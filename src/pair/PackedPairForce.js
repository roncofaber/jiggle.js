import { ljMix } from '../utils/mixingRules.js';
import { cellIndex } from '../boundary/wrap.js';
import { Force } from '../force/Force.js';
import { SpecialPairs } from '../core/SpecialPairs.js';
import { Topology } from '../core/Topology.js';
import { BlendPartners } from './BlendPartners.js';

function checkWeights(where, { lj, coul }) {
    for (const [key, w] of [['lj', lj], ['coul', coul]]) {
        SpecialPairs.checkWeights(`${where} ${key}`, w);
        if (w.some(v => v !== 0 && v !== 1)) throw new RangeError(`${where}: special ${key} weights must be 0 or 1, got ${w.join(', ')}`);
    }
}

// Cells per list radius in x and y; each column of the stencil reaches only the rows within the list radius of it.
const CX = 3, CY = 6;

// What a build fills: the packed sites, the lists and what they were built from (_seen: the topology's keys). ljType
// is not among them: it is the atoms' present types, which a KinematicSite shares.
const LIST = ['map', 'lx', 'ly', 'xp', 'yp', 'lx0', 'ly0', 'lq', 'lfx', 'lfy', '_lc', '_lt', '_lm', '_lfix', '_lcell', '_lb',
    'cStart', 'fStart', 'lStart', 'cj', 'cs', 'cx', 'fj', 'fs', 'fx', 'lj', 'ls', 'lxs', 'ltp', 'xa', 'xb', 'xsx', 'xsy',
    '_builtType', '_charged', '_mol', '_bonded', '_special', '_wl', '_wc', '_seen', 'n', 'nNear', 'nFar', 'nLJ', 'nX', '_px', '_H', '_W'];
const blank = v => (ArrayBuffer.isView(v) ? new v.constructor(v.length) : typeof v === 'number' ? 0 : null);

// DSF Coulomb and shifted-force Lennard-Jones over cell-sorted, packed copies of the sites.
// Per step the sites are gathered into local arrays in cell order, each site's y is kept unwrapped,
// and every listed pair carries the periodic y shift found at build time, so the pair loops have no
// minimum-image branch. Lists are CSR (i-major) Verlet lists, rebuilt when any site has moved more
// than skin/2. Coulomb pairs inside the cutoff at build are evaluated every step without a distance
// test. The rest, the skin shell, can only enter the cutoff during the list's life; they are evaluated
// every shellEvery-th step as an impulse of shellEvery times their force, which keeps the integrator
// time-reversible (shellEvery = 1 is exact).
// The LJ force is shifted in force/r, so it is the exact derivative of
// U(r) - U(rc) + fc (r^2 - rc^2) / 2 with fc = f(rc) the force/r at the cutoff.
// With a boundary periodic in x, x is handled like y (unwrapped, per-pair shift). Below r = clamp (default sqrt(3) Å)
// the LJ force is held at its value there.
// On a topology, pairs within one rigid molecule (level 4) and bonded pairs whose special weight is 0 are left out of
// the lists; special weights must be 0 or 1. With a kernel that has exclusion tables (EwaldKernel), left-out charged
// pairs get its correction every step, since the reciprocal sum includes them. LJ types (ljTypes by species name),
// charges and exclusions are read at each list build, and a topology edit that changes them or a change in atom count
// rebuilds the lists at the next evaluation. alwaysCharged flags neutral atoms kept in the Coulomb lists because they
// are charged between builds (electrodes); pairs between two anchored atoms have no LJ while both are fixed and in no
// rigid body. Atoms added later are not always charged, and are anchored when fixed.
export class PackedPairForce extends Force {
    constructor({ kernel, ljCutoff, skin = 2.0, shellEvery = 1, topology = null, ljTypes = {}, ljPairs = [], alwaysCharged = null, anchored = null, clamp = null }) {
        super();
        // r² = 3 exactly by default: sqrt(3) squared is not 3 in floating point, and the scenes' trajectories use 3.
        this.clamp2 = clamp === null ? 3 : clamp * clamp;
        this.k = kernel;
        this.rcC = kernel.rc;
        this.rcL = ljCutoff;
        this.rcL2 = ljCutoff * ljCutoff;
        this.skin = skin;
        this.shellEvery = shellEvery;
        const names = Object.keys(ljTypes), nt = names.length;
        this._typeOf = new Map(names.map((name, t) => [name, t]));
        this.nt = nt;
        this.a12 = new Float64Array(nt * nt);
        this.a6 = new Float64Array(nt * nt);
        this.fc = new Float64Array(nt * nt);
        const explicit = new Map();
        for (const { types: [a, b], epsilon, sigma } of ljPairs) {
            const ta = this._typeOf.get(a), tb = this._typeOf.get(b);
            if (ta === undefined || tb === undefined) throw new RangeError(`PackedPairForce: ljPairs ${a}-${b} names a species not in ljTypes`);
            explicit.set(ta * nt + tb, { epsilon, sigma });
            explicit.set(tb * nt + ta, { epsilon, sigma });
        }
        for (let i = 0; i < nt; i++) for (let j = 0; j < nt; j++) {
            const m = explicit.get(i * nt + j) ?? ljMix(ljTypes[names[i]], ljTypes[names[j]]);
            const s6 = m.sigma ** 6;
            const a12 = 48 * m.epsilon * s6 * s6, a6 = 24 * m.epsilon * s6;
            this.a12[i * nt + j] = a12;
            this.a6[i * nt + j] = a6;
            this.fc[i * nt + j] = a12 / this.rcL2 ** 7 - a6 / this.rcL2 ** 4;
        }
        this.ljType = new Int32Array(0);
        this.alwaysCharged = alwaysCharged ?? new Uint8Array(0);
        this.anchored = anchored ?? new Uint8Array(0);
        this._flagged = Math.min(this.alwaysCharged.length, this.anchored.length);
        this.topology = null;
        this._seen = { special: -1, species: -1, pos: -1, count: -1 };
        this._charged = new Uint8Array(0);
        this._builtType = new Int32Array(0);
        this._spare = null;
        this._blendPartners = null;
        if (topology) this.setSpecial(topology);
        this.stale = true;
        this.phase = 0;
        this.rebuilds = 0;
        this.buildMs = 0;
        this.n = 0;
        this.nNear = 0; this.nFar = 0; this.nLJ = 0;
        const c = 1 << 15;
        this.cj = new Int32Array(c); this.cs = new Float64Array(c); this.cx = new Float64Array(c);
        this.fj = new Int32Array(c); this.fs = new Float64Array(c); this.fx = new Float64Array(c);
        this.lj = new Int32Array(c); this.ls = new Float64Array(c); this.lxs = new Float64Array(c);
        this.ltp = new Uint16Array(c);
        this.xa = new Int32Array(256); this.xb = new Int32Array(256); this.xsx = new Float64Array(256); this.xsy = new Float64Array(256);
        this.nX = 0;
    }

    // Follows the topology's special pairs and weights, which must be 0 or 1 at every level.
    setSpecial(topology) {
        if (!(topology instanceof Topology)) throw new RangeError('PackedPairForce.setSpecial: give the simulation\'s topology');
        checkWeights('PackedPairForce.setSpecial', topology.weights);
        this.topology = topology;
        this._types(topology.sim.store);
        this.invalidate();
        return this;
    }

    invalidate() { this.stale = true; this._spare = null; }

    // The LJ tables of a force made for a larger species table (topology.defineSpecies). The clamp stays this force's:
    // its default comes from the smallest sigma, and an unused species must not change the system.
    adoptTypes(from) {
        for (const key of ['_typeOf', 'nt', 'a12', 'a6', 'fc']) this[key] = from[key];
        this.invalidate();
    }

    _grow(...names) {
        for (const name of names) {
            const old = this[name], next = new old.constructor(old.length * 2);
            next.set(old);
            this[name] = next;
        }
    }

    _buf(name, Type, length) {
        let b = this[name];
        if (!b || b.length < length) b = this[name] = new Type(Math.max(length, b ? b.length * 2 : 0));
        return b;
    }

    // The moved atom takes the removed one's flags; the topology renumbers its special pairs.
    onRemove(index, last, store) {
        this._flags(store);
        const { alwaysCharged: ac, anchored: an } = this;
        ac[index] = ac[last]; an[index] = an[last];
        ac[last] = 0; an[last] = 0;
        this._flagged = last;
        this.invalidate();
    }

    // An anchored atom set free takes part in LJ again, which the lists leave out.
    onSetFixed() { this.invalidate(); }

    // Atoms added since the flags were last sized: not always charged, anchored as store.fixed.
    _flags(store) {
        const { count, fixed } = store;
        if (this._flagged >= count) return;
        for (const name of ['alwaysCharged', 'anchored']) {
            const old = this[name];
            if (old.length < count) { const next = new Uint8Array(Math.max(count, 2 * old.length)); next.set(old); this[name] = next; }
        }
        for (let i = this._flagged; i < count; i++) { this.alwaysCharged[i] = 0; this.anchored[i] = fixed[i] ? 1 : 0; }
        this._flagged = count;
    }

    // Per-atom LJ type from the species, and from the special snapshot each atom's rigid molecule (its lowest index, -1
    // for none) and whether it has bonded partners whose weights leave the pair out.
    _types(store) {
        const { count, species } = store, typeOf = this._typeOf;
        if (this.ljType.length < count) this.ljType = new Int32Array(Math.max(count, 2 * this.ljType.length));
        const ljType = this.ljType;
        for (let i = 0; i < count; i++) ljType[i] = typeOf.get(species[i]) ?? -1;
        const top = this.topology, special = top?.special() ?? null;
        this._special = special;
        if (!special) return;
        const mol = this._buf('_mol', Int32Array, count), bonded = this._buf('_bonded', Uint8Array, count);
        checkWeights('PackedPairForce', top.weights);
        const { lj, coul } = top.weights, wl = this._wl = [1, ...lj, 0], wc = this._wc = [1, ...coul, 0];
        const out = [false, wl[1] === 0 || wc[1] === 0, wl[2] === 0 || wc[2] === 0, wl[3] === 0 || wc[3] === 0, false];
        const { start, partners, levels } = special;
        for (let i = 0; i < count; i++) {
            let m = -1, b = 0;
            for (let k = start[i], e = start[i + 1]; k < e; k++) {
                if (levels[k] === 4) { if (m < 0) m = i; if (partners[k] < m) m = partners[k]; }
                else if (out[levels[k]]) b = 1;
            }
            mol[i] = m; bonded[i] = b;
        }
    }

    // Lists go stale on a change in atom count, or on a topology edit that changes what they were built from: special
    // levels or weights, or an atom's LJ type or whether it is charged. During a transaction the lists of the state
    // before it are kept aside, and a rollback, which gives that state its key back, takes them up again, so the steps
    // after it are those of a simulation that never began the transaction.
    _current(store) {
        const top = this.topology, seen = this._seen;
        if (store.count !== seen.count) { this.stale = true; return; }
        if (!top || this.stale || (top._specialKey === seen.special && top._speciesKey === seen.species)) return;
        const spare = this._spare?._seen;
        if (spare && spare.count === store.count && spare.special === top._specialKey && spare.species === top._speciesKey) {
            this._swap();
            this.ljType.set(this._builtType.subarray(0, store.count));
            return;
        }
        if (top._specialKey === seen.special && top._posKey === seen.pos && this._sameSites(store)) { seen.species = top._speciesKey; return; }
        if (top._tx && this._spare?.tx !== top._txCount) { this._swap(); this._spare.tx = top._txCount; }
        this.stale = true;
    }

    _swap() {
        const spare = this._spare ??= {};
        for (const k of LIST) { const v = this[k]; this[k] = k in spare ? spare[k] : blank(v); spare[k] = v; }
        this._seen ??= { special: -1, species: -1, pos: -1, count: -1 };
    }

    // Whether every atom has the LJ type and the charged flag the lists were built with.
    _sameSites(store) {
        const { count, species, charge } = store, { _typeOf: typeOf, _builtType: built, _charged: charged, alwaysCharged } = this;
        for (let i = 0; i < count; i++) {
            if ((typeOf.get(species[i]) ?? -1) !== built[i] || (charge[i] !== 0 || alwaysCharged[i] ? 1 : 0) !== charged[i]) return false;
        }
        return true;
    }

    build(store, sim) {
        const t0 = performance.now();
        const { x, y, charge, fixed, body, count } = store;
        this._flags(store);
        this._types(store);
        const W = sim.width, H = sim.height, hH = 0.5 * H, hW = 0.5 * W;
        const px = !!sim.boundary?.periodicX, excl = !!this.k.exclusionFOverR;
        const { ljType, alwaysCharged, anchored, nt, _special: special } = this;
        const charged = this._buf('_charged', Uint8Array, count);
        for (let i = 0; i < count; i++) charged[i] = charge[i] !== 0 || alwaysCharged[i] ? 1 : 0;
        this._buf('_builtType', Int32Array, count).set(ljType.subarray(0, count));
        const top = this.topology, seen = this._seen;
        seen.count = count;
        if (top) { seen.special = top._specialKey; seen.species = top._speciesKey; seen.pos = top._posKey; }
        const molId = special ? this._mol : null, bonded = special ? this._bonded : null, wl = this._wl, wc = this._wc;
        const rl = Math.max(this.rcC, this.rcL) + this.skin, rl2 = rl * rl;
        const rC2 = (this.rcC + this.skin) ** 2, rL2 = (this.rcL + this.skin) ** 2;
        if (H < 2.5 * rl) throw new RangeError('height must be at least 2.5 times (cutoff + skin)');
        if (px && W < 2.5 * rl) throw new RangeError('a box periodic in x must be at least 2.5 times (cutoff + skin) wide');
        const nx = Math.max(1, Math.floor(W / (rl / CX))), ny = Math.floor(H / (rl / CY));
        const cw = W / nx, ch = H / ny;
        const reach = this._reach ??= new Int32Array(CX + 1);
        for (let ox = 0; ox <= CX; ox++) {
            const gx = Math.max(0, ox - 1) * cw;
            reach[ox] = Math.min(CY, Math.ceil(Math.sqrt(Math.max(0, rl2 - gx * gx)) / ch));
        }
        const nCells = nx * ny;
        const cellOf = this._buf('_cellOf', Int32Array, count).fill(-1, 0, count);
        const cstart = this._buf('_cstart', Int32Array, nCells + 1).fill(0, 0, nCells + 1);
        let n = 0;
        for (let i = 0; i < count; i++) {
            if (ljType[i] < 0 && charge[i] === 0 && !alwaysCharged[i]) continue;
            const c = cellIndex(x[i], W, nx, px) * ny + cellIndex(y[i], H, ny, true);
            cellOf[i] = c;
            cstart[c + 1]++;
            n++;
        }
        for (let c = 0; c < nx * ny; c++) cstart[c + 1] += cstart[c];
        const fill = this._buf('_fill', Int32Array, nCells);
        for (let c = 0; c < nCells; c++) fill[c] = cstart[c];
        const map = this._buf('map', Int32Array, n);
        for (let i = 0; i < count; i++) if (cellOf[i] >= 0) map[fill[cellOf[i]]++] = i;
        this.n = n;
        this.map = map;
        for (const name of ['lx', 'ly', 'xp', 'yp', 'lx0', 'ly0', 'lq', 'lfx', 'lfy']) this._buf(name, Float64Array, n);
        this.lfx.fill(0, 0, n); this.lfy.fill(0, 0, n);
        const lx = this.lx, ly = this.ly;
        const lc = this._buf('_lc', Uint8Array, n), lt = this._buf('_lt', Int32Array, n), lm = this._buf('_lm', Int32Array, n);
        const lfix = this._buf('_lfix', Uint8Array, n), lcell = this._buf('_lcell', Int32Array, n), lb = this._buf('_lb', Uint8Array, n);
        for (let a = 0; a < n; a++) {
            const m = map[a];
            lx[a] = x[m]; ly[a] = y[m]; this.xp[a] = x[m]; this.yp[a] = y[m]; this.lx0[a] = x[m]; this.ly0[a] = y[m];
            this.lq[a] = charge[m];
            lc[a] = charge[m] !== 0 || alwaysCharged[m] ? 1 : 0;
            lt[a] = ljType[m]; lm[a] = molId ? molId[m] : -1; lb[a] = bonded ? bonded[m] : 0; lfix[a] = anchored[m] && fixed[m] && body[m] < 0 ? 1 : 0; lcell[a] = cellOf[m];
        }
        this._buf('cStart', Int32Array, n + 1); this._buf('fStart', Int32Array, n + 1); this._buf('lStart', Int32Array, n + 1);
        let nC = 0, nF = 0, nL = 0, nX = 0;
        const nearLim = this.rcC * this.rcC;
        for (let a = 0; a < n; a++) {
            const c = lcell[a], ci = (c / ny) | 0, cj = c - ci * ny;
            const xa = lx[a], ya = ly[a], ca = lc[a], ta = lt[a], ma = lm[a], fa = lfix[a], ba = lb[a];
            for (let ox = 0; ox <= CX; ox++) {
                const yl = cj - reach[ox], yh = cj + reach[ox];
                let s1l = yl, s1h = yh, s2l = 0, s2h = -1;
                if (yl < 0) { s1l = 0; s2l = ny + yl; s2h = ny - 1; }
                else if (yh >= ny) { s1h = ny - 1; s2h = yh - ny; }
                let ax = ci + ox;
                if (ax >= nx) { if (!px) continue; ax -= nx; }
                const base = ax * ny;
                for (let span = 0; span < 2; span++) {
                    const lo = span ? s2l : s1l, hi = span ? s2h : s1h;
                    if (hi < lo) continue;
                    const bEnd = cstart[base + hi + 1];
                    // Within the own column only later sites pair with a; other columns hold each pair once.
                    for (let b = ox === 0 ? Math.max(a + 1, cstart[base + lo]) : cstart[base + lo]; b < bEnd; b++) {
                        let dx = xa - lx[b], sx = 0;
                        if (px) { if (dx > hW) sx = -W; else if (dx < -hW) sx = W; dx += sx; }
                        if (dx * dx >= rl2) continue;
                        let dy = ya - ly[b], sy = 0;
                        if (dy > hH) sy = -H; else if (dy < -hH) sy = H;
                        dy += sy;
                        const d2 = dx * dx + dy * dy;
                        if (d2 >= rl2) continue;
                        let outC = ma >= 0 && lm[b] === ma, outL = outC;
                        if (ba && lb[b]) {
                            const level = special.level(map[a], map[b]);
                            if (level) { outC = wc[level] === 0; outL = wl[level] === 0; }
                        }
                        if (d2 < rC2 && ca && lc[b] && !outC) {
                            if (d2 < nearLim) {
                                if (nC >= this.cj.length) this._grow('cj', 'cs', 'cx');
                                this.cj[nC] = b; this.cs[nC] = sy; if (px) this.cx[nC] = sx; nC++;
                            } else {
                                if (nF >= this.fj.length) this._grow('fj', 'fs', 'fx');
                                this.fj[nF] = b; this.fs[nF] = sy; if (px) this.fx[nF] = sx; nF++;
                            }
                        } else if (outC && excl && ca && lc[b]) {
                            if (nX >= this.xa.length) this._grow('xa', 'xb', 'xsx', 'xsy');
                            this.xa[nX] = a; this.xb[nX] = b; this.xsx[nX] = sx; this.xsy[nX++] = sy;
                        }
                        const tb = lt[b];
                        if (d2 < rL2 && ta >= 0 && tb >= 0 && !outL && !(fa && lfix[b])) {
                            if (nL >= this.lj.length) this._grow('lj', 'ls', 'lxs', 'ltp');
                            this.lj[nL] = b; this.ls[nL] = sy; if (px) this.lxs[nL] = sx; this.ltp[nL++] = ta * nt + tb;
                        }
                    }
                }
            }
            this.cStart[a + 1] = nC; this.fStart[a + 1] = nF; this.lStart[a + 1] = nL;
        }
        this.nNear = nC; this.nFar = nF; this.nLJ = nL; this.nX = nX;
        this._px = px;
        this.stale = false;
        this.rebuilds++;
        this.buildMs += performance.now() - t0;
    }

    _gather(store, sim) {
        const { x, y, charge } = store, { map, lx, ly, xp, yp, lx0, ly0, lq, lfx, lfy, n } = this;
        const H = sim.height, hh = 0.5 * H, W = sim.width, hw = 0.5 * W, lim = 0.25 * this.skin * this.skin;
        const px = !!sim.boundary?.periodicX;
        let moved = false;
        if (px) {
            for (let a = 0; a < n; a++) {
                const xx = x[map[a]];
                let e = xx - xp[a];
                if (e > hw) e -= W; else if (e < -hw) e += W;
                lx[a] += e;
                xp[a] = xx;
            }
        }
        for (let a = 0; a < n; a++) {
            const m = map[a];
            if (!px) lx[a] = x[m];
            const yy = y[m];
            let d = yy - yp[a];
            if (d > hh) d -= H; else if (d < -hh) d += H;
            ly[a] += d;
            yp[a] = yy;
            lq[a] = charge[m];
            lfx[a] = 0; lfy[a] = 0;
            const ex = lx[a] - lx0[a], ey = ly[a] - ly0[a];
            if (ex * ex + ey * ey > lim) moved = true;
        }
        return moved;
    }

    _prepare(store, sim) {
        this._current(store);
        if (this.stale || sim.height !== this._H || sim.width !== this._W) {
            this._H = sim.height;
            this._W = sim.width;
            this.build(store, sim);
        } else if (this._gather(store, sim)) {
            this.build(store, sim);
        }
    }

    // Near pairs are almost all inside the cutoff and the table is zero beyond it, so their loop stays
    // branch-free; most far pairs are still beyond the cutoff, so the far loop skips them.
    _coulomb(start, jj, ss, xs, outX, outY, skipBeyond, weight = 1) {
        const { lx, ly, lq, n } = this;
        const tab = this.k.table, tn = this.k.n, scale = tn / this.k.rc2;
        for (let a = 0; a < n; a++) {
            const qa = weight * lq[a];
            if (qa === 0) continue;
            const xa = lx[a], ya = ly[a];
            let fxa = 0, fya = 0;
            for (let p = start[a], e = start[a + 1]; p < e; p++) {
                const b = jj[p];
                const dx = xa - lx[b] + xs[p], dy = ya - ly[b] + ss[p];
                const u = (dx * dx + dy * dy) * scale;
                if (skipBeyond && u >= tn) continue;
                const t = u < tn ? u | 0 : tn;
                const f = qa * lq[b] * (tab[t] + (tab[t + 1] - tab[t]) * (u - t));
                const gx = f * dx, gy = f * dy;
                fxa += gx; fya += gy; outX[b] -= gx; outY[b] -= gy;
            }
            outX[a] += fxa; outY[a] += fya;
        }
    }

    // The walled (non-periodic x) copy without x shifts: reading them costs about 6% of a hero step.
    _coulombWalled(start, jj, ss, outX, outY, skipBeyond, weight = 1) {
        const { lx, ly, lq, n } = this;
        const tab = this.k.table, tn = this.k.n, scale = tn / this.k.rc2;
        for (let a = 0; a < n; a++) {
            const qa = weight * lq[a];
            if (qa === 0) continue;
            const xa = lx[a], ya = ly[a];
            let fxa = 0, fya = 0;
            for (let p = start[a], e = start[a + 1]; p < e; p++) {
                const b = jj[p];
                const dx = xa - lx[b], dy = ya - ly[b] + ss[p];
                const u = (dx * dx + dy * dy) * scale;
                if (skipBeyond && u >= tn) continue;
                const t = u < tn ? u | 0 : tn;
                const f = qa * lq[b] * (tab[t] + (tab[t + 1] - tab[t]) * (u - t));
                const gx = f * dx, gy = f * dy;
                fxa += gx; fya += gy; outX[b] -= gx; outY[b] -= gy;
            }
            outX[a] += fxa; outY[a] += fya;
        }
    }

    _exclusions(outX, outY) {
        const { lx, ly, lq, xa, xb, xsx, xsy, nX, k } = this;
        for (let p = 0; p < nX; p++) {
            const a = xa[p], b = xb[p], dx = lx[a] - lx[b] + xsx[p], dy = ly[a] - ly[b] + xsy[p];
            const f = lq[a] * lq[b] * k.exclusionFOverR(dx * dx + dy * dy);
            outX[a] += f * dx; outY[a] += f * dy; outX[b] -= f * dx; outY[b] -= f * dy;
        }
    }

    apply(store, sim) {
        this._prepare(store, sim);
        const { lfx, lfy } = this;
        if (this._px) {
            this._coulomb(this.cStart, this.cj, this.cs, this.cx, lfx, lfy);
            if (this.phase === 0) this._coulomb(this.fStart, this.fj, this.fs, this.fx, lfx, lfy, true, this.shellEvery);
        } else {
            this._coulombWalled(this.cStart, this.cj, this.cs, lfx, lfy);
            if (this.phase === 0) this._coulombWalled(this.fStart, this.fj, this.fs, lfx, lfy, true, this.shellEvery);
        }
        this.phase = (this.phase + 1) % this.shellEvery;
        if (this.nX) this._exclusions(lfx, lfy);
        const { lx, ly, lStart, lj, ltp, a12, a6, fc, ls, lxs, rcL2, n, _px: px, clamp2 } = this;
        for (let a = 0; a < n; a++) {
            const xa = lx[a], ya = ly[a];
            let fxa = 0, fya = 0;
            for (let p = lStart[a], e = lStart[a + 1]; p < e; p++) {
                const b = lj[p], tp = ltp[p];
                const dx = xa - lx[b] + (px ? lxs[p] : 0), dy = ya - ly[b] + ls[p];
                let d2 = dx * dx + dy * dy;
                if (d2 >= rcL2) continue;
                if (d2 < clamp2) d2 = clamp2;
                const r2i = 1 / d2, r6i = r2i * r2i * r2i;
                const f = r2i * (a12[tp] * r6i * r6i - a6[tp] * r6i) - fc[tp];
                const gx = f * dx, gy = f * dy;
                fxa += gx; fya += gy; lfx[b] -= gx; lfy[b] -= gy;
            }
            lfx[a] += fxa; lfy[a] += fya;
        }
        const { fx, fy } = store, map = this.map;
        for (let a = 0; a < n; a++) { const m = map[a]; fx[m] += lfx[a]; fy[m] += lfy[a]; }
        if (sim.topology?._blendCount) this._blendCorrection(store, sim, fx, fy);
    }

    // The LJ part of the pair blends (topology.setBlend): adds the forces to fx and fy when given, or else returns the
    // energy, with the lists brought up to date first as apply and potentialEnergy do.
    blendCorrection(store, sim, fx = null, fy = null) {
        if (!sim.topology?._blendCount) return 0;
        this._prepare(store, sim);
        return this._blendCorrection(store, sim, fx, fy);
    }

    // After _prepare, which the partner list's validity rests on. The blended atoms' partners come from a scan at the LJ
    // cutoff plus two skins, kept while the lists stand and no blended atom has moved half a skin: a listed site moves
    // at most a skin meanwhile, and a blended atom need not be a site.
    _blendCorrection(store, sim, fx, fy) {
        const top = sim.topology;
        const b = this._blendPartners ??= new BlendPartners(), ljType = this.ljType;
        if (b.stale(this.rebuilds, top._specialKey, top._speciesKey, top._posKey, store.count, top._blendKey) || b.moved(store, sim, top, 0.25 * this.skin * this.skin)) {
            b.build(store, sim, top, this.rcL + 2 * this.skin, j => ljType[j] >= 0);
        }
        return b.correct(store, sim, top, this, ljType, this.rcL2, fx, fy);
    }

    _blendType(name) { return this._typeOf.get(name) ?? -1; }

    _blendScale(i, j) {
        const an = this.anchored, special = this._special;
        if (an[i] && an[j]) return 0;
        return special ? this._wl[special.level(i, j)] : 1;
    }

    _blendPair(ta, tb, d2, i, j, energy) {
        const tp = ta * this.nt + tb, { a12, a6, fc, rcL2, clamp2 } = this;
        const r2 = d2 < clamp2 ? clamp2 : d2;
        if (!energy) { const r2i = 1 / r2, r6i = r2i * r2i * r2i; return r2i * (a12[tp] * r6i * r6i - a6[tp] * r6i) - fc[tp]; }
        const i6 = 1 / (r2 * r2 * r2), c6 = 1 / (rcL2 * rcL2 * rcL2);
        let u = a12[tp] / 12 * i6 * i6 - a6[tp] / 6 * i6 - (a12[tp] / 12 * c6 * c6 - a6[tp] / 6 * c6) + fc[tp] * (r2 - rcL2) / 2;
        if (d2 < clamp2) u += (i6 / r2 * (a12[tp] * i6 - a6[tp]) - fc[tp]) * (clamp2 - d2) / 2;
        return u;
    }

    potentialEnergy(store, sim) {
        this._prepare(store, sim);
        const { lx, ly, lq, n, k, rcL2, _px: px } = this;
        let lj = 0;
        const et = k.eTable, tn = k.n, krc2 = k.rc2;
        const sum = (start, jj, ss, xs) => {
            let e = 0;
            for (let a = 0; a < n; a++) {
                const xa = lx[a], ya = ly[a], qa = lq[a];
                for (let p = start[a], end = start[a + 1]; p < end; p++) {
                    const b = jj[p], dx = xa - lx[b] + (px ? xs[p] : 0), dy = ya - ly[b] + ss[p];
                    const u = (dx * dx + dy * dy) / krc2 * tn, t = u | 0;
                    if (t < tn) e += qa * lq[b] * (et[t] + (et[t + 1] - et[t]) * (u - t));
                }
            }
            return e;
        };
        let coul = sum(this.cStart, this.cj, this.cs, this.cx) + sum(this.fStart, this.fj, this.fs, this.fx);
        for (let p = 0; p < this.nX; p++) {
            const a = this.xa[p], b = this.xb[p], dx = lx[a] - lx[b] + this.xsx[p], dy = ly[a] - ly[b] + this.xsy[p];
            coul += lq[a] * lq[b] * k.exclusionEnergyR2(dx * dx + dy * dy);
        }
        const { lStart, lj: lji, ltp, a12, a6, fc, ls, lxs, clamp2 } = this;
        const rc4 = rcL2 * rcL2;
        for (let a = 0; a < n; a++) {
            for (let p = lStart[a]; p < lStart[a + 1]; p++) {
                const b = lji[p], tp = ltp[p], dx = lx[a] - lx[b] + (px ? lxs[p] : 0), dy = ly[a] - ly[b] + ls[p];
                const d2 = dx * dx + dy * dy;
                if (d2 >= rcL2) continue;
                // Below the clamp the force is held at its value there, so the energy continues linearly in r².
                const r2 = d2 < clamp2 ? clamp2 : d2, i6 = 1 / (r2 * r2 * r2), c6 = 1 / (rc4 * rcL2);
                const u = a12[tp] / 12 * i6 * i6 - a6[tp] / 6 * i6;
                const uc = a12[tp] / 12 * c6 * c6 - a6[tp] / 6 * c6;
                lj += u - uc + fc[tp] * (r2 - rcL2) / 2;
                if (d2 < clamp2) lj += (i6 / r2 * (a12[tp] * i6 - a6[tp]) - fc[tp]) * (clamp2 - d2) / 2;
            }
        }
        if (sim.topology?._blendCount) lj += this._blendCorrection(store, sim, null, null);
        return { coulomb: coul, lj };
    }
}
