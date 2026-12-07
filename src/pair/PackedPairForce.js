import { ljMix } from '../utils/mixingRules.js';
import { Force } from '../force/Force.js';

// Cells per list radius in x and y; each column of the stencil reaches only the rows within the list radius of it.
const CX = 3, CY = 6;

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
// With a boundary periodic in x, x is handled like y (unwrapped, per-pair shift). With a kernel that has
// exclusion tables (EwaldKernel), same-molecule pairs get its correction every step, since the reciprocal
// sum includes them. Below r = clamp (default sqrt(3) Å) the LJ force is held at its value there. Pairs within one
// molecule (molId) are left out, so createSystem needs no setSpecial for rigid molecules (excludesMolecules).
export class PackedPairForce extends Force {
    excludesMolecules = true;

    constructor({ kernel, ljCutoff, skin = 2.0, shellEvery = 1, ljType, ljTypes, ljPairs = [], molId, alwaysCharged, anchored, clamp = null }) {
        super();
        // r² = 3 exactly by default: sqrt(3) squared is not 3 in floating point, and the scenes' trajectories use 3.
        this.clamp2 = clamp === null ? 3 : clamp * clamp;
        this.k = kernel;
        this.rcC = kernel.rc;
        this.rcL = ljCutoff;
        this.rcL2 = ljCutoff * ljCutoff;
        this.skin = skin;
        this.shellEvery = shellEvery;
        this.ljType = ljType;
        this.molId = molId;
        this.alwaysCharged = alwaysCharged;
        this.anchored = anchored;
        const nt = ljTypes.length;
        this.nt = nt;
        this.a12 = new Float64Array(nt * nt);
        this.a6 = new Float64Array(nt * nt);
        this.fc = new Float64Array(nt * nt);
        const explicit = new Map();
        for (const { types: [a, b], epsilon, sigma } of ljPairs) {
            explicit.set(a * nt + b, { epsilon, sigma });
            explicit.set(b * nt + a, { epsilon, sigma });
        }
        for (let i = 0; i < nt; i++) for (let j = 0; j < nt; j++) {
            const m = explicit.get(i * nt + j) ?? ljMix(ljTypes[i], ljTypes[j]);
            const s6 = m.sigma ** 6;
            const a12 = 48 * m.epsilon * s6 * s6, a6 = 24 * m.epsilon * s6;
            this.a12[i * nt + j] = a12;
            this.a6[i * nt + j] = a6;
            this.fc[i * nt + j] = a12 / this.rcL2 ** 7 - a6 / this.rcL2 ** 4;
        }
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

    invalidate() { this.stale = true; }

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

    // Its type, molecule and charge arrays are sized when it is made.
    assertRemovable() {
        throw new RangeError('PackedPairForce (the lj/sf pair styles) cannot remove atoms; build the system without them');
    }

    build(store, sim) {
        const t0 = performance.now();
        const { x, y, charge, count } = store;
        if (count > this.ljType.length) throw new RangeError('PackedPairForce (the lj/sf pair styles): atoms added after it was made; build the system with them');
        const W = sim.width, H = sim.height, hH = 0.5 * H, hW = 0.5 * W;
        const px = !!sim.boundary?.periodicX, excl = !!this.k.exclusionFOverR;
        const { ljType, molId, alwaysCharged, anchored, nt } = this;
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
            const xi = px ? x[i] - W * Math.floor(x[i] / W) : x[i];
            const c = Math.min(nx - 1, Math.max(0, (xi / cw) | 0)) * ny + Math.min(ny - 1, Math.max(0, (y[i] / ch) | 0));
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
        const lfix = this._buf('_lfix', Uint8Array, n), lcell = this._buf('_lcell', Int32Array, n);
        for (let a = 0; a < n; a++) {
            const m = map[a];
            lx[a] = x[m]; ly[a] = y[m]; this.xp[a] = x[m]; this.yp[a] = y[m]; this.lx0[a] = x[m]; this.ly0[a] = y[m];
            this.lq[a] = charge[m];
            lc[a] = charge[m] !== 0 || alwaysCharged[m] ? 1 : 0;
            lt[a] = ljType[m]; lm[a] = molId[m]; lfix[a] = anchored[m]; lcell[a] = cellOf[m];
        }
        this._buf('cStart', Int32Array, n + 1); this._buf('fStart', Int32Array, n + 1); this._buf('lStart', Int32Array, n + 1);
        let nC = 0, nF = 0, nL = 0, nX = 0;
        const nearLim = this.rcC * this.rcC;
        for (let a = 0; a < n; a++) {
            const c = lcell[a], ci = (c / ny) | 0, cj = c - ci * ny;
            const xa = lx[a], ya = ly[a], ca = lc[a], ta = lt[a], ma = lm[a], fa = lfix[a];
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
                        const same = ma >= 0 && lm[b] === ma;
                        if (d2 < rC2 && ca && lc[b] && !same) {
                            if (d2 < nearLim) {
                                if (nC >= this.cj.length) this._grow('cj', 'cs', 'cx');
                                this.cj[nC] = b; this.cs[nC] = sy; if (px) this.cx[nC] = sx; nC++;
                            } else {
                                if (nF >= this.fj.length) this._grow('fj', 'fs', 'fx');
                                this.fj[nF] = b; this.fs[nF] = sy; if (px) this.fx[nF] = sx; nF++;
                            }
                        } else if (same && excl && ca && lc[b]) {
                            if (nX >= this.xa.length) this._grow('xa', 'xb', 'xsx', 'xsy');
                            this.xa[nX] = a; this.xb[nX] = b; this.xsx[nX] = sx; this.xsy[nX++] = sy;
                        }
                        const tb = lt[b];
                        if (d2 < rL2 && ta >= 0 && tb >= 0 && !(fa && lfix[b])) {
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
        return { coulomb: coul, lj };
    }
}
