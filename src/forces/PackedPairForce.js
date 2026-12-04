import { ljMix } from '../utils/mixingRules.js';

const CELLS = 2;

// DSF Coulomb and shifted-force Lennard-Jones over cell-sorted, packed copies of the sites.
// Per step the sites are gathered into local arrays in cell order, each site's y is kept unwrapped,
// and every listed pair carries the periodic y shift found at build time, so the pair loops have no
// minimum-image branch. Lists are CSR (i-major) Verlet lists, rebuilt when any site has moved more
// than skin/2. Coulomb pairs closer than nearRadius + skin at build are evaluated every step; the
// rest ("far") every farEvery-th step with the force reused in between.
// The LJ force is shifted in force/r, so it is the exact derivative of
// U(r) - U(rc) + fc (r^2 - rc^2) / 2 with fc = f(rc) the force/r at the cutoff.
export class PackedPairForce {
    constructor({ kernel, ljCutoff, skin = 2.0, nearRadius = 3.5, farEvery = 2, farScheme = 'hold',
                  ljType, ljTypes, ljPairs = [], molId, alwaysCharged, anchored }) {
        this.k = kernel;
        this.rcC = kernel.rc;
        this.rcL = ljCutoff;
        this.rcL2 = ljCutoff * ljCutoff;
        this.skin = skin;
        this.nearRadius = nearRadius;
        if (!['hold', 'respa'].includes(farScheme)) throw new RangeError(`Unknown farScheme: ${farScheme}`);
        this.farEvery = farEvery;
        this.farScheme = farScheme;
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
        this.needFar = true;
        this.phase = 0;
        this.rebuilds = 0;
        this.buildMs = 0;
        this.n = 0;
        this.nNear = 0; this.nFar = 0; this.nLJ = 0;
        const c = 1 << 15;
        this.cj = new Int32Array(c); this.cs = new Float64Array(c);
        this.fj = new Int32Array(c); this.fs = new Float64Array(c);
        this.lj = new Int32Array(c); this.ls = new Float64Array(c);
        this.ltp = new Uint16Array(c);
    }

    invalidate() { this.stale = true; }

    invalidateFar() { this.needFar = true; }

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

    build(store, sim) {
        const t0 = performance.now();
        const { x, y, charge, count } = store;
        const W = sim.width, H = sim.height, hH = 0.5 * H;
        const { ljType, molId, alwaysCharged, anchored, nt } = this;
        const rl = Math.max(this.rcC, this.rcL) + this.skin, rl2 = rl * rl;
        const rC2 = (this.rcC + this.skin) ** 2, rL2 = (this.rcL + this.skin) ** 2;
        const nx = Math.max(1, Math.floor(W / (rl / CELLS))), ny = Math.floor(H / (rl / CELLS));
        if (ny < 2 * CELLS + 1) throw new RangeError('height must be at least 3 times (cutoff + skin)');
        const cw = W / nx, ch = H / ny;
        const nCells = nx * ny;
        const cellOf = this._buf('_cellOf', Int32Array, count).fill(-1, 0, count);
        const cstart = this._buf('_cstart', Int32Array, nCells + 1).fill(0, 0, nCells + 1);
        let n = 0;
        for (let i = 0; i < count; i++) {
            if (ljType[i] < 0 && charge[i] === 0 && !alwaysCharged[i]) continue;
            const c = Math.min(nx - 1, Math.max(0, (x[i] / cw) | 0)) * ny + Math.min(ny - 1, Math.max(0, (y[i] / ch) | 0));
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
        for (const name of ['lx', 'ly', 'yp', 'lx0', 'ly0', 'lq', 'lfx', 'lfy', 'lffx', 'lffy']) this._buf(name, Float64Array, n);
        this.lfx.fill(0, 0, n); this.lfy.fill(0, 0, n);
        const lx = this.lx, ly = this.ly;
        const lc = this._buf('_lc', Uint8Array, n), lt = this._buf('_lt', Int32Array, n), lm = this._buf('_lm', Int32Array, n);
        const lfix = this._buf('_lfix', Uint8Array, n), lcell = this._buf('_lcell', Int32Array, n);
        for (let a = 0; a < n; a++) {
            const m = map[a];
            lx[a] = x[m]; ly[a] = y[m]; this.yp[a] = y[m]; this.lx0[a] = x[m]; this.ly0[a] = y[m];
            this.lq[a] = charge[m];
            lc[a] = charge[m] !== 0 || alwaysCharged[m] ? 1 : 0;
            lt[a] = ljType[m]; lm[a] = molId[m]; lfix[a] = anchored[m]; lcell[a] = cellOf[m];
        }
        this._buf('cStart', Int32Array, n + 1); this._buf('fStart', Int32Array, n + 1); this._buf('lStart', Int32Array, n + 1);
        let nC = 0, nF = 0, nL = 0;
        const nearLim = this.nearRadius > 0 ? (this.nearRadius + this.skin) ** 2 : Infinity;
        for (let a = 0; a < n; a++) {
            const c = lcell[a], ci = (c / ny) | 0, cj = c - ci * ny;
            const xa = lx[a], ya = ly[a], ca = lc[a], ta = lt[a], ma = lm[a], fa = lfix[a];
            const yl = cj - CELLS, yh = cj + CELLS;
            let s1l = yl, s1h = yh, s2l = 0, s2h = -1;
            if (yl < 0) { s1l = 0; s2l = ny + yl; s2h = ny - 1; }
            else if (yh >= ny) { s1h = ny - 1; s2h = yh - ny; }
            for (let ox = 0; ox <= CELLS; ox++) {
                const ax = ci + ox;
                if (ax < 0 || ax >= nx) continue;
                const base = ax * ny;
                for (let span = 0; span < 2; span++) {
                    const lo = span ? s2l : s1l, hi = span ? s2h : s1h;
                    if (hi < lo) continue;
                    const bEnd = cstart[base + hi + 1];
                    for (let b = Math.max(a + 1, cstart[base + lo]); b < bEnd; b++) {
                        const dx = xa - lx[b];
                        if (dx * dx >= rl2) continue;
                        let dy = ya - ly[b], sy = 0;
                        if (dy > hH) sy = -H; else if (dy < -hH) sy = H;
                        dy += sy;
                        const d2 = dx * dx + dy * dy;
                        if (d2 >= rl2) continue;
                        if (d2 < rC2 && ca && lc[b] && !(ma >= 0 && lm[b] === ma)) {
                            if (d2 < nearLim) {
                                if (nC >= this.cj.length) this._grow('cj', 'cs');
                                this.cj[nC] = b; this.cs[nC++] = sy;
                            } else {
                                if (nF >= this.fj.length) this._grow('fj', 'fs');
                                this.fj[nF] = b; this.fs[nF++] = sy;
                            }
                        }
                        const tb = lt[b];
                        if (d2 < rL2 && ta >= 0 && tb >= 0 && !(fa && lfix[b])) {
                            if (nL >= this.lj.length) this._grow('lj', 'ls', 'ltp');
                            this.lj[nL] = b; this.ls[nL] = sy; this.ltp[nL++] = ta * nt + tb;
                        }
                    }
                }
            }
            this.cStart[a + 1] = nC; this.fStart[a + 1] = nF; this.lStart[a + 1] = nL;
        }
        this.nNear = nC; this.nFar = nF; this.nLJ = nL;
        this.needFar = true;
        this.stale = false;
        this.rebuilds++;
        this.buildMs += performance.now() - t0;
    }

    _gather(store, sim) {
        const { x, y, charge } = store, { map, lx, ly, yp, lx0, ly0, lq, lfx, lfy, n } = this;
        const H = sim.height, hh = 0.5 * H, lim = 0.25 * this.skin * this.skin;
        let moved = false;
        for (let a = 0; a < n; a++) {
            const m = map[a];
            lx[a] = x[m];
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

    // Near pairs are almost all inside the cutoff, so their loop stays branch-free; most far pairs lie
    // in the skin beyond it, where the force is zero, so the far loop skips them.
    _coulomb(start, jj, ss, outX, outY, skipBeyond) {
        const { lx, ly, lq, n } = this;
        const tab = this.k.table, tn = this.k.n, scale = tn / this.k.rc2;
        for (let a = 0; a < n; a++) {
            const qa = lq[a];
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

    apply(store, sim) {
        this._prepare(store, sim);
        const { lfx, lfy, n } = this;
        this._coulomb(this.cStart, this.cj, this.cs, lfx, lfy);
        if (this.nFar && this.farScheme === 'respa') {
            // Impulse r-RESPA: the far force, evaluated every farEvery-th step, kicks with farEvery times its
            // weight there and not at all in between, which keeps velocity Verlet time-reversible.
            if (this.phase === 0) {
                this.lffx.fill(0, 0, n); this.lffy.fill(0, 0, n);
                this._coulomb(this.fStart, this.fj, this.fs, this.lffx, this.lffy, true);
                const { lffx, lffy } = this, w = this.farEvery;
                for (let a = 0; a < n; a++) { lfx[a] += w * lffx[a]; lfy[a] += w * lffy[a]; }
            }
            this.phase = (this.phase + 1) % this.farEvery;
        } else if (this.nFar) {
            if (this.needFar || this.phase === 0) {
                this.lffx.fill(0, 0, n); this.lffy.fill(0, 0, n);
                this._coulomb(this.fStart, this.fj, this.fs, this.lffx, this.lffy, true);
                this.needFar = false;
                this.phase = 0;
            }
            this.phase = (this.phase + 1) % this.farEvery;
            const { lffx, lffy } = this;
            for (let a = 0; a < n; a++) { lfx[a] += lffx[a]; lfy[a] += lffy[a]; }
        }
        const { lx, ly, lStart, lj, ltp, a12, a6, fc, ls, rcL2 } = this;
        for (let a = 0; a < n; a++) {
            const xa = lx[a], ya = ly[a];
            let fxa = 0, fya = 0;
            for (let p = lStart[a], e = lStart[a + 1]; p < e; p++) {
                const b = lj[p], tp = ltp[p];
                const dx = xa - lx[b], dy = ya - ly[b] + ls[p];
                let d2 = dx * dx + dy * dy;
                if (d2 >= rcL2) continue;
                if (d2 < 3) d2 = 3;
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
        const { lx, ly, lq, n, k, rcL2 } = this;
        let lj = 0;
        const sum = (start, jj, ss) => {
            let e = 0;
            for (let a = 0; a < n; a++) {
                for (let p = start[a]; p < start[a + 1]; p++) {
                    const b = jj[p], dx = lx[a] - lx[b], dy = ly[a] - ly[b] + ss[p];
                    e += lq[a] * lq[b] * k.energyR2(dx * dx + dy * dy);
                }
            }
            return e;
        };
        const coul = sum(this.cStart, this.cj, this.cs) + sum(this.fStart, this.fj, this.fs);
        const { lStart, lj: lji, ltp, a12, a6, fc, ls } = this;
        const rc4 = rcL2 * rcL2;
        for (let a = 0; a < n; a++) {
            for (let p = lStart[a]; p < lStart[a + 1]; p++) {
                const b = lji[p], tp = ltp[p], dx = lx[a] - lx[b], dy = ly[a] - ly[b] + ls[p];
                let d2 = dx * dx + dy * dy;
                if (d2 >= rcL2) continue;
                if (d2 < 3) d2 = 3;
                const i6 = 1 / (d2 * d2 * d2), c6 = 1 / (rc4 * rcL2);
                const u = a12[tp] / 12 * i6 * i6 - a6[tp] / 6 * i6;
                const uc = a12[tp] / 12 * c6 * c6 - a6[tp] / 6 * c6;
                lj += u - uc + fc[tp] * (d2 - rcL2) / 2;
            }
        }
        return { coulomb: coul, lj };
    }
}
