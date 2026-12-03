import { SlabBoundary } from '../boundaries/SlabBoundary.js';

// A_ii = e(selfRadius = 1 A) keeps A positive definite (lambda_min 1.1 on the initial lattice) and sets the capacitance.
// Add before the Coulomb force: the charges it solves make that force the exact derivative of E = U_coul - sum q V.
export class ConstantPotential {
    constructor({ coulomb, left, right, potential = 0, every = 4, tolerance = 1e-6,
                  maxIterations = 200, selfRadius = 1.0 }) {
        if (!Number.isInteger(every) || every <= 0) throw new RangeError('every must be a positive integer');
        if (!Number.isFinite(tolerance) || tolerance <= 0) throw new RangeError('tolerance must be finite and positive');
        if (!Number.isInteger(maxIterations) || maxIterations <= 0) throw new RangeError('maxIterations must be a positive integer');
        if (!Number.isFinite(selfRadius) || selfRadius < 0) throw new RangeError('selfRadius must be finite and non-negative');
        this.coulomb       = coulomb;
        this.every         = every;
        this.tolerance     = tolerance;
        this.maxIterations = maxIterations;
        this.diag          = coulomb.energy(selfRadius);
        this.gold          = Int32Array.from([...left, ...right]);
        this.nLeft         = left.length;
        const n = this.gold.length;
        this.n    = n;
        this.volt = new Float64Array(n);
        this.phi  = new Float64Array(n);
        this.x    = new Float64Array(n);
        this.y    = new Float64Array(n);
        this._r   = new Float64Array(n);
        this._p   = new Float64Array(n);
        this._Ap  = new Float64Array(n);
        this._b   = new Float64Array(n);
        this._ones = new Float64Array(n).fill(1);
        this._rowStart = new Int32Array(n + 1);
        this._cols = new Int32Array(n * 64);
        this._vals = new Float64Array(n * 64);
        this._since = 0;
        this._stale = true;
        this.solves = 0;
        this.iterations = 0;
        this.failures = 0;
        this._ys = new Int32Array(3);
        this.setPotential(potential);
    }

    setPotential(dV) {
        if (!Number.isFinite(dV)) throw new RangeError('potential must be finite');
        this.potential = dV;
        this.volt.fill(dV / 2, 0, this.nLeft);
        this.volt.fill(-dV / 2, this.nLeft);
        this._stale = true;
    }

    apply(store, sim) {
        if (this._stale || ++this._since >= this.every) this.update(store, sim);
    }

    update(store, sim) {
        const bc = sim.boundary;
        if (bc?.isPeriodic && !(bc instanceof SlabBoundary)) {
            throw new Error('ConstantPotential needs a boundary that is not periodic in x');
        }
        this._assemble(store, sim);
        this._electrolytePotential(store, sim);
        const { n, x, y, _b, _ones, phi, volt } = this;
        for (let a = 0; a < n; a++) _b[a] = volt[a] - phi[a];
        const ix = this._solve(x, _b), iy = this._solve(y, _ones);
        this._since = 0;
        if (ix < 0 || iy < 0) {
            this.failures++;
            x.fill(0);
            y.fill(0);
            return;
        }
        this.iterations += ix + iy;
        this.solves++;
        let sx = 0, sy = 0;
        for (let a = 0; a < n; a++) { sx += x[a]; sy += y[a]; }
        const mu = sx / sy;
        const { charge } = store;
        for (let a = 0; a < n; a++) charge[this.gold[a]] = x[a] - mu * y[a];
        this._stale = false;
    }

    onResize() { this._stale = true; }

    _solve(q, b) {
        const it = this._cg(q, b);
        if (it >= 0) return it;
        q.fill(0);
        return this._cg(q, b);
    }

    _assemble(store, sim) {
        const { x, y } = store;
        const { n, gold, coulomb, _rowStart } = this;
        const rc2 = coulomb.rc2, H = sim.height;
        const bc = sim.boundary, wrap = bc?.isPeriodic ?? false;
        let cols = this._cols, vals = this._vals, nnz = 0;
        for (let a = 0; a < n; a++) {
            _rowStart[a] = nnz;
            const i = gold[a], xi = x[i], yi = y[i];
            if (nnz + n > cols.length) {
                const grown = new Int32Array(cols.length * 2), grownV = new Float64Array(cols.length * 2);
                grown.set(cols); grownV.set(vals);
                this._cols = cols = grown; this._vals = vals = grownV;
            }
            for (let b = a + 1; b < n; b++) {
                const j = gold[b];
                const dx = xi - x[j];
                if (dx * dx >= rc2) continue;
                let dy = yi - y[j];
                if (wrap) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 < rc2) { cols[nnz] = b; vals[nnz++] = coulomb.energyR2(d2); }
            }
        }
        _rowStart[n] = nnz;
    }

    _electrolytePotential(store, sim) {
        const { x, y, charge, count } = store;
        const { n, gold, coulomb, phi } = this;
        const rc = coulomb.rc, rc2 = coulomb.rc2, H = sim.height;
        const bc = sim.boundary, wrap = bc?.isPeriodic ?? false;

        if (!this._isGold || this._isGold.length < count) this._isGold = new Uint8Array(count);
        const isGold = this._isGold.fill(0);
        for (let a = 0; a < n; a++) isGold[gold[a]] = 1;

        const nx = Math.max(1, Math.floor(sim.width / rc));
        const ny = Math.max(1, Math.floor(sim.height / rc));
        const cellW = sim.width / nx, cellH = sim.height / ny;
        if (!this._head || this._head.length !== nx * ny) this._head = new Int32Array(nx * ny);
        if (!this._next || this._next.length < count) this._next = new Int32Array(count);
        const head = this._head.fill(-1), next = this._next;
        const cx = v => Math.min(nx - 1, Math.max(0, (v / cellW) | 0));
        const cy = v => Math.min(ny - 1, Math.max(0, (v / cellH) | 0));
        for (let j = 0; j < count; j++) {
            if (isGold[j] || charge[j] === 0) continue;
            const c = cx(x[j]) * ny + cy(y[j]);
            next[j] = head[c];
            head[c] = j;
        }

        const ys = this._ys;
        for (let a = 0; a < n; a++) {
            const i = gold[a], xi = x[i], yi = y[i];
            const ci = cx(xi), cj = cy(yi);
            let nys = 0;
            if (wrap && ny < 3) for (let k = 0; k < ny; k++) ys[nys++] = k;
            else for (let o = -1; o <= 1; o++) {
                const ay = wrap ? (cj + o + ny) % ny : cj + o;
                if (ay >= 0 && ay < ny) ys[nys++] = ay;
            }
            let v = 0;
            for (let ox = -1; ox <= 1; ox++) {
                const ax = ci + ox;
                if (ax < 0 || ax >= nx) continue;
                for (let m = 0; m < nys; m++) {
                    const ay = ys[m];
                    for (let j = head[ax * ny + ay]; j !== -1; j = next[j]) {
                        const dx = xi - x[j];
                        let dy = yi - y[j];
                        if (wrap) dy -= H * Math.round(dy / H);
                        const d2 = dx * dx + dy * dy;
                        if (d2 < rc2) v += charge[j] * coulomb.energyR2(d2);
                    }
                }
            }
            const p = coulomb.probe;
            if (p) {
                const dx = xi - p.x;
                let dy = yi - p.y;
                if (wrap) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 < rc2) v += p.q * coulomb.energyR2(d2);
            }
            phi[a] = v;
        }
    }

    _matvec(v, out) {
        const { n, diag, _rowStart, _cols, _vals } = this;
        for (let a = 0; a < n; a++) out[a] = diag * v[a];
        for (let a = 0; a < n; a++) {
            const va = v[a];
            let s = 0;
            for (let k = _rowStart[a], e = _rowStart[a + 1]; k < e; k++) {
                const b = _cols[k], w = _vals[k];
                s += w * v[b];
                out[b] += w * va;
            }
            out[a] += s;
        }
    }

    _cg(q, b) {
        const { n, _r: r, _p: p, _Ap: Ap } = this;
        this._matvec(q, Ap);
        let rr = 0, bb = 0;
        for (let a = 0; a < n; a++) {
            r[a] = b[a] - Ap[a];
            p[a] = r[a];
            rr += r[a] * r[a];
            bb += b[a] * b[a];
        }
        if (!Number.isFinite(rr + bb)) return -1;
        const target = this.tolerance * this.tolerance * bb;
        let it = 0;
        while (rr > target && rr > 1e-300 && it < this.maxIterations) {
            this._matvec(p, Ap);
            let pAp = 0;
            for (let a = 0; a < n; a++) pAp += p[a] * Ap[a];
            if (!(pAp > 0) || !Number.isFinite(pAp)) return -1;
            const alpha = rr / pAp;
            let rn = 0;
            for (let a = 0; a < n; a++) {
                q[a] += alpha * p[a];
                r[a] -= alpha * Ap[a];
                rn += r[a] * r[a];
            }
            const beta = rn / rr;
            for (let a = 0; a < n; a++) p[a] = r[a] + beta * p[a];
            if (!Number.isFinite(rn)) return -1;
            rr = rn;
            it++;
        }
        return rr > target && rr > 1e-300 ? -1 : it;
    }
}
