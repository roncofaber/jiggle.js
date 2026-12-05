import { ljMix, pairKey, normalizePairs } from '../utils/mixingRules.js';
import { CellGrid }        from '../utils/CellGrid.js';
import { rejectUnknown }   from '../utils/validate.js';

// Lennard-Jones 12-6 pair potential with shifted potential (V(rc) = 0).
// f = 24ε/r² [2(σ/r)¹² − (σ/r)⁶], folding 1/r into the unit vector
export class LJForce {
    constructor(options = {}) {
        rejectUnknown('LJForce', options, ['species', 'cutoffMult', 'cutoff', 'minDistMult', 'overrides', 'skin']);
        let { species = {}, cutoffMult = 2.5, cutoff = null, minDistMult = 0.5, overrides = {}, skin = 0 } = options;
        for (const [name, sp] of Object.entries(species)) {
            rejectUnknown(`LJForce species '${name}'`, sp, ['epsilon', 'sigma', 'mass', 'q', 'radius']);
            if (!Number.isFinite(sp.epsilon) || sp.epsilon < 0) throw new RangeError(`LJForce species '${name}': epsilon must be finite and non-negative`);
            if (!Number.isFinite(sp.sigma) || sp.sigma <= 0) throw new RangeError(`LJForce species '${name}': sigma must be finite and positive`);
        }
        if (!Number.isFinite(skin) || skin < 0) throw new RangeError('skin must be finite and non-negative');
        const names = Object.keys(species);
        const n     = names.length;
        overrides   = normalizePairs(overrides, names);

        this._si = Object.fromEntries(names.map((s, i) => [s, i]));
        this._n  = n;

        this._fp = new Array(n * n).fill(null);
        let maxRc = 0;
        for (let i = 0; i < n; i++) {
            for (let j = i; j < n; j++) {
                const key = pairKey(names[i], names[j]);
                const raw = key in overrides ? overrides[key] : ljMix(species[names[i]], species[names[j]]);
                const rc  = cutoff ?? cutoffMult * raw.sigma;
                if (rc > maxRc) maxRc = rc;
                const minD = minDistMult * raw.sigma;
                // Shifted potential: subtract V(rc) so energy → 0 continuously at cutoff.
                const src  = raw.sigma / rc;
                const src6 = (src * src * src) * (src * src * src);
                const entry = {
                    sigma2:  raw.sigma * raw.sigma,
                    f24:     24 * raw.epsilon,
                    rc2:     rc * rc,
                    minD2:   minD * minD,
                    V_shift: 4 * raw.epsilon * (src6 * src6 - src6),
                };
                this._fp[i * n + j] = entry;
                this._fp[j * n + i] = entry;
            }
        }

        this._maxRc  = maxRc;
        this._typeOf = null;
        this._grid   = new CellGrid();

        this.skin     = skin;
        this.rebuilds = 0;
        this._pi      = null;
        this._pj      = null;
        this._pairs   = 0;
        this._ref     = null;
        this._stale   = true;
        this._lastN   = -1;
        this._lastW   = 0;
        this._lastH   = 0;
        this._lastSkin = 0;
    }

    // Swap-remove reorders indices, so a stored pair list would point at the wrong particles.
    onRemove() { this._stale = true; }

    _needsRebuild(store, sim, periodic) {
        const { count } = store;
        if (this._stale || count !== this._lastN || sim.width !== this._lastW || sim.height !== this._lastH || this.skin !== this._lastSkin) return true;
        const { x, y } = store;
        const ref = this._ref;
        const lim = 0.25 * this.skin * this.skin;
        const bc  = sim.boundary;
        for (let k = 0; k < count; k++) {
            let dx = x[k] - ref[2 * k];
            let dy = y[k] - ref[2 * k + 1];
            if (periodic) { const mi = bc.minImage(dx, dy, sim); dx = mi[0]; dy = mi[1]; }
            if (dx * dx + dy * dy > lim) return true;
        }
        return false;
    }

    _buildPairs(store, sim, periodic) {
        const { x, y, count } = store;
        const bc   = sim.boundary;
        const rl   = this._maxRc + this.skin;
        const rl2  = rl * rl;
        if (!this._ref || this._ref.length < 2 * count) this._ref = new Float64Array(2 * count);
        for (let k = 0; k < count; k++) { this._ref[2 * k] = x[k]; this._ref[2 * k + 1] = y[k]; }

        let n = 0;
        this._grid.build(store, rl, sim.width, sim.height);
        this._grid.forEachPair(count, (i, j) => {
            let dx = x[i] - x[j];
            let dy = y[i] - y[j];
            if (periodic) { const mi = bc.minImage(dx, dy, sim); dx = mi[0]; dy = mi[1]; }
            if (dx * dx + dy * dy >= rl2) return;
            if (!this._pi || n >= this._pi.length) {
                const cap = this._pi ? this._pi.length * 2 : 4096;
                const pi = new Int32Array(cap), pj = new Int32Array(cap);
                if (this._pi) { pi.set(this._pi); pj.set(this._pj); }
                this._pi = pi; this._pj = pj;
            }
            this._pi[n] = i; this._pj[n] = j; n++;
        }, periodic);

        this._pairs = n;
        this._stale = false;
        this._lastN = count;
        this._lastW = sim.width;
        this._lastH = sim.height;
        this._lastSkin = this.skin;
        this.rebuilds++;
    }

    potentialEnergy(store, sim) {
        const { _si: si, _fp: fp, _n: n, _maxRc: maxRc } = this;
        const { x, y, species, count } = store;
        const bc       = sim?.boundary;
        const periodic = bc?.isPeriodic ?? false;
        let   pe       = 0;
        this._grid.build(store, maxRc, sim.width, sim.height);
        this._grid.forEachPair(count, (i, j) => {
            const ti = si[species[i]] ?? -1; if (ti < 0) return;
            const tj = si[species[j]] ?? -1; if (tj < 0) return;
            const p  = fp[ti * n + tj]; if (!p) return;
            let dx = x[i] - x[j];
            let dy = y[i] - y[j];
            if (periodic) { const mi = bc.minImage(dx, dy, sim); dx = mi[0]; dy = mi[1]; }
            const d2 = dx * dx + dy * dy;
            if (d2 === 0 || d2 >= p.rc2) return;
            const d2eff = d2 < p.minD2 ? p.minD2 : d2;
            const sr    = p.sigma2 / d2eff;
            const sr3   = sr * sr * sr;
            const sr6   = sr3 * sr3;
            pe += (p.f24 / 6) * (sr6 - sr3) - p.V_shift; // 4ε[(σ/r)¹²-(σ/r)⁶] - V(rc)
        }, periodic);
        return pe;
    }

    apply(store, sim) {
        const { _si: si, _fp: fp, _n: n, _maxRc: maxRc } = this;
        const { x, y, fx, fy, species, count } = store;
        const bc       = sim?.boundary;
        const periodic = bc?.isPeriodic ?? false;

        if (!this._typeOf || this._typeOf.length < count) this._typeOf = new Int32Array(count);
        const typeOf = this._typeOf;
        for (let k = 0; k < count; k++) typeOf[k] = si[species[k]] ?? -1;

        if (this.skin > 0) {
            if (this._needsRebuild(store, sim, periodic)) this._buildPairs(store, sim, periodic);
            const pi = this._pi, pj = this._pj;
            for (let k = 0, m = this._pairs; k < m; k++) {
                const i = pi[k], j = pj[k];
                const ti = typeOf[i]; if (ti < 0) continue;
                const tj = typeOf[j]; if (tj < 0) continue;
                const p  = fp[ti * n + tj]; if (!p) continue;

                let dx = x[i] - x[j];
                let dy = y[i] - y[j];
                if (periodic) {
                    const mi = bc.minImage(dx, dy, sim);
                    dx = mi[0]; dy = mi[1];
                }
                const d2 = dx * dx + dy * dy;
                if (d2 === 0 || d2 >= p.rc2) continue;

                const d2eff = d2 < p.minD2 ? p.minD2 : d2;
                const sr    = p.sigma2 / d2eff;
                const sr3   = sr * sr * sr;
                const sr6   = sr3 * sr3;
                const f     = p.f24 / d2eff * (2 * sr6 - sr3);
                fx[i] += f * dx;  fy[i] += f * dy;
                fx[j] -= f * dx;  fy[j] -= f * dy;
            }
            return;
        }

        this._grid.build(store, maxRc, sim.width, sim.height);

        this._grid.forEachPair(count, (i, j) => {
            const ti = typeOf[i]; if (ti < 0) return;
            const tj = typeOf[j]; if (tj < 0) return;
            const p  = fp[ti * n + tj]; if (!p) return;

            let dx = x[i] - x[j];
            let dy = y[i] - y[j];
            if (periodic) {
                const mi = bc.minImage(dx, dy, sim);
                dx = mi[0]; dy = mi[1];
            }
            const d2 = dx * dx + dy * dy;
            if (d2 === 0 || d2 >= p.rc2) return;

            const d2eff = d2 < p.minD2 ? p.minD2 : d2;
            const sr    = p.sigma2 / d2eff;
            const sr3   = sr * sr * sr;
            const sr6   = sr3 * sr3;
            const f     = p.f24 / d2eff * (2 * sr6 - sr3);
            fx[i] += f * dx;  fy[i] += f * dy;
            fx[j] -= f * dx;  fy[j] -= f * dy;
        }, periodic);
    }
}
