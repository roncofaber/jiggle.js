import { pairKey, normalizePairs } from '../utils/mixingRules.js';
import { CellGrid }                from '../utils/CellGrid.js';
import { SpecialPairs }            from '../core/SpecialPairs.js';
import { SpecialWeights }          from './SpecialWeights.js';
import { Force } from '../force/Force.js';
import { BlendPartners } from './BlendPartners.js';

// The shared engine of the species pair styles: a table of per-pair entries built from species coefficients, a
// mixing rule and explicit pairs, a cell list (or a Verlet list with skin > 0), and special-pair weights. A style
// passes entry(raw, rc) to the constructor and defines force(entry, r2), the force over r, and energy(entry, r2);
// both are only called for 0 < r2 < entry.rc2. entry also gets the pair's name ('A-B') for error messages.
// With indexed: true both also get the atoms' indices (entry, r2, i, j), so a style can read per-atom values
// (store.properties), fetching the arrays in an apply/potentialEnergy override before calling super since growing
// the store replaces them; the indices are opt-in because passing them slows the cell-list loop by a few percent.
export class PairForce extends Force {
    constructor({ species = {}, overrides = {}, mix, cutoff, entry, skin = 0, indexed = false }) {
        super();
        if (!Number.isFinite(skin) || skin < 0) throw new RangeError('skin must be finite and non-negative');
        const names = Object.keys(species);
        const n     = names.length;
        overrides   = normalizePairs(overrides, names);

        this._si = Object.fromEntries(names.map((s, i) => [s, i]));
        this._n  = n;
        this._fp = new Array(n * n).fill(null);
        this._rcOf = new Float64Array(n);
        let maxRc = 0;
        for (let i = 0; i < n; i++) {
            for (let j = i; j < n; j++) {
                const key = pairKey(names[i], names[j]);
                const raw = key in overrides ? overrides[key] : mix(species[names[i]], species[names[j]], names[i], names[j]);
                const rc  = cutoff(raw);
                if (rc > maxRc) maxRc = rc;
                if (rc > this._rcOf[i]) this._rcOf[i] = rc;
                if (rc > this._rcOf[j]) this._rcOf[j] = rc;
                const e = entry(raw, rc, `'${names[i]}-${names[j]}'`);
                e.rc2 = rc * rc;
                this._fp[i * n + j] = e;
                this._fp[j * n + i] = e;
            }
        }

        this._maxRc   = maxRc;
        this._built   = n;
        this._radius  = maxRc;
        this._indexed = indexed;
        this._typeOf  = null;
        this._grid    = new CellGrid();
        this._special = new SpecialWeights(['lj']);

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
        this._lastRadius = 0;
        this._blendPartners = null;
        this._blendSpecial = null;
    }

    // The largest pair cutoff.
    get maxCutoff() { return this._rcOf.reduce((a, b) => Math.max(a, b), this._maxRc); }

    // special: a SpecialPairs (or anything with level(i, j) giving 0 for ordinary pairs, 1 to 3 for 1-2, 1-3 and 1-4
    // pairs and 4 for pairs in one rigid molecule, which are left out); lj: the factors of the three bonded levels.
    // Or a Topology alone, followed on every call: its special() snapshot and its weights.lj.
    setSpecial(special, { lj } = {}) {
        this._special.set(`${this.constructor.name}.setSpecial`, special, { lj });
        return this;
    }

    // The type tables of a force of the same class made for a larger species table (topology.defineSpecies).
    // The cell radius stays the build's largest cutoff while no atom has a species defined later, so an unused species
    // changes neither the cells nor the summation order; _types widens it for the species present.
    adoptTypes(from) {
        this._si = from._si; this._n = from._n; this._fp = from._fp; this._rcOf = from._rcOf;
        this._stale = true;
    }

    assertRemovable() { if (this._special.special) SpecialPairs.refuseRemoval(this); }

    // Swap-remove reorders indices, so a stored pair list would point at the wrong particles.
    onRemove() { this._stale = true; }

    _needsRebuild(store, sim, periodic) {
        const { count } = store;
        if (this._stale || count !== this._lastN || sim.width !== this._lastW || sim.height !== this._lastH || this.skin !== this._lastSkin || this._radius !== this._lastRadius) return true;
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

    // A Verlet list rebuilt inside a topology transaction leaves the list of the state before it aside, and a rollback
    // takes it up again, so the steps after it are those of a simulation that never began the transaction. A list kept
    // is valid whatever its age: the evaluation checks each atom's distance from where the list saw it.
    _keepAside(top) {
        const a = this._aside ??= { pi: null, pj: null, ref: null, kept: false };
        if (!top?._tx || a.kept) return;
        this._trade(a);
        a.tx = top._txCount;
        a.kept = true;
    }

    _transactionClosed(id, rolledBack) {
        const a = this._aside;
        if (!a?.kept || a.tx !== id) return;
        if (rolledBack) {
            const stale = this._stale;
            this._trade(a);
            this._stale ||= stale;
        }
        a.kept = false;
    }

    _trade(a) {
        for (const k of ['_pi', '_pj', '_ref']) { const v = this[k]; this[k] = a[k.slice(1)]; a[k.slice(1)] = v; }
        for (const k of ['_pairs', '_stale', '_lastN', '_lastW', '_lastH', '_lastSkin', '_lastRadius']) { const v = this[k]; this[k] = a[k] ?? (k === '_stale' ? true : v); a[k] = v; }
    }

    _buildPairs(store, sim, periodic) {
        this._keepAside(sim.topology);
        const { x, y, count } = store;
        const bc   = sim.boundary;
        const rl   = this._radius + this.skin;
        const rl2  = rl * rl;
        if (!this._ref || this._ref.length < 2 * count) this._ref = new Float64Array(2 * count);
        for (let k = 0; k < count; k++) { this._ref[2 * k] = x[k]; this._ref[2 * k + 1] = y[k]; }

        let n = 0;
        this._grid.build(store, rl, sim.width, sim.height, bc);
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
        this._lastRadius = this._radius;
        this.rebuilds++;
    }

    _types(store) {
        const { species, count } = store, si = this._si;
        if (!this._typeOf || this._typeOf.length < count) this._typeOf = new Int32Array(count);
        const typeOf = this._typeOf;
        for (let k = 0; k < count; k++) typeOf[k] = si[species[k]] ?? -1;
        if (this._n > this._built) {
            const built = this._built, rcOf = this._rcOf;
            let r = this._maxRc;
            for (let k = 0; k < count; k++) { const t = typeOf[k]; if (t >= built && rcOf[t] > r) r = rcOf[t]; }
            this._radius = r;
        }
        return typeOf;
    }

    potentialEnergy(store, sim) {
        const { _fp: fp, _n: n, _indexed: indexed } = this, special = this._special.now(), w = this._special.w?.lj;
        const { x, y, count } = store;
        const bc       = sim?.boundary;
        const periodic = bc?.isPeriodic ?? false;
        const typeOf   = this._types(store);
        let   pe       = 0;
        this._grid.build(store, this._radius, sim.width, sim.height, bc);
        this._grid.forEachPair(count, (i, j) => {
            const ti = typeOf[i]; if (ti < 0) return;
            const tj = typeOf[j]; if (tj < 0) return;
            const p  = fp[ti * n + tj]; if (!p) return;
            let dx = x[i] - x[j];
            let dy = y[i] - y[j];
            if (periodic) { const mi = bc.minImage(dx, dy, sim); dx = mi[0]; dy = mi[1]; }
            const d2 = dx * dx + dy * dy;
            if (d2 === 0 || d2 >= p.rc2) return;
            if (special) {
                const s = w[special.level(i, j)];
                if (s !== 0) pe += s * (indexed ? this.energy(p, d2, i, j) : this.energy(p, d2));
                return;
            }
            pe += indexed ? this.energy(p, d2, i, j) : this.energy(p, d2);
        }, periodic);
        if (sim.topology?._blendCount) pe += this.blendCorrection(store, sim);
        return pe;
    }

    apply(store, sim) {
        const { _fp: fp, _n: n, _indexed: indexed } = this, special = this._special.now(), w = this._special.w?.lj;
        const { x, y, fx, fy, count } = store;
        const bc       = sim?.boundary;
        const periodic = bc?.isPeriodic ?? false;
        const typeOf   = this._types(store);

        const pair = (i, j) => {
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

            let f = indexed ? this.force(p, d2, i, j) : this.force(p, d2);
            if (special) {
                const s = w[special.level(i, j)];
                if (s === 0) return;
                f *= s;
            }
            fx[i] += f * dx;  fy[i] += f * dy;
            fx[j] -= f * dx;  fy[j] -= f * dy;
        };

        if (this.skin > 0) {
            if (this._needsRebuild(store, sim, periodic)) this._buildPairs(store, sim, periodic);
            const pi = this._pi, pj = this._pj;
            for (let k = 0, m = this._pairs; k < m; k++) pair(pi[k], pj[k]);
        } else {
            this._grid.build(store, this._radius, sim.width, sim.height, bc);
            this._grid.forEachPair(count, pair, periodic);
        }
        if (sim.topology?._blendCount) this.blendCorrection(store, sim, fx, fy);
    }

    // The pair blends (topology.setBlend), after the main kernel: adds the forces to fx and fy when given, or else
    // returns the energy. The blended atoms' partners come from a scan over all atoms on every call.
    blendCorrection(store, sim, fx = null, fy = null) {
        const top = sim.topology;
        if (!top?._blendCount) return 0;
        const b = this._blendPartners ??= new BlendPartners(), rc = this.maxCutoff;
        this._blendSpecial = this._special.now();
        b.build(store, sim, top, rc);
        return b.correct(store, sim, top, this, this._types(store), rc * rc, fx, fy);
    }

    _blendType(name) { return this._si[name] ?? -1; }

    _blendScale(i, j) {
        const special = this._blendSpecial;
        return special ? this._special.w.lj[special.level(i, j)] : 1;
    }

    _blendPair(ta, tb, d2, i, j, energy) {
        const p = this._fp[ta * this._n + tb];
        if (!p || d2 >= p.rc2) return 0;
        if (this._indexed) return energy ? this.energy(p, d2, i, j) : this.force(p, d2, i, j);
        return energy ? this.energy(p, d2) : this.force(p, d2);
    }
}
