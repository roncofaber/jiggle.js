import { pairKey, normalizePairs } from '../utils/mixingRules.js';
import { SpecialPairs }            from '../core/SpecialPairs.js';
import { SpecialWeights }          from './SpecialWeights.js';
import { VerletList }              from './VerletList.js';
import { Force } from '../force/Force.js';
import { BlendPartners } from './BlendPartners.js';

// The shared engine of the species pair styles: a table of per-pair entries built from species coefficients, a
// mixing rule and explicit pairs, a neighbour list (kept between steps with skin > 0), and special-pair weights. A
// style passes entry(raw, rc) to the constructor and defines force(entry, r2), the force over r, and
// energy(entry, r2); both are only called for 0 < r2 < entry.rc2. An entry of null is a pair that does not interact. entry also gets the pair's name ('A-B') for error messages.
// With indexed: true both also get the atoms' indices (entry, r2, i, j), so a style can read per-atom values
// (store.properties), fetching the arrays in an apply/potentialEnergy override before calling super since growing
// the store replaces them; the indices are opt-in because passing them slows the pair loop by a few percent.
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
                if (e) e.rc2 = rc * rc;
                this._fp[i * n + j] = e;
                this._fp[j * n + i] = e;
            }
        }

        this._maxRc   = maxRc;
        this._built   = n;
        this._radius  = maxRc;
        this._indexed = indexed;
        this._typeOf  = null;
        this._mask    = null;
        this._special = new SpecialWeights(['lj']);
        this._list    = new VerletList();
        this.skin     = skin;
        this._blendPartners = null;
        this._blendSpecial = null;
    }

    get rebuilds() { return this._list.rebuilds; }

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
    // The list's radius stays the build's largest cutoff while no atom has a species defined later, so an unused species
    // changes neither the list nor the summation order; _types widens it for the species present.
    adoptTypes(from) {
        this._si = from._si; this._n = from._n; this._fp = from._fp; this._rcOf = from._rcOf;
        this._list.invalidate();
    }

    assertRemovable() { if (this._special.special) SpecialPairs.refuseRemoval(this); }

    // Swap-remove reorders indices, so a stored pair list would point at the wrong particles.
    onRemove() { this._list.invalidate(); }

    _transactionClosed(id, rolledBack) { this._list.closed(id, rolledBack); }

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

    // Which atoms have a species with any interaction.
    _interacting(typeOf, count) {
        const { _fp: fp, _n: n } = this;
        if (!this._mask || this._mask.length < count) this._mask = new Uint8Array(typeOf.length);
        const live = new Uint8Array(n);
        for (let k = 0; k < n * n; k++) if (fp[k]) live[(k / n) | 0] = 1;
        for (let i = 0; i < count; i++) this._mask[i] = typeOf[i] >= 0 ? live[typeOf[i]] : 0;
        return this._mask;
    }

    potentialEnergy(store, sim) {
        const { _fp: fp, _n: n, _indexed: indexed } = this, special = this._special.now(), w = this._special.w?.lj;
        const { x, y, count } = store, typeOf = this._types(store);
        const { n: rows, order, start, partner } = this._list.read(store, sim, this._radius, this.skin, this._interacting(typeOf, count));
        const W = sim.width, H = sim.height, hW = W / 2, hH = H / 2, px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
        let pe = 0;
        for (let a = 0; a < rows; a++) {
            const i = order[a], xi = x[i], yi = y[i], row = typeOf[i] * n;
            for (let k = start[a], end = start[a + 1]; k < end; k++) {
                const j = partner[k], tj = typeOf[j];
                if (row < 0 || tj < 0) continue;
                const p = fp[row + tj];
                if (!p) continue;
                let dx = xi - x[j], dy = yi - y[j];
                if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 === 0 || d2 >= p.rc2) continue;
                const s = special ? w[special.level(i, j)] : 1;
                if (s !== 0) pe += s * (indexed ? this.energy(p, d2, i, j) : this.energy(p, d2));
            }
        }
        if (sim.topology?._blendCount) pe += this.blendCorrection(store, sim);
        return pe;
    }

    apply(store, sim) {
        const { _fp: fp, _n: n, _indexed: indexed } = this, special = this._special.now(), w = this._special.w?.lj;
        const { x, y, fx, fy, count } = store, typeOf = this._types(store);
        const { n: rows, order, start, partner } = this._list.update(store, sim, this._radius, this.skin, this._interacting(typeOf, count));
        const W = sim.width, H = sim.height, hW = W / 2, hH = H / 2, px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
        for (let a = 0; a < rows; a++) {
            const i = order[a], xi = x[i], yi = y[i], row = typeOf[i] * n;
            let fxi = 0, fyi = 0;
            for (let k = start[a], end = start[a + 1]; k < end; k++) {
                const j = partner[k], tj = typeOf[j];
                if (row < 0 || tj < 0) continue;
                const p = fp[row + tj];
                if (!p) continue;
                let dx = xi - x[j], dy = yi - y[j];
                if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 === 0 || d2 >= p.rc2) continue;
                let f = indexed ? this.force(p, d2, i, j) : this.force(p, d2);
                if (special) {
                    const s = w[special.level(i, j)];
                    if (s === 0) continue;
                    f *= s;
                }
                const gx = f * dx, gy = f * dy;
                fxi += gx; fyi += gy; fx[j] -= gx; fy[j] -= gy;
            }
            fx[i] += fxi; fy[i] += fyi;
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
