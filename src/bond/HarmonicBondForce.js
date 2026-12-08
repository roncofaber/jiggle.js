import { BondedForce, runsLoopsOf, ownValue } from '../force/BondedForce.js';

// Harmonic bonds, E = K (r - r0)^2 as LAMMPS bond_style harmonic (K holds the 1/2). bonds: [{ i, j, K, r0 }], or the
// bonds of a topology ({ topology, skipTypes }).
export class HarmonicBondForce extends BondedForce {
    get weighted() { return runsLoopsOf(this, HarmonicBondForce); }
    set weighted(v) { ownValue(this, 'weighted', v); }

    constructor({ bonds = [], ...topology } = {}) {
        super({ kind: 'bond', keys: ['K', 'r0'], list: bonds, atoms: ['i', 'j'] }, topology);
    }

    _each(store, sim, visit, from = 0, to = this._table.count) {
        const { x, y } = store, bc = sim.boundary, c = this._coeffs(), skip = this._skip;
        const { atoms, type, weight } = this._table;
        for (let b = from; b < to; b++) {
            const t = type[b], w = weight[b];
            if ((skip && skip[t]) || w === 0) continue;
            const i = atoms[2 * b], j = atoms[2 * b + 1];
            const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
            visit(i, j, dx, dy, Math.sqrt(dx * dx + dy * dy), w * c[2 * t], c[2 * t + 1]);
        }
    }

    applyTerms(store, sim, from, to) {
        const { fx, fy } = store;
        this._each(store, sim, (i, j, dx, dy, r, K, r0) => {
            if (r === 0) return;
            const f = -2 * K * (r - r0) / r;
            fx[i] += f * dx; fy[i] += f * dy;
            fx[j] -= f * dx; fy[j] -= f * dy;
        }, from, to);
    }

    potentialEnergy(store, sim, from, to) {
        let e = 0;
        this._each(store, sim, (i, j, dx, dy, r, K, r0) => { e += K * (r - r0) * (r - r0); }, from, to);
        return e;
    }
}
