import { BondedForce, runsLoopsOf, ownValue } from '../force/BondedForce.js';

// FENE bonds as LAMMPS bond_style fene: E = -K R0^2 / 2 ln(1 - (r/R0)^2) plus a WCA repulsion
// 4 epsilon [(sigma/r)^12 - (sigma/r)^6] + epsilon for r < 2^(1/6) sigma. bonds: [{ i, j, K, R0, epsilon, sigma }], or
// the bonds of a topology ({ topology, skipTypes }). As in LAMMPS, a bond stretched to where 1 - (r/R0)^2 < 0.1 is
// held at 0.1, and one past -3 throws.
export class FENEBondForce extends BondedForce {
    get weighted() { return runsLoopsOf(this, FENEBondForce); }
    set weighted(v) { ownValue(this, 'weighted', v); }

    constructor({ bonds = [], ...topology } = {}) {
        super({ kind: 'bond', keys: ['K', 'R0', 'epsilon', 'sigma'], list: bonds, atoms: ['i', 'j'] }, topology);
    }

    _each(store, sim, visit, from = 0, to = this._table.count) {
        const { x, y } = store, bc = sim.boundary, c = this._coeffs(), skip = this._skip;
        const { atoms, type, weight } = this._table;
        for (let b = from; b < to; b++) {
            const t = type[b], w = weight[b];
            if ((skip && skip[t]) || w === 0) continue;
            const i = atoms[2 * b], j = atoms[2 * b + 1], K = c[4 * t], R0 = c[4 * t + 1], epsilon = c[4 * t + 2], sigma = c[4 * t + 3];
            const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
            const r2 = dx * dx + dy * dy;
            let arg = 1 - r2 / (R0 * R0);
            if (arg < 0.1) {
                if (arg <= -3) throw new RangeError(`FENEBondForce: bond ${i}-${j} stretched to ${Math.sqrt(r2)}, far past R0 = ${R0}`);
                arg = 0.1;
            }
            let fWCA = 0, eWCA = 0;
            if (r2 < 2 ** (1 / 3) * sigma * sigma) {
                const sr6 = (sigma * sigma / r2) ** 3;
                fWCA = 24 * epsilon * (2 * sr6 * sr6 - sr6) / r2;
                eWCA = 4 * epsilon * (sr6 * sr6 - sr6) + epsilon;
            }
            visit(i, j, dx, dy, w * (-K / arg + fWCA), w * (-0.5 * K * R0 * R0 * Math.log(arg) + eWCA));
        }
    }

    applyTerms(store, sim, from, to) {
        const { fx, fy } = store;
        this._each(store, sim, (i, j, dx, dy, f) => {
            fx[i] += f * dx; fy[i] += f * dy;
            fx[j] -= f * dx; fy[j] -= f * dy;
        }, from, to);
    }

    potentialEnergy(store, sim, from, to) {
        let e = 0;
        this._each(store, sim, (i, j, dx, dy, f, u) => { e += u; }, from, to);
        return e;
    }
}
