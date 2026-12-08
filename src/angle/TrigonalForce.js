import { BondedForce, runsLoopsOf, ownValue } from '../force/BondedForce.js';

// Planar trigonal terms, E = K |u1 + u2 + u3|^2 with u the unit vectors from the centre i to its ligands, which is
// 2K sum over ligand pairs of (cos theta + 1/2). Its only minimum is at 120 degree gaps, where it is (K/2) sum (gap -
// 2 pi/3)^2 to second order, so K is in energy per rad^2; unlike three harmonic angles, it leaves no minimum with the
// ligands on one side. trigonals: [{ i, j, k, l, K }], or the trigonals of a topology ({ topology }).
export class TrigonalForce extends BondedForce {
    get weighted() { return runsLoopsOf(this, TrigonalForce); }
    set weighted(v) { ownValue(this, 'weighted', v); }

    constructor({ trigonals = [], ...topology } = {}) {
        super({ kind: 'trigonal', keys: ['K'], list: trigonals, atoms: ['i', 'j', 'k', 'l'] }, topology);
        this._u = new Float64Array(9);
    }

    // The energy, adding the forces to fx and fy when given: -2K (I - u u^T) S / r on each ligand, S the sum of the u.
    _sum(store, sim, fx, fy, from = 0, to = this._table.count) {
        const { x, y } = store, bc = sim.boundary, c = this._coeffs(), skip = this._skip, u = this._u;
        const { atoms, type, weight } = this._table;
        let e = 0;
        for (let a = from; a < to; a++) {
            const t = type[a], w = weight[a];
            if ((skip && skip[t]) || w === 0) continue;
            const i = atoms[4 * a];
            let sx = 0, sy = 0;
            for (let m = 0; m < 3; m++) {
                const l = atoms[4 * a + 1 + m], [dx, dy] = bc.minImage(x[l] - x[i], y[l] - y[i], sim), r = Math.sqrt(dx * dx + dy * dy);
                const inv = r > 0 ? 1 / r : 0;
                u[3 * m] = dx * inv; u[3 * m + 1] = dy * inv; u[3 * m + 2] = inv;
                sx += dx * inv; sy += dy * inv;
            }
            const K = w * c[t];
            e += K * (sx * sx + sy * sy);
            if (!fx) continue;
            for (let m = 0; m < 3; m++) {
                const ux = u[3 * m], uy = u[3 * m + 1], g = -2 * K * u[3 * m + 2], dot = ux * sx + uy * sy;
                const gx = g * (sx - dot * ux), gy = g * (sy - dot * uy), l = atoms[4 * a + 1 + m];
                fx[l] += gx; fy[l] += gy;
                fx[i] -= gx; fy[i] -= gy;
            }
        }
        return e;
    }

    applyTerms(store, sim, from, to) { this._sum(store, sim, store.fx, store.fy, from, to); }

    potentialEnergy(store, sim, from, to) { return this._sum(store, sim, null, null, from, to); }
}
