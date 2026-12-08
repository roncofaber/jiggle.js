import { BondedForce, runsLoopsOf, ownValue } from '../force/BondedForce.js';

// Harmonic angles, E = K (theta - theta0)^2 as LAMMPS angle_style harmonic, j the vertex. angles: [{ i, j, k, K,
// theta0 }] with theta0 in radians, or the angles of a topology ({ topology }), whose theta0 is in degrees.
export class HarmonicAngleForce extends BondedForce {
    get weighted() { return runsLoopsOf(this, HarmonicAngleForce); }
    set weighted(v) { ownValue(this, 'weighted', v); }

    constructor({ angles = [], ...topology } = {}) {
        super({ kind: 'angle', keys: ['K', 'theta0'], list: angles, atoms: ['i', 'j', 'k'], fromTopology: { theta0: deg => deg * Math.PI / 180 } }, topology);
    }

    _each(store, sim, visit, from = 0, to = this._table.count) {
        const { x, y } = store, bc = sim.boundary, c = this._coeffs(), skip = this._skip;
        const { atoms, type, weight } = this._table;
        for (let a = from; a < to; a++) {
            const t = type[a], w = weight[a];
            if ((skip && skip[t]) || w === 0) continue;
            const i = atoms[3 * a], j = atoms[3 * a + 1], k = atoms[3 * a + 2];
            const [x1, y1] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
            const [x2, y2] = bc.minImage(x[k] - x[j], y[k] - y[j], sim);
            const r1s = x1 * x1 + y1 * y1, r2s = x2 * x2 + y2 * y2, r1 = Math.sqrt(r1s), r2 = Math.sqrt(r2s);
            const cos = Math.max(-1, Math.min(1, (x1 * x2 + y1 * y2) / (r1 * r2)));
            const s = 1 / Math.max(Math.sqrt(1 - cos * cos), 0.001);
            const dtheta = Math.acos(cos) - c[2 * t + 1], tk = w * c[2 * t] * dtheta;
            const g = -2 * tk * s, a11 = g * cos / r1s, a12 = -g / (r1 * r2), a22 = g * cos / r2s;
            visit(i, j, k, a11 * x1 + a12 * x2, a11 * y1 + a12 * y2, a22 * x2 + a12 * x1, a22 * y2 + a12 * y1, tk * dtheta);
        }
    }

    applyTerms(store, sim, from, to) {
        const { fx, fy } = store;
        this._each(store, sim, (i, j, k, f1x, f1y, f3x, f3y) => {
            fx[i] += f1x; fy[i] += f1y;
            fx[j] -= f1x + f3x; fy[j] -= f1y + f3y;
            fx[k] += f3x; fy[k] += f3y;
        }, from, to);
    }

    potentialEnergy(store, sim, from, to) {
        let e = 0;
        this._each(store, sim, (i, j, k, f1x, f1y, f3x, f3y, u) => { e += u; }, from, to);
        return e;
    }
}
