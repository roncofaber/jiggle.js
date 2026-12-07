import { BondedForce } from '../force/BondedForce.js';

// Harmonic angles, E = K (theta - theta0)^2 as LAMMPS angle_style harmonic, theta0 in radians and j the vertex.
// angles: [{ i, j, k, K, theta0 }].
export class HarmonicAngleForce extends BondedForce {
    constructor({ angles = [] } = {}) {
        super();
        this.angles = angles.map(a => ({ ...a }));
    }

    _each(store, sim, visit) {
        const { x, y } = store, bc = sim.boundary;
        for (const a of this.angles) {
            const [x1, y1] = bc.minImage(x[a.i] - x[a.j], y[a.i] - y[a.j], sim);
            const [x2, y2] = bc.minImage(x[a.k] - x[a.j], y[a.k] - y[a.j], sim);
            const r1s = x1 * x1 + y1 * y1, r2s = x2 * x2 + y2 * y2, r1 = Math.sqrt(r1s), r2 = Math.sqrt(r2s);
            const c = Math.max(-1, Math.min(1, (x1 * x2 + y1 * y2) / (r1 * r2)));
            const s = 1 / Math.max(Math.sqrt(1 - c * c), 0.001);
            const dtheta = Math.acos(c) - a.theta0, tk = a.K * dtheta;
            const g = -2 * tk * s, a11 = g * c / r1s, a12 = -g / (r1 * r2), a22 = g * c / r2s;
            visit(a, a11 * x1 + a12 * x2, a11 * y1 + a12 * y2, a22 * x2 + a12 * x1, a22 * y2 + a12 * y1, tk * dtheta);
        }
    }

    apply(store, sim) {
        const { fx, fy } = store;
        this._each(store, sim, (a, f1x, f1y, f3x, f3y) => {
            fx[a.i] += f1x; fy[a.i] += f1y;
            fx[a.j] -= f1x + f3x; fy[a.j] -= f1y + f3y;
            fx[a.k] += f3x; fy[a.k] += f3y;
        });
    }

    potentialEnergy(store, sim) {
        let e = 0;
        this._each(store, sim, (a, f1x, f1y, f3x, f3y, u) => { e += u; });
        return e;
    }
}
