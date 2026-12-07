import { BondedForce } from '../force/BondedForce.js';

// Harmonic bonds, E = K (r - r0)^2 as LAMMPS bond_style harmonic (K holds the 1/2). bonds: [{ i, j, K, r0 }].
export class HarmonicBondForce extends BondedForce {
    constructor({ bonds = [] } = {}) {
        super();
        this.i  = Int32Array.from(bonds, b => b.i);
        this.j  = Int32Array.from(bonds, b => b.j);
        this.K  = Float64Array.from(bonds, b => b.K);
        this.r0 = Float64Array.from(bonds, b => b.r0);
    }

    _each(store, sim, visit) {
        const { x, y } = store, bc = sim.boundary;
        for (let b = 0; b < this.i.length; b++) {
            const i = this.i[b], j = this.j[b];
            const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
            visit(i, j, dx, dy, Math.sqrt(dx * dx + dy * dy), this.K[b], this.r0[b]);
        }
    }

    apply(store, sim) {
        const { fx, fy } = store;
        this._each(store, sim, (i, j, dx, dy, r, K, r0) => {
            if (r === 0) return;
            const f = -2 * K * (r - r0) / r;
            fx[i] += f * dx; fy[i] += f * dy;
            fx[j] -= f * dx; fy[j] -= f * dy;
        });
    }

    potentialEnergy(store, sim) {
        let e = 0;
        this._each(store, sim, (i, j, dx, dy, r, K, r0) => { e += K * (r - r0) * (r - r0); });
        return e;
    }
}
