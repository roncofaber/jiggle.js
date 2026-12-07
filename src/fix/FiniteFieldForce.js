import { Force } from '../force/Force.js';

// Uniform electric field along +x (kcal/(mol A e)) on every charge, as LAMMPS fix efield; with a box periodic
// in x it applies a potential drop field * width across the cell (finite-field method, Dufils et al., PRL 123,
// 195501, 2019). The energy -field * sum q x uses each charge's unwrapped x, x + imageX * width, so the sawtooth of
// -field * x lies where no charge crosses (a scene can start atoms one image on to place it).
// probe ({ x, y, q }), if given, is a charge outside the store; its force is added to probe.fx.
export class FiniteFieldForce extends Force {
    constructor({ field = 0, probe = null } = {}) {
        super();
        if (!Number.isFinite(field)) throw new RangeError('field must be finite');
        this.field = field;
        this.probe = probe;
    }


    apply(store) {
        const E = this.field;
        if (E === 0) return;
        const { charge, count, fx } = store;
        for (let i = 0; i < count; i++) if (charge[i] !== 0) fx[i] += charge[i] * E;
        const p = this.probe;
        if (p && p.q) p.fx = (p.fx ?? 0) + p.q * E;
    }

    potentialEnergy(store, sim) {
        const { x, imageX, charge, count } = store, W = sim.width;
        let m = 0;
        for (let i = 0; i < count; i++) if (charge[i] !== 0) m += charge[i] * (x[i] + imageX[i] * W);
        const p = this.probe;
        if (p && p.q) m += p.q * p.x;
        return -this.field * m;
    }
}
