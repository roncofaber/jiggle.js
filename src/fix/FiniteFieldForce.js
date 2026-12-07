import { Force } from '../force/Force.js';

// Uniform electric field along +x (kcal/(mol A e)) on every charge, as LAMMPS fix efield; with a box periodic
// in x it applies a potential drop field * width across the cell (finite-field method, Dufils et al., PRL 123,
// 195501, 2019). The energy -field * sum q (x + shift) uses shift to unwrap bodies that straddle the x boundary
// (the scene's left gold half gets +width), so the sawtooth of -field * x lies where no charge crosses.
// probe ({ x, y, q }), if given, is a charge outside the store; its force is added to probe.fx.
export class FiniteFieldForce extends Force {
    constructor({ field = 0, shift = null, probe = null } = {}) {
        super();
        if (!Number.isFinite(field)) throw new RangeError('field must be finite');
        this.field = field;
        this.shift = shift;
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

    energy(store) {
        const { x, charge, count } = store, shift = this.shift;
        let m = 0;
        for (let i = 0; i < count; i++) if (charge[i] !== 0) m += charge[i] * (x[i] + (shift ? shift[i] : 0));
        const p = this.probe;
        if (p && p.q) m += p.q * p.x;
        return -this.field * m;
    }
}
