// Constant directional gravity. gx/gy are accelerations in Å/fs².
// Internally scales to kcal/(mol·Å) via FORCE_CONV so the BAOAB integrator
// produces the correct acceleration regardless of particle mass.
import { FORCE_CONV } from '../utils/units.js';
import { Force } from '../force/Force.js';

export class GravityForce extends Force {
    constructor({ gx = 0, gy = 0 } = {}) {
        super();
        this.gx = gx; // Å/fs²
        this.gy = gy; // Å/fs²
    }

    apply(store) {
        const { fx, fy, mass, count } = store;
        const { gx, gy } = this;
        for (let i = 0; i < count; i++) {
            fx[i] += gx * mass[i] / FORCE_CONV;
            fy[i] += gy * mass[i] / FORCE_CONV;
        }
    }

    // -sum m (gx x + gy y), in kcal/mol, with x and y unwrapped by the image flags so it is continuous across the
    // boundary: the work its force does is the energy it loses.
    potentialEnergy(store, sim) {
        const { x, y, imageX, imageY, mass, count } = store, { gx, gy } = this, W = sim.width, H = sim.height;
        let u = 0;
        for (let i = 0; i < count; i++) u -= mass[i] * (gx * (x[i] + imageX[i] * W) + gy * (y[i] + imageY[i] * H));
        return u / FORCE_CONV;
    }
}
