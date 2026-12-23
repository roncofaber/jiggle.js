// Soft repulsion from box edges - a gentler alternative to ReflectiveBoundary.
// Particles feel no force beyond `margin` (Å) from a wall; force grows as a
// power law reaching the acceleration `strength` (Å/fs²) at the wall itself.
import { FORCE_CONV } from '../utils/units.js';
import { Force } from '../force/Force.js';

export class BoundaryForce extends Force {
    constructor({ margin = 30, strength = 0.05, power = 2 } = {}) {
        super();
        this.margin   = margin;   // Å
        this.strength = strength; // Å/fs² at wall (acceleration)
        this.power    = power;
    }

    apply(store, sim) {
        const { x, y, fx, fy, mass, count } = store;
        const { margin, power } = this;
        const { width, height } = sim;
        const invMargin = 1 / margin;

        for (let i = 0; i < count; i++) {
            const str = this.strength * mass[i] / FORCE_CONV; // kcal/(mol·Å)
            if (x[i] < margin) {
                fx[i] += str * Math.pow((margin - x[i]) * invMargin, power);
            } else if (x[i] > width - margin) {
                fx[i] -= str * Math.pow((x[i] - (width - margin)) * invMargin, power);
            }
            if (y[i] < margin) {
                fy[i] += str * Math.pow((margin - y[i]) * invMargin, power);
            } else if (y[i] > height - margin) {
                fy[i] -= str * Math.pow((y[i] - (height - margin)) * invMargin, power);
            }
        }
    }
}
