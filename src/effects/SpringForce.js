import { Force } from '../force/Force.js';

// Harmonic spring between explicitly bonded particle index pairs.
// bonds: [[i, j, restLength?], ...]  - an omitted restLength is the current distance when calibrate() runs, and until then
// the bond exerts no force
// Includes optional velocity damping along the bond axis to prevent oscillation.
export class SpringForce extends Force {
    constructor({ bonds = [], stiffness = 0.1, damping = 0.02 } = {}) {
        super();
        this.stiffness = stiffness;
        this.damping   = damping;
        // Normalise bond entries to [i, j, rest]
        this.bonds = bonds.map(b => [b[0], b[1], b[2] ?? null]);
    }

    // Convenience: set rest length from current particle positions.
    // Call after particles are placed if rest lengths were omitted; with sim, distances take the boundary's minimum image.
    calibrate(store, sim = null) {
        for (const b of this.bonds) {
            if (b[2] !== null) continue;
            if (b[0] >= store.count || b[1] >= store.count) continue;
            let dx = store.x[b[0]] - store.x[b[1]], dy = store.y[b[0]] - store.y[b[1]];
            if (sim) [dx, dy] = sim.boundary.minImage(dx, dy, sim);
            b[2] = Math.sqrt(dx * dx + dy * dy);
        }
    }

    apply(store, sim) {
        const { x, y, vx, vy, fx, fy, count } = store;
        const { stiffness, damping } = this, periodic = sim?.boundary?.isPeriodic ?? false;

        for (const [i, j, rest] of this.bonds) {
            if (i >= count || j >= count) continue;

            let dx = x[i] - x[j], dy = y[i] - y[j];
            if (periodic) { const mi = sim.boundary.minImage(dx, dy, sim); dx = mi[0]; dy = mi[1]; }
            const d2 = dx * dx + dy * dy;
            if (d2 === 0) continue;
            const d = Math.sqrt(d2);

            const r       = rest ?? d;
            const stretch = d - r;
            const fs      = stiffness * stretch / d;

            // Velocity damping along bond axis
            const dvx = vx[i] - vx[j];
            const dvy = vy[i] - vy[j];
            const fd  = damping * (dvx * dx + dvy * dy) / d2;

            const f = fs + fd;
            fx[i] -= f * dx;  fy[i] -= f * dy;
            fx[j] += f * dx;  fy[j] += f * dy;
        }
    }

    // The removed atom's springs go with it; the atom moved into its slot keeps its own.
    onRemove(index, last) {
        this.bonds = this.bonds.filter(b => b[0] !== index && b[1] !== index)
            .map(([i, j, rest]) => [i === last ? index : i, j === last ? index : j, rest]);
    }
}
