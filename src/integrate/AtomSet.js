import { IntegrableSet } from './IntegrableSet.js';
import { Channel }       from './Channel.js';

// Free atoms, integrated as point masses. The simulation builds one from every atom that is not fixed and not owned
// by another set, and rebuilds it whenever the topology changes.
export class AtomSet extends IntegrableSet {
    constructor(store, indices) {
        super();
        this.store = store;
        this.indices = Int32Array.from(indices);
        this._channel = null;
    }

    kick(h, sim) {
        const { vx, vy, fx, fy, mass } = this.store, idx = this.indices, k = h * sim._fconv;
        for (let n = 0; n < idx.length; n++) {
            const i = idx[n];
            vx[i] += k * fx[i] / mass[i];
            vy[i] += k * fy[i] / mass[i];
        }
    }

    drift(h) {
        const { x, y, vx, vy } = this.store, idx = this.indices;
        for (let n = 0; n < idx.length; n++) {
            const i = idx[n];
            x[i] += h * vx[i];
            y[i] += h * vy[i];
        }
    }

    // Only atoms that left the box go through the boundary: folding an inside position is not exact in floating point.
    wrap(sim) {
        const store = this.store, { x, y } = store, idx = this.indices, boundary = sim.boundary;
        for (let n = 0; n < idx.length; n++) {
            const i = idx[n];
            if (!boundary.contains(x[i], y[i], sim)) boundary.applyPosition(store, i, sim);
        }
    }

    guard(sim) {
        const { vx, vy, fx, fy } = this.store, idx = this.indices, v2max = sim.maxSpeed * sim.maxSpeed;
        for (let n = 0; n < idx.length; n++) {
            const i = idx[n];
            if (!Number.isFinite(vx[i]) || !Number.isFinite(vy[i])) {
                vx[i] = vy[i] = fx[i] = fy[i] = 0;
                sim.stats.speedCaps++;
                continue;
            }
            const s2 = vx[i] * vx[i] + vy[i] * vy[i];
            if (s2 > v2max) {
                const f = sim.maxSpeed / Math.sqrt(s2);
                vx[i] *= f; vy[i] *= f;
                sim.stats.speedCaps++;
            }
        }
    }

    channels() {
        const s = this.store;
        if (!this._channel || this._channel.mass !== s.mass) {
            this._channel = new Channel({ name: 'atoms', slot: this.indices, v: [s.vx, s.vy], mass: s.mass, x: s.x, y: s.y });
        }
        return [this._channel];
    }

    kinetic() {
        const { vx, vy, mass } = this.store, idx = this.indices;
        let k = 0;
        for (let n = 0; n < idx.length; n++) {
            const i = idx[n];
            k += 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
        }
        return k;
    }

    initVelocities(kBT, rng) {
        const { vx, vy, mass } = this.store, idx = this.indices;
        for (let n = 0; n < idx.length; n++) {
            const i = idx[n], s = Math.sqrt(kBT / mass[i]);
            vx[i] = s * rng.gaussian();
            vy[i] = s * rng.gaussian();
        }
    }

    owns(i) { return this.indices.includes(i); }
}
