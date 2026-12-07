import { Thermostat } from './Thermostat.js';
import { KB, FORCE_CONV } from '../utils/units.js';

// Andersen collisions: each entry of its channels has its velocity redrawn from the Maxwell-Boltzmann distribution
// with probability nu dt per step (nu in 1/fs). Canonical, but it destroys velocity correlations, so it does not suit
// transport properties.
export class AndersenThermostat extends Thermostat {
    constructor({ nu = 0.01, ...options } = {}) {
        super(options);
        if (!(nu >= 0)) throw new RangeError('AndersenThermostat: nu must be non-negative');
        this.nu = nu;
    }

    apply(channels, dt) {
        const kBT = KB * this.temperature * FORCE_CONV, p = Math.min(1, this.nu * dt), rng = this.rng;
        for (const { slot, v, mass } of channels) {
            for (let e = 0; e < slot.length; e++) {
                if (rng.random() >= p) continue;
                const j = slot[e], sig = Math.sqrt(kBT / mass[j]);
                for (const comp of v) comp[j] = sig * rng.gaussian();
            }
        }
    }
}
