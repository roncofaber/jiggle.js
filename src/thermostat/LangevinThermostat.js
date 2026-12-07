import { Thermostat } from './Thermostat.js';
import { KB, FORCE_CONV } from '../utils/units.js';

// Langevin dynamics: the exact Ornstein-Uhlenbeck update of every velocity component, v = c1 v + sqrt((1 - c1^2) kT / m) g
// with c1 = exp(-gamma dt), so the fluctuation-dissipation balance holds for any step. gamma is the friction in 1/fs.
// It acts on each degree of freedom on its own, so it removes heat where it is made.
export class LangevinThermostat extends Thermostat {
    constructor({ gamma = 0.01, ...options } = {}) {
        super(options);
        if (!Number.isFinite(gamma) || gamma < 0) throw new RangeError('LangevinThermostat: gamma must be finite and non-negative');
        this.gamma = gamma;
    }

    apply(channels, dt) {
        const c1 = Math.exp(-this.gamma * dt);
        const kBT = KB * this.temperature;
        const c2sq = (1 - c1 * c1) * kBT * FORCE_CONV;
        const g = this.rng.gaussian;
        for (const { slot, v, mass } of channels) {
            const nc = v.length;
            for (let e = 0; e < slot.length; e++) {
                const j = slot[e], c2 = Math.sqrt(c2sq / mass[j]);
                for (let c = 0; c < nc; c++) v[c][j] = c1 * v[c][j] + c2 * g();
            }
        }
    }
}
