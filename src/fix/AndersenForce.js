// Andersen thermostat - stochastic collision model.
// At rate nu (1/fs), each particle's velocity is redrawn from Maxwell-Boltzmann
// at T_target. Produces the correct canonical ensemble but disrupts velocity
// autocorrelation (not suitable for transport property measurements).
//
// Parameters:
//   temperature  - target temperature in Kelvin
//   nu           - collision frequency in 1/fs; higher = tighter temperature control
import { KB, FORCE_CONV } from '../utils/units.js';
import { createRng } from '../utils/random.js';


export class AndersenForce {
    constructor({ temperature = 300, nu = 0.01, rng = createRng() } = {}) {
        this.rng         = rng;
        this.temperature = temperature; // K
        this.nu          = nu;          // 1/fs
        this.isLangevin  = true;
        this.enabled     = false;
    }

    apply(store, sim) {
        const { vx, vy, mass, fixed, count } = store;
        const dt     = sim?.dt ?? 1;
        const kBT_fc = KB * this.temperature * FORCE_CONV; // [amu·Å²/fs²]
        const p      = Math.min(1, this.nu * dt);
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            if (this.rng.random() < p) {
                const sig = Math.sqrt(kBT_fc / mass[i]);
                vx[i] = sig * this.rng.gaussian();
                vy[i] = sig * this.rng.gaussian();
            }
        }
    }
}
