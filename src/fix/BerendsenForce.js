// Berendsen thermostat - exponential velocity rescaling toward T_target.
// Not a true canonical ensemble (kinetic energy fluctuations are suppressed),
// but smooth and widely used for equilibration. Coupling time tau controls
// how aggressively the thermostat drives the system toward T_target.
//
// Parameters:
//   temperature  - target temperature in Kelvin
//   tau          - coupling time in fs; larger = weaker coupling
import { KB, FORCE_CONV } from '../utils/units.js';

export class BerendsenForce {
    constructor({ temperature = 300, tau = 100 } = {}) {
        this.temperature = temperature; // K
        this.tau         = tau;         // fs
        this.isLangevin  = true;
        this.enabled     = false;
    }

    apply(store, sim) {
        const { vx, vy, mass, fixed, count } = store;
        const dt = sim?.dt ?? 1;
        let KE = 0;
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            KE += 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
        }
        if (KE < 1e-30) return;
        // The same degrees of freedom Simulation.temperature() divides by, so the thermostat holds the reported temperature.
        const KE_target = 0.5 * sim.degreesOfFreedom() * KB * this.temperature * FORCE_CONV; // [amu·(Å/fs)²]
        // Exact solution of dT/dt = (T_target − T)/τ - always real and positive,
        // unlike the Euler form (1 + dt/τ·(KE_target/KE − 1)) which can go negative.
        const decay = Math.exp(-dt / this.tau);
        const lam   = Math.sqrt(decay + (1 - decay) * (KE_target / KE));
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            vx[i] *= lam; vy[i] *= lam;
        }
    }
}
