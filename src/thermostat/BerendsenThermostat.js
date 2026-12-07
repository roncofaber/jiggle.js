import { Thermostat } from './Thermostat.js';
import { KB, FORCE_CONV } from '../utils/units.js';

// Berendsen weak coupling: all its channels' velocities scaled together so the kinetic energy relaxes exponentially
// towards its target with time constant tau (fs). Smooth and robust for equilibration, but it suppresses the
// kinetic-energy fluctuations, so it does not sample the canonical ensemble; CSVRThermostat does.
export class BerendsenThermostat extends Thermostat {
    constructor({ tau = 100, ...options } = {}) {
        super(options);
        this.conservesMomentum = true;
        if (!(tau > 0)) throw new RangeError('BerendsenThermostat: tau must be positive');
        this.tau = tau;
    }

    apply(channels, dt, sim) {
        let K = 0, dof = 0;
        for (const ch of channels) { K += ch.kinetic(); dof += this.dof(ch, sim); }
        if (K < 1e-30) return;
        const target = 0.5 * dof * KB * this.temperature * FORCE_CONV;
        // The exact solution of dK/dt = (target - K) / tau, always real and positive
        const decay = Math.exp(-dt / this.tau);
        const lam = Math.sqrt(decay + (1 - decay) * (target / K));
        for (const { slot, v } of channels) for (let e = 0; e < slot.length; e++) for (const comp of v) comp[slot[e]] *= lam;
    }
}
