import { Thermostat } from './Thermostat.js';
import { rescaleFactor } from './csvr.js';
import { KB, FORCE_CONV } from '../utils/units.js';

// Stochastic velocity rescaling (Bussi, Donadio and Parrinello 2007): every velocity of a channel is scaled by one
// factor drawn so that the kinetic energy samples the canonical distribution, relaxing with time constant tau (fs).
// partition 'channel' draws one factor per channel; 'all' one for all its channels together. Global by design: heat
// made in one place is removed everywhere; RegionalCSVRThermostat removes it where it is made.
export class CSVRThermostat extends Thermostat {
    constructor({ tau = 100, partition = 'channel', ...options } = {}) {
        super(options);
        this.conservesMomentum = true;
        this.perChannel = partition === 'channel';
        if (!(tau > 0)) throw new RangeError('CSVRThermostat: tau must be positive');
        if (partition !== 'channel' && partition !== 'all') throw new RangeError(`CSVRThermostat: partition must be 'channel' or 'all', got ${partition}`);
        this.tau = tau;
        this.partition = partition;
    }

    apply(channels, dt, sim) {
        const kBT = KB * this.temperature * FORCE_CONV, c = Math.exp(-dt / this.tau);
        if (this.partition === 'all') {
            let K = 0, dof = 0;
            for (const ch of channels) { K += ch.kinetic(); dof += this.dof(ch, sim); }
            const f = rescaleFactor(this.rng, K, dof, kBT, c);
            for (const ch of channels) scale(ch, f);
            return;
        }
        for (const ch of channels) scale(ch, rescaleFactor(this.rng, ch.kinetic(), this.dof(ch, sim), kBT, c));
    }
}

export function scale({ slot, v }, f, keep = null) {
    if (f === 1) return;
    for (let e = 0; e < slot.length; e++) {
        if (keep && !keep[e]) continue;
        for (const comp of v) comp[slot[e]] *= f;
    }
}
