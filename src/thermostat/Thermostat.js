import { FORCE_CONV } from '../utils/units.js';

// What every thermostat shares. It acts every `every` steps, with an effective time step of every * dt, on the
// channels of its group (all channels when group is null), and tallies the heat it exchanges with the bath in
// kcal/mol: the kinetic energy of its channels after apply, and after any constraint projection that follows, less
// the kinetic energy before; enabled = false skips it. Subclasses implement apply(channels, dt, sim); reservoir() is the energy a deterministic
// thermostat stores (Nose-Hoover chains), which joins the conserved quantity instead of the heat.
export class Thermostat {
    constructor({ temperature = 300, group = null, every = 1, rng = null } = {}) {
        if (!Number.isFinite(temperature) || temperature < 0) throw new RangeError(`${this.constructor.name}: temperature must be finite and non-negative`);
        if (!Number.isInteger(every) || every <= 0) throw new RangeError(`${this.constructor.name}: every must be a positive integer`);
        this.temperature = temperature;
        this.group = group;
        this.every = every;
        this.rng = rng;
        this.enabled = true;
        this.heat = 0;
        this.tallies = true;
        this.conservesMomentum = false;
        this._count = 0;
        this._cache = null;
    }

    apply(channels, dt, sim) { throw new Error(`${this.constructor.name} must implement apply`); }

    reservoir() { return 0; }

    // Called when a topology edit changes the degrees of freedom; a thermostat whose reservoir depends on them
    // updates it here, so that the energy commit takes in the jump.
    followDof(sim) {}

    // The degrees of freedom of one of its channels, less those the constraints remove from the atoms and, for a
    // thermostat on the whole system, the momentum degrees of freedom, as Simulation.temperature() counts them.
    dof(channel, sim) {
        const group = typeof this.group === 'string' ? sim.groups.get(this.group) : this.group;
        let dof = channel.dof;
        if (channel.name === 'atoms') dof -= sim.constraintDof(group);
        if (this.group === null && channel === sim.momentumChannel()) dof -= sim.momentumDof();
        return dof;
    }

    // The channels this thermostat acts on, rebuilt when the simulation rebuilds its integrated sets or adds a group.
    channels(sim) {
        if (this._cache?.version === sim._setsVersion) return this._cache.channels;
        const group = typeof this.group === 'string' ? sim.groups.get(this.group) : this.group;
        if (this.group !== null && !group) throw new RangeError(`${this.constructor.name}: unknown group '${this.group}'`);
        const all = sim.sets.flatMap(s => s.channels());
        const channels = group ? all.map(c => c.subset(i => group.has(i))).filter(c => c.count) : all;
        this._cache = { version: sim._setsVersion, channels };
        return channels;
    }

    run(sim) {
        if (this.enabled === false) return;
        if (++this._count % this.every !== 0) return;
        this.rng ??= sim.rng;
        const channels = this.channels(sim);
        const k0 = this.tallies ? kineticOf(channels) : 0;
        this.apply(channels, sim.dt * this.every, sim);
        sim.projectVelocities?.();
        if (this.tallies) this.heat += (kineticOf(channels) - k0) / FORCE_CONV;
    }
}

export function kineticOf(channels) {
    let k = 0;
    for (const c of channels) k += c.kinetic();
    return k;
}
