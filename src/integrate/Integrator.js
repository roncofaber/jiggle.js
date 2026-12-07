// The scheme that advances a simulation by one dt. Subclasses implement step(sim); the simulation holds the parts
// (sets, forces, thermostats, constraints, hooks) and the integrator decides when each runs.
export class Integrator {
    step(sim) { throw new Error(`${this.constructor.name} must implement step`); }
}
