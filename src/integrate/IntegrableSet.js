// Degrees of freedom the integrator moves. The integrator calls, per step: kick, drift, (thermostats on channels),
// drift, wrap, afterDrift (write member positions), forces, gatherForces, kick, guard, afterKick (write member
// velocities). A set owns its atoms: owns(i) is true for each, and nothing else integrates them.
export class IntegrableSet {
    // Bumped when the set takes or adopts atoms, so the simulation rebuilds the free atoms around it.
    version = 0;

    kick(h, sim) { throw new Error(`${this.constructor.name} must implement kick`); }

    drift(h, sim) { throw new Error(`${this.constructor.name} must implement drift`); }

    wrap(sim) {}

    afterDrift(sim) {}

    gatherForces(sim) {}

    guard(sim) {}

    afterKick(sim) {}

    channels() { return []; }

    kinetic() {
        let k = 0;
        for (const c of this.channels()) k += c.kinetic();
        return k;
    }

    initVelocities(kBT, rng) {}

    owns(i) { return false; }

    onRemove(index, last) {}
}
