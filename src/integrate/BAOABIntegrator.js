import { Integrator } from './Integrator.js';

// BAOAB (Leimkuhler and Matthews): half kick, half drift, thermostats, half drift, forces, half kick. Positions are
// wrapped through the boundary after the second drift, before the forces; rigid sets write their members' positions
// then and their members' velocities after the last kick.
export class BAOABIntegrator extends Integrator {
    step(sim) {
        sim.refresh();
        if (sim._forcesStale) sim.computeForces();
        const h = 0.5 * sim.dt;
        for (const set of sim.sets) set.kick(h, sim);
        for (const set of sim.sets) set.drift(h, sim);
        this.thermostats(sim);
        for (const set of sim.sets) set.drift(h, sim);
        for (const set of sim.sets) set.wrap(sim);
        if (sim.boundary.filterParticles) {
            sim.boundary.filterParticles(sim.store, sim);
            sim.refresh();
        }
        for (const set of sim.sets) set.afterDrift(sim);
        sim.computeForces();
        for (const set of sim.sets) set.kick(h, sim);
        for (const set of sim.sets) set.guard(sim);
        for (const set of sim.sets) set.afterKick(sim);
        if (sim.zeroCOMVelocity) sim.removeDrift();
        for (const c of sim.constraints) c.apply(sim.store, sim);
        for (const hook of sim.hooks.endOfStep) hook(sim);
        sim.timeFs += sim.dt;
    }

    thermostats(sim) {
        for (const t of sim.thermostats) t.run(sim);
        // Forces that act on velocities rather than add forces (FlockForce) run in the same slot
        for (const f of sim.forces) if (f.enabled !== false && f.isLangevin) f.apply(sim.store, sim);
    }
}
