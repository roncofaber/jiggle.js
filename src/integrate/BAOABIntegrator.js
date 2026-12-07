import { Integrator } from './Integrator.js';
import { jointly } from '../constrain/Constraint.js';

// BAOAB (Leimkuhler and Matthews), with constraints as in their constrained scheme (Proc. R. Soc. A 472, 20160138,
// 2016): half kick, half drift, thermostats, half drift, forces, half kick, with holonomic constraints projecting the
// positions after each drift and the velocities after each kick and thermostat. Positions are then wrapped through the
// boundary; non-holonomic constraints (recentring) act after that, then rigid sets write their members' positions and
// kinematic sites move, before the forces. Rigid sets write their members' velocities after the last kick.
export class BAOABIntegrator extends Integrator {
    constructor() {
        super();
        this._ref = { x: null, y: null };
    }

    step(sim) {
        sim.refresh();
        if (sim._forcesStale) sim.computeForces();
        const h = 0.5 * sim.dt, holonomic = sim.constraints.filter(c => c.holonomic);
        this.kick(sim, h, holonomic);
        this.drift(sim, h, holonomic);
        this.thermostats(sim);
        this.drift(sim, h, holonomic);
        for (const set of sim.sets) set.wrap(sim);
        if (sim.boundary.filterParticles) {
            sim.boundary.filterParticles(sim.store, sim);
            sim.refresh();
        }
        for (const c of sim.constraints) if (!c.holonomic) c.adjust(sim);
        for (const set of sim.sets) set.afterDrift(sim);
        for (const f of sim.forces) if (f.enabled !== false && f.move) f.move(sim);
        sim.computeForces();
        this.kick(sim, h, holonomic);
        for (const set of sim.sets) set.guard(sim);
        for (const set of sim.sets) set.afterKick(sim);
        if (sim.zeroCOMVelocity) sim.removeDrift();
        for (const hook of sim.hooks.endOfStep) hook(sim);
        sim.timeFs += sim.dt;
    }

    kick(sim, h, holonomic) {
        for (const set of sim.sets) set.kick(h, sim);
        jointly(holonomic, c => c.velocities(sim));
    }

    drift(sim, h, holonomic) {
        let ref = null;
        if (holonomic.length) {
            const { x, y, count } = sim.store;
            if (!this._ref.x || this._ref.x.length < count) this._ref = { x: new Float64Array(x.length), y: new Float64Array(y.length) };
            this._ref.x.set(x.subarray(0, count));
            this._ref.y.set(y.subarray(0, count));
            ref = this._ref;
        }
        for (const set of sim.sets) set.drift(h, sim);
        jointly(holonomic, c => c.positions(sim, ref, h));
    }

    thermostats(sim) {
        for (const t of sim.thermostats) t.run(sim);
        // Forces that act on velocities rather than add forces (FlockForce) run in the same slot
        for (const f of sim.forces) if (f.enabled !== false && f.isLangevin) f.apply(sim.store, sim);
    }
}
