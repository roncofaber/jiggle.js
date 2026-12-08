import { Integrator } from './Integrator.js';
import { jointly } from '../constrain/Constraint.js';

// BAOAB (Leimkuhler and Matthews), with constraints as in their constrained scheme (Proc. R. Soc. A 472, 20160138,
// 2016): half kick, half drift, thermostats, half drift, forces, half kick, with holonomic constraints projecting the
// positions after each drift and the velocities after each kick and thermostat. Positions are then wrapped through the
// boundary; non-holonomic constraints (recentring) act after that, then rigid sets write their members' positions and
// kinematic sites move, before the forces. Rigid sets write their members' velocities after the last kick. Velocity
// limits cap after each kick's projection and before each drift, so that the thermostats' velocities are capped too.
export class BAOABIntegrator extends Integrator {
    constructor() {
        super();
        this._ref = { x: null, y: null };
    }

    step(sim) {
        sim.refresh();
        if (sim._forcesStale) sim.computeForces();
        const h = 0.5 * sim.dt, holonomic = sim._holonomic(), limits = sim.velocityLimits.length ? sim.velocityLimits : null;
        if (limits && holonomic.length) for (let k = 0; k < limits.length; k++) limits[k]._check(sim, holonomic, 'VelocityLimit');
        this.kick(sim, h, holonomic, limits);
        this.drift(sim, h, holonomic, limits);
        this.thermostats(sim);
        this.drift(sim, h, holonomic, limits);
        let sets = sim.sets;
        for (let k = 0; k < sets.length; k++) sets[k].wrap(sim);
        if (sim.boundary.filterParticles) {
            sim.boundary.filterParticles(sim.store, sim);
            sim.refresh();
            sets = sim.sets;
        }
        const { constraints, forces } = sim;
        for (let k = 0; k < constraints.length; k++) if (!constraints[k].holonomic) constraints[k].adjust(sim);
        for (let k = 0; k < sets.length; k++) sets[k].afterDrift(sim);
        for (let k = 0; k < forces.length; k++) { const f = forces[k]; if (f.enabled !== false && f.move) f.move(sim); }
        sim.computeForces();
        this.kick(sim, h, holonomic, limits);
        for (let k = 0; k < sets.length; k++) sets[k].guard(sim);
        for (let k = 0; k < sets.length; k++) sets[k].afterKick(sim);
        if (sim.zeroCOMVelocity) sim.removeDrift();
        const end = sim.hooks.endOfStep;
        for (let k = 0; k < end.length; k++) end[k](sim);
        sim.timeFs += sim.dt;
    }

    kick(sim, h, holonomic, limits = null) {
        const sets = sim.sets;
        for (let k = 0; k < sets.length; k++) sets[k].kick(h, sim);
        if (holonomic.length) jointly(holonomic, c => c.velocities(sim));
        if (limits) for (let k = 0; k < limits.length; k++) limits[k].cap(sim);
    }

    drift(sim, h, holonomic, limits = null) {
        let ref = null;
        if (holonomic.length) {
            const { x, y, count } = sim.store;
            if (!this._ref.x || this._ref.x.length < count) this._ref = { x: new Float64Array(x.length), y: new Float64Array(y.length) };
            this._ref.x.set(x.subarray(0, count));
            this._ref.y.set(y.subarray(0, count));
            ref = this._ref;
        }
        const sets = sim.sets;
        if (limits) for (let k = 0; k < limits.length; k++) limits[k].cap(sim);
        for (let k = 0; k < sets.length; k++) sets[k].drift(h, sim);
        if (holonomic.length) jointly(holonomic, c => c.positions(sim, ref, h));
    }

    thermostats(sim) {
        const { thermostats, forces } = sim;
        for (let k = 0; k < thermostats.length; k++) thermostats[k].run(sim);
        // Forces that act on velocities rather than add forces (FlockForce) run in the same slot
        for (let k = 0; k < forces.length; k++) { const f = forces[k]; if (f.enabled !== false && f.isLangevin) f.apply(sim.store, sim); }
    }
}
