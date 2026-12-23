import { ParticleStore }     from './ParticleStore.js';
import { PeriodicBoundary }  from '../boundary/PeriodicBoundary.js';
import { FORCE_CONV, KB, createUnits } from '../utils/units.js';
import { createRng }         from '../utils/random.js';
import { rejectUnknown, positive } from '../utils/validate.js';
import { jitteredGrid }      from '../utils/placement.js';
import { Group }             from './Group.js';
import { Constraint, jointly } from '../constrain/Constraint.js';
import { EnergyLedger }      from './EnergyLedger.js';
import { Topology }          from './Topology.js';
import { NeighborQuery }     from './NeighborQuery.js';
import { Switch }            from '../fix/Switch.js';
import { Reaction }          from '../fix/Reaction.js';
import { VelocityLimit }     from '../fix/VelocityLimit.js';
import { RigidBodySet }      from '../integrate/RigidBodySet.js';
import { AtomSet }           from '../integrate/AtomSet.js';
import { BAOABIntegrator }   from '../integrate/BAOABIntegrator.js';
import { LangevinThermostat } from '../thermostat/LangevinThermostat.js';

const NONE = Object.freeze([]);
const SIM_OPTIONS = ['count', 'width', 'height', 'boundary', 'maxSpeed', 'dt', 'rng', 'units', 'integrator'];
const MIXTURE_OPTIONS = ['width', 'height', 'boundary', 'dt', 'maxSpeed', 'rng'];
const MIXTURE_GROUP = ['species', 'count', 'radius', 'radiusMin', 'radiusMax', 'radiusSampler', 'mass'];


// The state of a simulation and the parts that act on it: the atoms (store), the boundary, forces, integrable sets,
// thermostats, constraints, groups, hooks and the energy ledger. The integrator (BAOAB by default) owns the order in
// which the parts run; step() delegates to it. Atoms that are fixed or owned by another set are not integrated; every
// other atom belongs to a default AtomSet, rebuilt whenever the topology changes.
export class Simulation {
    constructor(options = {}) {
        rejectUnknown('Simulation', options, SIM_OPTIONS);
        const { count = 0, width = 800, height = 600, boundary = new PeriodicBoundary(), maxSpeed = 50, dt = 1, rng = createRng(), units = 'real', integrator = new BAOABIntegrator() } = options;
        this.units           = createUnits(units); // the style energy() and temperature() report in; everything else is internal real
        this.rng             = rng;
        this.width           = width;
        this.height          = height;
        this.boundary        = boundary;
        this.maxSpeed        = maxSpeed;
        this.dt              = dt;
        this._fconv          = FORCE_CONV;
        this.forces          = [];
        this.constraints     = [];
        this.thermostats     = [];
        this.groups          = new Map();
        this.hooks           = { postForce: [], endOfStep: [] };
        this.switches        = [];
        this.reactions       = [];
        this.velocityLimits  = [];
        this.ledger          = new EnergyLedger();
        this.integrator      = integrator;
        this.timeFs          = 0;
        this.stats           = { speedCaps: 0, omegaCaps: 0, bodyResets: 0 };
        this.sets            = [];
        this.topologyVersion = 0;
        this._setsVersion    = 0;
        this.zeroCOMVelocity = false; // subtract COM drift every step (only meaningful without periodic boundaries)
        this._forcesStale    = true;
        this._forceEvaluations = 0;
        this._staleMarks     = 0;
        this._userSets       = [];
        this._atoms          = null;
        this._topologyStale  = true;
        this._seen           = { count: -1, vx: null, sets: 0 };
        this._relaxing       = false;
        this.store           = new ParticleStore(Math.max(count, 32));
        this.topology        = new Topology(this);
        for (let i = 0; i < count; i++) this.store.add(this._mkDesc());
    }

    get staleMarks() { return this._staleMarks; }

    get query() { return this._query ??= new NeighborQuery(this); }

    _mkDesc(species = 'default') {
        return {
            x:  this.rng.random() * this.width,
            y:  this.rng.random() * this.height,
            vx: 0,
            vy: 0,
            radius: 1.7,
            species,
        };
    }

    // ── Structured initialisers ───────────────────────────────────────

    static fromMixture(groups, options = {}) {
        rejectUnknown('Simulation.fromMixture', options, MIXTURE_OPTIONS);
        groups.forEach(g => rejectUnknown(`Simulation.fromMixture group '${g.species}'`, g, MIXTURE_GROUP));
        const { width = 800, height = 600, boundary, dt, maxSpeed, rng } = options;
        const sim   = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }), ...(rng && { rng }) });
        const random = sim.rng.random;
        const total = groups.reduce((s, g) => s + g.count, 0);

        const positions = jitteredGrid(total, width, height, random);

        let idx = 0;
        for (const { species, count, radius, radiusMin, radiusMax, radiusSampler, mass = 1.0 } of groups) {
            for (let i = 0; i < count; i++) {
                const r = radiusSampler
                    ? radiusSampler()
                    : (radius
                        ?? (radiusMin !== undefined
                            ? radiusMin + random() * ((radiusMax ?? radiusMin) - radiusMin)
                            : 1.7));
                const [x, y] = positions[idx++] ?? [random() * width, random() * height];
                sim.store.add({ x, y, vx: 0, vy: 0, radius: r, mass, species });
            }
        }
        return sim;
    }

    // Particles evenly spaced on a circle.
    static fromRing(count, {
        radius = 200, cx, cy, species = 'default',
        particleRadius = 2, width = 800, height = 600, boundary, dt, maxSpeed,
    } = {}) {
        const sim = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }) });
        const ox  = cx ?? width  / 2;
        const oy  = cy ?? height / 2;
        for (let i = 0; i < count; i++) {
            const angle = (2 * Math.PI * i) / count;
            sim.store.add({
                x: ox + radius * Math.cos(angle),
                y: oy + radius * Math.sin(angle),
                species,
                radius: particleRadius,
            });
        }
        return sim;
    }

    // Particles on a regular lattice.
    static fromGrid(cols, rows, {
        spacing = 30, ox, oy, species = 'default',
        particleRadius = 2, width = 800, height = 600, boundary, dt, maxSpeed,
    } = {}) {
        const sim = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }) });
        const x0  = ox ?? (width  - (cols - 1) * spacing) / 2;
        const y0  = oy ?? (height - (rows - 1) * spacing) / 2;
        for (let r = 0; r < rows; r++) {
            for (let c = 0; c < cols; c++) {
                sim.store.add({
                    x: x0 + c * spacing,
                    y: y0 + r * spacing,
                    species,
                    radius: particleRadius,
                });
            }
        }
        return sim;
    }

    // ── Particle management ───────────────────────────────────────────

    addParticle(descriptor) {
        this._refuseInTransaction('addParticle');
        this.store.add(descriptor);
        this.topology._syncIds();
        this.ledger.bump();
        this._markForcesStale();
        this._topologyStale = true;
        return this;
    }

    // Fixes or frees atom i (or each of an array of indices); a fixed atom keeps zero velocity and is not integrated.
    setFixed(indices, on = true) {
        const { fixed, vx, vy } = this.store, value = on ? 1 : 0;
        let changed = false;
        for (const i of typeof indices === 'number' ? [indices] : indices) {
            if (fixed[i] !== value) { fixed[i] = value; changed = true; }
            if (on) { vx[i] = 0; vy[i] = 0; }
        }
        if (changed) {
            for (const f of this.forces) f.onSetFixed?.();
            this.ledger.bump();
        }
        this._topologyStale = true;
        return this;
    }

    _refuseInTransaction(where) {
        if (this.topology._tx) throw new RangeError(`${where}: a topology transaction is open; commit or roll it back first`);
    }

    // Remove by index (O(1) swap-with-last). The atom's bonded terms go with it, and the topology renumbers the moved
    // atom.
    removeParticle(index) {
        this._refuseInTransaction('removeParticle');
        const last = this.store.count - 1, id = this.store.id[index];
        // Forces first: a bonded force refuses by throwing, before any constraint has renumbered its indices.
        for (const part of [...this.forces, ...this.constraints, ...this._userSets, ...this.switches]) part.assertRemovable?.(index, this);
        this.topology._removeAtomTerms(index);
        for (const sw of this.switches) sw.onRemove(index, last);
        for (const c of this.constraints) c.onRemove?.(index, last, this.store);
        for (const f of this.forces) f.onRemove?.(index, last, this.store);
        for (const set of this._userSets) set.onRemove(index, last, this.store);
        for (const g of this.groups.values()) g.onRemove(index, last);
        for (const l of this.velocityLimits) l.onRemove(index, last);
        this.store.remove(index);
        this.topology._renumber(last, index, id);
        this.ledger.bump();
        this._markForcesStale();
        this._topologyStale = true;
        return this;
    }

    // ── Integrable sets, thermostats, groups and hooks ─────────────────

    addSet(set) {
        this._userSets.push(set);
        this._topologyStale = true;
        this._markForcesStale();
        return this;
    }

    addRigidBodies(set) {
        return this.addSet(set);
    }

    // The atoms of a rigid-body set become free atoms with the velocities they have in their bodies.
    removeSet(set) {
        this._refuseInTransaction('removeSet');
        if (!this._userSets.includes(set)) return this;
        if (set instanceof RigidBodySet) while (set.count) this.topology.dissolve(set, set.count - 1);
        this._userSets = this._userSets.filter(s => s !== set);
        this._topologyStale = true;
        this._markForcesStale();
        return this;
    }

    addThermostat(thermostat) {
        this._setThermostats([...this.thermostats, thermostat]);
        return this;
    }

    removeThermostat(thermostat) {
        if (!this.thermostats.includes(thermostat)) return this;
        this.ledger.retire(thermostat);
        this._setThermostats(this.thermostats.filter(t => t !== thermostat));
        return this;
    }

    // A thermostat on part of the atoms changes momentumDof, and so the reservoir of a chain on the whole system;
    // the ledger takes in that jump and a removed chain's reservoir, so conserved stays continuous.
    _setThermostats(next) {
        const ledger = this.ledger, before = ledger.reservoir(this.thermostats);
        this.thermostats = next;
        for (const t of next) t.followDof?.(this);
        ledger.keepReservoir(before - ledger.reservoir(next));
    }

    // Starts a Switch: it sets its start values now and runs from the end-of-step hooks until it completes, when it
    // removes itself. Refused inside an open transaction, whose rollback could not undo the start.
    addSwitch(sw) {
        this._refuseInTransaction('addSwitch');
        if (!(sw instanceof Switch)) throw new TypeError('addSwitch: expects a Switch');
        sw._start(this);
        this.switches.push(sw);
        this.hooks.endOfStep = [...this.hooks.endOfStep, sw._hook];
        return this;
    }

    // Stops a running Switch where it is: what it set keeps its value, a blend included (topology.clearBlend clears
    // it), nothing more is booked, its atoms are free again and onDone does not run.
    removeSwitch(sw) {
        if (!this.switches.includes(sw)) return this;
        sw._stop();
        this._endSwitch(sw);
        return this;
    }

    // New arrays rather than splicing or pushing, so that a step's hooks are those it began with, all of them run.
    _endSwitch(sw) {
        this.switches = this.switches.filter(s => s !== sw);
        this.hooks.endOfStep = this.hooks.endOfStep.filter(h => h !== sw._hook);
    }

    // Runs a Reaction from the end-of-step hooks until removed. Refused inside an open transaction.
    addReaction(reaction) {
        this._refuseInTransaction('addReaction');
        if (!(reaction instanceof Reaction)) throw new TypeError('addReaction: expects a Reaction');
        reaction._attach(this);
        this.reactions = [...this.reactions, reaction];
        this.hooks.endOfStep = [...this.hooks.endOfStep, reaction._hook];
        return this;
    }

    // Ends its stabilizations at once.
    removeReaction(reaction) {
        if (!this.reactions.includes(reaction)) return this;
        reaction._detach(this);
        this.reactions = this.reactions.filter(r => r !== reaction);
        this.hooks.endOfStep = this.hooks.endOfStep.filter(h => h !== reaction._hook);
        return this;
    }

    addVelocityLimit(limit) {
        if (!(limit instanceof VelocityLimit)) throw new TypeError('addVelocityLimit: expects a VelocityLimit');
        limit._attach(this);
        this.velocityLimits = [...this.velocityLimits, limit];
        return this;
    }

    // Its heat stays in the ledger.
    removeVelocityLimit(limit) {
        if (this.velocityLimits.includes(limit)) this.ledger.retire(limit);
        this.velocityLimits = this.velocityLimits.filter(l => l !== limit);
        return this;
    }

    addGroup(name, indices) {
        this.groups.set(name, new Group(name, indices));
        this.topologyVersion++;
        this._setsVersion++;
        return this;
    }

    // Forces must be computed again before the next kick; counted, so that a topology rollback keeps a mark made while
    // its transaction was open.
    _markForcesStale() {
        this._forcesStale = true;
        this._staleMarks++;
    }

    // Also advances topologyVersion at once, so that what is compiled from the atoms (a renderer's marks) follows an
    // edit made between steps.
    markTopologyStale() {
        this._topologyStale = true;
        this.topologyVersion++;
        return this;
    }

    // Rebuilds the default atom set when the topology changed: atoms added, removed or fixed, sets added, or the store
    // grown, and places the members of every other set. Integrators call it at the start of a step and after a
    // boundary removes atoms.
    refresh() {
        const store = this.store;
        const user = this._userSets;
        let sets = 0;
        for (let k = 0; k < user.length; k++) sets += user[k].version;
        if (!this._topologyStale && this._seen.count === store.count && this._seen.vx === store.vx && this._seen.sets === sets) return;
        const owned = new Uint8Array(store.count);
        for (const set of this._userSets) for (let i = 0; i < store.count; i++) if (set.owns(i)) owned[i] = 1;
        const free = [];
        let integrated = 0;
        for (let i = 0; i < store.count; i++) {
            if (owned[i]) integrated++;
            else if (!store.fixed[i] && !store.kinematic[i]) { free.push(i); integrated++; }
        }
        this._atoms = new AtomSet(store, free);
        this._everyAtomIntegrated = integrated === store.count;
        this.sets = [this._atoms, ...this._userSets];
        // Bodies added since the last refresh have their members placed
        for (const set of this._userSets) { set.afterDrift(this); set.afterKick(this); }
        this._topologyStale = false;
        this._seen = { count: store.count, vx: store.vx, sets };
        this.topologyVersion++;
        this._setsVersion++;
    }

    computeForces(context = {}) {
        this.store.resetForces();
        const { forces, sets } = this, post = this.hooks.postForce;
        for (let k = 0; k < forces.length; k++) {
            const force = forces[k];
            if (force.enabled === false || force.isLangevin) continue;
            force.apply(this.store, this, context);
        }
        for (let k = 0; k < post.length; k++) post[k](this);
        for (let k = 0; k < sets.length; k++) sets[k].gatherForces(this);
        this._forcesStale = false;
        this._forceEvaluations++;
    }

    // Subtracts the centre-of-mass velocity of the free atoms and, in a box with no periodic direction, their rigid
    // rotation about the centre of mass.
    removeDrift() {
        const { x, y, vx, vy, mass } = this.store, idx = this._atoms?.indices ?? [];
        if (!idx.length) return;
        let px = 0, py = 0, M = 0;
        for (const i of idx) { px += mass[i] * vx[i]; py += mass[i] * vy[i]; M += mass[i]; }
        const vcx = px / M, vcy = py / M;
        for (const i of idx) { vx[i] -= vcx; vy[i] -= vcy; }
        if (this.boundary?.periodicX || this.boundary?.periodicY) return;
        let comX = 0, comY = 0;
        for (const i of idx) { comX += mass[i] * x[i]; comY += mass[i] * y[i]; }
        comX /= M; comY /= M;
        let L = 0, I = 0;
        for (const i of idx) {
            const rx = x[i] - comX, ry = y[i] - comY;
            L += mass[i] * (rx * vy[i] - ry * vx[i]);
            I += mass[i] * (rx * rx + ry * ry);
        }
        if (I > 1e-12) {
            const omega = L / I;
            for (const i of idx) { vx[i] += omega * (y[i] - comY); vy[i] -= omega * (x[i] - comX); }
        }
    }

    // ── Force management ──────────────────────────────────────────────

    addForce(force) {
        force.attach?.(this);
        this.forces.push(force);
        this._markForcesStale();
        return this;
    }

    removeForce(force) {
        const blends = (f => typeof f.blendCorrection === 'function' && f.blendsSpecies !== false);
        if (this.forces.includes(force) && blends(force) && this.topology?._blendCount && !this.forces.some(f => f !== force && blends(f))) {
            throw new RangeError(`removeForce: the ${force.constructor.name} is the only force that blends species, and atoms still have blends (topology.setBlend); clear them first`);
        }
        this.forces = this.forces.filter(f => f !== force);
        this._markForcesStale();
        return this;
    }

    // ── Constraint management ─────────────────────────────────────────

    addConstraint(constraint) {
        if (!(constraint instanceof Constraint)) throw new TypeError('addConstraint: expects a Constraint (RattleConstraint, GroupRecenter or a subclass)');
        this.constraints.push(constraint);
        return this;
    }

    removeConstraint(constraint) {
        this.constraints = this.constraints.filter(c => c !== constraint);
        return this;
    }

    // ── Queries ───────────────────────────────────────────────────────

    get particleCount() { return this.store.count; }

    // In amu Å²/fs², the integrator's internal units; energy() gives kcal/mol.
    kineticEnergy() {
        this.refresh();
        let ke = 0;
        for (const set of this.sets) ke += set.kinetic();
        return ke;
    }

    // Kinetic, potential and total energy in the units style (kcal/mol for real), and the ledger: heat the thermostats
    // and velocity limits exchanged, work done by sites moved by code, and conserved = kinetic + potential - heat
    // - work + reservoir - topology, which stays constant up to integration error while epoch stays the same.
    energy() {
        const kinetic = this.kineticEnergy() / FORCE_CONV, potential = this._potentialEnergy(), ledger = this.ledger;
        const e = v => this.units.toUser('energy', v);
        const heat = ledger.heat(this.velocityLimits.length ? [...this.thermostats, ...this.velocityLimits] : this.thermostats);
        const work = ledger.work, reservoir = ledger.reservoir(this.thermostats);
        return {
            kinetic: e(kinetic), potential: e(potential), total: e(kinetic + potential),
            heat: e(heat), work: e(work), conserved: e(kinetic + potential - heat - work + reservoir - ledger.topology), epoch: ledger.epoch,
        };
    }

    // The sum over every enabled force, in kcal/mol.
    _potentialEnergy() {
        let potential = 0;
        for (const force of this.forces) {
            if (force.enabled === false || typeof force.potentialEnergy !== 'function') continue;
            const u = force.potentialEnergy(this.store, this);
            if (typeof u === 'number') potential += u;
            else for (const v of Object.values(u)) if (typeof v === 'number') potential += v;
        }
        return potential;
    }

    // Two per free particle, less the two of the total momentum, which is conserved only in a fully periodic
    // box with nothing pinned (forces that break it, such as a Langevin bath, are not detected).
    // Of the whole system, or of a group (a name or a Group): the channels' degrees of freedom, less those the
    // constraints remove and, for the whole system, the conserved momentum.
    degreesOfFreedom(group = null) {
        this.refresh();
        const g = typeof group === 'string' ? this.groups.get(group) : group;
        let dof = 0;
        for (const set of this.sets) for (const c of set.channels()) dof += g ? c.subset(i => g.has(i)).dof : c.dof;
        return dof - this.constraintDof(g) - (g ? 0 : this.momentumDof());
    }

    constraintDof(group = null) {
        let n = 0;
        for (const c of this.constraints) n += c.dof?.(group) ?? 0;
        return n;
    }

    // The degrees of freedom the total momentum takes: those zeroCOMVelocity removes (2, and 1 more for the rotation
    // in a box with no periodic direction), else 2 when the momentum is conserved: every atom free or in a rigid body
    // in a fully periodic box, no thermostat that kicks atoms independently, acts on part of them or scales the
    // translations of free atoms and bodies apart, and nothing recentred.
    momentumDof() {
        this.refresh();
        const bc = this.boundary;
        if (this.zeroCOMVelocity && this._atoms.indices.length > 1) return bc?.periodicX || bc?.periodicY ? 2 : 3;
        const carriers = this.sets.flatMap(s => s.channels()).filter(c => c.v.length === 2 && c.count);
        const n = carriers.reduce((k, c) => k + c.count, 0);
        const conserved = bc?.periodicX && bc?.periodicY && this._everyAtomIntegrated && n > 1
            && this.thermostats.every(t => t.enabled === false || (t.conservesMomentum && t.group === null && !(t.perChannel && carriers.length > 1)))
            && this.constraints.every(c => c.holonomic !== false);
        return conserved ? 2 : 0;
    }

    // The channel the momentum degrees of freedom are taken from: the first that carries translations.
    momentumChannel() {
        this.refresh();
        for (const set of this.sets) for (const c of set.channels()) if (c.v.length === 2 && c.count) return c;
        return null;
    }

    // Removes the velocity components the holonomic constraints forbid; thermostats call it after acting.
    projectVelocities() {
        const holonomic = this._holonomic();
        if (holonomic.length) jointly(holonomic, c => c.velocities(this));
    }

    _holonomic() { return this.constraints.length ? this.constraints.filter(c => c.holonomic) : NONE; }

    // Instantaneous temperature from 2D equipartition, KE = dof kBT / 2, in the units style (K for real).
    // KE is in amu·(Å/fs)²; kB in those units = KB * FORCE_CONV.
    temperature() {
        const dof = this.degreesOfFreedom();
        return dof ? this.units.toUser('temperature', 2 * this.kineticEnergy() / (dof * KB * FORCE_CONV)) : 0;
    }

    // Assign velocities from the Maxwell-Boltzmann distribution at `temperature` K.
    // Each component drawn from N(0, √(kBT/m)).  COM velocity is zeroed afterward
    // so the system starts with no bulk drift.
    initVelocities(temperature, rng = this.rng) {
        this.refresh();
        const { vx, vy, mass, fixed, count } = this.store;
        const kBT = KB * temperature * FORCE_CONV; // amu·(Å/fs)²
        for (let i = 0; i < count; i++) if (fixed[i] && !this._userSets.some(s => s.owns(i))) { vx[i] = 0; vy[i] = 0; }
        for (const set of this.sets) set.initVelocities(kBT, rng);
        const carriers = this.sets.flatMap(s => s.channels()).filter(c => c.v.length === 2);
        let px = 0, py = 0, M = 0;
        for (const { slot, v: [cx, cy], mass: m } of carriers) {
            for (const j of slot) { px += m[j] * cx[j]; py += m[j] * cy[j]; M += m[j]; }
        }
        if (M > 0) {
            const vcx = px / M, vcy = py / M;
            for (const { slot, v: [cx, cy] } of carriers) for (const j of slot) { cx[j] -= vcx; cy[j] -= vcy; }
        }
        for (const set of this._userSets) set.afterKick(this);
        this.projectVelocities();
        return this;
    }

    // ── Resize ────────────────────────────────────────────────────────

    // Scales the box with everything in it: atoms, the centres of rigid bodies (which keep their shape), tether points and
    // a kinematic site's target. Constrained bonds go back to their length.
    resize(width, height) {
        this._refuseInTransaction('resize');
        positive('resize: width', width);
        positive('resize: height', height);
        const sx = width  / this.width;
        const sy = height / this.height;
        this.width  = width;
        this.height = height;
        const { x, y, count } = this.store;
        for (let i = 0; i < count; i++) { x[i] *= sx; y[i] *= sy; }
        for (const part of [...this._userSets, ...this.constraints, ...this.forces, ...this.switches]) part.onResize?.(sx, sy);
        for (const set of this._userSets) set.afterDrift(this);
        const holonomic = this._holonomic();
        if (holonomic.length) jointly(holonomic, c => c.project(this));
        this.ledger.bump();
        this._markForcesStale();
    }

    // ── Step ─────────────────────────────────────────────────────────

    step() {
        this.integrator.step(this);
    }

    // Damped steps to remove overlaps: a strong Langevin thermostat in place of the thermostats, a shorter step and
    // tighter caps on speed and body spin, all restored afterwards (also when a step throws), with the clock where it
    // was. Starts a new energy epoch; the cap counters are reset after a run that finishes. Internal units.
    relax({ steps = 500, temperature, gamma = 0.1, every = 1, dt = 0.5, maxSpeed = 0.02, maxOmega = 0.1 } = {}) {
        temperature ??= this.thermostats.find(t => t.enabled !== false)?.temperature;
        if (!Number.isFinite(temperature)) throw new RangeError('relax: give a temperature when no thermostat is enabled');
        this.refresh();
        this.ledger.bump();
        const spun = this.sets.filter(s => 'maxOmega' in s);
        const saved = { integrator: this.integrator, thermostats: this.thermostats, dt: this.dt, maxSpeed: this.maxSpeed, timeFs: this.timeFs, maxOmega: spun.map(s => s.maxOmega) };
        const strong = new LangevinThermostat({ temperature, gamma, every, rng: this.rng });
        this.thermostats = [strong];
        // BAOAB for the damping: velocity Verlet (a BAOAB subclass) skips the thermostat step
        this.integrator = new BAOABIntegrator();
        this.dt = dt;
        this.maxSpeed = maxSpeed;
        for (const s of spun) s.maxOmega = maxOmega;
        this._relaxing = true;
        try {
            for (let k = 0; k < steps; k++) this.step();
        } finally {
            this._relaxing = false;
            this.integrator = saved.integrator;
            this.thermostats = saved.thermostats;
            this.ledger.retire(strong);
            this.dt = saved.dt;
            this.maxSpeed = saved.maxSpeed;
            spun.forEach((s, n) => { s.maxOmega = saved.maxOmega[n]; });
            this.timeFs = saved.timeFs;
        }
        this.stats.speedCaps = this.stats.omegaCaps = this.stats.bodyResets = 0;
        return this;
    }
}
