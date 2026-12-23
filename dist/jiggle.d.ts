// Type definitions for jiggle.js - 2D particle physics in LAMMPS real units
// (distance Å, time fs, energy kcal/mol, mass amu).

export interface ParticleDescriptor {
    x: number;
    y: number;
    vx?: number;
    vy?: number;
    radius?: number;
    mass?: number;
    charge?: number;
    fixed?: boolean;
    species?: string;
}

export interface SpeciesParams {
    epsilon: number;
    sigma: number;
    mass?: number;
    q?: number;
    radius?: number;
}

export interface MorseParams {
    De: number;
    re: number;
    a: number;
    mass?: number;
    q?: number;
    radius?: number;
}

/** Structure-of-arrays particle container: positions in Å, velocities in Å/fs, masses in amu, charges in e. Removal swaps with the last particle. */
export class ParticleStore {
    constructor(capacity?: number);
    count: number;
    x: Float64Array;
    y: Float64Array;
    vx: Float64Array;
    vy: Float64Array;
    fx: Float64Array;
    fy: Float64Array;
    radius: Float64Array;
    mass: Float64Array;
    charge: Float64Array;
    fixed: Uint8Array;
    /** Stable atom id, assigned when the atom is added and carried through swap-removal; topology.indexOf(id) gives the index. */
    id: Int32Array;
    /** Box lengths crossed in x and y since the atom was added, as LAMMPS image flags; x + imageX * width is unwrapped. */
    imageX: Int32Array;
    imageY: Int32Array;
    /** Index of the rigid body owning the atom in its set, or -1. */
    body: Int32Array;
    /** 1 for an atom moved by a kinematic site, not integrated. */
    kinematic: Uint8Array;
    species: string[];
    /** Per-atom arrays made by addProperty, keyed by name; replaced when the store grows. */
    properties: Record<string, Float64Array | Int32Array>;
    /** A per-atom array, as LAMMPS fix property/atom; type 'float' (default) or 'int', value (default 0) for atoms already stored and for added atoms whose descriptor does not set it. */
    addProperty(name: string, options?: { type?: 'float' | 'int'; value?: number }): Float64Array | Int32Array;
    /** Defaults: velocities 0, radius 2 Å, mass 1 amu, charge 0, fixed false, species 'default', each property its value. Returns the index. */
    add(descriptor: ParticleDescriptor & { [property: string]: unknown }): number;
    remove(index: number): void;
    resetForces(): void;
}

export interface SimulationOptions {
    /** Particles placed at random; default 0. */
    count?: number;
    /** Box width in Å (default 800). */
    width?: number;
    /** Box height in Å (default 600). */
    height?: number;
    /** Default PeriodicBoundary. */
    boundary?: PeriodicBoundary | SlabBoundary | ReflectiveBoundary | AbsorbingBoundary;
    /** Per-step speed guard in Å/fs (default 50). */
    maxSpeed?: number;
    /** Timestep in fs (default 1). */
    dt?: number;
    /** Units style that energy() and temperature() report in (default 'real'); everything else stays real. */
    units?: UnitStyle;
    /** Random source for initial velocities and mixtures (default: a fresh unseeded createRng()). */
    rng?: Rng;
    /** The step scheme (default new BAOABIntegrator()). */
    integrator?: Integrator;
}

/** A seeded random source (mulberry32): random() in [0, 1), gaussian() standard normal. */
export interface Rng {
    random(): number;
    gaussian(): number;
    readonly seed: number;
}

/** Without a seed, one is drawn from Math.random. */
export function createRng(seed?: number): Rng;

export interface MixtureGroup {
    species: string;
    count: number;
    radius?: number;
    radiusMin?: number;
    radiusMax?: number;
    radiusSampler?: () => number;
    mass?: number;
}

export class Simulation {
    width: number;
    height: number;
    dt: number;
    maxSpeed: number;
    zeroCOMVelocity: boolean;
    store: ParticleStore;
    forces: Force[];
    constraints: Constraint[];
    thermostats: Thermostat[];
    groups: Map<string, Group>;
    /** The default AtomSet first, then every set added. */
    sets: IntegrableSet[];
    hooks: { postForce: ((sim: Simulation) => void)[]; endOfStep: ((sim: Simulation) => void)[] };
    /** The running Switches. */
    readonly switches: readonly Switch[];
    /** The added Reactions. */
    readonly reactions: readonly Reaction[];
    /** The velocity limits, those of running stabilizations included; the integrator caps once a step, between the drifts after the thermostats, so the displacement bound is approximate (about dt^2 |F| / m over). */
    readonly velocityLimits: readonly VelocityLimit[];
    ledger: EnergyLedger;
    /** Bonds, angles, species, special levels and rigid membership; edited by commands and transactions. */
    readonly topology: Topology;
    /** Neighbour queries for choosing reaction candidates, built on first use. */
    readonly query: NeighborQuery;
    /** Advances each time the forces are marked stale (an atom, set or force added or removed, the special weights changed); a rollback keeps a mark made while its transaction was open. */
    readonly staleMarks: number;
    /** Advances when the atom sets are rebuilt (atoms added, removed or fixed), on addGroup, and at once on markTopologyStale, which every topology command and rollback calls; thermostats and renderers watch it. */
    topologyVersion: number;
    integrator: Integrator;
    /** Simulated time in fs. */
    timeFs: number;
    stats: { speedCaps: number; omegaCaps: number; bodyResets: number };
    boundary: PeriodicBoundary | SlabBoundary | ReflectiveBoundary | AbsorbingBoundary;

    constructor(options?: SimulationOptions);
    static fromMixture(groups: MixtureGroup[], options?: Omit<SimulationOptions, 'count'>): Simulation;
    static fromRing(count: number, options?: {
        radius?: number; cx?: number; cy?: number; species?: string;
        particleRadius?: number; width?: number; height?: number;
        boundary?: SimulationOptions['boundary']; dt?: number; maxSpeed?: number;
    }): Simulation;
    static fromGrid(cols: number, rows: number, options?: {
        spacing?: number; ox?: number; oy?: number; species?: string;
        particleRadius?: number; width?: number; height?: number;
        boundary?: SimulationOptions['boundary']; dt?: number; maxSpeed?: number;
    }): Simulation;

    step(): void;
    /** Damped steps under a temporary strong Langevin thermostat, shorter dt and tighter caps, all restored afterwards; starts a new energy epoch. Running Switches, Reactions and their stabilizations do not advance during it. */
    relax(options?: { steps?: number; temperature?: number; gamma?: number; every?: number; dt?: number; maxSpeed?: number; maxOmega?: number }): this;
    /** Rescales the box with the atoms, rigid-body centres, tether points and a kinematic site's target; rigid bodies keep their shape and constrained bonds their length. Starts a new energy epoch. */
    resize(width: number, height: number): void;
    addForce(force: object): this;
    /** Refuses the only force that blends species while atoms have blends. */
    removeForce(force: object): this;
    addConstraint(constraint: Constraint): this;
    removeConstraint(constraint: Constraint): this;
    /** The jump of a Nose-Hoover chain's reservoir when the momentum degrees of freedom change is kept in the ledger, so conserved stays continuous. */
    addThermostat(thermostat: Thermostat): this;
    /** Its heat and reservoir stay in the ledger, as does the reservoir jump of a chain whose degrees of freedom change. */
    removeThermostat(thermostat: Thermostat): this;
    addGroup(name: string, indices: ArrayLike<number>): this;
    /** Starts a Switch: sets its start values now (their work accounted) and runs it from the end-of-step hooks until it completes. Refuses atoms another running Switch holds, a blend atom that already has a blend, and an open topology transaction. */
    addSwitch(sw: Switch): this;
    /** Stops a running Switch where it is: what it set keeps its value, a blend included, nothing more is booked, its atoms are free again and onDone does not run. */
    removeSwitch(sw: Switch): this;
    /** Runs a Reaction from the end-of-step hooks until removed; refused in an open topology transaction. */
    addReaction(reaction: Reaction): this;
    /** Ends its stabilizations at once, also when called from one of its listeners. */
    removeReaction(reaction: Reaction): this;
    addVelocityLimit(limit: VelocityLimit): this;
    /** Its heat stays in the ledger. */
    removeVelocityLimit(limit: VelocityLimit): this;
    addSet(set: IntegrableSet): this;
    addRigidBodies(set: RigidBodySet): this;
    /** Removing a rigid-body set dissolves its bodies into free atoms. */
    removeSet(set: IntegrableSet): this;
    setFixed(indices: number | ArrayLike<number>, on?: boolean): this;
    /** Rebuilds the default atom set after a topology change; integrators call it. */
    refresh(): void;
    /** Marks the atom sets for a rebuild at the next refresh and advances topologyVersion now. */
    markTopologyStale(): this;
    computeForces(context?: object): void;
    addParticle(descriptor: ParticleDescriptor): this;
    /** Removes the atom's bonds and angles and renumbers the atom that takes its slot; throws for a rigid-body member (dissolve the body first) or while a topology transaction is open. */
    removeParticle(index: number): this;
    rng: Rng;
    /** Two per free atom and three per planar body, less constraint dof, less two for momentum when the box is periodic, nothing is fixed and every thermostat conserves momentum. */
    degreesOfFreedom(group?: string | null): number;
    /** The units style of energy() and temperature(); converts anything read from the store (real) to it. */
    readonly units: Units;
    /** From KE = dof kBT / 2, in the units style (K for real and metal, T* for lj). */
    temperature(): number;
    /** In amu Å²/fs², the integrator's internal units; use energy() for kcal/mol. */
    kineticEnergy(): number;
    /** In the units style (kcal/mol for real); conserved = kinetic + potential - heat - work + the thermostats' reservoirs - ledger.topology, constant within an epoch. */
    energy(): { kinetic: number; potential: number; total: number; heat: number; work: number; conserved: number; epoch: number };
    initVelocities(temperature: number, rng?: Rng): this;
    readonly particleCount: number;
}

/** Base of every force: apply adds to store.fx and fy; disabled forces are skipped. */
export abstract class Force {
    enabled: boolean;
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
    potentialEnergy?(store: ParticleStore, sim: Simulation): number | object;
    /** Throws if the particle cannot be removed (a bonded atom); checked before any part changes. */
    assertRemovable(index: number, sim: Simulation): void;
    onRemove(index: number, last: number, store: ParticleStore): void;
}

/** A named set of atom indices, kept current when atoms are removed. */
export class Group {
    constructor(name: string, indices: ArrayLike<number>);
    readonly name: string;
    indices: Int32Array;
    has(i: number): boolean;
    onRemove(index: number, last: number): void;
}

/** Heat from thermostats, work from kinematic sites, and the epoch of discrete external changes. */
export class EnergyLedger {
    work: number;
    /** Energy that topology edits committed with { energy: true } added, kcal/mol; conserved subtracts it. */
    topology: number;
    epoch: number;
    bump(): void;
    /** Keeps a removed thermostat's or velocity limit's heat. */
    retire(part: { heat: number }): void;
    /** The heat of parts (pass the thermostats and sim.velocityLimits), plus that of retired parts. */
    heat(parts: { heat: number }[]): number;
    /** The thermostats' reservoirs, plus the reservoir energy kept when thermostats were added or removed. */
    reservoir(thermostats: Thermostat[]): number;
    /** Adds e (kcal/mol) to the kept reservoir energy. */
    keepReservoir(e: number): void;
}

/** The step scheme; sets, thermostats, constraints and forces are its parts. */
export abstract class Integrator {
    abstract step(sim: Simulation): void;
}
/** Leimkuhler-Matthews BAOAB with SHAKE/RATTLE after each drift and kick; the default. */
export class BAOABIntegrator extends Integrator {
    step(sim: Simulation): void;
}
/** BAOAB without the thermostat slot (NVE). */
export class VelocityVerletIntegrator extends BAOABIntegrator {}

/** One kind of velocity a thermostat acts on: entry k has components v[c][slot[k]], inertia mass[slot[k]], position x[slot[k]], y[slot[k]], and belongs to atom atom[k]. */
export class Channel {
    name: string;
    slot: Int32Array;
    atom: Int32Array;
    v: Float64Array[];
    mass: Float64Array;
    x: Float64Array;
    y: Float64Array;
    readonly count: number;
    readonly dof: number;
    /** In amu Å²/fs². */
    kinetic(): number;
    /** The entries whose atom passes keep(atom), over the same arrays. */
    subset(keep: (atom: number) => boolean): Channel;
}

/** Something the integrator moves: atoms, rigid bodies. */
export abstract class IntegrableSet {
    /** Bumped when the set takes or adopts atoms, so the simulation rebuilds its free atoms. */
    version: number;
    kick(h: number, sim: Simulation): void;
    drift(h: number, sim: Simulation): void;
    wrap(sim: Simulation): void;
    afterDrift(sim: Simulation): void;
    gatherForces(sim: Simulation): void;
    afterKick(sim: Simulation): void;
    guard(sim: Simulation): void;
    channels(sim: Simulation): Channel[];
    kinetic(): number;
    initVelocities(kBT: number, rng: Rng): void;
    owns(i: number): boolean;
    onRemove(index: number, last: number): void;
}

/** The free atoms (not fixed, kinematic or in a body); built by Simulation. */
export class AtomSet extends IntegrableSet {
    constructor(store: ParticleStore, indices: ArrayLike<number>);
}

export interface RigidMember { species?: string; mass: number; charge?: number; radius?: number; dx: number; dy: number }

/** Planar rigid bodies, central-particle form: a centre of mass and angle per body, members stored as fixed atoms placed every step. Offsets are about the centre of mass. */
export class RigidBodySet extends IntegrableSet {
    /** name (createSystem: the template's) names the set in error messages. */
    constructor(options: { template: RigidMember[]; mass?: number | null; inertia?: number | null; maxOmega?: number; name?: string | null });
    name: string | null;
    count: number;
    maxOmega: number;
    x: Float64Array; y: Float64Array; theta: Float64Array;
    vx: Float64Array; vy: Float64Array; omega: Float64Array;
    imageX: Int32Array; imageY: Int32Array;
    /** Adds a body, creating its member atoms or adopting members; returns its index. */
    add(store: ParticleStore, pose: { x: number; y: number; theta?: number; vx?: number; vy?: number; omega?: number }, members?: ArrayLike<number>): number;
    /** Swap-removes body b (the last body takes index b) and frees its members. Leaves the topology's same-body rows behind: use sim.topology.dissolve. Returns what is needed to undo it. */
    remove(b: number): object;
    /** The pose, in internal units, that best fits free atoms (in template order) to the template: their centre of mass and its velocity, the least-squares angle and omega from their angular momentum. */
    fit(sim: Simulation, atoms: ArrayLike<number>): { x: number; y: number; theta: number; vx: number; vy: number; omega: number };
}

export interface ThermostatOptions {
    /** K (default 300). */
    temperature?: number;
    /** A name given to sim.addGroup; default every atom. */
    group?: string | null;
    /** Act every n-th step, with the time step scaled to match (default 1). */
    every?: number;
    rng?: Rng | null;
}

/** Acts on channels in the integrator's velocity slot and tallies the energy it exchanged as heat. */
export abstract class Thermostat {
    constructor(options?: ThermostatOptions);
    temperature: number;
    group: string | null;
    every: number;
    enabled: boolean;
    tallies: boolean;
    conservesMomentum: boolean;
    /** Scales each channel by its own factor, so it conserves the total momentum only when one channel carries translations. */
    perChannel?: boolean;
    abstract apply(channels: Channel[], dt: number, sim: Simulation): void;
    run(sim: Simulation): void;
    /** Energy stored in the thermostat's own variables, kcal/mol. */
    reservoir(): number;
    /** Called by an energy commit after the degrees of freedom changed; a no-op except for Nose-Hoover chains, whose first mass and reservoir follow them. */
    followDof(sim: Simulation): void;
}
export class LangevinThermostat extends Thermostat {
    constructor(options?: ThermostatOptions & { gamma?: number });
    /** 1/fs (default 0.01). */
    gamma: number;
}
export class CSVRThermostat extends Thermostat {
    /** partition 'channel' (default) rescales each channel on its own, 'all' rescales them together. */
    constructor(options?: ThermostatOptions & { tau?: number; partition?: 'channel' | 'all' });
    tau: number;
}
export class RegionalCSVRThermostat extends Thermostat {
    constructor(options?: ThermostatOptions & { tau?: number; region?: number; axis?: 'x' | 'y'; minDof?: number });
    tau: number;
    region: number;
}
export class NoseHooverChainThermostat extends Thermostat {
    constructor(options?: ThermostatOptions & { tau?: number; chain?: number; nRespa?: number });
    tau: number;
}
export class BerendsenThermostat extends Thermostat {
    constructor(options?: ThermostatOptions & { tau?: number });
    tau: number;
}
export class AndersenThermostat extends Thermostat {
    constructor(options?: ThermostatOptions & { nu?: number });
    /** Collision rate in 1/fs. */
    nu: number;
}

/** Holonomic constraints act inside the step (positions after each drift, velocities after each kick and thermostat); others adjust after the drifts. */
export abstract class Constraint {
    holonomic: boolean;
    /** Each returns whether it moved anything; with several holonomic constraints the passes repeat until none does. */
    positions(sim: Simulation, reference: { x: Float64Array; y: Float64Array } | null, h: number): boolean | void;
    velocities(sim: Simulation): boolean | void;
    /** Puts positions and then velocities on the constraint at once, as at setup (a no-op by default); a topology commit with energy calls it. */
    project(sim: Simulation): boolean | void;
    adjust(sim: Simulation): void;
    /** Degrees of freedom it removes from a group (all atoms when null). */
    dof(group: Group | null): number;
    /** For a holonomic constraint, the atom pairs [i, j, ...] it joins, which a VelocityLimit reads to slow joined atoms together; one without pairs must hold no limited atom, which the limit reads from dof(group) (0: none held). */
    readonly pairs?: readonly (readonly number[])[];
    assertRemovable(index: number, sim: Simulation): void;
    onRemove(index: number, last: number, store: ParticleStore): void;
}
/** Fixed distances [i, j, d]: SHAKE on positions, RATTLE on velocities. */
export class RattleConstraint extends Constraint {
    constructor(options: { pairs: [number, number, number][]; tolerance?: number; maxIter?: number });
    /** The explicit list, or for a fromTopology constraint the topology's bonds of the held types, each at its type's r0. */
    readonly pairs: [number, number, number][];
    /** A view of the bonds of the given types in topology, each held at its r0; a bond added or removed adds or removes a constraint. */
    static fromTopology(topology: Topology, types: Set<string>, options?: { tolerance?: number; maxIter?: number }): RattleConstraint;
}
/** Keeps a group's mass-weighted centre where it was at its first step and removes its centre-of-mass velocity. */
export class GroupRecenter extends Constraint {
    indices: number[];
    constructor(options: { indices: number[] });
    onResize(sx: number, sy: number): void;
    offset(store: ParticleStore, sim: Simulation): number;
}

/** An atom moved along a prescribed path (LAMMPS fix move) that interacts by shifted-force LJ and, with a kernel, Coulomb; the work its motion does goes into sim.ledger.work. */
export class KinematicSite extends Force {
    constructor(options: {
        index: number; cutoff: number; sigma: number; epsilon: number;
        types?: { epsilon: number; sigma: number }[]; ljType: Int32Array;
        mix?: (a: { epsilon: number; sigma: number }, b: { epsilon: number; sigma: number }) => { epsilon: number; sigma: number };
        kernel?: DSFKernel | EwaldKernel | null; charge?: number; growSteps?: number; minR2?: number;
        extraForce?: { fx: number; fy: number } | null;
        onActivate?: (site: KinematicSite) => void; onDeactivate?: (site: KinematicSite) => void;
    });
    readonly active: boolean;
    readonly charge: number;
    /** Growth after activation, 0 to 1. */
    scale: number;
    probe: { x: number; y: number; q: number; fx: number; fy: number };
    /** Taken off the reported force and cleared at each evaluation. */
    extraForce: { fx: number; fy: number } | null;
    /** Activates at p, then moves there linearly over steps steps; null removes it. */
    setTarget(p: { x: number; y: number } | null, steps?: number): void;
    setCharge(q: number): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}

export interface RollingProfileOptions {
    width: number;
    bin: number;
    window: number;
    groups: string[];
    axis?: 'x' | 'y';
    classify: (store: ParticleStore, index: number) => string | null;
    /** Bins each particle with this value instead of 1 (a charge, say). */
    weight?: ((store: ParticleStore, index: number) => number) | null;
}

export class RollingProfile {
    bins: number;
    constructor(options: RollingProfileOptions);
    setWindow(n: number): void;
    push(hists: Record<string, Float64Array>): void;
    sample(store: ParticleStore, indices?: ArrayLike<number> | null): void;
    mean(group: string): Float64Array;
    /** mean / (bin * span), with span the box length across the binned axis. */
    density(group: string, span: number): Float64Array;
}

/** Potential of a unit charge spread over one bin, averaged over y and over a bin m bins away (index m), in the kernel's units. */
export function yAveragedKernel(kernel: DSFKernel | EwaldKernel, options: { bin: number; height: number }): Float64Array;
/** Convolves a charge per bin with a yAveragedKernel table: the potential per bin. */
/** periodic wraps the bins across x, for a box periodic in x. */
export function potentialProfile(charge: ArrayLike<number>, table: Float64Array, options?: { periodic?: boolean }): Float64Array;

/** Radial distribution in a slab (x bounded, y periodic), from origins at least rMax inside region. */
export class RadialDistribution {
    constructor(options: { rMax: number; bin: number; height: number; region: [number, number] });
    frames: number;
    sample(store: ParticleStore, a: ArrayLike<number>, b: ArrayLike<number>, exclude?: ((i: number, j: number) => boolean) | null): void;
    readonly r: Float64Array;
    readonly g: Float64Array;
}

/** Mean squared displacement with every sample as an origin; positions are unwrapped against the given periods. */
export class MeanSquaredDisplacement {
    constructor(options: { maxLag: number; width?: number; height?: number });
    samples: number;
    sample(store: ParticleStore, indices: ArrayLike<number>): void;
    /** Indexed by lag in samples; msd[0] is 0. */
    readonly msd: Float64Array;
}

export interface UmbrellaWindow { samples: ArrayLike<number>; center: number; k: number }
/** WHAM of harmonic umbrella windows: free energy F per bin (minimum 0, NaN where unsampled) and window offsets f, in the units of kT. */
export function wham(windows: UmbrellaWindow[], options: { min: number; max: number; bin: number; kT: number; tol?: number; maxIter?: number }):
    { x: Float64Array; F: Float64Array; f: Float64Array; iterations: number };

/** A setBias function: the spring 0.5 k (r - center)^2 on one coordinate of one particle; center and k may change between steps. */
export interface HarmonicRestraint {
    (store: ParticleStore, sim?: Simulation): void;
    center: number;
    k: number;
    energy(store: ParticleStore): number;
}
export function harmonicRestraint(options: { index: number; center: number; k: number; axis?: 'x' | 'y' }): HarmonicRestraint;

/** kcal/(mol K), as LAMMPS real units. */
export const KB: number;
/** (Å/fs)² per (kcal/mol) per amu, LAMMPS real units' 1/mvv2e. */
export const FORCE_CONV: number;
/** kcal/(mol e) per volt: the potential option of the constant-potential scenes is in kcal/(mol e). */
export const KCAL_PER_VOLT: number;
/** kcal Å/(mol e²), the Coulomb constant in real units. */
export const COULOMB_K: number;

export type UnitStyle = 'real' | 'metal' | 'lj';
export type UnitDimension = 'length' | 'time' | 'mass' | 'energy' | 'charge' | 'temperature' | 'velocity' | 'force' | 'inverseLength' | 'frequency';
/** Internal (real) value of one user unit per base dimension, and the unit labels. */
export const UNIT_STYLES: { [style in UnitStyle]: { length: number; time: number; mass: number; energy: number; charge: number; temperature: number; labels: { length: string; time: string; mass: string; energy: string; charge: string; temperature: string } } };
export interface Units {
    readonly style: UnitStyle;
    /** From the style to the internal real units. */
    /** dimension: a name or an expression such as 'energy/length^2'. */
    toInternal(dimension: UnitDimension | string, value: number): number;
    /** From the internal real units to the style. */
    toUser(dimension: UnitDimension | string, value: number): number;
    label(dimension: UnitDimension | string): string;
}
/** A converter between a units style and the internal real units; an unknown style or dimension throws. */
export function createUnits(style?: UnitStyle): Units;

/** Uniform cell list: build() bins particles by cutoff-sized cells, forEachPair() visits each pair in neighbouring cells once. */
export class CellGrid {
    build(store: ParticleStore, cutoff: number, width: number, height: number): void;
    forEachPair(count: number, cb: (i: number, j: number) => void, periodic?: boolean): void;
}

export type ElectrodeMode = 'anchored' | 'frozen' | 'recenter';

export interface ElectrodeSpeciesParams extends SpeciesParams {
    mass: number;
    q: number;
}

export const ELECTRODE_FF: {
    Na: ElectrodeSpeciesParams;
    Cl: ElectrodeSpeciesParams;
    W: ElectrodeSpeciesParams;
    Au: ElectrodeSpeciesParams;
    /** Explicit cross terms keyed 'A-B' over Na, Cl, W, Au; empty by default, so every pair mixes. */
    pairs: Record<string, LJParams>;
};

export interface ElectrodeSlabForceField {
    Na: ElectrodeSpeciesParams;
    Cl: ElectrodeSpeciesParams;
    W: ElectrodeSpeciesParams;
    Au: ElectrodeSpeciesParams;
    pairs: Record<string, LJParams>;
}

export interface ElectrodeSlabOptions {
    width: number;
    height: number;
    /** Entries given replace those of ELECTRODE_FF whole; pairs merge key by key ('mix' removes a default). */
    forceField?: Partial<Omit<ElectrodeSlabForceField, 'pairs'>> & { pairs?: Record<string, LJParams | 'mix'> };
    dt?: number;
    temperature?: number;
    gamma?: number;
    waterDensity?: number;
    pairsPerWater?: number;
    coupling?: number;
    lambda?: number;
    ljCutoff?: number;
    ljSkin?: number;
    auLayers?: number;
    latticeA?: number;
    electrodeMode?: ElectrodeMode;
    charge?: number;
    chargeMode?: 'uniform' | 'potential';
    potential?: number;
    cpmEvery?: number;
    cpmSites?: 'surface' | 'all';
    ionBin?: number;
    waterBin?: number;
    window?: number;
    /** Seed of all the scene's randomness; omitted, a random one. */
    seed?: number;
}

export interface ElectrodeSlabScene {
    sim: Simulation;
    store: ParticleStore;
    coulomb: ScreenedCoulomb2DForce;
    cpm: ConstantPotential | null;
    thermostat: LangevinThermostat;
    profiles: { ions: RollingProfile; water: RollingProfile };
    surfXL: number;
    surfXR: number;
    electrodes: { left: number[]; right: number[] };
    /** The resolved force field. */
    forceField: ElectrodeSlabForceField;
    setCharge(q: number): void;
    setPotential(dV: number): void;
    setCpmSites(mode: 'surface' | 'all'): void;
    setElectrodeMode(mode: ElectrodeMode): void;
    setProbe(p: { x: number; y: number; q: number; sigma: number } | null): void;
    relax(steps?: number): void;
    sample(): void;
    readonly timeFs: number;
}

export function createElectrodeSlab(options: ElectrodeSlabOptions): ElectrodeSlabScene;

export interface WaterSlabOptions {
    width: number;
    height: number;
    dt?: number;
    temperature?: number;
    /** Or any Thermostat, or an array of them, used as given. */
    thermostat?: 'csvr' | 'langevin' | 'csvr/regional' | 'nose-hoover' | Thermostat | Thermostat[];
    /** Slab width in Å of 'csvr/regional' (default 20). */
    region?: number;
    /** CSVR time constant in fs. */
    tau?: number;
    gamma?: number;
    ionGamma?: number;
    maxSpeed?: number;
    waterDensity?: number;
    pairsPerWater?: number;
    /** Charges, masses and Lennard-Jones terms; entries given replace those of WATER_SLAB_FF whole, except pairs, which merge key by key (either key order; 'mix' removes a default pair). */
    forceField?: Partial<Omit<WaterSlabForceField, 'pairs'>> & { pairs?: Record<string, LJParams | 'mix'> };
    coulombCutoff?: number;
    /** DSF damping in 1/Å (default 0.2). */
    coulombAlpha?: number;
    /** Electrostatics, as LAMMPS kspace_style: 'dsf' (default) the damped shifted force in the walled slab; 'ewald' or 'pppm' long range in a box periodic in x and y, with the electrodes as one conductor under a finite field (chargeMode 'potential' or 'thermo'), or two with vacuum (also 'charge'); electrodeMode 'anchored' or 'frozen'. */
    coulomb?: 'dsf' | 'ewald' | 'pppm';
    /** Relative force accuracy for 'ewald' and 'pppm' (default 1e-5); sets the Ewald splitting from coulombCutoff, and the k-vectors or mesh. */
    accuracy?: number;
    /** PPPM charge-assignment order, 2 to 7 (default 5). */
    pppmOrder?: number;
    /** PPPM mesh [mx, my] (powers of two); null picks the coarsest that meets accuracy. */
    pppmMesh?: [number, number] | null;
    ljCutoff?: number;
    skin?: number;
    /** Steps between evaluations of the Coulomb pairs in the list's skin shell, as an impulse (default 2; 1 is exact). */
    shellEvery?: number;
    thermostatEvery?: number;
    auLayers?: number;
    latticeA?: number;
    electrodeMode?: ElectrodeMode;
    charge?: number;
    /** 'uniform' fixed charges; 'potential' constant potential; 'charge' constant charge; 'thermo' the thermo-potentiostat. */
    chargeMode?: 'uniform' | 'potential' | 'charge' | 'thermo';
    /** In kcal/(mol e). */
    potential?: number;
    /** Left electrode charge in e for chargeMode 'charge'. */
    electrodeCharge?: number;
    /** Thermo-potentiostat time constant in fs. */
    thermoTau?: number;
    cpmEvery?: number;
    cpmSites?: 'surface' | 'all';
    cpmInvertEvery?: number;
    ionBin?: number;
    waterBin?: number;
    window?: number;
    selfRadius?: number | null;
    /** Inverse width in 1/Å of Gaussian electrode charges, in place of selfRadius. */
    eta?: number | null;
    /** Å of width left empty behind the electrodes, with 'ewald' or 'pppm' (default 0); at least coulombCutoff. */
    vacuum?: number;
    cursorSigma?: number;
    cursorEpsilon?: number;
    cursorCharge?: number;
    cursorCutoff?: number;
    cursorGrowSteps?: number;
    start?: WaterSlabState | null;
    healSteps?: number | null;
    /** Seed of all the scene's randomness; omitted, a random one. */
    seed?: number;
}

export interface WaterSlabState {
    version: number;
    width: number;
    height: number;
    latticeA: number;
    auLayers: number;
    /** Left out when 0. */
    vacuum?: number;
    /** Charges in e of Na, Cl and water O the start was made with. */
    charges: { Na: number; Cl: number; O: number };
    /** Version 3: the resolved force field, which a start must equal; version 2 starts have none and are checked on charges only. */
    forceField?: WaterSlabForceField;
    electrodeMode: ElectrodeMode;
    /** Flat triples: centre of mass x, y and angle of each water. */
    water: number[];
    /** Flat pairs: x, y of each ion, in the order of ionSpecies. */
    ions: number[];
    ionSpecies: ('Na' | 'Cl')[];
}

export const TIP3P: {
    rOH: number;
    angle: number;
    qO: number;
    qH: number;
    mO: number;
    mH: number;
    O: { epsilon: number; sigma: number };
};

export interface WaterBodies {
    count: number;
    mass: number;
    inertia: number;
    /** Store index of each molecule's O. */
    o: Int32Array;
    /** Store indices of the two H of molecule m: h[2m] and h[2m + 1]. */
    h: Int32Array;
    /** Centre of mass, angle, velocity and angular velocity per molecule. */
    x: Float64Array;
    y: Float64Array;
    theta: Float64Array;
    vx: Float64Array;
    vy: Float64Array;
    omega: Float64Array;
}

export interface WaterSlabScene {
    sim: Simulation;
    store: ParticleStore;
    coulomb: DSFKernel | EwaldKernel;
    /** The resolved force field. */
    forceField: WaterSlabForceField;
    pairs: PackedPairForce;
    cpm: ConstantPotential | null;
    /** The first of sim.thermostats. */
    thermostat: Thermostat | null;
    state: {
        readonly thermostat: string; readonly tau: number; readonly gamma: number; readonly ionGamma: number; maxOmega: number;
        readonly chargeMode: string; readonly chargeScale: number; readonly ionChargeScale: number;
    };
    profiles: { ions: RollingProfile; water: RollingProfile; charge: RollingProfile };
    stats: { bodyResets: number; speedCaps: number; omegaCaps: number };
    water: WaterBodies;
    surfXL: number;
    surfXR: number;
    electrodes: { left: number[]; right: number[] };
    nAu: number;
    nIon: number;
    nWater: number;
    /** Store indices per species. */
    indices: { Au: Int32Array; Na: Int32Array; Cl: Int32Array; O: Int32Array; H: Int32Array };
    /** Profiles over the sampling window divided by their mean over the middle of the cell, at bin centres `x` (Å) between `from` and `to`. */
    relativeProfiles(): { from: number; to: number; water: WaterSlabProfile; Na: WaterSlabProfile; Cl: WaterSlabProfile };
    step(): void;
    setCharge(q: number): void;
    setPotential(dV: number): void;
    /** Left electrode charge in e (chargeMode 'charge'). */
    setElectrodeCharge(Q: number): void;
    setCpmSites(mode: 'surface' | 'all'): void;
    setElectrodeMode(mode: ElectrodeMode): void;
    /** Sets the thermostat target in K. */
    setTemperature(T: number): void;
    /** Changes the cursor charge in e. */
    setCursorCharge(q: number): void;
    /** Replaces the thermostats with a built-in kind at the current target, keeping positions and velocities; the time constants given are kept for later kinds; starts a new energy epoch. */
    setThermostat(kind: 'csvr' | 'langevin' | 'csvr/regional' | 'nose-hoover', options?: { tau?: number; gamma?: number; ionGamma?: number }): void;
    /** 'uniform' stops the constant-potential solve and sets the gold charges to 0; the scene's own constant-potential mode resumes it. */
    setChargeMode(mode: 'uniform' | 'potential' | 'charge' | 'thermo'): void;
    /** Water charges, and with ions the ion charges, at k times their values at build. */
    setChargeScale(k: number, options?: { ions?: boolean }): void;
    /** Pins the cursor to (x, y), moving there over `steps` steps; null removes it. */
    setProbe(p: { x: number; y: number } | null, steps?: number): void;
    cursor: { readonly index: number; readonly sigma: number; readonly active: boolean; readonly charge: number; readonly x: number; readonly y: number };
    relax(steps?: number): void;
    /** Calls fn(store, sim) after the pair forces of every force evaluation, to add forces (for example an umbrella restraint); null removes it. */
    setBias(fn: ((store: any, sim: any) => void) | null): void;
    exportState(): WaterSlabState;
    sample(): void;
    kinetic(): { gold: number; ions: number; trans: number; rot: number; nGold: number; total: number };
    temperatures(): { waterTrans: number; waterRot: number; ions: number; gold: number };
    /** Pair, constant-potential and cursor energy in kcal/mol. */
    potentialEnergy(): number;
    /** heat: energy the thermostats added; work: energy the moving cursor added; conserved = kinetic + potential - heat - work,
     *  constant up to integration error while epoch (bumped by discrete changes such as settings) stays the same. kcal/mol. */
    energy(): { kinetic: number; potential: number; heat: number; work: number; conserved: number; epoch: number };
    /** Mean y-averaged DSF potential per charge-profile bin over the sampling window, kcal/(mol e). */
    potentialProfile(): Float64Array;
    /** var(Q)/kT of the left electrode over the sampling window, e^2/(kcal/mol); null unless chargeMode is 'potential' or 'thermo'. */
    capacitance(): number | null;
    readonly timeFs: number;
}

export function createWaterSlab(options: WaterSlabOptions): WaterSlabScene;
/** The water slab as a createSystem input in real units, and what its scene layer reads; custom Thermostat instances are left out of the input. */
export function waterSlabInput(options: WaterSlabOptions): {
    input: SystemInput;
    layout: {
        options: { [option: string]: unknown }; nAu: number; nIon: number; nWater: number; cursor: number; surfXL: number; surfXR: number; layerX: number[];
        electrodes: { left: number[]; right: number[] }; surfL: number[]; surfR: number[]; back: number[]; ions: Int32Array; o: Int32Array; h: Int32Array;
    };
};

/** mass and q, plus the pair style's per-species coefficients (epsilon and sigma for the built-ins). */
export interface SystemSpecies { mass: number; q?: number; epsilon?: number; sigma?: number; [coefficient: string]: number | undefined }
/** Declared properties may be set per atom. */
export interface SystemAtom { species: string; x: number; y: number; vx?: number; vy?: number; q?: number; ix?: number; iy?: number; [property: string]: number | string | undefined }
export type SystemFix =
    | { style: 'langevin' | 'nvt' | 'temp/berendsen'; temperature: number; damp: number }
    | { style: 'andersen'; temperature: number; nu: number }
    /** Caps the group's speed at xmax / dt (xmax in length), as LAMMPS fix nve/limit, once a step between the drifts: an approximate bound on the displacement per step. */
    | { style: 'nve/limit'; group: string; xmax: number }
    /** A RestraintForce, with k in energy/length^2 and r0 and the points in length of the units style. */
    | { style: 'restrain'; entries: (TetherEntry | DistanceRestraintEntry)[] }
    | { style: string; [key: string]: unknown };
export interface SystemTermTypes { [type: string]: { [coefficient: string]: number } }
export interface SystemInput {
    /** Units style of every dimensioned input value; default 'real'. */
    units?: UnitStyle;
    box: { width: number; height: number };
    /** x then y: 'p p' periodic, 'f p' walls in x, 'f f' walls on all sides; walls reflect. Default 'p p'. */
    boundary?: 'p p' | 'f p' | 'f f' | PeriodicBoundary | SlabBoundary | ReflectiveBoundary | AbsorbingBoundary;
    /** In the units style's time (fs for real); default 1 fs. */
    timestep?: number;
    /** Species entries, `pairs` (cross terms keyed 'A-B' in either order, or 'mix'), and `bonds`, `angles` and `trigonals` (coefficients per type). */
    forceField: { pairs?: { [pair: string]: { [coefficient: string]: number } | 'mix' }; bonds?: SystemTermTypes; angles?: SystemTermTypes; trigonals?: SystemTermTypes; [species: string]: SystemSpecies | { [key: string]: { [coefficient: string]: number } | 'mix' } | undefined };
    /** Counts per species on a jittered grid, or explicit atoms. */
    atoms: { [species: string]: number } | SystemAtom[];
    /** Required; null for no pair force (not allowed with charged species). Cutoffs in the style's length. */
    pair: { style: 'lj/cut'; cutoff: number }
        | { style: 'lj/cut/coul/dsf'; cutoff: number; coulCutoff?: number; alpha?: number }
        | { style: 'buck' | 'soft' | 'morse'; cutoff: number }
        | { style: 'yukawa'; kappa: number; cutoff: number }
        | { style: 'wca' }
        | { style: string; [key: string]: unknown }
        | null;
    /** Bond style (built-ins 'harmonic' and 'fene'); needed when bonds are given. */
    bond?: { style: string; [key: string]: unknown };
    /** Angle style (built-in 'harmonic'); needed when angles are given. */
    angle?: { style: string; [key: string]: unknown };
    /** Trigonal style (built-in 'cosine'); needed when trigonals are given. */
    trigonal?: { style: string; [key: string]: unknown };
    /** [type, i, j] with indices into the atoms array, which must then be explicit. */
    bonds?: [string, number, number][];
    /** [type, i, j, k] with j the vertex. */
    angles?: [string, number, number, number][];
    /** [type, centre, l1, l2, l3]; the ligands in any order. */
    trigonals?: [string, number, number, number, number][];
    /** Weights of 1-2, 1-3 and 1-4 pairs along the bonds, as LAMMPS special_bonds; default [0, 0, 0] each. */
    special?: { lj?: [number, number, number]; coul?: [number, number, number] };
    /** Verlet list skin in the style's length; default 0. */
    neighbor?: { skin?: number };
    velocity?: { temperature: number; seed?: number };
    /** Per-atom properties (store.properties), made before the atoms are placed; explicit atoms may set them. Unitless. */
    properties?: { [name: string]: { type?: 'float' | 'int'; value?: number } };
    fixes?: SystemFix[];
    seed?: number;
    /** The reciprocal Coulomb sum for a coul/long pair style, in a 'p p' box. */
    kspace?: { style: 'ewald' | 'pppm'; accuracy?: number; order?: number; mesh?: [number, number]; /** Removes the periodic images along x, for a vacuum gap at the x boundary (SlabCorrection). */ slab?: boolean };
    /** Relative permittivity dividing every Coulomb interaction, as LAMMPS dielectric; default 1. */
    dielectric?: number;
    /** Safety caps: speed on every atom and body, omega (rad per time unit) on every rigid body. */
    limit?: { speed?: number; omega?: number };
}
/** Builds a Simulation from a LAMMPS-style input in the given units style. Unknown keys throw. */
export function createSystem(input: SystemInput): Simulation;

/** A force createSystem can add: apply adds kcal/(mol Å) to store.fx and store.fy; potentialEnergy is in kcal/mol. */
export interface SystemForce {
    apply(store: ParticleStore, sim: Simulation, context?: unknown): void;
    /** Needed on pair forces when bonds give special pairs whose weights are not all 1. */
    setSpecial?(special: SpecialPairs, weights: { lj: number[]; coul: number[] }): unknown;
    potentialEnergy?(store: ParticleStore, sim: Simulation): number | { [term: string]: number };
    enabled?: boolean;
}
export interface PairStyleContext {
    sim: Simulation;
    /** Species entries in internal real units. */
    species: { [species: string]: { mass: number; q?: number; [coefficient: string]: number | undefined } };
    /** Cross terms keyed 'A-B', in internal real units. */
    pairs: { [pair: string]: { [coefficient: string]: number } };
    neighbor: { skin?: number };
    /** Throws when rc plus the neighbor skin reaches half a periodic box length. */
    checkCutoff(name: string, rc: number): void;
    /** 1 for the atoms a freeze fix fixed. */
    frozen: Uint8Array;
    /** 1 for atoms charged at build or in an electrode/conp group. */
    charged: Uint8Array;
    /** Member atom indices of each rigid molecule. */
    molecules: number[][];
    /** The special weights, and whether the input has bonds. */
    weights: { lj: number[]; coul: number[] };
    bonded: boolean;
    /** The Coulomb constant over the input's dielectric, for the style's Coulomb kernel. */
    coupling: number;
}
export interface PairStyle {
    /** The pair command's keys (style implied) and their dimensions. */
    keys?: { [key: string]: UnitDimension | string | null };
    /** Per-species coefficients, also accepted in forceField.pairs entries. */
    species?: { [coefficient: string]: UnitDimension | string | null };
    /** Whether the style handles charges; charged species need one that does. */
    coulomb?: boolean;
    /** The real-space part of a kspace sum: requires kspace, and kspace requires it. */
    longRange?: boolean;
    /** params: the pair input without style, in internal real units. topology.defineSpecies calls make again with the whole species table and gives each new force to the one it made at build (adoptTypes), so every force it makes needs adoptTypes for species defined at runtime. */
    make(params: { [key: string]: unknown }, context: PairStyleContext): SystemForce | SystemForce[];
}
export interface FixStyle {
    keys?: { [key: string]: UnitDimension | string | null };
    /** Applied before the pair style (as freeze), which may read what it changed. */
    topology?: boolean;
    /** Returns a force or thermostat to add, or null when the fix only changes the system. */
    /** context.coulomb, kspace and field are the pair style's Coulomb kernel, the kspace solver and the efield force, or null. */
    make(params: { [key: string]: unknown }, context: { sim: Simulation; rng: Rng; style: string; frozen: Uint8Array; coulomb: DSFKernel | EwaldKernel | null; kspace: EwaldForce | PPPMForce | null; field: FiniteFieldForce | null }): SystemForce | Thermostat | null;
}
/** Adds a pair style createSystem can use by name; a registered name throws unless replace is true. */
export function registerPairStyle(name: string, style: PairStyle, options?: { replace?: boolean }): void;
/** Adds a fix style createSystem can use by name; a registered name throws unless replace is true. */
export function registerFixStyle(name: string, style: FixStyle, options?: { replace?: boolean }): void;
export interface BondEntry { type: string; i: number; j: number; [coefficient: string]: number | string }
export interface AngleEntry { type: string; i: number; j: number; k: number; [coefficient: string]: number | string }
/** i the centre. */
export interface TrigonalEntry { type: string; i: number; j: number; k: number; l: number; [coefficient: string]: number | string }
export interface BondStyle {
    /** The bond command's keys (style implied) and their dimensions. */
    keys?: { [key: string]: UnitDimension | string | null };
    /** Per-type coefficients, given in forceField.bonds, and their dimensions. Every one must be a finite number. */
    coeffs?: { [coefficient: string]: UnitDimension | string | null };
    /** Throws on a type's coefficients (internal real units) outside the style's range; run by createSystem and topology.defineBondType. where ends with a colon. */
    check?(coeffs: { [coefficient: string]: number }, where: string): void;
    /** bonds: every bond with its type's coefficients, in internal real units. */
    make(params: { [key: string]: unknown }, context: { sim: Simulation; types: SystemTermTypes; bonds: BondEntry[]; topology: Topology; skipTypes: Set<string> }): SystemForce;
}
export interface AngleStyle {
    keys?: { [key: string]: UnitDimension | string | null };
    /** Per-type coefficients, given in forceField.angles. Every one must be a finite number. */
    coeffs?: { [coefficient: string]: UnitDimension | string | null };
    /** As BondStyle.check, run by createSystem and topology.defineAngleType. */
    check?(coeffs: { [coefficient: string]: number }, where: string): void;
    make(params: { [key: string]: unknown }, context: { sim: Simulation; types: SystemTermTypes; angles: AngleEntry[]; topology: Topology }): SystemForce;
}
export interface TrigonalStyle {
    keys?: { [key: string]: UnitDimension | string | null };
    /** Per-type coefficients, given in forceField.trigonals. Every one must be a finite number. */
    coeffs?: { [coefficient: string]: UnitDimension | string | null };
    /** As BondStyle.check, run by createSystem and topology.defineTrigonalType. */
    check?(coeffs: { [coefficient: string]: number }, where: string): void;
    make(params: { [key: string]: unknown }, context: { sim: Simulation; types: SystemTermTypes; trigonals: TrigonalEntry[]; topology: Topology }): SystemForce;
}
/** Adds a bond style createSystem can use by name; a registered name throws unless replace is true. */
export function registerBondStyle(name: string, style: BondStyle, options?: { replace?: boolean }): void;
/** Adds an angle style createSystem can use by name; a registered name throws unless replace is true. */
export function registerAngleStyle(name: string, style: AngleStyle, options?: { replace?: boolean }): void;
/** Adds a trigonal style createSystem can use by name; a registered name throws unless replace is true. */
export function registerTrigonalStyle(name: string, style: TrigonalStyle, options?: { replace?: boolean }): void;

/** Sites of a periodic 2D lattice: positions in Å, neighbours of site i at neighbors[offsets[i]] .. neighbors[offsets[i + 1] - 1]. */
export class Lattice {
    constructor(options: { style: string; x: ArrayLike<number>; y: ArrayLike<number>; width: number; height: number; spacing: number; neighbors: number[][] });
    readonly style: string;
    readonly count: number;
    readonly x: Float64Array;
    readonly y: Float64Array;
    readonly width: number;
    readonly height: number;
    readonly spacing: number;
    readonly offsets: Int32Array;
    readonly neighbors: Int32Array;
}
export interface LatticeSize { nx: number; ny: number; /** Å; default 1. */ spacing?: number }
/** Square lattice, 4 neighbours; nx, ny >= 3. */
export function squareLattice(size: LatticeSize): Lattice;
/** Triangular lattice, 6 neighbours, odd rows shifted half a spacing; nx >= 3, ny even and >= 4. */
export function triangularLattice(size: LatticeSize): Lattice;
/** Honeycomb lattice, 3 neighbours, as zigzag rows; nx even and >= 4, ny even and >= 2. */
export function honeycombLattice(size: LatticeSize): Lattice;

/** A lattice Hamiltonian as a bond energy pair(a, b) plus a site energy site(i, v, bias), in kcal/mol. */
export abstract class LatticeModel {
    constructor(lattice: Lattice);
    readonly lattice: Lattice;
    /** The site states. */
    values: number[];
    abstract pair(a: number, b: number): number;
    abstract site(i: number, v: number, bias: Float64Array): number;
    abstract order(state: Int8Array): number;
    /** A new value for site i; default a uniformly chosen other value. Must be a symmetric proposal. */
    propose(state: Int8Array, i: number, random: () => number): number;
    /** Energy change if site i took the value v. */
    delta(state: Int8Array, i: number, v: number, bias: Float64Array): number;
    energy(state: Int8Array, bias: Float64Array): number;
}
/** E = -J sum s_i s_j - sum (h + bias_i) s_i, s = +-1; order: magnetisation per site. */
export class IsingModel extends LatticeModel {
    constructor(options: { lattice: Lattice; J: number; h?: number });
    pair(a: number, b: number): number;
    site(i: number, v: number, bias: Float64Array): number;
    order(state: Int8Array): number;
}
/** E = -J sum delta(s_i, s_j) - sum (h + bias_i) delta(s_i, 0), s = 0 .. q-1; order (q max_k N_k / N - 1)/(q - 1). */
export class PottsModel extends LatticeModel {
    constructor(options: { lattice: Lattice; q: number; J: number; h?: number });
    pair(a: number, b: number): number;
    site(i: number, v: number, bias: Float64Array): number;
    order(state: Int8Array): number;
}
/** E = -epsilon sum n_i n_j - sum (mu + bias_i) n_i, n = 0 or 1; order: coverage. */
export class LatticeGasModel extends LatticeModel {
    constructor(options: { lattice: Lattice; epsilon: number; mu?: number });
    pair(a: number, b: number): number;
    site(i: number, v: number, bias: Float64Array): number;
    order(state: Int8Array): number;
}
/** One sweep: moves on sim.state that add their energy change to sim.rawEnergy. Single-site sweeps (partial) take a move count, default one per site. */
export type LatticeSweep = ((sim: LatticeSimulation, moves?: number) => void) & { partial?: boolean };
export function metropolis(params?: object, context?: { model: LatticeModel }): LatticeSweep;
export function glauber(params?: object, context?: { model: LatticeModel }): LatticeSweep;
/** clusters: cluster flips per sweep, default 1. Needs a Potts-like pair (depending only on whether the states match, as ising and potts) with J >= 0. */
export function wolff(params: { clusters?: number }, context: { model: LatticeModel }): LatticeSweep;
/** Swendsen-Wang: all clusters of the bond configuration resampled each sweep; same models as wolff. */
export function swendsenWang(params: object, context: { model: LatticeModel }): LatticeSweep;
export function kawasaki(params?: object, context?: { model: LatticeModel }): LatticeSweep;

export interface LatticeAverages {
    samples: number;
    /** Mean total energy, in the units style. */
    energy: number;
    /** Mean |order|. */
    order: number;
    /** N (<m^2> - <|m|>^2) / kT, per energy of the units style. */
    susceptibility: number;
    /** (<E^2> - <E>^2) / kT^2, in kB. */
    heatCapacity: number;
    /** 1 - <m^4> / (3 <m^2>^2). */
    binder: number;
}
export class LatticeSimulation {
    constructor(options: { model: LatticeModel; sweep: LatticeSweep; temperature: number; state?: ArrayLike<number>; rng?: Rng; units?: Units });
    readonly model: LatticeModel;
    readonly lattice: Lattice;
    readonly units: Units;
    readonly state: Int8Array;
    /** Per-site field in kcal/mol; set it with setBias. */
    readonly bias: Float64Array;
    readonly sweeps: number;
    /** Energy kept up by the moves, in kcal/mol. */
    rawEnergy: number;
    /** In the units style. */
    temperature: number;
    /** kB T in kcal/mol. */
    readonly kT: number;
    random: () => number;
    run(sweeps?: number): this;
    /** That many single-site moves, part of a sweep (metropolis, glauber, kawasaki only); sweeps counts whole sweeps. */
    runMoves(moves: number): this;
    /** In the units style. */
    energy(): number;
    order(): number;
    /** A per-site field in energy units (array, function of the site index, or null to clear). */
    setBias(values: ArrayLike<number> | ((i: number) => number) | null): this;
    /** Per-site temperature factor (> 0; array, function of the site index, or null to clear): moves at site i are accepted at heat[i] times the temperature. Single-site sweeps only. */
    setHeat(values: ArrayLike<number> | ((i: number) => number) | null): this;
    /** The per-site temperature factors set by setHeat, or null. */
    readonly heat: Float64Array | null;
    sample(): this;
    resetAverages(): this;
    /** Over the samples since resetAverages, divided by the current kT: reset after changing the temperature. */
    averages(): LatticeAverages;
}
export interface LatticeInput {
    units?: UnitStyle;
    /** 'sq', 'tri', 'hex' (nx, ny, spacing in the style's length) or a registered style. */
    lattice: { style: string; nx?: number; ny?: number; spacing?: number; [key: string]: unknown };
    /** 'ising' (J, h), 'potts' (q, J, h), 'latticegas' (epsilon, mu) or a registered style; energies in the style's units. */
    model: { style: string; [key: string]: unknown };
    /** 'metropolis', 'glauber', 'wolff' (clusters), 'swendsen-wang', 'kawasaki' or a registered style. */
    sweep: { style: string; [key: string]: unknown };
    temperature: number;
    /** Default random with every value equally likely; fraction (two-state models only) is the share of the second value (spin up, occupied). */
    init?: { style: 'random'; fraction?: number } | { style: 'uniform'; value: number };
    seed?: number;
}
/** Builds a LatticeSimulation from a SPPARKS-like input in the given units style. Unknown keys throw. */
export function createLattice(input: LatticeInput): LatticeSimulation;
export interface LatticeStyle { keys?: { [key: string]: UnitDimension | string | null }; make(params: { [key: string]: unknown }): Lattice }
export interface ModelStyle { keys?: { [key: string]: UnitDimension | string | null }; make(params: { [key: string]: unknown }, context: { lattice: Lattice }): LatticeModel }
export interface SweepStyle { keys?: { [key: string]: UnitDimension | string | null }; make(params: { [key: string]: unknown }, context: { model: LatticeModel }): LatticeSweep }
/** Adds a lattice, model or sweep style createLattice can use by name; params arrive in internal real units. */
export function registerLatticeStyle(name: string, style: LatticeStyle, options?: { replace?: boolean }): void;
export function registerModelStyle(name: string, style: ModelStyle, options?: { replace?: boolean }): void;
export function registerSweepStyle(name: string, style: SweepStyle, options?: { replace?: boolean }): void;

export const AU_ION_3D: { Na: { epsilon: number; sigma: number }; Cl: { epsilon: number; sigma: number } };
export const AU_ION_2D: { Na: { epsilon: number; sigma: number }; Cl: { epsilon: number; sigma: number } };

export interface LJParams { epsilon: number; sigma: number }
/** The water slab's model: explicit values in kcal/mol, Å, amu and e. */
export interface WaterSlabForceField {
    Au: LJParams & { mass: number };
    /** Cl.q must be -Na.q. */
    Na: LJParams & { mass: number; q: number };
    Cl: LJParams & { mass: number; q: number };
    /** Rigid TIP3P geometry and masses; qH = -qO / 2; Lennard-Jones on O. */
    water: LJParams & { qO: number };
    /** Explicit cross terms keyed 'A-B' over sites Au, Na, Cl, O (resolved keys are in sorted order); others mix by Lorentz-Berthelot. */
    pairs: Record<string, LJParams>;
}
/** Default water slab model: Joung-Cheatham ions at +-0.48, water O -0.498, gold-ion terms AU_ION_2D. */
export const WATER_SLAB_FF: WaterSlabForceField;

/** Relaxed bare gold slab: row spacing (optimised when spacing is null), gaps between consecutive layers, energy per atom. */
export function relaxGoldSlab(options?: { auLayers?: number; ljCutoff?: number; spacing?: number | null; gold?: LJParams }): { spacing: number; gaps: number[]; energy: number };

export interface DSFKernelOptions {
    /** Å (default 6). */
    cutoff?: number;
    /** Damping in 1/Å (default 2 / cutoff). */
    alpha?: number;
    /** kcal Å/(mol e²) (default 332.0637). */
    coupling?: number;
    /** Entries over [0, cutoff²] (default 16384, growing with cutoff² past a cutoff of 20; past 226 it must be given). */
    tableSize?: number;
    /** Å, the table's inner end (default 0.3). */
    rMin?: number;
}

export class DSFKernel implements ConstantPotentialKernel {
    constructor(options?: DSFKernelOptions);
    rc: number;
    rc2: number;
    alpha: number;
    probe: { x: number; y: number; q: number } | null;
    probeKernel: DSFKernel | null;
    /** The limit of energy(r) - C / r at r = 0. */
    readonly selfLimit: number;
    energy(r: number): number;
    energyR2(r2: number): number;
    fOverR(r2: number): number;
}

export interface EwaldKernelOptions {
    /** Å (default 6). */
    cutoff?: number;
    /** Relative accuracy erfc(alpha * cutoff) that sets alpha when alpha is not given (default 1e-5). */
    accuracy?: number;
    /** Splitting parameter in 1/Å (default from cutoff and accuracy). */
    alpha?: number;
    /** kcal Å/(mol e²) (default 332.0637). */
    coupling?: number;
    /** Entries over [0, cutoff²] (default 16384, growing with cutoff² past a cutoff of 20; past 226 it must be given). */
    tableSize?: number;
    /** Å (default 0.3). */
    rMin?: number;
}

/** Real-space part of the Ewald sum, C erfc(alpha r) / r, tabulated; its exclusion terms correct pairs left out of the real-space sum. */
export class EwaldKernel implements ConstantPotentialKernel {
    static alphaFor(cutoff: number, accuracy: number): number;
    constructor(options?: EwaldKernelOptions);
    rc: number;
    rc2: number;
    alpha: number;
    accuracy: number;
    C: number;
    /** -C alpha / sqrt(pi), times sum q^2 for the self energy. */
    selfCoefficient: number;
    /** The limit of energy(r) - C / r at r = 0. */
    readonly selfLimit: number;
    probe: { x: number; y: number; q: number } | null;
    probeKernel: EwaldKernel | null;
    energy(r: number): number;
    energyR2(r2: number): number;
    fOverR(r2: number): number;
    exclusionEnergyR2(r2: number): number;
    exclusionFOverR(r2: number): number;
}

/** Reciprocal-space terms of the Ewald sum by direct summation over k-vectors (charges in a plane periodic in x and y, 1/r interactions): the reference solver. */
export class EwaldForce {
    constructor(options: { kernel: EwaldKernel; accuracy?: number });
    kernel: EwaldKernel;
    accuracy: number;
    /** Number of k-vectors in the half space, after setup. */
    nk: number;
    /** Reciprocal pair potential at zero separation less 2 C alpha / sqrt(pi). */
    madelung: number;
    setup(sim: Simulation): void;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): { reciprocal: number; self: number; background: number };
    potentialAt(store: ParticleStore, sim: Simulation, sites: ArrayLike<number>, out: Float64Array, skip?: Uint8Array | null): void;
    pairPotential(dx: number, dy: number): number;
}

/** Takes the periodic images along x off an Ewald or PPPM sum, for a slab with a vacuum gap at the x boundary; the charges may span 90% of the width. */
export class SlabCorrection {
    constructor(options: { kernel: EwaldKernel });
    kernel: EwaldKernel;
    /** The correction of a pair of unit charges dx apart, kcal/mol. */
    pair(dx: number, sim: Simulation): number;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
    addPotentialAt(store: ParticleStore, sim: Simulation, sites: ArrayLike<number>, out: Float64Array, skip?: Uint8Array | null): void;
}

export interface PPPMForceOptions {
    kernel: EwaldKernel;
    /** RMS force error relative to two unit charges 1 Å apart, as LAMMPS (default 1e-5). */
    accuracy?: number;
    /** Charge-assignment order, 2 to 7 (default 5). */
    order?: number;
    /** [mx, my]; null picks the coarsest power-of-two mesh whose error estimate meets accuracy (setup throws a RangeError if none up to 2^18 points does). */
    mesh?: [number, number] | null;
}

/** Particle-particle particle-mesh for the reciprocal terms: B-spline assignment, optimal influence function, ik-differentiation (momentum conserving). */
export class PPPMForce {
    constructor(options: PPPMForceOptions);
    kernel: EwaldKernel;
    accuracy: number;
    order: number;
    mx: number;
    my: number;
    /** Hockney-Eastwood RMS force error estimate for the current mesh, relative as accuracy. */
    estimatedError: number;
    readonly madelung: number;
    setup(sim: Simulation, store?: ParticleStore | null): void;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): { reciprocal: number; self: number; background: number };
    potentialAt(store: ParticleStore, sim: Simulation, sites: ArrayLike<number>, out: Float64Array, skip?: Uint8Array | null): void;
    pairPotential(dx: number, dy: number): number;
}

/** Real-space Coulomb pairs within kernel.rc for any Simulation, by cell list and minimum image. */
export class CoulombPairForce {
    constructor(options: { kernel: DSFKernel | EwaldKernel; exclude?: ((i: number, j: number) => boolean) | null; /** Verlet list skin in Å (default 0: rebuild the list every step). */ skin?: number });
    skin: number;
    readonly rebuilds: number;
    onRemove(): void;
    /** As LAMMPS: a special pair gets the kernel term less (1 - coul) times the bare Coulomb, and is left out only when lj (default coul) is 0 too. Removing a particle then throws. */
    /** A Topology makes it follow the topology's levels and weights through edits; a SpecialPairs with weights is a fixed snapshot. */
    setSpecial(special: SpecialPairs | Topology | null, weights?: { coul: number[]; lj?: number[] }): this;
    /** Does nothing: charges are read per atom. */
    adoptTypes(from: CoulombPairForce): void;
    /** False: it blends nothing, so a simulation whose only pair force it is refuses setBlend. */
    readonly blendsSpecies: false;
    /** Returns 0: pair blends leave the charges alone. */
    blendCorrection(store: ParticleStore, sim: Simulation, fx?: Float64Array | null, fy?: Float64Array | null): number;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}

/** Uniform field along +x in kcal/(mol Å e), as LAMMPS fix efield; with a box periodic in x it holds a potential drop field * width across the cell. The energy takes x unwrapped through the image flags, x + imageX * width. */
export class FiniteFieldForce extends Force {
    constructor(options?: { field?: number; probe?: { x: number; y: number; q: number } | null });
    field: number;
    probe: { x: number; y: number; q: number; fx?: number; fy?: number } | null;
    apply(store: ParticleStore, sim: Simulation): void;
    /** -field * sum q x (x unwrapped), kcal/mol; sim.energy() includes it. */
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}

/** A tether of an atom to a box point, E = w k/2 (r - r0)^2 (LAMMPS fix spring tether); r0 defaults to 0, w to 1. Internal units (kcal/(mol Å^2), Å). */
export interface TetherEntry { atom: number; point: { x: number; y: number }; k: number; r0?: number; w?: number }
/** A distance restraint between two atoms (LAMMPS fix restrain bond). */
export interface DistanceRestraintEntry { atoms: [number, number]; k: number; r0: number; w?: number }

/** Tethers and distance restraints with minimum images; sim.energy() includes their energy. */
export class RestraintForce extends Force {
    constructor(options?: { entries?: (TetherEntry | DistanceRestraintEntry)[] });
    /** Each entry as stored: k, r0, w, atom indices i and j (j is -1 for a tether) and, for a tether, px and py. */
    entries: { i: number; j: number; k: number; r0: number; w: number; px?: number; py?: number }[];
    attach(sim: Simulation): void;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
    /** Edits an entry (point only on a tether). The energy change at fixed positions goes to the ledger's topology term, unless a transaction is open: its energy commit takes it in and its rollback undoes the edit. Needs the force added to a simulation. */
    set(index: number, changes: { point?: { x: number; y: number }; k?: number; r0?: number; w?: number }): void;
}

/** A value a Switch ramps from `from` to `to`. */
export interface SwitchRamp<T> { from: T; to: T }
export interface SwitchOptions {
    /** In the units style's time (fs for real). */
    duration: number;
    /** 'linear': w = s; 'smooth' (default): w = 3s^2 - 2s^3, s the progress from 0 to 1. */
    shape?: 'linear' | 'smooth';
    /** Bonded term weights, 0 to 1 (topology.setWeight). */
    terms?: ({ kind: 'bond' | 'angle' | 'trigonal'; atoms: number[] } & SwitchRamp<number>)[];
    /** Charges in the units style (topology.setCharge); each step with charges is an energy transaction. */
    charges?: ({ atom: number } & SwitchRamp<number>)[];
    /** Pair blends of an atom to a species, 0 to 1 (topology.setBlend); at completion one with `to` 1 is cleared and the atom takes the species (keeping its charge), one with `to` 0 is cleared, and one in between stays. */
    blends?: ({ atom: number; species: string } & SwitchRamp<number>)[];
    /** An entry of a RestraintForce added to the simulation (RestraintForce.set); from and to give the same keys, in internal units (kcal/(mol Å²), Å) as RestraintForce takes them. */
    restraints?: ({ force: RestraintForce; index: number } & SwitchRamp<{ point?: { x: number; y: number }; k?: number; r0?: number; w?: number }>)[];
    /** Runs once the Switch has completed and left sim.switches. */
    onDone?: ((sim: Simulation) => void) | null;
}

/** A schedule that ramps term weights, charges, pair blends and restraints over time (LAMMPS fix adapt), with its work at fixed positions in sim.ledger.topology so that conserved stays flat. Without charges a step is measured locally (blend corrections, termEnergy, restraint energies) and booked, and the forces are patched locally (blend correction, termForces and restraint forces, after minus before); it evaluates no full potential or forces, unless a bonded style other than the built-in ones has its weights ramped, which is measured from its whole energy and evaluated again. */
export class Switch {
    constructor(options: SwitchOptions);
    readonly duration: number;
    readonly shape: 'linear' | 'smooth';
    /** From 0 at addSwitch to 1 at completion. */
    readonly progress: number;
    readonly done: boolean;
    /** The potential work at fixed positions so far, start values included, in the units style; the ledger also takes the kinetic energy a mass change moves at completion, which this leaves out. */
    readonly work: number;
    /** The atoms of its entries, held while it runs, in index order. */
    readonly atoms: number[];
    holds(i: number): boolean;
    onDone: ((sim: Simulation) => void) | null;
}

/** Caps the speed of a group's atoms at maxDisplacement / dt (LAMMPS fix nve/limit xmax) once a step, between the drifts after the thermostats, where only the kinetic energy changes, so the heat it tallies in the ledger (the kinetic energy removed) is exact. The displacement bound is approximate: a step can exceed maxDisplacement (Å) by about dt^2 |F| / m from the kicks around the cap. An atom held by holonomic constraints is slowed with every atom they join it to, by one factor, so their velocities stay on the constraints. The atoms a holonomic constraint joins come from its pairs; addVelocityLimit, and each step before it changes anything, refuse a holonomic constraint without pairs whose dof(group) counts atoms of the group. Rigid members, fixed and kinematic atoms of the group are left alone. */
export class VelocityLimit {
    /** group: a Group, a name of sim.groups or atom indices, copied at sim.addVelocityLimit. */
    constructor(options: { group: Group | string | ArrayLike<number>; maxDisplacement: number });
    readonly maxDisplacement: number;
    /** The copy of the group, kept current when atoms are removed; null until added. */
    readonly group: Group | null;
    /** kcal/mol, negative: the kinetic energy the caps removed. */
    readonly heat: number;
    cap(sim: Simulation): void;
}

export interface ReactionOptions {
    /** Steps between rounds (default 1). */
    every?: number;
    /** The round's candidates, of any shape. */
    candidates: (sim: Simulation, query: NeighborQuery) => Iterable<unknown>;
    /** A filter on the candidates, applied before choosing. */
    accept?: ((candidate: any, sim: Simulation) => boolean) | null;
    /** Edits with the transaction's commands and leaves it open; the reaction commits or rolls it back. It runs twice for a candidate, first in a plain transaction that is rolled back, to read the atoms it edits (so tx.dU() is not available), then in the energy transaction. It must therefore make the same edits for a given state, which is checked atom by atom (the atoms edited, their positions, velocities, charges, masses, species, blends and terms). Its side effects outside the transaction happen at least twice (again for a candidate tried a second time), held and rejected candidates included, and it must not draw from sim.rng. Under 'all' without Metropolis, the second run follows the edits of the candidates accepted before it in the round: one that also edits their atoms, or leaves its own otherwise, is dropped (not counted) and gives its atoms back, and the candidates its atoms alone kept out are tried again, accept included, on the state the commit left; any other difference from the first run throws. */
    apply: (tx: TopologyTransaction, candidate: any, sim: Simulation) => void;
    /** 'one' (default): one candidate at random, another if its edit touches a held atom; 'all': each in order, skipping those that touch a held atom or an atom an earlier accepted candidate of the round edited. */
    choose?: 'one' | 'all';
    /** Acceptance probability (default 1), drawn once the candidate's atoms are found eligible, and before the Metropolis test when there is one. */
    probability?: number;
    /** Accepts with min(1, exp(-(dU - offset) / kT)) on the transaction's dU; temperature and offset in the units style (offset default 0). */
    metropolis?: { temperature: number; offset?: number } | null;
    /** The atoms an accepted edit touched get a VelocityLimit (maxDisplacement in length) and the thermostat thermostat(group, sim) returns, if given, for steps steps; other reactions skip them meanwhile. A thermostat needs an integrator with a thermostat step: addReaction refuses it under VelocityVerletIntegrator. */
    stabilize?: { steps: number; maxDisplacement: number; thermostat?: ((group: Group, sim: Simulation) => Thermostat) | null } | null;
    /** The reaction's own generator or a seed (default a fresh unseeded createRng()); the simulation's is never drawn. */
    rng?: Rng | number;
}

/** Instant topology edits accepted by probability or Metropolis (LAMMPS fix bond/react without templates), run every `every` steps from the end-of-step hooks. Each candidate's edit is first applied in a plain transaction and rolled back, to read the atoms it touches; one that touches an atom a running Switch or stabilization holds, or under 'all' an atom an earlier accepted candidate of the round edited, takes no draw and is not counted. Under Metropolis a candidate that passes the probability is applied again in an energy transaction of its own; without it the round's accepted candidates are applied again in one energy transaction, committed once, so a round without an acceptance evaluates no potential. Either way the change goes to sim.ledger.topology, so conserved stays continuous. */
export class Reaction {
    constructor(options: ReactionOptions);
    /** Attempts so far, accepted and rejected, and the last attempt's dU (units style; null without Metropolis, before any attempt, or when the probability rejected the attempt before its Metropolis test). */
    readonly stats: { attempts: number; accepted: number; rejected: number; dU: number | null };
    /** Once per accepted ('react') or rejected ('reject') attempt, in order, after the round's edits are committed or rolled back (with no transaction open). */
    on(event: 'react' | 'reject', listener: (e: { candidate: any; dU: number | null }) => void): this;
    /** Whether atom i is under one of its stabilizations. */
    holds(i: number): boolean;
}

/** Breaks bonds of the type longer than rmax (units style), as LAMMPS fix bond/break: each atom picks its longest such bond, a bond both its atoms picked breaks with the probability, and the angle and trigonal terms over it are removed with it. The energy goes to sim.ledger.topology. */
export function bondBreak(options: { type: string; rmax: number; probability?: number; every?: number; rng?: Rng | number }): Reaction;
/** Bonds pairs of species [a, b] from rmin to rmax apart (units style) with the bond type, as LAMMPS fix bond/create: each atom with fewer than maxBonds bonds of the type picks its nearest unbonded partner, and a pair that picked each other bonds with the probability. The energy goes to sim.ledger.topology. */
export function bondCreate(options: { species: [string, string]; rmin?: number; rmax: number; type: string; probability?: number; maxBonds?: number; every?: number; rng?: Rng | number }): Reaction;

export interface PackedPairForceOptions {
    /** An EwaldKernel adds the exclusion correction for pairs within a molecule; a box periodic in x needs at least 5 cells across. */
    kernel: DSFKernel | EwaldKernel;
    ljCutoff: number;
    /** Verlet list skin in Å (default 2). */
    skin?: number;
    /** Steps between evaluations of the skin-shell Coulomb pairs, as an impulse (default 1, exact). */
    shellEvery?: number;
    /** Reads species, charges, special exclusions and the atom count at each list build; pairs within a rigid body (level 4, LJ and Coulomb) and bonded pairs with weight 0 are left out; special weights must be 0 or 1. */
    topology?: Topology | null;
    /** Lennard-Jones parameters by species name; a species not listed has no LJ site. */
    ljTypes?: { [species: string]: { epsilon: number; sigma: number } };
    /** Explicit Lennard-Jones cross terms between species names of ljTypes; other pairs mix by Lorentz-Berthelot. */
    ljPairs?: { types: [string, string]; epsilon: number; sigma: number }[];
    /** Neutral atoms kept in the Coulomb lists because they become charged between builds (electrodes); one flag per atom. */
    alwaysCharged?: Uint8Array | null;
    /** Atoms whose pairs with each other have no LJ; one flag per atom (atoms added later are anchored when fixed). */
    anchored?: Uint8Array | null;
    /** Below this distance (Å) the LJ force is held at its value there; default r² = 3 Å². */
    clamp?: number | null;
}

export class PackedPairForce {
    constructor(options: PackedPairForceOptions);
    rebuilds: number;
    buildMs: number;
    invalidate(): void;
    /** As PairForce.adoptTypes: the LJ tables of a force made for a larger species table. The clamp stays this force's (the build's default unless clamp was given), so pass clamp to match a fresh build exactly. */
    adoptTypes(from: PackedPairForce): void;
    /** The pair blends' correction (topology.setBlend), which apply and potentialEnergy add after the main kernel: with fx and fy it adds the forces, else returns the energy (kcal/mol), for the present positions. setBlend needs it on every force a createSystem pair style made, and on at least one pair force other than CoulombPairForce. */
    blendCorrection(store: ParticleStore, sim: Simulation, fx?: Float64Array | null, fy?: Float64Array | null): number;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): { coulomb: number; lj: number };
}

/** Bonded terms of one kind as flat typed arrays with per-atom incidence; holds type indices and per-term weights. */
export class TermTable {
    /** arity: 2 for bonds, 3 for angles (the vertex in the middle), 4 for trigonals (the centre first), or more (dihedrals). match: the rule find uses, default 'reversed'. */
    constructor(options: { kind: string; arity: number; match?: 'reversed' | 'centre' });
    readonly kind: string;
    readonly arity: number;
    readonly match: 'reversed' | 'centre';
    count: number;
    version: number;
    /** The weight of term t (dimensionless, 0 to 1; 1 unless topology.setWeight changed it), by which its bonded force multiplies its energy and force; valid below count. */
    weight: Float64Array;
    /** The atoms of term t at atoms[t * arity] .. atoms[t * arity + arity - 1] (the vertex in the middle for an angle); valid below count. */
    atoms: Int32Array;
    type: Int32Array;
    /** Returns the new term's index. */
    add(type: number, atoms: ArrayLike<number>, weight?: number): number;
    /** Swap-removes: the last term takes index t. */
    removeAt(t: number): void;
    /** Puts a term at index t and moves the term there to the end: the exact inverse of removeAt(t). Returns t. */
    insertAt(t: number, type: number, atoms: ArrayLike<number>, weight?: number): number;
    /** The index of the term on these atoms, or -1: with match 'reversed' in order or reversed (a bond either way, an angle with its ends swapped), with 'centre' the same first atom and the others in any order. */
    find(atoms: ArrayLike<number>): number;
    termsOf(i: number): number[];
    /** The number of terms atom i is in. */
    countOf(i: number): number;
    /** Atom from becomes to; atom to must have no terms. */
    renumber(from: number, to: number): void;
    /** Removes and returns the terms of atom i. */
    removeAtom(i: number): { type: number; atoms: number[] }[];
}

/** sim.query: minimum-image neighbour queries on a cell grid rebuilt when the simulation has stepped, atoms were added or removed, or a topology edit moved an atom. Lengths in the units style's length, angles in degrees. */
export interface NeighborQuery {
    /** Atoms j != i within r of atom i. A view of a buffer the next within() or pairs() overwrites: copy what you keep. */
    within(i: number, r: number): Int32Array;
    /** Flat [i0, j0, i1, j1, ...] with species a at i and b at j and rmin <= distance <= rmax; i < j when a === b. A view of a buffer the next within() or pairs() overwrites. */
    pairs(a: string, b: string, rmin: number, rmax: number): Int32Array;
    /** Minimum-image distance. */
    distance(i: number, j: number): number;
    /** Angle at vertex j between the bonds to i and k, in degrees. */
    angle(i: number, j: number, k: number): number;
    /** The number of grid builds so far. */
    readonly builds: number;
}

export interface TopologyEnergy { dU: number }
export interface TopologyPose { x: number; y: number; theta?: number; vx?: number; vy?: number; omega?: number }

/** A batch of commands, committed together or rolled back exactly. Every command validates first and throws a RangeError, leaving the transaction as it was. */
export interface TopologyTransaction {
    addBond(type: string, i: number, j: number): void;
    /** Removes every bond between i and j; throws if there is none. */
    removeBond(i: number, j: number): void;
    /** j is the vertex. */
    addAngle(type: string, i: number, j: number, k: number): void;
    removeAngle(i: number, j: number, k: number): void;
    /** The general form for any kind, atoms in its order (a trigonal's centre first, its ligands in any order). */
    addTerm(kind: 'bond' | 'angle' | 'trigonal', atoms: number[], type: string): void;
    removeTerm(kind: 'bond' | 'angle' | 'trigonal', atoms: number[]): void;
    /** The atom takes the species' mass, charge (keepCharge keeps its charge) and drawn radius (sigma / 2, or 1 Å); throws on a rigid-body member whose mass would change. */
    setSpecies(i: number, name: string, options?: { keepCharge?: boolean }): void;
    /** Charge in the units style; a nonzero charge under a createSystem pair style without Coulomb throws. */
    setCharge(i: number, q: number): void;
    /** Moves atom i to (x, y) in the units style, folded by the boundary as a step folds it; along a periodic axis the image counters take the shortest displacement from the old position. An energy transaction's constraint projection leaves the atom where it was put, unless a constraint joins it to another atom set in the same transaction or to a fixed atom. Refused for rigid members, kinematic atoms and electrode atoms. */
    setPosition(i: number, x: number, y: number): void;
    /** Atom i's velocity in the units style; refused for rigid members and fixed atoms. The energy commit counts the kinetic energy it changes. */
    setVelocity(i: number, vx: number, vy: number): void;
    /** Body b becomes free atoms with the velocities they had in the body. The set must be registered (sim.addRigidBodies) with mass and inertia equal to its template's sums, and the members' masses must equal the template's. */
    dissolve(set: RigidBodySet, b: number): void;
    /** Free atoms in template order become a new body at pose (units style), or at set.fit(sim, members). Refuses fixed atoms, atoms already in a body or set, wrong species or mass, atoms bonded to each other, and a set with mass or inertia overrides. */
    adopt(set: RigidBodySet, members: number[], pose?: TopologyPose): void;
    /** Closes the transaction; takes no arguments (ask for the energy at begin). */
    commit(): void;
    /** Undoes every command in reverse and restores the store fields they changed. */
    rollback(): void;
    /** The weight w (0 to 1) of the term on these atoms (in the kind's order, as removeTerm), by which its bonded force multiplies its energy and force. Not a topology change: no version advances and no list rebuilds. Refused on a shaken bond type and on a style whose force does not weight its terms. */
    setWeight(kind: 'bond' | 'angle' | 'trigonal', atoms: number[], w: number): void;
    /** Atom i interacts in the pair forces as (1 - w) times its species plus w times this species, and with a blended partner bilinearly; Coulomb is not blended (its charge stays). The species must be defined and differ from the atom's; w from 0 to 1. Not a topology change, as setWeight. */
    setBlend(i: number, species: string, w: number): void;
    /** Removes atom i's blend; throws if it has none. */
    clearBlend(i: number): void;
    /** Runs fn when the transaction rolls back, after the edits made before it are undone; for state a force keeps, as RestraintForce.set. Not a topology change: the versions stay as they are. */
    onRollback(fn: () => void): void;
    /** The atoms the commands so far edited (terms, weights, blends, species, charges, positions, velocities, bodies), in index order; atoms a constraint projection moved are not included. */
    touched(): number[];
}

/** A transaction begun with { work: true }: the caller measures the energy change of its edits and books it. It takes only the weights, blends and force edits (RestraintForce.set); the other commands throw in it. */
export interface TopologyWorkTransaction extends Pick<TopologyTransaction, 'setWeight' | 'setBlend' | 'clearBlend' | 'onRollback' | 'touched' | 'rollback'> {
    /** Adds dU (units style), the energy change at fixed positions of the edits made, to what the commit puts in the ledger. */
    book(dU: number): void;
    /** Adds the booked sum to sim.ledger.topology without evaluating the potential or starting a new epoch, and returns it. */
    commit(): TopologyEnergy;
}

/** A transaction begun with { energy: true }. */
export interface TopologyEnergyTransaction extends TopologyTransaction {
    /** The change of the potential energy since begin, in the units style, with the transaction left open: the electrode charges are solved for the edited topology and the constraints the edit added are applied, both of which rollback undoes. */
    dU(): number;
    /** Returns { dU } and adds the change of the conserved energy to sim.ledger.topology. Rolls back and throws if the constraints the edit added cannot be satisfied. */
    commit(): TopologyEnergy;
}

/** sim.topology: bonds, angles, trigonals, species, special levels and rigid membership of a simulation. A command outside a transaction is a transaction of one. */
export class Topology {
    readonly sim: Simulation;
    tables: { bond: TermTable; angle: TermTable; trigonal: TermTable };
    /** Weights of the 1-2, 1-3 and 1-4 pairs, as LAMMPS special_bonds; assigning checks and freezes them, advances specialVersion and starts a new ledger epoch, and throws while a transaction is open. */
    get weights(): { readonly lj: readonly number[]; readonly coul: readonly number[] };
    set weights(w: { lj: number[]; coul: number[] });
    /** Advances once per committed or rolled-back transaction. */
    version: number;
    /** Advances when special levels change, at the command. */
    specialVersion: number;
    /** Advances on defineSpecies, on setSpecies and setCharge at the command, and on a rollback that undid them. */
    speciesVersion: number;
    /** The compiled special levels, or null with no bonds and no rigid bodies. */
    special(): SpecialPairs | null;
    /** The current index of the atom with this store.id, or -1. */
    indexOf(id: number): number;
    /** The atoms bonded to i; with out, into that array (emptied first), allocating nothing. */
    partners(i: number, out?: number[]): number[];
    bondCount(i: number): number;
    /** Throws on another kind or a wrong number of atoms. */
    has(kind: 'bond', i: number, j: number): boolean;
    has(kind: 'angle', i: number, j: number, k: number): boolean;
    has(kind: 'trigonal', i: number, j: number, k: number, l: number): boolean;
    terms(kind: 'bond' | 'angle' | 'trigonal', i: number): { type: string; atoms: number[] }[];
    /** The special level of a pair (0 none, 1 to 3 for 1-2 to 1-4, 4 within a rigid body), read without compiling special(). */
    level(i: number, j: number): number;
    /** The definition of atom i's species (internal units), or undefined. */
    speciesOf(i: number): Readonly<{ mass: number; q: number; [coefficient: string]: number }> | undefined;
    /** The number of atoms in rigid bodies. */
    readonly rigidAtoms: number;
    /** Type names in type-index order, as table.type stores them. */
    typeNames(kind: 'bond' | 'angle' | 'trigonal'): readonly string[];
    /** The index of a type, or -1. */
    typeIndex(kind: 'bond' | 'angle' | 'trigonal', name: string): number;
    /** The names of the columns of coefficients(kind), from the kind's style. */
    coefficientNames(kind: 'bond' | 'angle' | 'trigonal'): string[];
    /** Sets the bond, angle, trigonal or pair style the types and species are checked against. */
    defineStyle(kind: 'bond' | 'angle' | 'trigonal' | 'pair', spec: BondStyle | AngleStyle | TrigonalStyle | PairStyle): void;
    defineBondType(name: string, coeffs: { [coefficient: string]: number }): void;
    defineAngleType(name: string, coeffs: { [coefficient: string]: number }): void;
    defineTrigonalType(name: string, coeffs: { [coefficient: string]: number }): void;
    /** One row of coefficients per type, in internal units. */
    coefficients(kind: 'bond' | 'angle' | 'trigonal'): Float64Array[];
    /** In a createSystem system the pair style makes its forces again for the whole species table, so the new species is checked and mixed as at build; one the style cannot take (lj/cut without sigma, a charge without Coulomb) throws. */
    defineSpecies(name: string, values: { mass: number; q?: number; [coefficient: string]: number | undefined }): void;
    species(name: string): Readonly<{ mass: number; q: number; [coefficient: string]: number }> | undefined;
    /** Whether a transaction is open. */
    readonly inTransaction: boolean;
    /** With { energy: true }, tx.dU() and tx.commit() give the change of the potential energy in the units style, and the commit adds the change of the conserved energy to sim.ledger.topology. With { work: true }, the caller books the energy change (tx.book) and the commit adds it, with no potential evaluated. Without either, a commit that changed anything starts a new ledger epoch. */
    begin(options: { energy: true }): TopologyEnergyTransaction;
    begin(options: { work: true }): TopologyWorkTransaction;
    begin(options?: { energy?: false; work?: false }): TopologyTransaction;
    begin(options?: { energy?: boolean; work?: boolean }): TopologyTransaction | TopologyEnergyTransaction | TopologyWorkTransaction;
    /** Runs fn(tx) and commits, returning what commit returns; rolls back and rethrows if fn throws. */
    edit(fn: (tx: TopologyEnergyTransaction) => void, options: { energy: true }): TopologyEnergy;
    edit(fn: (tx: TopologyWorkTransaction) => void, options: { work: true }): TopologyEnergy;
    edit(fn: (tx: TopologyTransaction) => void, options?: { energy?: false }): void;
    edit(fn: (tx: TopologyTransaction) => void, options?: { energy?: boolean }): TopologyEnergy | void;
    addBond(type: string, i: number, j: number): void;
    removeBond(i: number, j: number): void;
    addAngle(type: string, i: number, j: number, k: number): void;
    removeAngle(i: number, j: number, k: number): void;
    addTerm(kind: 'bond' | 'angle' | 'trigonal', atoms: number[], type: string): void;
    removeTerm(kind: 'bond' | 'angle' | 'trigonal', atoms: number[]): void;
    setWeight(kind: 'bond' | 'angle' | 'trigonal', atoms: number[], w: number): void;
    setBlend(i: number, species: string, w: number): void;
    clearBlend(i: number): void;
    /** The active pair blends, in atom order. */
    blends(): { atom: number; species: string; w: number }[];
    setSpecies(i: number, name: string, options?: { keepCharge?: boolean }): void;
    setCharge(i: number, q: number): void;
    setPosition(i: number, x: number, y: number): void;
    setVelocity(i: number, vx: number, vy: number): void;
    dissolve(set: RigidBodySet, b: number): void;
    adopt(set: RigidBodySet, members: number[], pose?: TopologyPose): void;
}

export interface SimulationClockOptions {
    stepsPerSecond?: number;
    maxStepsPerFrame?: number;
    maxFrameSeconds?: number;
}

/** Fixed-timestep driver: decouples simulation speed from the display refresh rate. */
export class SimulationClock {
    stepsPerSecond: number;
    maxStepsPerFrame: number;
    maxFrameSeconds: number;
    constructor(options?: SimulationClockOptions);
    /** Call once per animation frame; returns how many fixed-dt steps to run. */
    tick(now?: number): number;
    reset(): void;
}

export interface LJForceOptions {
    species?: Record<string, SpeciesParams>;
    /** Cutoff as a multiple of each pair's sigma (default 2.5); ignored when cutoff is given. */
    cutoffMult?: number;
    /** One cutoff in Å for every pair (default null). */
    cutoff?: number | null;
    /** Closest distance, as a multiple of sigma, that the force is clamped at (default 0.5). */
    minDistMult?: number;
    /** Explicit cross terms keyed 'A-B' in either order; a key naming an unknown species, or a pair given twice, throws. */
    overrides?: Record<string, SpeciesParams>;
    /** Verlet list skin in Å; 0 (default) rebuilds the cell list every step. */
    skin?: number;
}

/** The shared engine of the species pair styles: per-pair table, cell or Verlet list, special-pair weights. */
export interface PairForceOptions<C = any, E = any> {
    /** Per-species coefficients, mixed by mix for unlike pairs without an override. */
    species?: Record<string, C>;
    /** Explicit pairs keyed 'A-B' in either order. */
    overrides?: Record<string, C>;
    mix(a: C, b: C, nameA: string, nameB: string): C;
    /** The cutoff of a pair, in Å, from its coefficients. */
    cutoff(raw: C): number;
    /** The precomputed entry force() and energy() receive; the engine adds rc2. pair is 'A-B', for error messages. */
    entry(raw: C, rc: number, pair: string): E;
    /** Verlet list skin in Å (default 0: rebuild the cell list every step). */
    skin?: number;
    /** Pass the atom indices i and j to force() and energy(), to read per-atom properties; default false. */
    indexed?: boolean;
}
export class PairForce<E = any> {
    constructor(options: PairForceOptions<any, E>);
    /** Force over r for a pair at squared distance r2 (0 < r2 < entry.rc2). */
    force(entry: E & { rc2: number }, r2: number, i: number, j: number): number;
    energy(entry: E & { rc2: number }, r2: number, i: number, j: number): number;
    onRemove(): void;
    skin: number;
    readonly rebuilds: number;
    /** The largest pair cutoff in Å. */
    readonly maxCutoff: number;
    /** Scales special pairs (levels 1 to 3) by weights.lj, three numbers from 0 to 1. A Topology makes it follow the topology's levels and weights through edits; with a fixed SpecialPairs, removing a particle throws. */
    setSpecial(special: SpecialPairs | Topology | null, weights?: { lj: number[] }): this;
    /** Takes the type tables of a force the same pair style made for a larger species table (topology.defineSpecies). */
    adoptTypes(from: this): void;
    /** The pair blends' correction (topology.setBlend), which apply and potentialEnergy add after the main kernel: with fx and fy it adds the forces, else returns the energy (kcal/mol), for the present positions. setBlend needs it on every force a createSystem pair style made, and on at least one pair force other than CoulombPairForce. */
    blendCorrection(store: ParticleStore, sim: Simulation, fx?: Float64Array | null, fy?: Float64Array | null): number;
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}
export class LJForce extends PairForce {
    constructor(options?: LJForceOptions);
}
/** V = A exp(-r/rho) - C/r^6, shifted to 0 at the cutoff; no mixing, so unlike pairs go in overrides. */
export class BuckinghamForce extends PairForce {
    constructor(options: { species?: Record<string, { A: number; rho: number; C: number }>; cutoff: number; overrides?: Record<string, { A: number; rho: number; C: number }>; skin?: number });
}
/** V = A exp(-kappa r)/r, shifted to 0 at the cutoff; A mixed geometrically. */
export class YukawaForce extends PairForce {
    constructor(options: { species?: Record<string, { A: number }>; kappa: number; cutoff: number; overrides?: Record<string, { A: number }>; skin?: number });
}
/** V = A (1 + cos(pi r/rc)); A mixed geometrically. */
export class SoftForce extends PairForce {
    constructor(options: { species?: Record<string, { A: number }>; cutoff: number; overrides?: Record<string, { A: number }>; skin?: number });
}
/** The 1-2, 1-3 and 1-4 neighbours along a bond graph: level(i, j) is 1 to 3 for those pairs, 0 otherwise. */
export class SpecialPairs {
    /** rigid: groups of atoms in one rigid body, which are level 4 to each other. Levels 1 to 3 follow the shortest bond path through every atom, members included, and are symmetric; level 4 overrides them only within a body, as LAMMPS. */
    constructor(count: number, bonds: [number, number][], rigid?: number[][]);
    /** Throws unless w is three numbers from 0 to 1. */
    static checkWeights(where: string, w: number[]): number[];
    /** 1 to 3 along the bonds, 4 within one rigid body, 0 otherwise. */
    level(i: number, j: number): number;
}
/** Base of the bonded forces. Built from a list it holds a private table and refuses to remove a particle; built on a topology it reads the topology's table and coefficient rows on every call. */
export class BondedForce extends Force {
    /** The topology a force reads, or null for one built from a list. */
    readonly topology: Topology | null;
    /** Bond types left out because SHAKE holds them (on a topology only). */
    readonly skipTypes: Set<string>;
    /** True on the built-in styles while their own term loops run, which multiply each term's energy and force by table.weight[t] and take only the terms from to to - 1 in applyTerms and potentialEnergy(store, sim, from, to); a subclass that replaces either, or a style of your own, must set it itself and do both. topology.setWeight refuses a kind whose force does not say so; a Switch measures a style other than the built-in ones from its whole energy. */
    weighted?: boolean;
    /** The energy of term t of the force's table at weight 1 (kcal/mol, 0 for a skipped type): the derivative of the energy in the term's weight. */
    termEnergy(store: ParticleStore, sim: Simulation, t: number): number;
    /** Adds scale times the forces of term t at weight 1 to store.fx and fy: with the weight change as scale, the force change of that setWeight at fixed positions. */
    termForces(store: ParticleStore, sim: Simulation, t: number, scale: number): void;
    /** The forces of the terms from to to - 1 (all by default); apply calls it for every term. */
    applyTerms(store: ParticleStore, sim: Simulation, from?: number, to?: number): void;
    assertRemovable(): void;
}
/** E = K (r - r0)^2. */
export class HarmonicBondForce extends BondedForce {
    constructor(options?: { bonds?: { i: number; j: number; K: number; r0: number }[]; topology?: Topology; kind?: 'bond'; skipTypes?: Set<string> });
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}
/** LAMMPS FENE: -K R0^2/2 ln(1 - (r/R0)^2) plus WCA below 2^(1/6) sigma. */
export class FENEBondForce extends BondedForce {
    constructor(options?: { bonds?: { i: number; j: number; K: number; R0: number; epsilon: number; sigma: number }[]; topology?: Topology; kind?: 'bond'; skipTypes?: Set<string> });
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}
/** E = K (theta - theta0)^2 with theta0 in radians and j the vertex. */
export class HarmonicAngleForce extends BondedForce {
    constructor(options?: { angles?: { i: number; j: number; k: number; K: number; theta0: number }[]; topology?: Topology; kind?: 'angle' });
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}
/** E = K |u1 + u2 + u3|^2, u the unit vectors from the centre i to its ligands; (K/2) sum (gap - 2 pi/3)^2 near its minimum, so K is per rad^2. */
export class TrigonalForce extends BondedForce {
    constructor(options?: { trigonals?: { i: number; j: number; k: number; l: number; K: number }[]; topology?: Topology; kind?: 'trigonal' });
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}

export interface ScreenedCoulomb2DForceOptions {
    coupling: number;
    lambda: number;
    rcMult?: number;
    rMin?: number;
    tableSize?: number;
}

export class ScreenedCoulomb2DForce {
    rc: number;
    probe: { x: number; y: number; q: number; sigma: number } | null;
    probeRepulsionSkip: Set<number> | null;
    constructor(options: ScreenedCoulomb2DForceOptions);
    fOverR(r2: number): number;
    energy(r: number): number;
    energyR2(r2: number): number;
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}

/** What ConstantPotential needs from a pair kernel (ScreenedCoulomb2DForce and DSFKernel both fit). */
export interface ConstantPotentialKernel {
    rc: number;
    rc2: number;
    probe: { x: number; y: number; q: number } | null;
    energy(r: number): number;
    energyR2(r2: number): number;
}

export interface ConstantPotentialOptions {
    coulomb: ConstantPotentialKernel;
    left: number[];
    right: number[];
    potential?: number;
    every?: number;
    tolerance?: number;
    maxIterations?: number;
    /** Å (default 1); not with eta. */
    selfRadius?: number | null;
    /** Inverse width in 1/Å of Gaussian electrode charges, as LAMMPS fix electrode; needs a DSFKernel or EwaldKernel. */
    eta?: number | null;
    sites?: 'surface' | 'all';
    planeLeft: number;
    planeRight: number;
    /** Steps between Cholesky factorizations of the matrix, reused in between; 0 solves iteratively each update. */
    invertEvery?: number;
    /** 'potential' fixes the potential difference, 'charge' the left charge (-Q right), 'thermo' runs the thermo-potentiostat. */
    mode?: 'potential' | 'charge' | 'thermo';
    /** Left electrode charge in e for mode 'charge'. */
    charge?: number;
    /** K, for mode 'thermo'. */
    temperature?: number;
    /** fs, for mode 'thermo'. */
    thermoTau?: number;
    rng?: Rng;
    /** Reciprocal-space solver for long-range electrostatics (coulomb must then be its EwaldKernel); the box must be periodic in x and y. */
    kspace?: EwaldForce | PPPMForce | null;
    /** Removes the images along x, so that left and right are two conductors (needs kspace and a vacuum gap; not with field). */
    slab?: SlabCorrection | null;
    /** Finite field that holds the potential difference across the periodic cell (needs kspace; not with mode 'charge'). */
    field?: FiniteFieldForce | null;
}

/** Caches particle indices: the electrode atoms must not be removed from the simulation. */
export class ConstantPotential {
    mode: 'potential' | 'charge' | 'thermo';
    /** Charge on the left electrode after the last update, e. */
    charge: number;
    /** Potential difference left minus right after the last update, kcal/(mol e). */
    potentialDifference: number;
    /** Capacitance of the empty cell, e^2/(kcal/mol). */
    vacuumCapacitance: number;
    temperature: number;
    thermoTau: number;
    potential: number;
    every: number;
    tolerance: number;
    diag: number;
    solves: number;
    iterations: number;
    failures: number;
    invertEvery: number;
    factorizations: number;
    sites: 'surface' | 'all';
    planeLeft: number;
    planeRight: number;
    active: Int32Array;
    nActive: number;
    siteChanges: number;
    setSites(mode: 'surface' | 'all'): void;
    constructor(options: ConstantPotentialOptions);
    setPotential(dV: number): void;
    kspace: EwaldForce | PPPMForce | null;
    slab: SlabCorrection | null;
    eta: number | null;
    field: FiniteFieldForce | null;
    /** Switches to mode 'charge' with left charge Q; throws under a finite field. */
    setCharge(Q: number): void;
    /** Self energy of the electrode charges, less sum q V in mode 'potential' without a field, kcal/mol; sim.energy() includes it. */
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
    /** Marks the charges stale; they are re-solved at the next apply. */
    invalidate(): void;
    /** Solves the charges now for the present positions, charges and topology; mode 'thermo' keeps its charge instead of stepping its thermostat. */
    resolve(store: ParticleStore, sim: Simulation): void;
    /** The solver's whole state (charges solved, warm starts, factorization, schedule), for restoreState. */
    saveState(): object;
    restoreState(state: object): void;
    update(store: ParticleStore, sim: Simulation): void;
    apply(store: ParticleStore, sim: Simulation): void;
}

export interface MorseForceOptions {
    species?: Record<string, MorseParams>;
    /** Cutoff as a multiple of re (default 4). */
    cutoffMult?: number;
    /** One cutoff in Å for every pair; overrides cutoffMult. */
    cutoff?: number | null;
    /** Clamp distance as a multiple of re (default 0.3). */
    minDistMult?: number;
    overrides?: Record<string, MorseParams>;
    /** Verlet list skin in Å (default 0). */
    skin?: number;
}

/** Shifted to 0 at the cutoff. */
export class MorseForce extends PairForce {
    constructor(options?: MorseForceOptions);
}

export class MouseForce {
    x: number | null;
    y: number | null;
    /** Interaction radius in Å (default 120). */
    dist: number;
    /** Repulsion strength at the cursor (default 0.06). */
    strength: number;
    /** Stirring relaxation rate in 1/fs; 0 (default) disables it. */
    drag: number;
    /** Cap on the cursor speed used for the drag, Å/fs (default 0.1). */
    dragMax: number;
    /** The drag acts only above this cursor speed, Å/fs (default 0.05). */
    dragThreshold: number;
    constructor(options?: { dist?: number; strength?: number; drag?: number; dragMax?: number; dragThreshold?: number });
    setPosition(x: number, y: number): void;
    clear(): void;
    apply(store: ParticleStore, sim?: Simulation, context?: object): void;
}

export class MouseLJForce {
    x: number | null;
    y: number | null;
    epsilon: number;
    sigma: number;
    cutoffMult: number;
    constructor(options?: { epsilon?: number; sigma?: number; cutoffMult?: number });
    setPosition(x: number, y: number): void;
    clear(): void;
    apply(store: ParticleStore, sim?: Simulation, context?: object): void;
}

export class GravityForce {
    gx: number;
    gy: number;
    constructor(options?: { gx?: number; gy?: number });
    apply(store: ParticleStore, sim?: Simulation, context?: object): void;
    /** -sum m (gx x + gy y), kcal/mol. */
    /** Unwrapped by the image flags, so continuous across a periodic boundary. */
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}

export class AttractorForce {
    x: number;
    y: number;
    strength: number;
    falloff: number;
    minDist: number;
    constructor(options?: { x?: number; y?: number; strength?: number; falloff?: number; minDist?: number });
    apply(store: ParticleStore, sim?: Simulation, context?: object): void;
}

export class VortexForce {
    x: number;
    y: number;
    strength: number;
    falloff: number;
    minDist: number;
    constructor(options?: { x?: number; y?: number; strength?: number; falloff?: number; minDist?: number });
    apply(store: ParticleStore, sim?: Simulation, context?: object): void;
}

/** [i, j] or [i, j, restLength]; without a rest length, calibrate() takes it from the current positions. */
export type SpringBond = [number, number, number?];

export class SpringForce {
    /** Normalised to [i, j, restLength | null]. */
    bonds: [number, number, number | null][];
    stiffness: number;
    damping: number;
    constructor(options?: { bonds?: SpringBond[]; stiffness?: number; damping?: number });
    /** Sets each missing rest length from the current distance of its pair, its minimum image when sim is given. */
    calibrate(store: ParticleStore, sim?: Simulation): void;
    apply(store: ParticleStore, sim?: Simulation, context?: object): void;
}

export class RepulsionForce {
    dist: number;
    strength: number;
    minDistFrac: number;
    constructor(options?: { dist?: number; strength?: number; minDistFrac?: number });
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

export class BoundaryForce {
    margin: number;
    strength: number;
    power: number;
    constructor(options?: { margin?: number; strength?: number; power?: number });
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

export class FlockForce {
    perceptionRadius: number;
    separationRadius: number;
    separationWeight: number;
    alignmentWeight: number;
    cohesionWeight: number;
    constructor(options?: {
        perceptionRadius?: number;
        separationRadius?: number;
        separationWeight?: number;
        alignmentWeight?: number;
        cohesionWeight?: number;
    });
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

export class PeriodicBoundary {
    isPeriodic: boolean;
    readonly periodicX: true;
    readonly periodicY: true;
    applyPosition(store: ParticleStore, index: number, sim: Simulation): void;
    minImage(dx: number, dy: number, sim: Simulation): Float64Array;
}

export class SlabBoundary {
    isPeriodic: boolean;
    readonly periodicX: false;
    readonly periodicY: true;
    resets: number;
    applyPosition(store: ParticleStore, index: number, sim: Simulation): void;
    minImage(dx: number, dy: number, sim: Simulation): Float64Array;
}

export class ReflectiveBoundary {
    isPeriodic: boolean;
    readonly periodicX: false;
    readonly periodicY: false;
    applyPosition(store: ParticleStore, index: number, sim: Simulation): void;
}

export class AbsorbingBoundary {
    isPeriodic: boolean;
    readonly periodicX: false;
    readonly periodicY: false;
    applyPosition(store: ParticleStore, index: number, sim: Simulation): void;
    filterParticles?(store: ParticleStore, sim: Simulation): void;
}

type Context2D = CanvasRenderingContext2D | OffscreenCanvasRenderingContext2D;
type Colour = string;
type BySpecies<T> = { by: 'species'; values: Record<string, T>; default?: T };
type ByProperty<T> = { by: 'property'; name: string; values: Record<string, T>; default?: T };
type ByChargeColour = { by: 'charge'; values: { positive?: Colour; negative?: Colour; zero?: Colour } };

/** Which atoms a mark draws; every given key must match. */
export interface LookSelect { species?: string | string[]; kinematic?: boolean; fixed?: boolean; indices?: number[] }

interface MarkBase {
    /** For setMark. */
    id?: string;
    visible?: boolean;
}

export interface SpriteMark extends MarkBase {
    mark: 'disc' | 'square' | 'triangle';
    select?: LookSelect;
    /** Fixed positions in Å, drawn with constant channels, instead of select. */
    points?: Array<[number, number]>;
    fill?: Colour | null | BySpecies<Colour> | ByProperty<Colour> | ByChargeColour;
    stroke?: Colour | null | BySpecies<Colour> | ByProperty<Colour> | ByChargeColour;
    /** px at referenceScale. */
    strokeWidth?: number;
    /** px; default strokeWidth. */
    glyphWidth?: number | null;
    /** Å, or each atom's store.radius. */
    radius?: number | BySpecies<number> | ByProperty<number> | { by: 'radius' };
    /** px taken off the radius. */
    inset?: number;
    /** The fill's opacity; by charge, the whole sprite's. */
    opacity?: number | BySpecies<number> | ByProperty<number> | ChargeOpacity;
    glyph?: '+' | '-' | null | BySpecies<'+' | '-' | null> | ByProperty<'+' | '-' | null> | { by: 'charge' };
    /** px between hatch lines; 0 none. */
    hatch?: number;
    /** Hand-drawn outlines (discs): amplitude in px, variants picked by atom index (default 4), seed (default the mark's index). */
    wobble?: { amplitude: number; variants?: number; seed?: number } | null;
    /** px of a hard offset shadow in the stroke colour. */
    shadow?: number;
    /** Radians; triangles point along +x. */
    angle?: number | { by: 'velocity' };
}

/** |q| / max(min, fraction * M), M the mark's largest |q| smoothed over smoothMs; not drawn below cutoff. */
export interface ChargeOpacity { by: 'charge'; abs?: boolean; normalize?: { fraction?: number; smoothMs?: number; min?: number } | null; cutoff?: number }

export interface GlowMark extends MarkBase {
    mark: 'glow';
    select?: LookSelect;
    points?: Array<[number, number]>;
    color?: Colour | BySpecies<Colour> | ByProperty<Colour> | ByChargeColour;
    radius?: number | BySpecies<number> | ByProperty<number> | { by: 'radius' };
    opacity?: number | BySpecies<number> | ByProperty<number> | ChargeOpacity;
}

/** Lines between selected atoms closer than within Å, fading to 0 at within, by minimum image. */
export interface LinksMark extends MarkBase { mark: 'links'; select?: LookSelect; within: number; color?: Colour; width?: number; opacity?: number }
export interface BoxMark extends MarkBase { mark: 'box'; color?: Colour; width?: number }
export type Mark = SpriteMark | GlowMark | LinksMark | BoxMark;

export interface Look {
    /** null: transparent. */
    background?: Colour | null;
    /** px/Å at which widths in px hold, following the drawing scale (strokes at least 1 px, hatching 2 px); 0 keeps them fixed. */
    referenceScale?: number;
    /** Drawn in order. */
    marks?: Mark[];
}

export interface CanvasRendererOptions {
    look: Look;
    /** px per Å. */
    scale: number;
    /** Device pixel ratio of the canvas backing store (default 1). */
    dpr?: number;
    /** CSS px of the box's top-left corner (default 0, 0). */
    origin?: { x: number; y: number };
    /** 'auto' (default): WebGL2 unless missing or rendered in software, else the 2D canvas. */
    backend?: 'auto' | 'webgl2' | 'canvas2d';
    makeCanvas?: (width: number, height: number) => HTMLCanvasElement | OffscreenCanvas;
}

/** A Simulation, or anything with a store, a box and a boundary. */
export interface RenderSource {
    store: Pick<ParticleStore, 'count' | 'x' | 'y'> & Partial<ParticleStore>;
    width: number;
    height: number;
    boundary?: { periodicX: boolean; periodicY: boolean };
    topologyVersion?: number;
}

export class CanvasRenderer {
    readonly canvas: HTMLCanvasElement | OffscreenCanvas;
    readonly backend: 'webgl2' | 'canvas2d';
    constructor(canvas: HTMLCanvasElement | OffscreenCanvas, options: CanvasRendererOptions);
    /** elapsedMs (default 1000/60) paces smoothed encodings. */
    render(source: Simulation | RenderSource, options?: { elapsedMs?: number }): void;
    resize(view: { scale?: number; dpr?: number; origin?: { x: number; y: number } }): void;
    setLook(look: Look): void;
    /** Changes channels of the mark with that id. */
    setMark(id: string, patch: Partial<Mark>): void;
    destroy(): void;
}

export interface WaterSlabProfile { x: number[]; value: number[] }

export interface WaterSlabPalette {
    background: Colour; line: Colour; water: Colour; h: Colour; Na: Colour; Cl: Colour; Au: Colour;
    probe: Colour; chargePos: Colour; chargeNeg: Colour;
}

export interface WaterSlabSizes {
    /** Outline and glyph strokes, px. */
    line: number; lineGlyph: number;
    /** O and Cl radii over sigma / 2; H radius in Å. */
    oScale: number; clScale: number; hRadius: number;
    waterAlpha: number; cursorScale: number;
    /** The gold glow's radius over the gold's. */
    haloScale: number;
    /** Offset of a hard shadow in the outline colour, in CSS px; 0 draws none. */
    shadow: number;
    /** Amplitude of a hand-drawn jitter on the outlines, in CSS px; 0 draws circles. */
    wobble: number;
    /** Spacing of 45 degree hatching over the gold, in CSS px; 0 draws none. */
    hatch: number;
    /** px/Å at which line, lineGlyph, shadow, wobble and hatch hold; they then follow the drawing scale (lines at least 1 px, hatch spacing at least 2 px). 0 keeps them fixed. */
    referenceScale: number;
}

export const WATER_SLAB_PALETTE: WaterSlabPalette;
export const WATER_SLAB_SIZES: WaterSlabSizes;
/** The water slab's look; the cursor is the mark with id 'cursor', hidden until shown. */
export function waterSlabLook(options: { palette?: Partial<WaterSlabPalette>; sizes?: Partial<WaterSlabSizes>; forceField: WaterSlabForceField; cursorSigma: number }): Look;

export interface LatticePalette { background: Colour; /** One colour per model value, in order. */ states: Colour[] }
export const LATTICE_PALETTE: LatticePalette;
/** Square cells for 'sq', discs otherwise, coloured by the state property. */
export function latticeLook(options: { palette?: Partial<LatticePalette>; lattice: { style: string; spacing: number }; model: { values: number[] } }): Look;

export interface WaterSlabLayoutLimits {
    boxWidth?: number; boxHeight?: number; minScale?: number; maxScale?: number; minHeightPx?: number; maxHeightPx?: number;
}

/** Box size in Å and scale in px/Å for a canvas width: at most boxWidth wide, between minScale and maxScale px/Å, height in
 *  whole gold rows; offsetPx is the band on each side when the box at maxScale is narrower than the canvas. */
export function waterSlabLayout(view: { cssWidth: number }, limits?: WaterSlabLayoutLimits, slab?: { auLayers?: number; ljCutoff?: number; latticeA?: number | null; forceField?: Partial<WaterSlabForceField> }):
    { width: number; height: number; scale: number; heightPx: number; offsetPx: number };

export interface MountView { cssWidth: number; cssHeight: number; dpr: number; extras: Record<string, { cssWidth: number; cssHeight: number }> }

/** What a scene module's `createScene` returns; the engine drives it one fixed step at a time. */
export interface MountScene {
    dt: number;
    /** Simulated time run before the single frame under reduced motion; default 8000. */
    staticFs?: number;
    readonly timeFs: number;
    layout: { width: number; height: number; scale: number; heightPx: number };
    fresh: boolean;
    warning: string | null;
    step(): void;
    afterStep(): void;
    /** The probe position in Å (the engine divides CSS px by `layout.scale`), or null to remove it. */
    setProbe(point: { x: number; y: number } | null, steps: number): void;
    /** Needed when fresh is true. */
    relax?(steps?: number): void;
    readout(): Record<string, number>;
    observables(): Record<string, number> & { t: number };
    calls: Record<string, (...args: any[]) => void>;
    /** Given the main canvas (to open with CanvasRenderer), the extra canvases' 2D contexts and mount's renderer data. */
    renderer(canvas: HTMLCanvasElement | OffscreenCanvas, extras: Record<string, Context2D>, data: object): MountSceneRenderer;
    finite?(): boolean;
}

export interface MountSceneRenderer {
    draw(o?: { elapsedMs?: number }): void;
    /** Draws on the extra canvases, at most every 100 ms; ready is false while a reduced-motion frame is computed. */
    drawExtras?(o?: { ready?: boolean }): void;
    resize?(o: { dpr: number }): void;
    /** Receives handle.setLook's data. */
    setLook?(data: object): void;
    destroy?(): void;
}

/** The water slab mount scene; a page module wraps it to add marks (extendLook, called again on every setLook) and draw extra canvases. */
export function createWaterSlabScene(options: object, view: MountView, hooks?: {
    extendLook?(look: Look, slab: WaterSlabScene, layout: { width: number; height: number; scale: number; heightPx: number; offsetPx: number }): Look;
    drawExtras?(extras: Record<string, Context2D>, slab: WaterSlabScene, layout: { width: number; height: number; scale: number; heightPx: number; offsetPx: number }, o: { ready: boolean; dpr: number }): void;
}): Promise<MountScene>;

export interface MountOptions {
    /** 'waterSlab', 'lattice', or the URL of a module exporting createScene(options, view). */
    scene: string;
    /** Structured-cloneable options for the scene; for the water slab, createWaterSlab options plus start (URL or exported state), layout, sampleEveryFs, profileWindowFs, rampKPerPs; for 'lattice', createLattice input (sweep defaults to metropolis) plus cursor { field, radius } and staticSweeps, one step per sweep. */
    options?: object;
    /** Structured-cloneable renderer data: for the water slab { palette, sizes } or { look }, for 'lattice' { palette } or { look }; backend forces 'webgl2' or 'canvas2d'. */
    renderer?: object;
    /** Simulated fs per real second (default 600). */
    speed?: number;
    /** Real ms of stepping per frame before the simulation slows down (default 20). */
    budgetMs?: number;
    /** 'auto' starts a worker from jiggle's own file; a function returns a Worker running 'jiggle.js/worker' (for bundled apps); false stays on the main thread. */
    worker?: 'auto' | false | (() => Worker);
    workerUrl?: string | null;
    /** 'auto' (default) follows prefers-reduced-motion: one frame after 8 ps instead of animating. */
    reducedMotion?: 'auto' | boolean;
    /** Cap on the device pixel ratio (default 2). */
    maxDpr?: number;
    /** Mouse over the canvas moves the probe (default true); a filter returning false turns it off for that event. */
    pointer?: boolean | { filter(event: PointerEvent): boolean };
    /** Extra canvases, by name, that the scene's drawExtras draws on. */
    canvases?: Record<string, HTMLCanvasElement>;
    debug?: boolean;
}

export interface MountStats { fps?: number; physMs?: number; drawMs?: number; simSpeed: number; speed: number; readout: Record<string, number>; finite?: boolean }

export interface MountHandle {
    /** The canvas drawn on; a copy with the same attributes replaces it if a worker fails after taking it. */
    readonly canvas: HTMLCanvasElement;
    set(key: 'speed' | 'budgetMs', value: number): void;
    /** Calls a method of the scene's `calls`; the last call of each method is replayed after a rebuild. */
    call(method: string, ...args: any[]): void;
    /** Samples of the scene's observables every `everyFs` of simulated time. */
    observe(everyFs: number, fn: (msg: { reset?: boolean; list: Array<Record<string, number>> }) => void): void;
    unobserve(): void;
    on(event: 'ready', fn: () => void): () => void;
    on(event: 'layout', fn: (layout: { width: number; height: number; scale: number; heightPx: number }) => void): () => void;
    on(event: 'stats', fn: (stats: MountStats) => void): () => void;
    on(event: 'error' | 'warning', fn: (message: string) => void): () => void;
    /** Moves the probe to (x, y) in CSS px of the canvas; null removes it. */
    probe(x: number | null, y?: number): void;
    pause(): void;
    resume(): void;
    rebuild(options?: { options?: object; renderer?: object }): void;
    /** Restyles the running scene without restarting it: `data` replaces the renderer data, and is kept for later rebuilds. */
    setLook(data: object): void;
    destroy(): void;
}

export function mount(canvas: HTMLCanvasElement, options: MountOptions): MountHandle;
/** The 'lattice' scene's createScene, for a scene module that registers its own lattice styles in the worker. */
export function createLatticeScene(options: object, view: MountView): Promise<MountScene>;
