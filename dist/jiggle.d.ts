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

export interface Constraint {
    apply(store: ParticleStore, sim: Simulation): void;
    onRemove?(index: number, last: number, store: ParticleStore): void;
    onResize?(sx: number, sy: number): void;
}

export class Simulation {
    width: number;
    height: number;
    dt: number;
    maxSpeed: number;
    zeroCOMVelocity: boolean;
    store: ParticleStore;
    forces: object[];
    constraints: Constraint[];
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

    step(context?: object): void;
    resize(width: number, height: number): void;
    addForce(force: object): this;
    removeForce(force: object): this;
    addConstraint(constraint: Constraint): this;
    removeConstraint(constraint: Constraint): this;
    addParticle(descriptor: ParticleDescriptor): this;
    removeParticle(index: number): this;
    rng: Rng;
    /** Two per free particle, less two when the box is periodic in x and y and nothing is fixed. */
    degreesOfFreedom(): number;
    /** The units style of energy() and temperature(); converts anything read from the store (real) to it. */
    readonly units: Units;
    /** From KE = dof kBT / 2, in the units style (K for real and metal, T* for lj). */
    temperature(): number;
    /** In amu Å²/fs², the integrator's internal units; use energy() for kcal/mol. */
    kineticEnergy(): number;
    /** Kinetic, potential (every enabled force with potentialEnergy) and total energy in the units style (kcal/mol for real). */
    energy(): { kinetic: number; potential: number; total: number };
    initVelocities(temperature: number, rng?: Rng): this;
    readonly particleCount: number;
}

export class GroupRecenter {
    indices: number[];
    constructor(options: { indices: number[] });
    apply(store: ParticleStore, sim: Simulation): void;
    onRemove(index: number, last: number, store: ParticleStore): void;
    onResize(sx: number, sy: number): void;
    offset(store: ParticleStore, sim: Simulation): number;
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
    thermostat: ThermalForce;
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
    thermostat?: 'csvr' | 'langevin';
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
    /** Electrostatics, as LAMMPS kspace_style: 'dsf' (default) the damped shifted force in the walled slab; 'ewald' or 'pppm' long range in a box periodic in x and y, with the electrodes as one conductor under a finite field (chargeMode 'potential' or 'thermo', electrodeMode 'anchored' or 'frozen'). */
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
    selfRadius?: number;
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
    thermostat: ThermalForce;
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

/** mass and q, plus the pair style's per-species coefficients (epsilon and sigma for the built-ins). */
export interface SystemSpecies { mass: number; q?: number; epsilon?: number; sigma?: number; [coefficient: string]: number | undefined }
/** Declared properties may be set per atom. */
export interface SystemAtom { species: string; x: number; y: number; vx?: number; vy?: number; [property: string]: number | string | undefined }
export type SystemFix =
    | { style: 'langevin' | 'nvt' | 'temp/berendsen'; temperature: number; damp: number }
    | { style: 'andersen'; temperature: number; nu: number }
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
    /** Species entries, `pairs` (cross terms keyed 'A-B' in either order, or 'mix'), and `bonds` and `angles` (coefficients per bond or angle type). */
    forceField: { pairs?: { [pair: string]: { [coefficient: string]: number } | 'mix' }; bonds?: SystemTermTypes; angles?: SystemTermTypes; [species: string]: SystemSpecies | { [key: string]: { [coefficient: string]: number } | 'mix' } | undefined };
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
    /** [type, i, j] with indices into the atoms array, which must then be explicit. */
    bonds?: [string, number, number][];
    /** [type, i, j, k] with j the vertex. */
    angles?: [string, number, number, number][];
    /** Weights of 1-2, 1-3 and 1-4 pairs along the bonds, as LAMMPS special_bonds; default [0, 0, 0] each. */
    special?: { lj?: [number, number, number]; coul?: [number, number, number] };
    /** Verlet list skin in the style's length; default 0. */
    neighbor?: { skin?: number };
    velocity?: { temperature: number; seed?: number };
    /** Per-atom properties (store.properties), made before the atoms are placed; explicit atoms may set them. Unitless. */
    properties?: { [name: string]: { type?: 'float' | 'int'; value?: number } };
    fixes?: SystemFix[];
    seed?: number;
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
}
export interface PairStyle {
    /** The pair command's keys (style implied) and their dimensions. */
    keys?: { [key: string]: UnitDimension | string | null };
    /** Per-species coefficients, also accepted in forceField.pairs entries. */
    species?: { [coefficient: string]: UnitDimension | string | null };
    /** Whether the style handles charges; charged species need one that does. */
    coulomb?: boolean;
    /** params: the pair input without style, in internal real units. */
    make(params: { [key: string]: unknown }, context: PairStyleContext): SystemForce | SystemForce[];
}
export interface FixStyle {
    keys?: { [key: string]: UnitDimension | string | null };
    make(params: { [key: string]: unknown }, context: { sim: Simulation; rng: Rng; style: string }): SystemForce;
}
/** Adds a pair style createSystem can use by name; a registered name throws unless replace is true. */
export function registerPairStyle(name: string, style: PairStyle, options?: { replace?: boolean }): void;
/** Adds a fix style createSystem can use by name; a registered name throws unless replace is true. */
export function registerFixStyle(name: string, style: FixStyle, options?: { replace?: boolean }): void;
export interface BondEntry { type: string; i: number; j: number; [coefficient: string]: number | string }
export interface AngleEntry { type: string; i: number; j: number; k: number; [coefficient: string]: number | string }
export interface BondStyle {
    /** The bond command's keys (style implied) and their dimensions. */
    keys?: { [key: string]: UnitDimension | string | null };
    /** Per-type coefficients, given in forceField.bonds, and their dimensions. */
    coeffs?: { [coefficient: string]: UnitDimension | string | null };
    /** bonds: every bond with its type's coefficients, in internal real units. */
    make(params: { [key: string]: unknown }, context: { sim: Simulation; types: SystemTermTypes; bonds: BondEntry[] }): SystemForce;
}
export interface AngleStyle {
    keys?: { [key: string]: UnitDimension | string | null };
    /** Per-type coefficients, given in forceField.angles. */
    coeffs?: { [coefficient: string]: UnitDimension | string | null };
    make(params: { [key: string]: unknown }, context: { sim: Simulation; types: SystemTermTypes; angles: AngleEntry[] }): SystemForce;
}
/** Adds a bond style createSystem can use by name; a registered name throws unless replace is true. */
export function registerBondStyle(name: string, style: BondStyle, options?: { replace?: boolean }): void;
/** Adds an angle style createSystem can use by name; a registered name throws unless replace is true. */
export function registerAngleStyle(name: string, style: AngleStyle, options?: { replace?: boolean }): void;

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
    /** Default 16384. */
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
    /** Default 16384. */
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
    constructor(options: { kernel: DSFKernel | EwaldKernel; exclude?: ((i: number, j: number) => boolean) | null });
    /** As LAMMPS: a special pair gets the kernel term less (1 - coul) times the bare Coulomb, and is left out only when lj (default coul) is 0 too. Removing a particle then throws. */
    setSpecial(special: SpecialPairs | null, weights: { coul: number[]; lj?: number[] }): this;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}

/** Uniform field along +x in kcal/(mol Å e), as LAMMPS fix efield; with a box periodic in x it holds a potential drop field * width across the cell. shift unwraps x per particle for the energy. */
export class FiniteFieldForce {
    constructor(options?: { field?: number; shift?: Float64Array | null; probe?: { x: number; y: number; q: number } | null });
    field: number;
    shift: Float64Array | null;
    probe: { x: number; y: number; q: number; fx?: number; fy?: number } | null;
    apply(store: ParticleStore): void;
    energy(store: ParticleStore): number;
}

export interface PackedPairForceOptions {
    /** An EwaldKernel adds the exclusion correction for pairs within a molecule; a box periodic in x needs at least 5 cells across. */
    kernel: DSFKernel | EwaldKernel;
    ljCutoff: number;
    /** Verlet list skin in Å (default 2). */
    skin?: number;
    /** Steps between evaluations of the skin-shell Coulomb pairs, as an impulse (default 1, exact). */
    shellEvery?: number;
    ljType: Int32Array;
    ljTypes: { epsilon: number; sigma: number }[];
    /** Explicit Lennard-Jones cross terms between entries of ljTypes (indices in types); other pairs mix by Lorentz-Berthelot. */
    ljPairs?: { types: [number, number]; epsilon: number; sigma: number }[];
    molId: Int32Array;
    alwaysCharged: Uint8Array;
    anchored: Uint8Array;
}

export class PackedPairForce {
    constructor(options: PackedPairForceOptions);
    rebuilds: number;
    buildMs: number;
    invalidate(): void;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): { coulomb: number; lj: number };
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

export class ThermalForce {
    temperature: number;
    gamma: number;
    isLangevin: boolean;
    constructor(options?: { temperature?: number; gamma?: number; rng?: Rng });
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

export class BerendsenForce {
    temperature: number;
    tau: number;
    isLangevin: boolean;
    enabled: boolean;
    constructor(options?: { temperature?: number; tau?: number });
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

export class AndersenForce {
    temperature: number;
    nu: number;
    isLangevin: boolean;
    enabled: boolean;
    constructor(options?: { temperature?: number; nu?: number; rng?: Rng });
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

/** Nose-Hoover chain (Martyna-Tuckerman-Klein) of `chain` variables. */
export class NoseHooverForce {
    temperature: number;
    tau: number;
    nRespa: number;
    isLangevin: boolean;
    enabled: boolean;
    /** Chain positions and velocities (1/fs). */
    eta: Float64Array;
    vEta: Float64Array;
    constructor(options?: { temperature?: number; tau?: number; chain?: number; nRespa?: number });
    /** The chain's energy in kcal/mol: kinetic + potential + energy() is conserved. */
    energy(): number;
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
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
    rebuilds: number;
    /** The largest pair cutoff in Å. */
    readonly maxCutoff: number;
    /** Scales special pairs (levels 1 to 3) by weights.lj, three numbers from 0 to 1. Removing a particle then throws. */
    setSpecial(special: SpecialPairs | null, weights: { lj: number[] }): this;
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
    constructor(count: number, bonds: [number, number][]);
    /** Throws unless w is three numbers from 0 to 1. */
    static checkWeights(where: string, w: number[]): number[];
    level(i: number, j: number): number;
}
/** Base of the bonded forces: onRemove throws, since bonded terms refer to atoms by index. */
export class BondedForce {
    onRemove(): never;
}
/** E = K (r - r0)^2. */
export class HarmonicBondForce extends BondedForce {
    constructor(options?: { bonds?: { i: number; j: number; K: number; r0: number }[] });
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}
/** LAMMPS FENE: -K R0^2/2 ln(1 - (r/R0)^2) plus WCA below 2^(1/6) sigma. */
export class FENEBondForce extends BondedForce {
    constructor(options?: { bonds?: { i: number; j: number; K: number; R0: number; epsilon: number; sigma: number }[] });
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): number;
}
/** E = K (theta - theta0)^2 with theta0 in radians and j the vertex. */
export class HarmonicAngleForce extends BondedForce {
    constructor(options?: { angles?: { i: number; j: number; k: number; K: number; theta0: number }[] });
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
    selfRadius?: number;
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
    field: FiniteFieldForce | null;
    /** Switches to mode 'charge' with left charge Q; throws under a finite field. */
    setCharge(Q: number): void;
    /** Self energy of the electrode charges, less sum q V in mode 'potential' without a field, kcal/mol. */
    energy(store: ParticleStore): number;
    /** Marks the charges stale; they are re-solved at the next apply. */
    invalidate(): void;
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
    /** Sets each missing rest length from the current distance of its pair. */
    calibrate(store: ParticleStore): void;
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

export interface CanvasRendererOptions {
    dotColor?: string;
    lineColor?: string;
    mouseColor?: string;
    linkDist?: number;
    mouseLinkDist?: number;
    scale?: number;
    dpr?: number;
    colorMap?: Record<string, string>;
    boxColor?: string | null;
    viewX?: number;
    viewY?: number;
    linksEnabled?: boolean;
    mouseLinksEnabled?: boolean;
    drawParticle?: ((ctx: CanvasRenderingContext2D, p: { x: number; y: number; vx: number; vy: number; radius: number; species: string }) => void) | null;
    drawLink?: ((ctx: CanvasRenderingContext2D, pi: { x: number; y: number; radius: number; species: string }, pj: { x: number; y: number; radius: number; species: string }, alpha: number) => void) | null;
    drawMouseLink?: ((ctx: CanvasRenderingContext2D, p: { x: number; y: number; radius: number; species: string }, mouse: { x: number; y: number }, alpha: number) => void) | null;
    drawMouseNode?: ((ctx: CanvasRenderingContext2D, mouse: { x: number; y: number }) => void) | null;
}

export class CanvasRenderer {
    canvas: HTMLCanvasElement;
    ctx: CanvasRenderingContext2D;
    scale: number;
    dpr: number;
    viewX: number;
    viewY: number;
    linksEnabled: boolean;
    mouseLinksEnabled: boolean;
    constructor(canvas: HTMLCanvasElement, options?: CanvasRendererOptions);
    render(store: ParticleStore, mouse?: { x: number | null; y: number | null }, sim?: Simulation | null): void;
}

export interface WaterSlabProfile { x: number[]; value: number[] }

export interface WaterSlabTheme {
    bg: string; line: string; water: string; h: string; Na: string; Cl: string; Au: string;
    probe: string; chargePos: string; chargeNeg: string; guide: string; waterLine: string;
    /** Profile line colours; unset, the atoms' fill colours. */
    NaLine?: string; ClLine?: string;
}

export interface WaterSlabSizes {
    line: number; lineGlyph: number; oScale: number; clScale: number; hRadius: number; waterAlpha: number; cursorScale: number;
    haloScale: number; profileAlpha: number; pad: number; dash: number; guideLine: number; profWater: number; profIon: number;
    /** Offset of a hard shadow in the outline colour, in CSS px; 0 draws none. */
    shadow: number;
    /** Amplitude of a hand-drawn jitter on the outlines, in CSS px; 0 draws circles. */
    wobble: number;
    /** Spacing of 45 degree hatching over the gold, in CSS px; 0 draws none. */
    hatch: number;
    /** px/Å at which line, lineGlyph, shadow, wobble and hatch hold; they then follow the drawing scale (lines at least 1 px, hatch spacing at least 2 px). 0 keeps them fixed. */
    referenceScale: number;
}

export const WATER_SLAB_THEME: WaterSlabTheme;
export const WATER_SLAB_SIZES: WaterSlabSizes;

type Context2D = CanvasRenderingContext2D | OffscreenCanvasRenderingContext2D;

export interface WaterSlabRendererOptions {
    theme?: Partial<WaterSlabTheme>;
    sizes?: Partial<WaterSlabSizes>;
    /** Device pixel ratio of the canvas backing store. */
    dpr?: number;
    /** Pixels per Å. */
    scale: number;
    /** CSS px from the left of the canvas to the box; the bands beside the box get more gold, drawn but not simulated. Default 0. */
    offsetPx?: number;
    /** A second context for the concentration profiles. */
    profiles?: Context2D | null;
    makeCanvas?: (size: number) => HTMLCanvasElement | OffscreenCanvas;
}

export interface WaterSlabRenderer {
    /** Draws the scene; `elapsedMs` (real time since the last draw) sets the halo brightness smoothing. */
    draw(options?: { elapsedMs?: number }): void;
    drawProfiles(options?: { ready?: boolean }): void;
    resize(options: { dpr?: number; scale?: number }): void;
    /** Replaces the theme and sizes (each over the defaults) and rebuilds the sprites; the next draw uses them. */
    setTheme(look: { theme?: Partial<WaterSlabTheme>; sizes?: Partial<WaterSlabSizes> }): void;
}

export function createWaterSlabRenderer(ctx: Context2D, scene: WaterSlabScene, options: WaterSlabRendererOptions): WaterSlabRenderer;

export interface LatticeTheme { bg: string; /** One colour per model value, in order. */ states: string[] }
export const LATTICE_THEME: LatticeTheme;
export interface LatticeRenderer {
    draw(options?: { elapsedMs?: number }): void;
    resize(options: { dpr?: number; scale?: number }): void;
    setTheme(look: { theme?: Partial<LatticeTheme> }): void;
}
/** Square cells for 'sq', discs otherwise; scale in px per Å. */
export function createLatticeRenderer(ctx: Context2D, mc: LatticeSimulation, options: { theme?: Partial<LatticeTheme>; dpr?: number; scale: number }): LatticeRenderer;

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
    renderer(ctx: Context2D, extras: Record<string, Context2D>, data: object): {
        draw(o?: { elapsedMs?: number }): void;
        /** Draws on the extra canvases, if any. */
        drawProfiles?(o?: { ready?: boolean }): void;
        resize?(o: { dpr?: number }): void;
        setTheme?(look: { theme?: object; sizes?: object }): void;
    };
    finite?(): boolean;
}

export interface MountOptions {
    /** 'waterSlab', 'lattice', or the URL of a module exporting createScene(options, view). */
    scene: string;
    /** Structured-cloneable options for the scene; for the water slab, createWaterSlab options plus start (URL or exported state), layout, sampleEveryFs, profileWindowFs, rampKPerPs; for 'lattice', createLattice input (sweep defaults to metropolis) plus cursor { field, radius } and staticSweeps, one step per sweep. */
    options?: object;
    /** Structured-cloneable renderer data, for the water slab { theme, sizes }, for 'lattice' { theme }. */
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
    /** Extra canvases the renderer draws into, for the water slab { profiles }. */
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
    /** Restyles the running scene without restarting it: `theme` and `sizes` replace the renderer's, and are kept for later rebuilds. */
    setTheme(look: { theme?: object; sizes?: object }): void;
    destroy(): void;
}

export function mount(canvas: HTMLCanvasElement, options: MountOptions): MountHandle;
/** The 'lattice' scene's createScene, for a scene module that registers its own lattice styles in the worker. */
export function createLatticeScene(options: object, view: MountView): Promise<MountScene>;
