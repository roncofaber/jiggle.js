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
}

export interface MorseParams {
    De: number;
    re: number;
    a: number;
}

export interface ParticleStore {
    count: number;
    x: Float32Array;
    y: Float32Array;
    vx: Float32Array;
    vy: Float32Array;
    fx: Float32Array;
    fy: Float32Array;
    radius: Float32Array;
    mass: Float32Array;
    charge: Float32Array;
    fixed: Uint8Array;
    species: string[];
    add(descriptor: ParticleDescriptor): number;
    remove(index: number): void;
    resetForces(): void;
}

export interface SimulationOptions {
    count?: number;
    width?: number;
    height?: number;
    boundary?: PeriodicBoundary | SlabBoundary | ReflectiveBoundary | AbsorbingBoundary;
    maxSpeed?: number;
    dt?: number;
}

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
    static fromMixture(groups: MixtureGroup[], options?: SimulationOptions): Simulation;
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
    temperature(): number;
    kineticEnergy(): number;
    initVelocities(temperature: number): this;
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
}

export class RollingProfile {
    bins: number;
    constructor(options: RollingProfileOptions);
    setWindow(n: number): void;
    push(hists: Record<string, Float64Array>): void;
    sample(store: ParticleStore, indices?: ArrayLike<number> | null): void;
    mean(group: string): Float64Array;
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
};

export interface ElectrodeSlabOptions {
    width: number;
    height: number;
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
    waterScale?: number;
    ionScale?: number;
    ionMassScale?: number;
    coulombCutoff?: number;
    ljCutoff?: number;
    skin?: number;
    nearRadius?: number;
    farEvery?: number;
    farScheme?: 'respa' | 'hold';
    thermostatEvery?: number;
    auLayers?: number;
    latticeA?: number;
    electrodeMode?: ElectrodeMode;
    charge?: number;
    chargeMode?: 'uniform' | 'potential';
    potential?: number;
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
    /** Explicit gold-ion Lennard-Jones terms (default AU_ION_2D); null uses Lorentz-Berthelot mixing. */
    auIon?: { Na: { epsilon: number; sigma: number }; Cl: { epsilon: number; sigma: number } } | null;
}

export interface WaterSlabState {
    version: number;
    width: number;
    height: number;
    latticeA: number;
    auLayers: number;
    waterScale: number;
    ionScale: number;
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
    coulomb: DSFKernel;
    pairs: PackedPairForce;
    cpm: ConstantPotential | null;
    thermostat: ThermalForce;
    profiles: { ions: RollingProfile; water: RollingProfile };
    stats: { bodyResets: number; speedCaps: number; omegaCaps: number };
    water: WaterBodies;
    surfXL: number;
    surfXR: number;
    electrodes: { left: number[]; right: number[] };
    nAu: number;
    nIon: number;
    nWater: number;
    step(): void;
    setCharge(q: number): void;
    setPotential(dV: number): void;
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
    potentialEnergy(): number;
    readonly timeFs: number;
}

export function createWaterSlab(options: WaterSlabOptions): WaterSlabScene;

export const AU_ION_3D: { Na: { epsilon: number; sigma: number }; Cl: { epsilon: number; sigma: number } };
export const AU_ION_2D: { Na: { epsilon: number; sigma: number }; Cl: { epsilon: number; sigma: number } };

/** Relaxed bare gold slab: row spacing (optimised when spacing is null), gaps between consecutive layers, energy per atom. */
export function relaxGoldSlab(options?: { auLayers?: number; ljCutoff?: number; spacing?: number | null }): { spacing: number; gaps: number[]; energy: number };

export interface DSFKernelOptions {
    cutoff?: number;
    alpha?: number;
    coupling?: number;
    tableSize?: number;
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

export interface PackedPairForceOptions {
    kernel: DSFKernel;
    ljCutoff: number;
    skin?: number;
    nearRadius?: number;
    farEvery?: number;
    farScheme?: 'hold' | 'respa';
    ljType: Int32Array;
    ljTypes: { epsilon: number; sigma: number }[];
    molId: Int32Array;
    alwaysCharged: Uint8Array;
    anchored: Uint8Array;
}

export class PackedPairForce {
    constructor(options: PackedPairForceOptions);
    rebuilds: number;
    buildMs: number;
    invalidate(): void;
    invalidateFar(): void;
    apply(store: ParticleStore, sim: Simulation): void;
    potentialEnergy(store: ParticleStore, sim: Simulation): { coulomb: number; lj: number };
}

export class Particle {
    constructor(descriptor: ParticleDescriptor & { mass?: number });
    x: number;
    y: number;
    vx: number;
    vy: number;
    fx: number;
    fy: number;
    radius: number;
    mass: number;
    species: string;
    resetForces(): void;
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
    constructor(options?: { temperature?: number; gamma?: number });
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
    constructor(options?: { temperature?: number; nu?: number });
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

export class NoseHooverForce {
    temperature: number;
    tau: number;
    nRespa: number;
    isLangevin: boolean;
    enabled: boolean;
    xi: number;
    constructor(options?: { temperature?: number; tau?: number; nRespa?: number });
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

export interface LJForceOptions {
    species?: Record<string, SpeciesParams>;
    cutoffMult?: number;
    cutoff?: number | null;
    minDistMult?: number;
    overrides?: Record<string, SpeciesParams>;
    skin?: number;
}

export class LJForce {
    constructor(options?: LJForceOptions);
    skin: number;
    rebuilds: number;
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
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
}

/** Caches particle indices: the electrode atoms must not be removed from the simulation. */
export class ConstantPotential {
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
    /** Marks the charges stale; they are re-solved at the next apply. */
    invalidate(): void;
    update(store: ParticleStore, sim: Simulation): void;
    apply(store: ParticleStore, sim: Simulation): void;
}

export interface MorseForceOptions {
    species?: Record<string, MorseParams>;
    cutoffMult?: number;
    overrides?: Record<string, MorseParams>;
}

export class MorseForce {
    constructor(options?: MorseForceOptions);
    apply(store: ParticleStore, sim: Simulation, context?: object): void;
}

export class MouseForce {
    x: number | null;
    y: number | null;
    dist: number;
    strength: number;
    constructor(options?: { dist?: number; strength?: number });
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

export interface SpringBond {
    a: number;
    b: number;
    restLength?: number;
}

export class SpringForce {
    bonds: SpringBond[];
    stiffness: number;
    damping: number;
    constructor(options?: { bonds?: SpringBond[]; stiffness?: number; damping?: number });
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
    applyPosition(store: ParticleStore, index: number, sim: Simulation): void;
    minImage(dx: number, dy: number, sim: Simulation): Float64Array;
}

export class SlabBoundary {
    isPeriodic: boolean;
    resets: number;
    applyPosition(store: ParticleStore, index: number, sim: Simulation): void;
    minImage(dx: number, dy: number, sim: Simulation): Float64Array;
}

export class ReflectiveBoundary {
    isPeriodic: boolean;
    applyPosition(store: ParticleStore, index: number, sim: Simulation): void;
}

export class AbsorbingBoundary {
    isPeriodic: boolean;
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

export interface WaterSlabTheme {
    bg: string; line: string; water: string; h: string; Na: string; Cl: string; Au: string;
    probe: string; chargePos: string; chargeNeg: string; guide: string; waterLine: string;
}

export interface WaterSlabSizes {
    line: number; lineGlyph: number; oScale: number; clScale: number; hRadius: number; waterAlpha: number; cursorScale: number;
    haloScale: number; profileAlpha: number; pad: number; dash: number; guideLine: number; profWater: number; profIon: number;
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
    /** A second context for the concentration profiles. */
    profiles?: Context2D | null;
    makeCanvas?: (size: number) => HTMLCanvasElement | OffscreenCanvas;
}

export interface WaterSlabRenderer {
    /** Draws the scene; `elapsedMs` (real time since the last draw) sets the halo brightness smoothing. */
    draw(options?: { elapsedMs?: number }): void;
    drawProfiles(options?: { ready?: boolean }): void;
    resize(options: { dpr?: number; scale?: number }): void;
}

export function createWaterSlabRenderer(ctx: Context2D, scene: WaterSlabScene, options: WaterSlabRendererOptions): WaterSlabRenderer;

export interface WaterSlabLayoutLimits {
    boxWidth?: number; boxHeight?: number; minScale?: number; minHeightPx?: number; maxHeightPx?: number;
}

/** Box size in Å and scale in px/Å for a canvas width: at most boxWidth wide, at least minScale px/Å, height in whole gold rows. */
export function waterSlabLayout(view: { cssWidth: number }, limits?: WaterSlabLayoutLimits, slab?: { auLayers?: number; ljCutoff?: number }):
    { width: number; height: number; scale: number; heightPx: number };

export interface MountView { cssWidth: number; cssHeight: number; dpr: number; extras: Record<string, { cssWidth: number; cssHeight: number }> }

/** What a scene module's `createScene` returns; the engine drives it one fixed step at a time. */
export interface MountScene {
    dt: number;
    readonly timeFs: number;
    layout: { width: number; height: number; scale: number; heightPx: number };
    fresh: boolean;
    warning: string | null;
    step(): void;
    afterStep(): void;
    setProbe(point: { x: number; y: number } | null, steps: number): void;
    relax(steps?: number): void;
    readout(): Record<string, number>;
    observables(): Record<string, number> & { t: number };
    calls: Record<string, (...args: any[]) => void>;
    renderer(ctx: Context2D, extras: Record<string, Context2D>, data: object): { draw(o?: { elapsedMs?: number }): void; drawProfiles(o?: { ready?: boolean }): void };
    finite?(): boolean;
}

export interface MountOptions {
    /** 'waterSlab', or the URL of a module exporting createScene(options, view). */
    scene: string;
    /** Structured-cloneable options for the scene; for the water slab, createWaterSlab options plus start (URL or exported state), layout, sampleEveryFs, profileWindowFs, rampKPerPs. */
    options?: object;
    /** Structured-cloneable renderer data, for the water slab { theme, sizes }. */
    renderer?: object;
    /** Simulated fs per real second (default 600). */
    speed?: number;
    /** Real ms of stepping per frame before the simulation slows down (default 20). */
    budgetMs?: number;
    /** 'auto' starts a worker from jiggle's own file; a function returns a Worker running 'jiggle.js/worker' (for bundled apps); false stays on the main thread. */
    worker?: 'auto' | false | (() => Worker);
    workerUrl?: string | null;
    reducedMotion?: 'auto' | boolean;
    maxDpr?: number;
    /** Mouse over the canvas moves the probe; filter returning false turns it off for that event. */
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
    destroy(): void;
}

export function mount(canvas: HTMLCanvasElement, options: MountOptions): MountHandle;
