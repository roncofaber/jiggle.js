import { Simulation }         from '../core/Simulation.js';
import { DSFKernel }          from '../pair/DSFKernel.js';
import { EwaldKernel }        from '../pair/EwaldKernel.js';
import { EwaldForce }         from '../kspace/EwaldForce.js';
import { PPPMForce }          from '../kspace/PPPMForce.js';
import { FiniteFieldForce }   from '../fix/FiniteFieldForce.js';
import { PeriodicBoundary }   from '../boundary/PeriodicBoundary.js';
import { PackedPairForce }    from '../pair/PackedPairForce.js';
import { ConstantPotential }  from '../fix/ConstantPotential.js';
import { LangevinThermostat } from '../thermostat/LangevinThermostat.js';
import { CSVRThermostat }     from '../thermostat/CSVRThermostat.js';
import { RegionalCSVRThermostat } from '../thermostat/RegionalCSVRThermostat.js';
import { NoseHooverChainThermostat } from '../thermostat/NoseHooverChainThermostat.js';
import { Thermostat }         from '../thermostat/Thermostat.js';
import { RigidBodySet }       from '../integrate/RigidBodySet.js';
import { KinematicSite }      from '../fix/KinematicSite.js';
import { SlabBoundary }       from '../boundary/SlabBoundary.js';
import { RollingProfile }     from '../compute/RollingProfile.js';
import { TIP3P, WATER_SLAB_FF } from './forcefields.js';
import { KB, FORCE_CONV }     from '../utils/units.js';
import { createRng }          from '../utils/random.js';
import { yAveragedKernel, potentialProfile as convolve } from '../compute/potential.js';
import { longRangeProfile }   from '../compute/potentialLongRange.js';
import { positive, nonNegative, positiveInt0, positiveInt, finite, oneOf } from '../utils/validate.js';
import { relaxGoldSlab }      from './gold.js';
import { validateStart, cropStart, exportStart } from './waterSlabState.js';
import {
    checkElectrodeOptions, resolveSlabForceField, addElectrodes, fluidSlots, electrodeModes, electrodeCharges,
} from './slab.js';

const WATER_SLAB_OPTIONS = [
    'width', 'height', 'dt', 'temperature', 'thermostat', 'tau', 'gamma', 'ionGamma', 'maxSpeed', 'waterDensity', 'pairsPerWater',
    'forceField', 'coulomb', 'accuracy', 'pppmOrder', 'pppmMesh', 'coulombCutoff', 'coulombAlpha', 'ljCutoff', 'skin', 'shellEvery',
    'thermostatEvery', 'auLayers', 'latticeA', 'electrodeMode', 'charge', 'chargeMode', 'potential', 'electrodeCharge', 'thermoTau',
    'cpmEvery', 'cpmSites', 'cpmInvertEvery', 'ionBin', 'waterBin', 'window', 'selfRadius', 'cursorSigma', 'cursorEpsilon',
    'cursorCharge', 'cursorCutoff', 'cursorGrowSteps', 'start', 'healSteps', 'seed', 'region',
];
const THERMOSTATS = ['csvr', 'langevin', 'csvr/regional', 'nose-hoover'];
const LJ_INDEX = { Au: 0, Na: 1, Cl: 2, O: 3 };
const FF_FIELDS = { Au: ['epsilon', 'sigma', 'mass'], Na: ['epsilon', 'sigma', 'mass', 'q'], Cl: ['epsilon', 'sigma', 'mass', 'q'], water: ['qO', 'epsilon', 'sigma'] };

// The scene's force field: WATER_SLAB_FF with whole entries replaced by those given and pairs merged key by key, checked.
function resolveForceField(given) {
    const ff = resolveSlabForceField(WATER_SLAB_FF, given, { fields: FF_FIELDS, pairSpecies: Object.keys(LJ_INDEX) });
    // The liquid is kept neutral by matching ion counts.
    if (ff.Cl.q !== -ff.Na.q) throw new RangeError('forceField Cl.q must be -Na.q');
    return ff;
}

const PROFILE_INSET = 1.5; // Å from each electrode surface

export function createWaterSlab({
    width, height,
    dt = 2.0, temperature = 300, thermostat: thermostatKind = 'csvr', tau = 100, gamma = 0.005, ionGamma = 0.01, maxSpeed = 0.05,
    waterDensity = 0.08, pairsPerWater = 1 / 22,
    forceField: givenForceField,
    coulomb: coulombKind = 'dsf', accuracy = 1e-5, pppmOrder = 5, pppmMesh = null,
    coulombCutoff = 6, coulombAlpha = 0.2, ljCutoff = 6, skin = 2.5, shellEvery = 2, thermostatEvery = 6,
    auLayers = 3, latticeA = null,
    electrodeMode = 'anchored', charge = 0.5,
    chargeMode = 'potential', potential = 0, electrodeCharge = 0, thermoTau = 100, cpmEvery = 1, cpmSites = 'surface', cpmInvertEvery = 0,
    ionBin = 1.0, waterBin = 0.5, window = 900,
    selfRadius = 1.0,
    cursorSigma = 4.0, cursorEpsilon = 3.0, cursorCharge = 1, cursorCutoff = 8, cursorGrowSteps = 40,
    start = null, healSteps = null, seed, region = 20,
    ...rest
} = {}) {
    for (const k of ['ionScale', 'waterScale', 'ionMassScale', 'auIon']) {
        if (k in rest) throw new RangeError(`${k} was removed: set charges, masses and cross terms in forceField`);
    }
    for (const k of Object.keys(rest)) throw new RangeError(`createWaterSlab: unknown option '${k}'; accepted: ${WATER_SLAB_OPTIONS.join(', ')}`);
    const ff = resolveForceField(givenForceField);
    const LJ_TYPES = [ff.Au, ff.Na, ff.Cl, { epsilon: ff.water.epsilon, sigma: ff.water.sigma }];
    const charges = { Na: ff.Na.q, Cl: ff.Cl.q, O: ff.water.qO };
    const rng = createRng(seed);
    for (const [name, v] of Object.entries({ width, height, dt, coulombCutoff, ljCutoff, maxSpeed, cursorSigma, cursorCutoff })) positive(name, v);
    positiveInt('auLayers', auLayers);
    if (latticeA === null) latticeA = relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, gold: ff.Au }).spacing;
    positive('latticeA', latticeA);
    for (const [name, v] of Object.entries({ coulombAlpha, temperature, cursorEpsilon, gamma, ionGamma, waterDensity, pairsPerWater, skin })) nonNegative(name, v);
    for (const [name, v] of Object.entries({ shellEvery, thermostatEvery })) positiveInt(name, v);
    const custom = thermostatKind instanceof Thermostat || (Array.isArray(thermostatKind) && thermostatKind.length && thermostatKind.every(t => t instanceof Thermostat));
    if (!custom) oneOf('thermostat', thermostatKind, THERMOSTATS);
    positive('region', region);
    positive('tau', tau);
    checkElectrodeOptions({ auLayers, electrodeMode, charge, chargeMode, chargeModes: ['uniform', 'potential', 'charge', 'thermo'], potential, cpmEvery, cpmSites });
    oneOf('coulomb solver', coulombKind, ['dsf', 'ewald', 'pppm']);
    const longRange = coulombKind !== 'dsf';
    if (longRange && !['potential', 'thermo'].includes(chargeMode)) throw new RangeError("a long-range coulomb needs chargeMode 'potential' or 'thermo' (the voltage is a finite field)");
    finite('electrodeCharge', electrodeCharge);
    positive('thermoTau', thermoTau);
    finite('cursorCharge', cursorCharge);
    positiveInt0('cursorGrowSteps', cursorGrowSteps);
    if (healSteps !== null) nonNegative('healSteps', healSteps);
    const ljPairs = Object.entries(ff.pairs ?? {}).map(([key, p]) => {
        const [a, b] = key.split('-');
        return { types: [LJ_INDEX[a], LJ_INDEX[b]], epsilon: p.epsilon, sigma: p.sigma };
    });
    const pairSigma = (a, b) => ljPairs.find(p => (p.types[0] === a && p.types[1] === b) || (p.types[0] === b && p.types[1] === a))?.sigma
        ?? 0.5 * (LJ_TYPES[a].sigma + LJ_TYPES[b].sigma);
    if (start) validateStart(start, { width, height, latticeA, auLayers, charges, forceField: ff });
    if (height < 3 * (Math.max(coulombCutoff, ljCutoff) + skin)) {
        throw new RangeError('height must be at least 3 times (largest cutoff + skin)');
    }

    const nRows = Math.max(3, Math.round(height / latticeA));
    const ySp = height / nRows;
    // The two electrodes are halves of one slab of 2 * auLayers layers that continues through the
    // x boundary, in ABAB stacking, so the back layers face each other across the relaxed central gap.
    const { gaps } = relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, spacing: ySp, gold: ff.Au });
    const layerX = [gaps[auLayers - 1] / 2];
    for (let k = 0; k < auLayers - 1; k++) layerX.push(layerX[k] + gaps[auLayers + k]);
    const surfGap = gaps[2 * auLayers - 2];
    const surfXL = layerX[auLayers - 1], surfXR = width - surfXL;
    if (surfXR - surfXL - 5.2 <= 0) throw new RangeError('Electrode geometry leaves no positive fluid extent');

    // Long range: the box is periodic in x as well, the gold halves meet through the x boundary, and the voltage is a
    // uniform field across the cell (finite-field method).
    const sim = new Simulation({ count: 0, width, height, boundary: longRange ? new PeriodicBoundary() : new SlabBoundary(), dt, maxSpeed, rng });
    const store = sim.store;
    const { electrodes, surfL, surfR, backL, backR } = addElectrodes(store, {
        auLayers, nRows, ySp, gold: ff.Au, charge: 0,
        layerX: (layer, side) => side === 'left' ? layerX[layer] : width - layerX[layer],
        staggered: (layer, side) => (layer + (side === 'right' ? 1 : 0)) % 2 === 1,
    });
    const nAu = store.count;

    let waterPos, ionList;
    if (start) {
        const gold = [];
        for (let i = 0; i < nAu; i++) gold.push({ x: store.x[i], y: store.y[i] });
        ({ waterPos, ionList } = cropStart(start, { width, height, xMin: surfXL, xMax: surfXR, gold, pairSigma, ljIndex: LJ_INDEX }));
    } else {
        waterPos = [];
        ionList = [];
        for (const slot of fluidSlots({ xMin: surfXL + 2.6, xMax: surfXR - 2.6, height, waterDensity, pairsPerWater, rng })) {
            (slot.kind === 'W' ? waterPos : ionList).push(slot);
        }
    }
    const nW = waterPos.length;
    for (const { kind, x: ix, y: iy } of ionList) {
        store.add({
            x: ix, y: iy, mass: ff[kind].mass, species: kind, radius: ff[kind].sigma / 2,
            charge: ff[kind].q, fixed: false,
        });
    }
    const nIon = store.count - nAu;
    const cur = store.add({
        x: 0, y: 0, mass: 1, species: 'P', radius: cursorSigma / 2,
        charge: 0, fixed: true,
    });
    const nPoint = store.count;

    const { rOH, angle, mO, mH } = TIP3P;
    const qO = ff.water.qO, qH = -qO / 2;
    const M = mO + 2 * mH;
    const hx = rOH * Math.cos(angle / 2), hy = rOH * Math.sin(angle / 2);
    const com = 2 * mH * hx / M;
    const offX = Float64Array.of(-com, hx - com, hx - com), offY = Float64Array.of(0, hy, -hy);
    const Iz = mO * com * com + 2 * mH * ((hx - com) ** 2 + hy * hy);

    const oIndex = new Int32Array(nW), hIndex = new Int32Array(2 * nW);
    for (let b = 0; b < nW; b++) {
        oIndex[b] = store.add({ x: 0, y: 0, mass: mO, species: 'O', radius: ff.water.sigma / 2, charge: qO, fixed: true });
    }
    for (let b = 0; b < nW; b++) {
        for (let k = 0; k < 2; k++) {
            hIndex[2 * b + k] = store.add({ x: 0, y: 0, mass: mH, species: 'H', radius: 0.5, charge: qH, fixed: true });
        }
    }
    const total = store.count;
    const molId = new Int32Array(total).fill(-1);
    for (let b = 0; b < nW; b++) molId[oIndex[b]] = molId[hIndex[2 * b]] = molId[hIndex[2 * b + 1]] = b;
    const ljType = new Int32Array(total).fill(-1);
    for (let i = 0; i < total; i++) ljType[i] = LJ_INDEX[store.species[i]] ?? -1;
    const alwaysCharged = new Uint8Array(total);
    for (let i = 0; i < nAu; i++) alwaysCharged[i] = 1;
    const anchored = new Uint8Array(total);

    const water = new RigidBodySet({
        template: [
            { species: 'O', mass: mO, charge: qO, radius: ff.water.sigma / 2, dx: offX[0], dy: offY[0] },
            { species: 'H', mass: mH, charge: qH, radius: 0.5, dx: offX[1], dy: offY[1] },
            { species: 'H', mass: mH, charge: qH, radius: 0.5, dx: offX[2], dy: offY[2] },
        ],
        mass: M, inertia: Iz, maxOmega: 0.3,
    });
    waterPos.forEach((p, b) => water.add(store, { x: p.x, y: p.y, theta: p.theta ?? rng.random() * 2 * Math.PI }, [oIndex[b], hIndex[2 * b], hIndex[2 * b + 1]]));
    sim.addRigidBodies(water);
    const body = {
        count: nW, mass: M, inertia: Iz, o: oIndex, h: hIndex,
        x: water.x.subarray(0, nW), y: water.y.subarray(0, nW), theta: water.theta.subarray(0, nW),
        vx: water.vx.subarray(0, nW), vy: water.vy.subarray(0, nW), omega: water.omega.subarray(0, nW),
    };

    if (cursorCutoff > height / 2) throw new RangeError('cursorCutoff must not exceed height / 2');
    for (const t of LJ_TYPES) {
        if (0.5 * (t.sigma + cursorSigma) * 2 ** (1 / 6) >= cursorCutoff) throw new RangeError('cursorSigma puts the repulsive core beyond cursorCutoff');
    }
    const coulomb = longRange ? new EwaldKernel({ cutoff: coulombCutoff, accuracy }) : new DSFKernel({ cutoff: coulombCutoff, alpha: coulombAlpha });
    const cursorKernel = longRange ? new EwaldKernel({ cutoff: cursorCutoff, alpha: coulomb.alpha }) : new DSFKernel({ cutoff: cursorCutoff });
    coulomb.probeKernel = cursorKernel;
    const kspace = !longRange ? null : coulombKind === 'ewald'
        ? new EwaldForce({ kernel: coulomb, accuracy })
        : new PPPMForce({ kernel: coulomb, accuracy, order: pppmOrder, mesh: pppmMesh });
    // The left gold half sits one box width on (image flag 1), so the field's sawtooth lies inside the gold; image
    // flags then keep every charge's x unwrapped and the field energy continuous.
    if (longRange) for (const i of electrodes.left) store.imageX[i] = 1;
    const field = longRange ? new FiniteFieldForce() : null;
    const pairs = new PackedPairForce({
        kernel: coulomb, ljCutoff, skin, shellEvery, ljType, ljTypes: LJ_TYPES, ljPairs, molId, alwaysCharged, anchored,
    });
    const meanX = list => list.reduce((t, i) => t + store.x[i], 0) / list.length;
    const cpm = chargeMode !== 'uniform'
        ? new ConstantPotential({
            coulomb, left: electrodes.left, right: electrodes.right, potential, every: cpmEvery, sites: cpmSites, selfRadius, invertEvery: cpmInvertEvery,
            mode: chargeMode, charge: electrodeCharge, temperature, thermoTau, rng, kspace, field,
            planeLeft: surfXL - surfGap / 2 - meanX(electrodes.left),
            planeRight: surfXR + surfGap / 2 - meanX(electrodes.right),
        })
        : null;

    const profiles = {
        ions: new RollingProfile({
            width, bin: ionBin, window, groups: ['Na', 'Cl'],
            classify: (s, i) => s.species[i] === 'Na' || s.species[i] === 'Cl' ? s.species[i] : null,
        }),
        water: new RollingProfile({
            width, bin: waterBin, window, groups: ['W'],
            classify: (s, i) => s.species[i] === 'O' ? 'W' : null,
        }),
        charge: new RollingProfile({
            width, bin: waterBin, window, groups: ['q'],
            classify: (s, i) => (i === cur ? null : 'q'), weight: (s, i) => s.charge[i],
        }),
    };
    const chargeSamples = new Float64Array(window), fieldSamples = new Float64Array(window);
    let chargeSampled = 0, potentialTable = null;

    const ionSlots = Int32Array.from({ length: nIon }, (_, k) => nAu + k);
    const ionsOf = sp => ionSlots.filter(i => store.species[i] === sp);
    const gold = Int32Array.from([...electrodes.left, ...electrodes.right]);
    const indices = { Au: gold, Na: ionsOf('Na'), Cl: ionsOf('Cl'), O: oIndex, H: hIndex };
    const stats = sim.stats;
    // The ledger's heat is the energy the thermostats put in, its work the energy the moving cursor put in, and its
    // epoch counts discrete external changes (settings, cursor on, off or growing, relax), across which the conserved
    // energy jumps.
    const bump = () => sim.ledger.bump();
    const { x, y, vx, vy, mass, fixed } = store;

    const modes = electrodeModes({ sim, store, electrodes, back: [...backL, ...backR], anchored });
    const setElectrodeMode = mode => {
        bump();
        // Under long range the two halves are one slab joined through the x boundary; recentering each would fold gold across it.
        if (longRange && mode === 'recenter') throw new RangeError("electrodeMode 'recenter' is not available with a long-range coulomb; use 'anchored' or 'frozen'");
        modes.set(mode);
        pairs.invalidate();
    };

    // The cursor is a kinematic site; under long range it is also a charge the k-space solver and the field see
    // (its probe), whose push from them is taken off the cursor's own force.
    const site = new KinematicSite({
        index: cur, cutoff: cursorCutoff, sigma: cursorSigma, epsilon: cursorEpsilon, types: LJ_TYPES, ljType, kernel: cursorKernel,
        charge: cursorCharge, growSteps: cursorGrowSteps, minR2: 3,
        onActivate: s => { coulomb.probe = s.probe; if (field) field.probe = s.probe; cpm?.invalidate(); },
        onDeactivate: () => { coulomb.probe = null; if (field) field.probe = null; cpm?.invalidate(); },
    });
    if (kspace) site.extraForce = site.probe;

    // Forces in the order the water slab has always applied them, then setBias's function
    if (cpm) sim.addForce(cpm);
    sim.addForce(pairs);
    if (kspace) sim.addForce(kspace).addForce(field);
    sim.addForce(site);
    let bias = null;
    sim.hooks.postForce.push(() => { if (bias) bias(store, sim); });

    const fluid = [...ionSlots, ...oIndex];
    sim.addGroup('gold', gold);
    sim.addGroup('fluid', fluid);
    sim.addGroup('waters', oIndex);
    sim.addGroup('ionsAndGold', [...gold, ...ionSlots]);
    const scope = { temperature, every: thermostatEvery, rng };
    const thermostats = custom ? [thermostatKind].flat() : {
        csvr: () => [new CSVRThermostat({ ...scope, tau, group: 'gold' }), new CSVRThermostat({ ...scope, tau, group: 'fluid' })],
        langevin: () => [new LangevinThermostat({ ...scope, gamma, group: 'waters' }), new LangevinThermostat({ ...scope, gamma: ionGamma, group: 'ionsAndGold' })],
        'csvr/regional': () => [new RegionalCSVRThermostat({ ...scope, tau, region })],
        'nose-hoover': () => [new NoseHooverChainThermostat({ ...scope, tau })],
    }[thermostatKind]();
    for (const t of thermostats) sim.addThermostat(t);

    const { setCharge, setPotential, setElectrodeCharge, setCpmSites } = electrodeCharges({ sim, store, cpm, surfL, surfR, onChange: bump });
    let currentTemperature = temperature;
    const setTemperature = T => {
        if (!Number.isFinite(T) || T < 0) throw new RangeError('temperature must be finite and non-negative');
        currentTemperature = T;
        for (const t of sim.thermostats) t.temperature = T;
        if (cpm) cpm.temperature = T;
    };
    const setCursorCharge = q => {
        if (!Number.isFinite(q)) throw new RangeError('cursor charge must be finite');
        site.setCharge(q);
        if (cpm) cpm.invalidate();
    };
    const setProbe = (p, steps = 1) => {
        if (p !== null && p !== undefined) {
            for (const k of ['x', 'y']) if (!Number.isFinite(p[k])) throw new RangeError(`probe ${k} must be finite`);
            positiveInt('steps', steps);
        }
        site.setTarget(p, steps);
    };

    // Pair energy, the electrode self and potentiostat terms, and the cursor's interaction with every site.
    const potentialEnergy = () => {
        const e = pairs.potentialEnergy(store, sim);
        let u = e.coulomb + e.lj + (cpm ? cpm.potentialEnergy(store) : 0) + site.potentialEnergy(store, sim);
        if (kspace) {
            const k = kspace.potentialEnergy(store, sim);
            u += k.reciprocal + k.self + k.background + field.potentialEnergy(store, sim);
        }
        return u;
    };

    // Free atoms in index order, then each water's vx, vy and omega; no centre-of-mass correction
    const initVelocities = () => {
        sim.refresh();
        const kBT = KB * currentTemperature * FORCE_CONV;
        for (const set of sim.sets) set.initVelocities(kBT, rng);
    };

    setElectrodeMode(electrodeMode);
    if (!cpm) setCharge(charge);
    initVelocities();
    water.afterDrift(sim);
    if (cpm) cpm.update(store, sim);
    sim.computeForces();
    water.afterKick(sim);

    // Relaxes with a strong Langevin thermostat on everything, a short step and tight speed caps, restoring the
    // thermostats, step, caps and clock afterwards.
    const relax = (steps = 3000) => {
        bump();
        const saved = { thermostats: sim.thermostats, dt: sim.dt, maxSpeed: sim.maxSpeed, maxOmega: water.maxOmega, timeFs: sim.timeFs };
        const strong = new LangevinThermostat({ temperature: currentTemperature, gamma: 0.1, every: thermostatEvery, rng });
        sim.thermostats = [strong];
        sim.dt = 0.5;
        sim.maxSpeed = 0.02;
        water.maxOmega = 0.1;
        try {
            for (let k = 0; k < steps; k++) sim.step();
        } finally {
            sim.thermostats = saved.thermostats;
            sim.ledger.retire(strong);
            sim.dt = saved.dt;
            sim.maxSpeed = saved.maxSpeed;
            water.maxOmega = saved.maxOmega;
            sim.timeFs = saved.timeFs;
        }
        stats.speedCaps = stats.omegaCaps = stats.bodyResets = 0;
    };

    const step = () => sim.step();

    if (start) {
        const cropped = width < start.width || height < start.height;
        const steps = healSteps ?? (cropped ? 500 : 0);
        if (steps > 0) {
            relax(steps);
            initVelocities();
            water.afterKick(sim);
        }
    }

    function kinetic() {
        let gold = 0, ions = 0, trans = 0, rot = 0, nGold = 0;
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            const e = 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
            if (i < nAu) { gold += e; nGold++; } else ions += e;
        }
        const { vx: bvx, vy: bvy, omega: om } = water;
        for (let b = 0; b < nW; b++) {
            trans += 0.5 * M * (bvx[b] * bvx[b] + bvy[b] * bvy[b]);
            rot += 0.5 * Iz * om[b] * om[b];
        }
        const c = 1 / FORCE_CONV;
        return { gold: gold * c, ions: ions * c, trans: trans * c, rot: rot * c, nGold, total: (gold + ions + trans + rot) * c };
    }

    const exportState = () => exportStart({
        width, height, latticeA, auLayers, charges, forceField: ff, electrodeMode, water: body, store, ionFrom: nAu, ionCount: nIon,
    });

    return {
        sim, store, coulomb, pairs, cpm, thermostat: sim.thermostats[0], profiles, stats, forceField: ff,
        state: {
            get thermostat() { return custom ? 'custom' : thermostatKind; },
            get gamma() { return gamma; },
            get maxOmega() { return water.maxOmega; },
            set maxOmega(v) { water.maxOmega = v; },
        },
        water: body, electrodes, cursor: {
            index: cur, sigma: cursorSigma,
            get active() { return site.active; },
            get charge() { return site.charge; },
            get x() { return x[cur]; },
            get y() { return y[cur]; },
        }, surfXL, surfXR, nAu, nIon, nWater: nW, indices,
        step, exportState, setCharge, setPotential, setElectrodeCharge, setCpmSites, setElectrodeMode, setProbe, setCursorCharge, setTemperature,
        relax,
        setBias(fn) {
            if (fn !== null && typeof fn !== 'function') throw new TypeError('setBias takes a function or null');
            bias = fn;
            bump();
        },
        sample() {
            profiles.ions.sample(store, ionSlots);
            profiles.water.sample(store, oIndex);
            profiles.charge.sample(store);
            if (cpm) {
                if (field) fieldSamples[chargeSampled % window] = field.field;
                chargeSamples[chargeSampled++ % window] = cpm.charge;
            }
        },
        // Mean profiles divided by their mean over the middle of the cell, for the x range between the electrode
        // surfaces less an inset. Each series holds one value per bin from ceil(from / bin), water and ions on their own bins.
        relativeProfiles() {
            const bulkOf = (arr, bin) => {
                const lo = Math.floor(width * 0.35 / bin), hi = Math.floor(width * 0.65 / bin);
                let a = 0;
                for (let b = lo; b < hi; b++) a += arr[b];
                return a / (hi - lo) || 1;
            };
            const from = surfXL + PROFILE_INSET, to = surfXR - PROFILE_INSET;
            const rel = (prof, group) => {
                const raw = prof.mean(group), bin = prof.bin, bulk = bulkOf(raw, bin), x = [], value = [];
                for (let b = Math.ceil(from / bin), hi = Math.floor(to / bin) - 1; b <= hi; b++) { x.push((b + 0.5) * bin); value.push(raw[b] / bulk); }
                return { x, value };
            };
            return { from, to, water: rel(profiles.water, 'W'), Na: rel(profiles.ions, 'Na'), Cl: rel(profiles.ions, 'Cl') };
        },
        // Mean electrostatic potential across x over the sampling window, averaged over y, in kcal/(mol e) per
        // charge-profile bin; it is the model's own DSF potential, so it is exact up to the binning.
        // Under a long-range solver: the real-space part convolved periodically, plus the y-averaged reciprocal part
        // (its k_y = 0 terms), minus the mean field times x, offset so the gold halves read about +dV/2 and -dV/2.
        potentialProfile() {
            potentialTable ??= yAveragedKernel(coulomb, { bin: waterBin, height });
            const q = profiles.charge.mean('q');
            const phi = convolve(q, potentialTable, { periodic: longRange });
            if (!longRange) return phi;
            const n = Math.min(chargeSampled, window);
            let E = 0;
            for (let k = 0; k < n; k++) E += fieldSamples[k];
            E = n ? E / n : field.field;
            // Gauge: bins wholly inside the gold between its back two layers (clear of the charged surface plane),
            // centred on zero between the halves.
            const [lo, hi] = auLayers > 1 ? [layerX[0], layerX[1]] : [0, surfXL];
            return longRangeProfile(phi, q, { kernel: coulomb, field: E, width, height, bin: waterBin, lo, hi });
        },
        // Differential capacitance var(Q)/kT of the left electrode over the sampling window, in e^2/(kcal/mol),
        // the units of cpm.vacuumCapacitance; null where the charge does not fluctuate at fixed potential.
        capacitance() {
            if (!cpm || !['potential', 'thermo'].includes(cpm.mode) || chargeSampled < 2) return null;
            const n = Math.min(chargeSampled, window);
            let mean = 0, sq = 0;
            for (let k = 0; k < n; k++) mean += chargeSamples[k];
            mean /= n;
            for (let k = 0; k < n; k++) sq += (chargeSamples[k] - mean) ** 2;
            return sq / n / (KB * currentTemperature);
        },
        kinetic,
        temperatures() {
            const k = kinetic();
            return {
                waterTrans: k.trans / (nW * KB), waterRot: k.rot / (0.5 * nW * KB),
                ions: k.ions / (nIon * KB), gold: k.nGold ? k.gold / (k.nGold * KB) : 0,
            };
        },
        potentialEnergy,
        // The conserved energy is kinetic + potential - heat - work; it is defined for the 'uniform', 'potential' and
        // 'charge' modes with charges solved every step, and excludes setBias forces.
        energy() {
            const k = kinetic().total, u = potentialEnergy(), ledger = sim.ledger;
            const heat = ledger.heat(sim.thermostats), work = ledger.work, reservoir = ledger.reservoir(sim.thermostats);
            return { kinetic: k, potential: u, heat, work, conserved: k + u - heat - work + reservoir, epoch: ledger.epoch };
        },
        get timeFs() { return sim.timeFs; },
    };
}
