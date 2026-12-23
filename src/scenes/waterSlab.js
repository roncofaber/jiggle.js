import { createSystem }       from '../input/createSystem.js';
import { fixStyle }           from '../input/registry.js';
import { EwaldKernel }        from '../pair/EwaldKernel.js';
import { DSFKernel }          from '../pair/DSFKernel.js';
import { EwaldForce }         from '../kspace/EwaldForce.js';
import { SlabCorrection }     from '../kspace/SlabCorrection.js';
import { PPPMForce }          from '../kspace/PPPMForce.js';
import { FiniteFieldForce }   from '../fix/FiniteFieldForce.js';
import { PackedPairForce }    from '../pair/PackedPairForce.js';
import { ConstantPotential }  from '../fix/ConstantPotential.js';
import { Thermostat }         from '../thermostat/Thermostat.js';
import { RigidBodySet }       from '../integrate/RigidBodySet.js';
import { GroupRecenter }      from '../constrain/GroupRecenter.js';
import { KinematicSite }      from '../fix/KinematicSite.js';
import { RollingProfile }     from '../compute/RollingProfile.js';
import { TIP3P, WATER_SLAB_FF } from './forcefields.js';
import { KB, FORCE_CONV }     from '../utils/units.js';
import { createRng }          from '../utils/random.js';
import { yAveragedKernel, potentialProfile as convolve } from '../compute/potential.js';
import { longRangeProfile }   from '../compute/potentialLongRange.js';
import { positive, nonNegative, positiveInt0, positiveInt, finite, oneOf, rejectUnknown } from '../utils/validate.js';
import { relaxGoldSlab }      from './gold.js';
import { validateStart, cropStart, exportStart } from './waterSlabState.js';
import {
    checkElectrodeOptions, resolveSlabForceField, addElectrodes, fluidSlots, electrodeModes, electrodeCharges,
} from './slab.js';

const WATER_SLAB_OPTIONS = [
    'width', 'height', 'dt', 'temperature', 'thermostat', 'tau', 'gamma', 'ionGamma', 'maxSpeed', 'waterDensity', 'pairsPerWater',
    'forceField', 'coulomb', 'accuracy', 'pppmOrder', 'pppmMesh', 'coulombCutoff', 'coulombAlpha', 'ljCutoff', 'skin', 'shellEvery',
    'thermostatEvery', 'auLayers', 'latticeA', 'electrodeMode', 'charge', 'chargeMode', 'potential', 'electrodeCharge', 'thermoTau',
    'cpmEvery', 'cpmSites', 'cpmInvertEvery', 'ionBin', 'waterBin', 'window', 'selfRadius', 'eta', 'vacuum', 'cursorSigma', 'cursorEpsilon',
    'cursorCharge', 'cursorCutoff', 'cursorGrowSteps', 'start', 'healSteps', 'seed', 'region',
];
const THERMOSTATS = ['csvr', 'langevin', 'csvr/regional', 'nose-hoover'];

// The thermostat fixes of a built-in kind, at temperature T.
const thermostatFixes = (kind, o, T = o.temperature) => {
    const t = { temperature: T, every: o.thermostatEvery };
    return {
        csvr: () => [{ style: 'temp/csvr', ...t, damp: o.tau, group: 'gold' }, { style: 'temp/csvr', ...t, damp: o.tau, group: 'fluid' }],
        // gamma 0 is no thermostat
        langevin: () => [[o.gamma, 'waters'], [o.ionGamma, 'ionsAndGold']].filter(([g]) => g > 0).map(([g, group]) => ({ style: 'langevin', ...t, damp: 1 / g, group })),
        'csvr/regional': () => [{ style: 'temp/csvr/regional', ...t, damp: o.tau, region: o.region }],
        'nose-hoover': () => [{ style: 'nvt', ...t, damp: o.tau }],
    }[kind]();
};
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

function resolveOptions({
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
    selfRadius = null, eta = null, vacuum = 0,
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
    nonNegative('vacuum', vacuum);
    if (vacuum && !longRange) throw new RangeError("vacuum needs a long-range coulomb: with 'dsf' the box is walled in x");
    if (vacuum && vacuum < coulombCutoff) throw new RangeError('vacuum must be at least coulombCutoff');
    if (longRange && chargeMode === 'uniform') throw new RangeError("a long-range coulomb needs chargeMode 'potential', 'thermo' or, with vacuum, 'charge'");
    if (longRange && !vacuum && chargeMode === 'charge') throw new RangeError("chargeMode 'charge' with a long-range coulomb needs vacuum, a gap that makes the electrodes two conductors");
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
    if (start) validateStart(start, { width, height, latticeA, auLayers, vacuum, charges, forceField: ff });
    if (height < 3 * (Math.max(coulombCutoff, ljCutoff) + skin)) {
        throw new RangeError('height must be at least 3 times (largest cutoff + skin)');
    }
    // Under long range the two halves are one slab joined through the x boundary; recentering each would fold gold across it.
    if (longRange && electrodeMode === 'recenter') throw new RangeError("electrodeMode 'recenter' is not available with a long-range coulomb; use 'anchored' or 'frozen'");
    if (cursorCutoff > height / 2) throw new RangeError('cursorCutoff must not exceed height / 2');
    for (const t of LJ_TYPES) {
        if (0.5 * (t.sigma + cursorSigma) * 2 ** (1 / 6) >= cursorCutoff) throw new RangeError('cursorSigma puts the repulsive core beyond cursorCutoff');
    }
    return {
        width, height, dt, temperature, thermostatKind, tau, gamma, ionGamma, maxSpeed, waterDensity, pairsPerWater, coulombKind, accuracy,
        pppmOrder, pppmMesh, coulombCutoff, coulombAlpha, ljCutoff, skin, shellEvery, thermostatEvery, auLayers, latticeA, electrodeMode,
        charge, chargeMode, potential, electrodeCharge, thermoTau, cpmEvery, cpmSites, cpmInvertEvery, ionBin, waterBin, window, selfRadius, eta, vacuum,
        cursorSigma, cursorEpsilon, cursorCharge, cursorCutoff, cursorGrowSteps, start, healSteps, seed, region,
        ff, LJ_TYPES, charges, custom, longRange, pairSigma,
    };
}

// The water slab as a createSystem input (real units), and the layout the scene layer needs: gold (left electrode then
// right, back layer first), ions, the cursor (species P), then each rigid water's O, H, H. Custom Thermostat instances
// are not part of the input; createWaterSlab adds them.
export function waterSlabInput(options) {
    const o = resolveOptions(options);
    const { width, height, auLayers, ljCutoff, ff, longRange, chargeMode, electrodeMode, start } = o;
    const rng = createRng(o.seed);
    const nRows = Math.max(3, Math.round(height / o.latticeA));
    const ySp = height / nRows;
    // The two electrodes are halves of one slab of 2 * auLayers layers that continues through the
    // x boundary, in ABAB stacking, so the back layers face each other across the relaxed central gap.
    const { gaps } = relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, spacing: ySp, gold: ff.Au });
    // With vacuum they are two electrodes, each half the gap further in.
    const layerX = [(gaps[auLayers - 1] + o.vacuum) / 2], finiteField = longRange && !o.vacuum;
    for (let k = 0; k < auLayers - 1; k++) layerX.push(layerX[k] + gaps[auLayers + k]);
    const surfGap = gaps[2 * auLayers - 2];
    const surfXL = layerX[auLayers - 1], surfXR = width - surfXL;
    if (surfXR - surfXL - 5.2 <= 0) throw new RangeError('Electrode geometry leaves no positive fluid extent');

    const atoms = [];
    const { electrodes, surfL, surfR, backL, backR } = addElectrodes({ add: a => atoms.push({ species: 'Au', x: a.x, y: a.y }) - 1 }, {
        auLayers, nRows, ySp, gold: ff.Au, charge: 0,
        layerX: (layer, side) => side === 'left' ? layerX[layer] : width - layerX[layer],
        staggered: (layer, side) => (layer + (side === 'right' ? 1 : 0)) % 2 === 1,
    });
    const nAu = atoms.length;
    // The left gold half sits one box width on (image flag 1), so the field's sawtooth lies inside the gold; image
    // flags then keep every charge's x unwrapped and the field energy continuous.
    if (finiteField) for (const i of electrodes.left) atoms[i].ix = 1;
    if (chargeMode === 'uniform') {
        for (const i of surfL) atoms[i].q = o.charge;
        for (const i of surfR) atoms[i].q = -o.charge;
    }

    let waterPos, ionList;
    if (start) {
        ({ waterPos, ionList } = cropStart(start, { width, height, xMin: surfXL, xMax: surfXR, gold: atoms.slice(), pairSigma: o.pairSigma, ljIndex: LJ_INDEX }));
    } else {
        waterPos = [];
        ionList = [];
        for (const slot of fluidSlots({ xMin: surfXL + 2.6, xMax: surfXR - 2.6, height, waterDensity: o.waterDensity, pairsPerWater: o.pairsPerWater, rng })) {
            (slot.kind === 'W' ? waterPos : ionList).push(slot);
        }
    }
    for (const { kind, x, y } of ionList) atoms.push({ species: kind, x, y });
    const nIon = atoms.length - nAu;
    const cursor = atoms.length;
    atoms.push({ species: 'P', x: 0, y: 0 });
    const nPoint = atoms.length, nW = waterPos.length;
    const molecules = waterPos.map(p => ({ template: 'water', x: p.x, y: p.y, theta: p.theta ?? rng.random() * 2 * Math.PI }));

    const ions = Int32Array.from({ length: nIon }, (_, k) => nAu + k);
    const oIndex = Int32Array.from({ length: nW }, (_, b) => nPoint + 3 * b);
    const hIndex = Int32Array.from({ length: 2 * nW }, (_, k) => nPoint + 3 * (k >> 1) + 1 + (k & 1));
    const gold = [...electrodes.left, ...electrodes.right];
    const groups = {
        gold, fluid: [...ions, ...oIndex], waters: [...oIndex], ionsAndGold: [...gold, ...ions],
        left: electrodes.left, right: electrodes.right, back: [...backL, ...backR],
    };

    const fixes = [];
    if (electrodeMode !== 'recenter') fixes.push({ style: 'freeze', group: electrodeMode === 'frozen' ? 'gold' : 'back' });
    const constraints = electrodeMode === 'recenter' ? [{ style: 'recenter', group: 'left' }, { style: 'recenter', group: 'right' }] : [];
    if (!o.custom) fixes.push(...thermostatFixes(o.thermostatKind, o));
    if (finiteField) fixes.push({ style: 'efield', field: 0 });
    const meanX = list => list.reduce((s, i) => s + atoms[i].x, 0) / list.length;
    if (chargeMode !== 'uniform') fixes.push({
        style: 'electrode/conp', left: 'left', right: 'right', potential: o.potential, mode: chargeMode, charge: o.electrodeCharge,
        sites: o.cpmSites, every: o.cpmEvery, ...(o.eta !== null ? { eta: o.eta } : {}), ...(o.selfRadius !== null ? { selfRadius: o.selfRadius } : {}), invertEvery: o.cpmInvertEvery, temperature: o.temperature, thermoTau: o.thermoTau,
        planeLeft: surfXL - surfGap / 2 - meanX(electrodes.left), planeRight: surfXR + surfGap / 2 - meanX(electrodes.right),
    });

    const { rOH, angle, mO, mH } = TIP3P, qO = ff.water.qO;
    const hx = rOH * Math.cos(angle / 2), hy = rOH * Math.sin(angle / 2);
    const lj = e => ({ epsilon: e.epsilon, sigma: e.sigma });
    const pair = { cutoff: ljCutoff, coulCutoff: o.coulombCutoff, shellEvery: o.shellEvery, clamp: Math.sqrt(3) };
    const input = {
        units: 'real', box: { width, height }, boundary: longRange ? 'p p' : 'f p', timestep: o.dt,
        ...(o.seed !== undefined && { seed: Math.floor(rng.random() * 2 ** 31) }),
        forceField: {
            Au: { mass: ff.Au.mass, ...lj(ff.Au) }, Na: { mass: ff.Na.mass, q: ff.Na.q, ...lj(ff.Na) }, Cl: { mass: ff.Cl.mass, q: ff.Cl.q, ...lj(ff.Cl) },
            O: { mass: mO, q: qO, ...lj(ff.water) }, H: { mass: mH, q: -qO / 2 }, P: { mass: 1 },
            pairs: Object.fromEntries(Object.entries(ff.pairs ?? {}).map(([k, p]) => [k, lj(p)])),
        },
        atoms, groups, fixes, constraints,
        rigid: { templates: { water: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: hx, dy: hy }, { species: 'H', dx: hx, dy: -hy }] }, molecules },
        pair: longRange ? { style: 'lj/sf/coul/long', ...pair } : { style: 'lj/sf/coul/dsf', ...pair, alpha: o.coulombAlpha },
        ...(longRange && { kspace: { style: o.coulombKind, accuracy: o.accuracy, ...(o.vacuum && { slab: true }), ...(o.coulombKind === 'pppm' && { order: o.pppmOrder, ...(o.pppmMesh !== null && { mesh: o.pppmMesh }) }) } }),
        neighbor: { skin: o.skin },
        limit: { speed: o.maxSpeed, omega: 0.3 },
    };
    const layout = {
        options: o, nAu, nIon, nWater: nW, cursor, surfXL, surfXR, layerX, electrodes, surfL, surfR, back: groups.back, ions, o: oIndex, h: hIndex,
    };
    return { input, layout };
}

export function createWaterSlab(options) {
    const { input, layout } = waterSlabInput(options);
    const {
        width, height, temperature, thermostatKind, gamma, auLayers, latticeA, longRange, electrodeMode, charge, ionBin, waterBin, window,
        cursorSigma, cursorEpsilon, cursorCharge, cursorCutoff, cursorGrowSteps, start, healSteps, thermostatEvery, ff, LJ_TYPES, charges, custom,
    } = layout.options;
    const { nAu, nIon, nWater: nW, cursor: cur, surfXL, surfXR, layerX, electrodes, surfL, surfR, o: oIndex, h: hIndex } = layout;
    const nPoint = nAu + nIon + 1;
    const sim = createSystem(input);
    const store = sim.store, rng = sim.rng, builtCharge = Float64Array.from(store.charge.subarray(0, store.count));
    const find = (...types) => sim.forces.find(f => types.some(T => f instanceof T)) ?? null;
    const pairs = find(PackedPairForce), cpm = find(ConstantPotential), kspace = find(EwaldForce, PPPMForce), field = find(FiniteFieldForce), slab = find(SlabCorrection);
    const coulomb = pairs.k;
    // Every gold atom stays in the Coulomb lists: setCharge charges the surface after the lists are built.
    for (let i = 0; i < nAu; i++) pairs.alwaysCharged[i] = 1;
    sim.refresh();
    const water = sim.sets.find(s => s instanceof RigidBodySet) ?? null;
    const M = water?.bodyMass ?? 0, Iz = water?.bodyInertia ?? 0;
    const view = k => (water ? water[k].subarray(0, nW) : new Float64Array(0));
    const body = {
        count: nW, mass: M, inertia: Iz, o: oIndex, h: hIndex,
        x: view('x'), y: view('y'), theta: view('theta'), vx: view('vx'), vy: view('vy'), omega: view('omega'),
    };

    const cursorKernel = longRange ? new EwaldKernel({ cutoff: cursorCutoff, alpha: coulomb.alpha }) : new DSFKernel({ cutoff: cursorCutoff });
    coulomb.probeKernel = cursorKernel;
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
    // The charge profile binned directly: its classify and weight closures cost five times more per sample.
    const chargeHist = { q: new Float64Array(profiles.charge.bins) };
    const sampleCharge = () => {
        const h = chargeHist.q.fill(0), { x: xs, charge: q, count } = store;
        for (let i = 0; i < count; i++) {
            const xi = xs[i];
            if (i === cur || !(xi >= 0 && xi < width)) continue;
            h[Math.floor(xi / waterBin)] += q[i];
        }
        profiles.charge.push(chargeHist);
    };
    let chargeSampled = 0, potentialTable = null;

    const ionSlots = layout.ions;
    const ionsOf = sp => ionSlots.filter(i => store.species[i] === sp);
    const gold = Int32Array.from([...electrodes.left, ...electrodes.right]);
    const indices = { Au: gold, Na: ionsOf('Na'), Cl: ionsOf('Cl'), O: oIndex, H: hIndex };
    const stats = sim.stats;
    // The ledger's heat is the energy the thermostats put in, its work the energy the moving cursor put in, and its
    // epoch counts discrete external changes (settings, cursor on, off or growing, relax), across which the conserved
    // energy jumps.
    const bump = () => sim.ledger.bump();
    const { x, y, vx, vy, mass, fixed } = store;

    const modes = electrodeModes({ sim, store, electrodes, back: layout.back, anchored: pairs.anchored, constraints: sim.constraints.filter(c => c instanceof GroupRecenter) });
    const setElectrodeMode = mode => {
        bump();
        if (longRange && mode === 'recenter') throw new RangeError("electrodeMode 'recenter' is not available with a long-range coulomb; use 'anchored' or 'frozen'");
        modes.set(mode);
        pairs.invalidate();
    };

    // The cursor is a kinematic site; under long range it is also a charge the k-space solver and the field see
    // (its probe), whose push from them is taken off the cursor's own force.
    const site = new KinematicSite({
        index: cur, cutoff: cursorCutoff, sigma: cursorSigma, epsilon: cursorEpsilon, types: LJ_TYPES, ljType: pairs.ljType, kernel: cursorKernel,
        charge: cursorCharge, growSteps: cursorGrowSteps, minR2: 3,
        onActivate: s => { coulomb.probe = s.probe; if (field) field.probe = s.probe; cpm?.invalidate(); },
        onDeactivate: () => { coulomb.probe = null; if (field) field.probe = null; cpm?.invalidate(); },
    });
    if (kspace) site.extraForce = site.probe;

    // After the input's forces (electrodes, pairs, k-space, field), then setBias's function
    sim.addForce(site);
    let bias = null;
    sim.hooks.postForce.push(() => { if (bias) bias(store, sim); });

    if (custom) for (const t of [thermostatKind].flat()) sim.addThermostat(t);

    const { setCharge, setPotential, setElectrodeCharge, setCpmSites } = electrodeCharges({ sim, store, cpm, surfL, surfR, onChange: bump });
    let currentTemperature = temperature, kind = custom ? 'custom' : thermostatKind, chargeScale = 1, ionChargeScale = 1;
    // tau, gamma and ionGamma given here are kept for later kinds.
    const times = { tau: layout.options.tau, gamma: layout.options.gamma, ionGamma: layout.options.ionGamma };
    const setThermostat = (next, given = {}) => {
        oneOf('thermostat', next, THERMOSTATS);
        rejectUnknown('setThermostat', given, Object.keys(times));
        if (given.tau !== undefined) positive('tau', given.tau);
        for (const name of ['gamma', 'ionGamma']) if (given[name] !== undefined) nonNegative(name, given[name]);
        Object.assign(times, given);
        for (const t of [...sim.thermostats]) sim.removeThermostat(t);
        for (const { style, ...params } of thermostatFixes(next, { ...layout.options, ...times }, currentTemperature)) {
            sim.addThermostat(fixStyle(style).make(params, { sim, rng, style }));
        }
        kind = next;
        bump();
    };
    // 'uniform' stops the constant-potential solve and uncharges the gold; the scene's own constant-potential mode solves
    // again at the next force pass.
    const setChargeMode = mode => {
        if (mode === 'uniform') {
            if (cpm) cpm.enabled = false;
            store.charge.fill(0, 0, nAu);
        } else {
            if (!cpm) throw new RangeError(`setChargeMode('${mode}') needs a scene built with constant potential, not chargeMode 'uniform'`);
            if (mode !== cpm.mode) throw new RangeError(`setChargeMode: the scene's constant potential runs in mode '${cpm.mode}', not '${mode}'`);
            cpm.enabled = true;
            cpm.invalidate();
        }
        bump();
    };
    // Water charges (and with ions, the ion charges) at k times their values at build; gold and the cursor are unchanged.
    const setChargeScale = (k, { ions = false } = {}) => {
        if (!Number.isFinite(k) || k < 0) throw new RangeError('charge scale must be finite and non-negative');
        const q = store.charge;
        for (const i of oIndex) q[i] = k * builtCharge[i];
        for (const i of hIndex) q[i] = k * builtCharge[i];
        const s = ions ? k : 1;
        for (let i = nAu; i < nAu + nIon; i++) q[i] = s * builtCharge[i];
        chargeScale = k;
        ionChargeScale = s;
        pairs.invalidate();
        cpm?.invalidate();
        bump();
    };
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
        let u = e.coulomb + e.lj + (cpm ? cpm.potentialEnergy(store, sim) : 0) + site.potentialEnergy(store, sim);
        if (kspace) {
            const k = kspace.potentialEnergy(store, sim);
            u += k.reciprocal + k.self + k.background + (field ? field.potentialEnergy(store, sim) : 0) + (slab ? slab.potentialEnergy(store, sim) : 0);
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
    water?.afterDrift(sim);
    if (cpm) cpm.update(store, sim);
    sim.computeForces();
    water?.afterKick(sim);

    // Relaxes with a strong Langevin thermostat on everything, a short step and tight speed caps, restoring the
    // thermostats, step, caps and clock afterwards.
    const relax = (steps = 3000) => { sim.relax({ steps, temperature: currentTemperature, every: thermostatEvery }); };

    const step = () => sim.step();

    if (start) {
        const cropped = width < start.width || height < start.height;
        const steps = healSteps ?? (cropped ? 500 : 0);
        if (steps > 0) {
            relax(steps);
            initVelocities();
            water?.afterKick(sim);
        }
    }

    function kinetic() {
        let gold = 0, ions = 0, trans = 0, rot = 0, nGold = 0;
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            const e = 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
            if (i < nAu) { gold += e; nGold++; } else ions += e;
        }
        const { vx: bvx, vy: bvy, omega: om } = body;
        for (let b = 0; b < nW; b++) {
            trans += 0.5 * M * (bvx[b] * bvx[b] + bvy[b] * bvy[b]);
            rot += 0.5 * Iz * om[b] * om[b];
        }
        const c = 1 / FORCE_CONV;
        return { gold: gold * c, ions: ions * c, trans: trans * c, rot: rot * c, nGold, total: (gold + ions + trans + rot) * c };
    }

    const exportState = () => exportStart({
        width, height, latticeA, auLayers, vacuum: layout.options.vacuum, charges, forceField: ff, electrodeMode, water: body, store, ionFrom: nAu, ionCount: nIon,
    });

    return {
        sim, store, coulomb, pairs, cpm, profiles, stats, forceField: ff,
        get thermostat() { return sim.thermostats[0] ?? null; },
        state: {
            get thermostat() { return kind; },
            get chargeMode() { return cpm && cpm.enabled !== false ? cpm.mode : 'uniform'; },
            get chargeScale() { return chargeScale; },
            get ionChargeScale() { return ionChargeScale; },
            get tau() { return times.tau; },
            get gamma() { return times.gamma; },
            get ionGamma() { return times.ionGamma; },
            get maxOmega() { return water?.maxOmega ?? 0.3; },
            set maxOmega(v) { if (water) water.maxOmega = v; },
        },
        water: body, electrodes, cursor: {
            index: cur, sigma: cursorSigma,
            get active() { return site.active; },
            get charge() { return site.charge; },
            get x() { return x[cur]; },
            get y() { return y[cur]; },
        }, surfXL, surfXR, nAu, nIon, nWater: nW, indices,
        step, exportState, setCharge, setPotential, setElectrodeCharge, setCpmSites, setElectrodeMode, setProbe, setCursorCharge, setTemperature,
        setThermostat, setChargeMode, setChargeScale, relax,
        setBias(fn) {
            if (fn !== null && typeof fn !== 'function') throw new TypeError('setBias takes a function or null');
            bias = fn;
            bump();
        },
        sample() {
            profiles.ions.sample(store, ionSlots);
            profiles.water.sample(store, oIndex);
            sampleCharge();
            if (cpm && cpm.enabled !== false) {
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
        // (its k_y = 0 terms), minus the mean field times x, offset so the gold halves read about +dV/2 and -dV/2; with vacuum, less the images along x.
        potentialProfile() {
            potentialTable ??= yAveragedKernel(coulomb, { bin: waterBin, height });
            const q = profiles.charge.mean('q');
            const phi = convolve(q, potentialTable, { periodic: longRange });
            if (!longRange) return phi;
            const n = Math.min(chargeSampled, window);
            let E = 0;
            for (let k = 0; k < n; k++) E += fieldSamples[k];
            E = n ? E / n : field?.field ?? 0;
            // Gauge: bins wholly inside the gold between its back two layers (clear of the charged surface plane),
            // centred on zero between the halves.
            const [lo, hi] = auLayers > 1 ? [layerX[0], layerX[1]] : [0, surfXL];
            return longRangeProfile(phi, q, { kernel: coulomb, field: E, width, height, bin: waterBin, lo, hi, slab: slab && (dx => slab.pair(dx, sim)) });
        },
        // Differential capacitance var(Q)/kT of the left electrode over the sampling window, in e^2/(kcal/mol),
        // the units of cpm.vacuumCapacitance; null where the charge does not fluctuate at fixed potential.
        capacitance() {
            if (!cpm || cpm.enabled === false || !['potential', 'thermo'].includes(cpm.mode) || chargeSampled < 2) return null;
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
            const T = (e, n) => (n ? e / (n * KB) : 0);
            return { waterTrans: T(k.trans, nW), waterRot: T(k.rot, 0.5 * nW), ions: T(k.ions, nIon), gold: T(k.gold, k.nGold) };
        },
        potentialEnergy,
        // The conserved energy is kinetic + potential - heat - work + reservoir - topology, as Simulation.energy(); it is
        // defined for the 'uniform', 'potential' and 'charge' modes with charges solved every step, and excludes setBias
        // forces.
        energy() {
            const k = kinetic().total, u = potentialEnergy(), ledger = sim.ledger;
            const heat = ledger.heat([...sim.thermostats, ...sim.velocityLimits]), work = ledger.work, reservoir = ledger.reservoir(sim.thermostats);
            return { kinetic: k, potential: u, heat, work, conserved: k + u - heat - work + reservoir - ledger.topology, epoch: ledger.epoch };
        },
        get timeFs() { return sim.timeFs; },
    };
}
