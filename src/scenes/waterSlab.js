import { Simulation }         from '../core/Simulation.js';
import { DSFKernel }          from '../forces/DSFKernel.js';
import { EwaldKernel }        from '../forces/EwaldKernel.js';
import { EwaldForce }         from '../forces/EwaldForce.js';
import { PPPMForce }          from '../forces/PPPMForce.js';
import { FiniteFieldForce }   from '../forces/FiniteFieldForce.js';
import { greens }             from '../forces/ewald2d.js';
import { PeriodicBoundary }   from '../boundaries/PeriodicBoundary.js';
import { PackedPairForce }    from '../forces/PackedPairForce.js';
import { ConstantPotential }  from '../forces/ConstantPotential.js';
import { ThermalForce }       from '../forces/ThermalForce.js';
import { GroupRecenter }      from '../constraints/GroupRecenter.js';
import { SlabBoundary }       from '../boundaries/SlabBoundary.js';
import { RollingProfile }     from '../analysis/RollingProfile.js';
import { TIP3P, WATER_SLAB_FF } from '../forcefields.js';
import { ljMix, resolvePairs } from '../utils/mixingRules.js';
import { KB, FORCE_CONV }     from '../utils/units.js';
import { createRng }          from '../utils/random.js';
import { yAveragedKernel, potentialProfile as convolve } from '../analysis/potential.js';

const WATER_SLAB_OPTIONS = [
    'width', 'height', 'dt', 'temperature', 'thermostat', 'tau', 'gamma', 'ionGamma', 'maxSpeed', 'waterDensity', 'pairsPerWater',
    'forceField', 'coulomb', 'accuracy', 'pppmOrder', 'pppmMesh', 'coulombCutoff', 'coulombAlpha', 'ljCutoff', 'skin', 'shellEvery',
    'thermostatEvery', 'auLayers', 'latticeA', 'electrodeMode', 'charge', 'chargeMode', 'potential', 'electrodeCharge', 'thermoTau',
    'cpmEvery', 'cpmSites', 'cpmInvertEvery', 'ionBin', 'waterBin', 'window', 'selfRadius', 'cursorSigma', 'cursorEpsilon',
    'cursorCharge', 'cursorCutoff', 'cursorGrowSteps', 'start', 'healSteps', 'seed',
];
const LJ_INDEX = { Au: 0, Na: 1, Cl: 2, O: 3 };
const FF_FIELDS = { Au: ['epsilon', 'sigma', 'mass'], Na: ['epsilon', 'sigma', 'mass', 'q'], Cl: ['epsilon', 'sigma', 'mass', 'q'], water: ['qO', 'epsilon', 'sigma'] };

// The scene's force field: WATER_SLAB_FF with whole entries replaced by those given and pairs merged key by key, checked.
function resolveForceField(given = {}) {
    if (!given || typeof given !== 'object') throw new RangeError('forceField must be an object');
    const { pairs: givenPairs = {}, ...entries } = given;
    const ff = { ...WATER_SLAB_FF, ...entries };
    for (const key of Object.keys(ff)) if (key !== 'pairs' && !FF_FIELDS[key]) throw new RangeError(`Unknown forceField entry: ${key}`);
    for (const [key, fields] of Object.entries(FF_FIELDS)) {
        const e = ff[key];
        if (!e || typeof e !== 'object') throw new RangeError(`forceField.${key} must be an object`);
        for (const f of Object.keys(e)) if (!fields.includes(f)) throw new RangeError(`Unknown field forceField.${key}.${f}`);
        for (const f of fields) {
            const v = e[f];
            if (!Number.isFinite(v)) throw new RangeError(`forceField.${key}.${f} must be finite`);
            if ((f === 'sigma' || f === 'mass') && v <= 0) throw new RangeError(`forceField.${key}.${f} must be positive`);
            if (f === 'epsilon' && v < 0) throw new RangeError(`forceField.${key}.epsilon must be non-negative`);
        }
    }
    // The liquid is kept neutral by matching ion counts.
    if (ff.Cl.q !== -ff.Na.q) throw new RangeError('forceField Cl.q must be -Na.q');
    ff.pairs = resolvePairs(WATER_SLAB_FF.pairs, givenPairs, Object.keys(LJ_INDEX));
    return ff;
}

// Marsaglia and Tsang (2000), shape a >= 1.
function randGamma(rng, a) {
    const randG = rng.gaussian;
    const d = a - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
        let g, v;
        do { g = randG(); v = 1 + c * g; } while (v <= 0);
        v = v * v * v;
        const u = rng.random();
        if (u < 1 - 0.0331 * g * g * g * g) return d * v;
        if (Math.log(u) < 0.5 * g * g + d * (1 - v + Math.log(v))) return d * v;
    }
}

function sumSquaredGaussians(rng, n) {
    if (n >= 2) return 2 * randGamma(rng, n / 2);
    let sum = 0;
    for (let k = 0; k < n; k++) { const g = rng.gaussian(); sum += g * g; }
    return sum;
}

// Stochastic velocity rescaling (Bussi, Donadio and Parrinello, J. Chem. Phys. 126, 014101, 2007): the factor
// that takes kinetic energy K of nf degrees of freedom one step of length c = exp(-dt / tau) towards kT.
function rescaleFactor(rng, K, nf, kT, c) {
    if (nf <= 0 || !(K > 0)) return 1;
    const Kt = 0.5 * nf * kT, r = rng.gaussian();
    const Knew = K + (1 - c) * (Kt * (sumSquaredGaussians(rng, nf - 1) + r * r) / nf - K) + 2 * r * Math.sqrt(K * Kt / nf * (1 - c) * c);
    return Knew > 0 ? Math.sqrt(Knew / K) : 0;
}

const goldCache = new Map();

const goldenMin = (f, lo, hi, tol = 1e-7) => {
    const r = (Math.sqrt(5) - 1) / 2;
    let a = lo, b = hi, c = b - r * (b - a), d = a + r * (b - a), fc = f(c), fd = f(d);
    while (b - a > tol) {
        if (fc < fd) { b = d; d = c; fd = fc; c = b - r * (b - a); fc = f(c); }
        else { a = c; c = d; fc = fd; d = a + r * (b - a); fd = f(d); }
    }
    return (a + b) / 2;
};

// Energy minimum of the bare gold slab with the scene's shifted-force Lennard-Jones: rows periodic
// along y at `spacing` (optimised when null, as a cell relaxation) and layer gaps relaxed in x.
export function relaxGoldSlab({ auLayers = 3, ljCutoff = 6, spacing = null, gold = WATER_SLAB_FF.Au } = {}) {
    positiveInt('auLayers', auLayers);
    positive('ljCutoff', ljCutoff);
    if (spacing !== null) positive('spacing', spacing);
    const { epsilon, sigma } = gold;
    positive('gold.sigma', sigma);
    nonNegative('gold.epsilon', epsilon);
    const key = `${auLayers},${ljCutoff},${spacing},${epsilon},${sigma}`;
    if (goldCache.has(key)) return goldCache.get(key);
    const rc2 = ljCutoff * ljCutoff, s6 = sigma ** 6;
    const u = r2 => { const q = s6 / (r2 * r2 * r2); return 4 * epsilon * q * (q - 1); };
    const fcut = (48 * epsilon * s6 * s6) / rc2 ** 7 - (24 * epsilon * s6) / rc2 ** 4;
    const pair = r2 => (r2 < rc2 ? u(r2) - u(rc2) + fcut * (r2 - rc2) / 2 : 0);
    const energy = (a, gaps) => {
        const xs = [0];
        for (const g of gaps) xs.push(xs[xs.length - 1] + g);
        const kMax = Math.ceil(ljCutoff / a) + 1;
        let e = 0;
        for (let l = 0; l < auLayers; l++) for (let m = 0; m < auLayers; m++) {
            const dx2 = (xs[l] - xs[m]) ** 2;
            if (dx2 >= rc2) continue;
            const shift = 0.5 * ((l % 2) - (m % 2));
            for (let k = -kMax; k <= kMax; k++) {
                if (l === m && k === 0) continue;
                e += 0.5 * pair(dx2 + ((k + shift) * a) ** 2);
            }
        }
        return e / auLayers;
    };
    const relaxGaps = a => {
        const gaps = Array(auLayers - 1).fill(a * Math.sqrt(3) / 2);
        for (let sweep = 0; sweep < 50; sweep++) {
            let moved = 0;
            for (let g = 0; g < gaps.length; g++) {
                const old = gaps[g];
                gaps[g] = goldenMin(v => { gaps[g] = v; return energy(a, gaps); }, 0.5 * sigma, 1.5 * sigma);
                moved = Math.max(moved, Math.abs(gaps[g] - old));
            }
            if (moved < 1e-6) break;
        }
        return gaps;
    };
    const a = spacing ?? goldenMin(v => energy(v, relaxGaps(v)), 0.9 * sigma, 1.4 * sigma, 1e-6);
    const gaps = relaxGaps(a);
    const result = { spacing: a, gaps, energy: energy(a, gaps) };
    goldCache.set(key, result);
    return result;
}

const STATE_VERSION = 3;
const OVERLAP = 0.7;

function firstDifference(a, b, path) {
    if (a && b && typeof a === 'object' && typeof b === 'object') {
        for (const k of new Set([...Object.keys(a), ...Object.keys(b)])) {
            const d = firstDifference(a[k], b[k], `${path}.${k}`);
            if (d) return d;
        }
        return null;
    }
    return a === b ? null : path;
}

function validateStart(start, p) {
    if (!start || typeof start !== 'object') throw new TypeError('start must be an object from exportState()');
    if (start.version !== 2 && start.version !== STATE_VERSION) throw new RangeError(`Unsupported start version: ${start.version}`);
    if (start.version === STATE_VERSION) {
        const path = firstDifference(start.forceField, p.forceField, 'forceField');
        if (path) throw new RangeError(`start was built with a different ${path}`);
    }
    for (const k of ['latticeA', 'auLayers']) {
        if (start[k] !== p[k]) throw new RangeError(`start was built with ${k} ${start[k]}, not ${p[k]}`);
    }
    for (const k of ['Na', 'Cl', 'O']) {
        if (start.charges?.[k] !== p.charges[k]) throw new RangeError(`start was built with ${k} charge ${start.charges?.[k]}, not ${p.charges[k]}`);
    }
    if (!(start.width > 0 && start.height > 0)) throw new RangeError('start has no box');
    if (p.width > start.width || p.height > start.height) {
        throw new RangeError(`Box ${p.width} x ${p.height} is larger than the start ${start.width} x ${start.height}`);
    }
    const { water, ions, ionSpecies } = start;
    if (!Array.isArray(water) || water.length % 3 || !Array.isArray(ions) || !Array.isArray(ionSpecies) || ions.length !== 2 * ionSpecies.length) {
        throw new RangeError('start has malformed water or ion lists');
    }
    if (ionSpecies.some(k => k !== 'Na' && k !== 'Cl')) throw new RangeError('start has an unknown ion species');
    if (![...water, ...ions].every(Number.isFinite)) throw new RangeError('start has non-finite coordinates');
}

function cropStart(start, { width, height, xMin, xMax, gold, pairSigma }) {
    const half = width / 2, shift = width - start.width;
    const mapX = x => x < half ? x : x >= start.width - half ? x + shift : null;
    const items = [];
    for (let m = 0; m < start.water.length; m += 3) {
        const x = mapX(start.water[m]), y = start.water[m + 1];
        if (x !== null && y >= 0 && y < height) items.push({ kind: 'W', x, y, theta: start.water[m + 2] });
    }
    start.ionSpecies.forEach((kind, n) => {
        const x = mapX(start.ions[2 * n]), y = start.ions[2 * n + 1];
        if (x !== null && y >= 0 && y < height) items.push({ kind, x, y });
    });
    const typeOf = it => LJ_INDEX[it.kind === 'W' ? 'O' : it.kind];
    const oCom = 2 * TIP3P.mH * TIP3P.rOH * Math.cos(TIP3P.angle / 2) / (TIP3P.mO + 2 * TIP3P.mH);
    for (const it of items) {
        it.hx = it.kind === 'W' ? it.x - oCom * Math.cos(it.theta) : it.x;
        it.hy = it.kind === 'W' ? it.y - oCom * Math.sin(it.theta) : it.y;
    }
    const alive = new Uint8Array(items.length).fill(1);
    const close = (a, b, dx, dy) => {
        dy -= height * Math.round(dy / height);
        const r = OVERLAP * pairSigma(a, b);
        return dx * dx + dy * dy < r * r;
    };
    items.forEach((it, i) => {
        const t = typeOf(it);
        if (it.x < xMin || it.x > xMax) { alive[i] = 0; return; }
        for (const g of gold) if (close(t, 0, it.hx - g.x, it.hy - g.y)) { alive[i] = 0; break; }
    });
    for (let i = 0; i < items.length; i++) {
        if (!alive[i]) continue;
        for (let j = i + 1; j < items.length; j++) {
            if (!alive[j] || !alive[i]) continue;
            const a = items[i], b = items[j];
            if (!close(typeOf(a), typeOf(b), a.hx - b.hx, a.hy - b.hy)) continue;
            if (a.kind !== 'W' && b.kind === 'W') alive[j] = 0; else alive[i] = 0;
        }
    }
    const waterPos = [], ionList = [];
    items.forEach((it, i) => { if (alive[i]) (it.kind === 'W' ? waterPos : ionList).push(it); });
    const excess = ionList.filter(it => it.kind === 'Na').length - ionList.filter(it => it.kind === 'Cl').length;
    if (excess !== 0) {
        const species = excess > 0 ? 'Na' : 'Cl';
        const drop = new Set(ionList.filter(it => it.kind === species)
            .sort((p, q) => Math.abs(p.x - half) - Math.abs(q.x - half)).slice(0, Math.abs(excess)));
        return { waterPos, ionList: ionList.filter(it => !drop.has(it)) };
    }
    return { waterPos, ionList };
}

const positive = (name, v) => {
    if (!Number.isFinite(v) || v <= 0) throw new RangeError(`${name} must be finite and positive`);
};
const nonNegative = (name, v) => {
    if (!Number.isFinite(v) || v < 0) throw new RangeError(`${name} must be finite and non-negative`);
};
const positiveInt0 = (name, v) => {
    if (!Number.isInteger(v) || v < 0) throw new RangeError(`${name} must be a non-negative integer`);
};
const positiveInt = (name, v) => {
    if (!Number.isInteger(v) || v <= 0) throw new RangeError(`${name} must be a positive integer`);
};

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
    start = null, healSteps = null, seed,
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
    const randG = rng.gaussian;
    for (const [name, v] of Object.entries({ width, height, dt, coulombCutoff, ljCutoff, maxSpeed, cursorSigma, cursorCutoff })) positive(name, v);
    positiveInt('auLayers', auLayers);
    if (latticeA === null) latticeA = relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, gold: ff.Au }).spacing;
    positive('latticeA', latticeA);
    for (const [name, v] of Object.entries({ coulombAlpha, temperature, cursorEpsilon, gamma, ionGamma, waterDensity, pairsPerWater, skin })) nonNegative(name, v);
    for (const [name, v] of Object.entries({ auLayers, cpmEvery, shellEvery, thermostatEvery })) positiveInt(name, v);
    if (!['csvr', 'langevin'].includes(thermostatKind)) throw new RangeError(`Unknown thermostat: ${thermostatKind}`);
    positive('tau', tau);
    if (!Number.isFinite(charge)) throw new RangeError('charge must be finite');
    if (!Number.isFinite(potential)) throw new RangeError('potential must be finite');
    if (!['uniform', 'potential', 'charge', 'thermo'].includes(chargeMode)) throw new RangeError(`Unknown charge mode: ${chargeMode}`);
    if (!['dsf', 'ewald', 'pppm'].includes(coulombKind)) throw new RangeError(`Unknown coulomb solver: ${coulombKind}`);
    const longRange = coulombKind !== 'dsf';
    if (longRange && !['potential', 'thermo'].includes(chargeMode)) throw new RangeError("a long-range coulomb needs chargeMode 'potential' or 'thermo' (the voltage is a finite field)");
    if (!Number.isFinite(electrodeCharge)) throw new RangeError('electrodeCharge must be finite');
    positive('thermoTau', thermoTau);
    if (!['surface', 'all'].includes(cpmSites)) throw new RangeError(`Unknown cpmSites: ${cpmSites}`);
    if (!['anchored', 'frozen', 'recenter'].includes(electrodeMode)) throw new RangeError(`Unknown electrode mode: ${electrodeMode}`);
    if (!Number.isFinite(cursorCharge)) throw new RangeError('cursorCharge must be finite');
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
    const sim = new Simulation({ count: 0, width, height, boundary: longRange ? new PeriodicBoundary() : new SlabBoundary(), dt, maxSpeed });
    const store = sim.store;
    const electrodes = { left: [], right: [] };
    const surfL = [], surfR = [], backL = [], backR = [];
    const addAu = (xpos, layer, side) => {
        const shift = (layer + (side === 'right' ? 1 : 0)) % 2 ? 0.5 : 0;
        for (let row = 0; row < nRows; row++) {
            const i = store.add({
                x: xpos, y: (row + shift) * ySp,
                mass: ff.Au.mass, species: 'Au', radius: ff.Au.sigma / 2, charge: 0, fixed: false,
            });
            electrodes[side].push(i);
            if (layer === 0) (side === 'left' ? backL : backR).push(i);
            if (layer === auLayers - 1) (side === 'left' ? surfL : surfR).push(i);
        }
    };
    for (let layer = 0; layer < auLayers; layer++) addAu(layerX[layer], layer, 'left');
    for (let layer = 0; layer < auLayers; layer++) addAu(width - layerX[layer], layer, 'right');
    const nAu = store.count;

    let waterPos, ionList;
    if (start) {
        const gold = [];
        for (let i = 0; i < nAu; i++) gold.push({ x: store.x[i], y: store.y[i] });
        ({ waterPos, ionList } = cropStart(start, { width, height, xMin: surfXL, xMax: surfXR, gold, pairSigma }));
    } else {
        const fx0 = surfXL + 2.6, fx1 = surfXR - 2.6;
        const nW0 = Math.round((fx1 - fx0) * height * waterDensity), nPair = Math.round(nW0 * pairsPerWater);
        const kinds = [];
        for (let i = 0; i < nPair; i++) kinds.push('Na', 'Cl');
        for (let i = 0; i < nW0; i++) kinds.push('W');
        for (let i = kinds.length - 1; i > 0; i--) {
            const j = (rng.random() * (i + 1)) | 0;
            [kinds[i], kinds[j]] = [kinds[j], kinds[i]];
        }
        const cols = Math.ceil(Math.sqrt(kinds.length * (fx1 - fx0) / height));
        const rows = Math.ceil(kinds.length / cols);
        const slot = n => ({
            x: fx0 + ((n % cols) + 0.5 + (rng.random() - 0.5) * 0.3) * (fx1 - fx0) / cols,
            y: (((n / cols) | 0) + 0.5 + (rng.random() - 0.5) * 0.3) * height / rows,
        });
        waterPos = [];
        ionList = [];
        kinds.forEach((kind, n) => {
            const p = slot(n);
            if (kind === 'W') waterPos.push(p); else ionList.push({ kind, ...p });
        });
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

    const body = {
        count: nW, mass: M, inertia: Iz, o: oIndex, h: hIndex,
        x: new Float64Array(nW), y: new Float64Array(nW), theta: new Float64Array(nW),
        vx: new Float64Array(nW), vy: new Float64Array(nW), omega: new Float64Array(nW),
    };
    const { x: bx, y: by, theta: th, vx: bvx, vy: bvy, omega: om } = body;
    const cb = new Float64Array(nW), sb = new Float64Array(nW);
    const bfx = new Float64Array(nW), bfy = new Float64Array(nW), btau = new Float64Array(nW);
    waterPos.forEach((p, b) => { bx[b] = p.x; by[b] = p.y; th[b] = p.theta ?? rng.random() * 2 * Math.PI; });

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
    // x + fieldShift is each charge's x unwrapped: the left gold half sits one box width on, so the field's sawtooth
    // lies inside the gold; wrap() moves the shift with any charge that crosses x = 0, keeping the field energy continuous.
    const fieldShift = longRange ? new Float64Array(total) : null;
    if (fieldShift) for (const i of electrodes.left) fieldShift[i] = width;
    const field = longRange ? new FiniteFieldForce({ shift: fieldShift }) : null;
    const pairs = new PackedPairForce({
        kernel: coulomb, ljCutoff, skin, shellEvery, ljType, ljTypes: LJ_TYPES, ljPairs, molId, alwaysCharged, anchored,
    });
    const thermostat = new ThermalForce({ temperature, gamma: ionGamma, rng });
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
    const stats = { bodyResets: 0, speedCaps: 0, omegaCaps: 0 };
    // heat: energy the thermostats put in; work: energy the moving cursor put in; epoch: counts discrete external changes
    // (settings, cursor on, off or growing, relax), across which the conserved energy jumps.
    const account = { heat: 0, work: 0, epoch: 0 };
    const bump = () => { account.epoch++; };
    const state = { gamma, maxOmega: 0.3, thermostat: thermostatKind };
    let thermoCount = 0, timeFs = 0;
    const { x, y, vx, vy, fx, fy, mass, fixed } = store;

    let recenterConstraints = [];
    const setElectrodeMode = mode => {
        bump();
        if (!['anchored', 'frozen', 'recenter'].includes(mode)) throw new RangeError(`Unknown electrode mode: ${mode}`);
        // Under long range the two halves are one slab joined through the x boundary; recentering each would fold gold across it.
        if (longRange && mode === 'recenter') throw new RangeError("electrodeMode 'recenter' is not available with a long-range coulomb; use 'anchored' or 'frozen'");
        for (const constraint of recenterConstraints) sim.removeConstraint(constraint);
        recenterConstraints = [];
        const gold = [...electrodes.left, ...electrodes.right];
        for (const i of gold) { fixed[i] = 0; anchored[i] = 0; }
        if (mode === 'recenter') {
            for (const indices of [electrodes.left, electrodes.right]) {
                const constraint = new GroupRecenter({ indices });
                recenterConstraints.push(constraint);
                sim.addConstraint(constraint);
            }
        } else {
            for (const i of mode === 'frozen' ? gold : [...backL, ...backR]) {
                fixed[i] = 1; anchored[i] = 1; vx[i] = 0; vy[i] = 0;
            }
        }
        pairs.invalidate();
    };

    // The water geometry is symmetric: offY[0] = 0, offX[2] = offX[1], offY[2] = -offY[1].
    const oOff = offX[0], hOffX = offX[1], hOffY = offY[1];
    const wrapY = v => {
        if (v >= 0 && v < height) return v;
        const r = v % height + (v < 0 ? height : 0);
        return r < height || r !== r ? r : 0;
    };

    const syncSites = () => {
        for (let b = 0; b < nW; b++) {
            const c = Math.cos(th[b]), s = Math.sin(th[b]);
            cb[b] = c; sb[b] = s;
            const X = bx[b], Y = by[b], ax = c * hOffX, ay = s * hOffX, ex = s * hOffY, ey = c * hOffY;
            let i = oIndex[b];
            x[i] = X + c * oOff; y[i] = wrapY(Y + s * oOff);
            i = hIndex[2 * b];
            x[i] = X + ax - ex; y[i] = wrapY(Y + ay + ey);
            i = hIndex[2 * b + 1];
            x[i] = X + ax + ex; y[i] = wrapY(Y + ay - ey);
        }
    };

    const gatherForces = () => {
        for (let b = 0; b < nW; b++) {
            const c = cb[b], s = sb[b];
            const o = oIndex[b], h1 = hIndex[2 * b], h2 = hIndex[2 * b + 1];
            const ax = c * hOffX, ay = s * hOffX, ex = s * hOffY, ey = c * hOffY;
            bfx[b] = fx[o] + fx[h1] + fx[h2];
            bfy[b] = fy[o] + fy[h1] + fy[h2];
            btau[b] = c * oOff * fy[o] - s * oOff * fx[o]
                + (ax - ex) * fy[h1] - (ay + ey) * fx[h1]
                + (ax + ex) * fy[h2] - (ay - ey) * fx[h2];
        }
    };

    let bias = null;
    const computeForces = () => {
        store.resetForces();
        if (cpm) cpm.apply(store, sim);
        pairs.apply(store, sim);
        if (kspace) {
            probe.fx = 0; probe.fy = 0;
            kspace.apply(store, sim);
            field.apply(store);
        }
        if (cursorState.on) {
            cursorForces();
            if (kspace) { cursorState.fx -= probe.fx; cursorState.fy -= probe.fy; }
        }
        if (bias) bias(store, sim);
        gatherForces();
    };

    const kick = h => {
        const k = h * FORCE_CONV;
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            vx[i] += k * fx[i] / mass[i];
            vy[i] += k * fy[i] / mass[i];
        }
        for (let b = 0; b < nW; b++) {
            bvx[b] += k * bfx[b] / M; bvy[b] += k * bfy[b] / M; om[b] += k * btau[b] / Iz;
        }
    };

    const drift = h => {
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            x[i] += h * vx[i]; y[i] += h * vy[i];
        }
        for (let b = 0; b < nW; b++) { bx[b] += h * bvx[b]; by[b] += h * bvy[b]; th[b] += h * om[b]; }
    };

    const guards = () => {
        const mv2 = sim.maxSpeed * sim.maxSpeed;
        for (let b = 0; b < nW; b++) {
            if (!Number.isFinite(bvx[b] + bvy[b] + om[b] + bx[b] + by[b] + th[b])) {
                stats.bodyResets++;
                bvx[b] = bvy[b] = om[b] = 0;
                bfx[b] = bfy[b] = btau[b] = 0;
                if (!Number.isFinite(bx[b] + by[b] + th[b])) { bx[b] = width / 2; by[b] = height / 2; th[b] = 0; }
            }
            const s2 = bvx[b] * bvx[b] + bvy[b] * bvy[b];
            if (s2 > mv2) { const f = sim.maxSpeed / Math.sqrt(s2); bvx[b] *= f; bvy[b] *= f; stats.speedCaps++; }
            if (Math.abs(om[b]) > state.maxOmega) { om[b] = Math.sign(om[b]) * state.maxOmega; stats.omegaCaps++; }
        }
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            if (!Number.isFinite(vx[i] + vy[i])) { vx[i] = vy[i] = fx[i] = fy[i] = 0; stats.speedCaps++; continue; }
            const s2 = vx[i] * vx[i] + vy[i] * vy[i];
            if (s2 > mv2) { const f = sim.maxSpeed / Math.sqrt(s2); vx[i] *= f; vy[i] *= f; stats.speedCaps++; }
        }
    };

    const thermalizeVelocities = () => {
        const dtT = sim.dt * thermostatEvery, kBT = KB * thermostat.temperature * FORCE_CONV;
        if (state.thermostat === 'langevin') {
            thermostat.apply(store, { dt: dtT, _fconv: FORCE_CONV });
            const c1 = Math.exp(-state.gamma * dtT), g = 1 - c1 * c1;
            const sv = Math.sqrt(g * kBT / M), sw = Math.sqrt(g * kBT / Iz);
            for (let b = 0; b < nW; b++) {
                bvx[b] = c1 * bvx[b] + sv * randG();
                bvy[b] = c1 * bvy[b] + sv * randG();
                om[b] = c1 * om[b] + sw * randG();
            }
            return;
        }
        const c = Math.exp(-dtT / tau);
        let kt = 0, kr = 0;
        for (let b = 0; b < nW; b++) { kt += bvx[b] * bvx[b] + bvy[b] * bvy[b]; kr += om[b] * om[b]; }
        const at = rescaleFactor(rng, 0.5 * M * kt, 2 * nW, kBT, c), ar = rescaleFactor(rng, 0.5 * Iz * kr, nW, kBT, c);
        for (let b = 0; b < nW; b++) { bvx[b] *= at; bvy[b] *= at; om[b] *= ar; }
        for (const [lo, hi] of [[0, nAu], [nAu, nPoint]]) {
            let k = 0, n = 0;
            for (let i = lo; i < hi; i++) {
                if (fixed[i]) continue;
                k += mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
                n++;
            }
            const a = rescaleFactor(rng, 0.5 * k, 2 * n, kBT, c);
            for (let i = lo; i < hi; i++) if (!fixed[i]) { vx[i] *= a; vy[i] *= a; }
        }
    };

    const wrap = () => {
        const W = width, H = height, period = 2 * W;
        if (longRange) {
            for (let b = 0; b < nW; b++) {
                const X = bx[b], Y = by[b];
                if (X >= 0 && X < W && Y >= 0 && Y < H) continue;
                if (!Number.isFinite(X + Y)) continue;
                const jump = W * Math.floor(X / W);
                bx[b] = X - jump;
                if (jump) for (const i of [oIndex[b], hIndex[2 * b], hIndex[2 * b + 1]]) fieldShift[i] += jump;
                by[b] = ((Y % H) + H) % H;
            }
            for (let i = 0; i < nPoint; i++) {
                const xx = x[i], yy = y[i];
                // The cursor stays where it is put, in [0, W], so its field energy never jumps.
                if (i === cur || (xx >= 0 && xx < W && yy >= 0 && yy < H)) continue;
                sim.boundary.applyPosition(store, i, sim);
                fieldShift[i] += xx - x[i];
            }
            return;
        }
        for (let b = 0; b < nW; b++) {
            const X = bx[b], Y = by[b];
            if (X >= 0 && X <= W && Y >= 0 && Y < H) continue;
            const fold = ((X % period) + period) % period;
            if (Number.isFinite(fold)) {
                if (fold > W) { bx[b] = period - fold; bvx[b] = -bvx[b]; } else bx[b] = fold;
                by[b] = ((Y % H) + H) % H;
            }
        }
        for (let i = 0; i < nPoint; i++) {
            const xx = x[i], yy = y[i];
            if (!(xx >= 0 && xx <= W && yy >= 0 && yy < H)) sim.boundary.applyPosition(store, i, sim);
        }
    };

    const siteVelocities = () => {
        for (let b = 0; b < nW; b++) {
            const c = cb[b], s = sb[b], w = om[b], vX = bvx[b], vY = bvy[b];
            const ax = c * hOffX, ay = s * hOffX, ex = s * hOffY, ey = c * hOffY;
            let i = oIndex[b];
            vx[i] = vX - w * s * oOff; vy[i] = vY + w * c * oOff;
            i = hIndex[2 * b];
            vx[i] = vX - w * (ay + ey); vy[i] = vY + w * (ax - ex);
            i = hIndex[2 * b + 1];
            vx[i] = vX - w * (ay - ey); vy[i] = vY + w * (ax + ex);
        }
    };

    const thermalize = () => {
        const k0 = kinetic().total;
        thermalizeVelocities();
        account.heat += kinetic().total - k0;
    };

    const advance = () => {
        const h = 0.5 * sim.dt;
        kick(h);
        drift(h);
        if (++thermoCount % thermostatEvery === 0) thermalize();
        drift(h);
        wrap();
        for (const c of recenterConstraints) c.apply(store, sim);
        syncSites();
        const fpx = cursorState.fx, fpy = cursorState.fy, moved = moveCursor();
        computeForces();
        if (moved) account.work += 0.5 * ((fpx + cursorState.fx) * moved.dx + (fpy + cursorState.fy) * moved.dy);
        kick(h);
        guards();
        siteVelocities();
    };

    const setCharge = q => {
        bump();
        if (cpm) throw new Error("setCharge needs chargeMode 'uniform'; use setPotential or setElectrodeCharge");
        if (!Number.isFinite(q)) throw new RangeError('charge must be finite');
        for (const i of surfL) store.charge[i] = q;
        for (const i of surfR) store.charge[i] = -q;
    };
    const setPotential = dV => {
        bump();
        if (!cpm || cpm.mode === 'charge') throw new Error("setPotential needs chargeMode 'potential' or 'thermo'");
        cpm.setPotential(dV);
        cpm.update(store, sim);
    };
    const setElectrodeCharge = Q => {
        bump();
        if (!cpm || cpm.mode !== 'charge') throw new Error("setElectrodeCharge needs chargeMode 'charge'");
        cpm.setCharge(Q);
        cpm.update(store, sim);
    };
    const setTemperature = T => {
        if (!Number.isFinite(T) || T < 0) throw new RangeError('temperature must be finite and non-negative');
        thermostat.temperature = T;
        if (cpm) cpm.temperature = T;
    };

    const setCpmSites = mode => {
        bump();
        if (!cpm) throw new Error("setCpmSites needs a constant-potential charge mode");
        cpm.setSites(mode);
        cpm.update(store, sim);
    };
    const cursorRc2 = cursorCutoff * cursorCutoff;
    const cA12 = new Float64Array(4), cA6 = new Float64Array(4), cFc = new Float64Array(4);
    const cursorState = { on: false, grow: 1, scale: 1, q: cursorCharge, tx: 0, ty: 0, left: 0, dx: 0, dy: 0, fx: 0, fy: 0 };
    const probe = { x: 0, y: 0, q: 0 };

    const setCursorScale = s => {
        cursorState.scale = s;
        const sig = cursorSigma * s;
        for (let t = 0; t < 4; t++) {
            const m = ljMix(LJ_TYPES[t], { sigma: sig, epsilon: cursorEpsilon });
            const s6 = m.sigma ** 6;
            cA12[t] = 48 * m.epsilon * s6 * s6;
            cA6[t] = 24 * m.epsilon * s6;
            cFc[t] = cA12[t] / cursorRc2 ** 7 - cA6[t] / cursorRc2 ** 4;
        }
        probe.q = cursorState.q * s;
    };
    const setCursorCharge = q => {
        bump();
        if (!Number.isFinite(q)) throw new RangeError('cursor charge must be finite');
        cursorState.q = q;
        probe.q = q * cursorState.scale;
        if (cpm) cpm.invalidate();
    };

    const cursorForces = () => {
        const px = x[cur], py = y[cur], q = probe.q;
        let sx = 0, sy = 0;
        const tab = cursorKernel.table, tn = cursorKernel.n, scale = tn / cursorRc2;
        for (let i = 0; i < total; i++) {
            if (i === cur) continue;
            let dx = x[i] - px;
            if (longRange) dx -= width * Math.round(dx / width);
            if (dx * dx >= cursorRc2) continue;
            let dy = y[i] - py;
            dy -= height * Math.round(dy / height);
            const d2 = dx * dx + dy * dy;
            if (d2 >= cursorRc2) continue;
            let f = 0;
            const t = ljType[i];
            if (t >= 0) {
                const r2 = d2 < 3 ? 3 : d2, r2i = 1 / r2, r6i = r2i * r2i * r2i;
                f += r2i * (cA12[t] * r6i * r6i - cA6[t] * r6i) - cFc[t];
            }
            if (store.charge[i] !== 0) {
                const u = d2 * scale, k = u | 0;
                f += q * store.charge[i] * (tab[k] + (tab[k + 1] - tab[k]) * (u - k));
            }
            fx[i] += f * dx; fy[i] += f * dy;
            sx += f * dx; sy += f * dy;
        }
        cursorState.fx = sx; cursorState.fy = sy;
    };

    const moveCursor = () => {
        const c = cursorState;
        if (!c.on) return null;
        let moved = null;
        if (c.left > 0) {
            c.left--;
            const x0 = x[cur], y0 = y[cur];
            x[cur] = c.left === 0 ? c.tx : x[cur] + c.dx;
            y[cur] = c.left === 0 ? c.ty : wrapY(y[cur] + c.dy);
            let dy = y[cur] - y0;
            dy -= height * Math.round(dy / height);
            moved = { dx: x[cur] - x0, dy };
        }
        if (c.grow < cursorGrowSteps) { setCursorScale(++c.grow / cursorGrowSteps); bump(); }
        probe.x = x[cur]; probe.y = y[cur];
        return moved;
    };

    const setProbe = (p, steps = 1) => {
        const c = cursorState;
        if (p === null || p === undefined) {
            if (!c.on) return;
            c.on = false;
            coulomb.probe = null;
            if (field) field.probe = null;
            c.fx = c.fy = 0;
            bump();
        } else {
            for (const k of ['x', 'y']) if (!Number.isFinite(p[k])) throw new RangeError(`probe ${k} must be finite`);
            positiveInt('steps', steps);
            c.tx = Math.min(width, Math.max(0, p.x));
            c.ty = ((p.y % height) + height) % height;
            if (c.on) {
                let dy = c.ty - y[cur];
                dy -= height * Math.round(dy / height);
                c.left = steps; c.dx = (c.tx - x[cur]) / steps; c.dy = dy / steps;
                return;
            }
            c.on = true;
            c.left = 0;
            x[cur] = c.tx; y[cur] = c.ty;
            c.grow = 0;
            setCursorScale(cursorGrowSteps > 0 ? 0 : 1);
            if (cursorGrowSteps === 0) c.grow = 1;
            probe.x = c.tx; probe.y = c.ty;
            coulomb.probe = probe;
            if (field) field.probe = probe;
            c.fx = c.fy = 0;
            bump();
        }
        if (cpm) cpm.invalidate();
    };

    const probeEnergy = () => {
        if (!cursorState.on) return 0;
        const px = x[cur], py = y[cur], q = probe.q, rc6 = cursorRc2 ** 3;
        let e = 0;
        for (let i = 0; i < total; i++) {
            if (i === cur) continue;
            let dx = x[i] - px;
            if (longRange) dx -= width * Math.round(dx / width);
            if (dx * dx >= cursorRc2) continue;
            let dy = y[i] - py;
            dy -= height * Math.round(dy / height);
            const d2 = dx * dx + dy * dy;
            if (d2 >= cursorRc2) continue;
            const t = ljType[i];
            if (t >= 0) {
                const r2 = d2 < 3 ? 3 : d2, i6 = 1 / (r2 * r2 * r2);
                e += cA12[t] / 12 * (i6 * i6 - 1 / (rc6 * rc6)) - cA6[t] / 6 * (i6 - 1 / rc6) + cFc[t] * (r2 - cursorRc2) / 2;
                if (d2 < 3) e += (i6 / r2 * (cA12[t] * i6 - cA6[t]) - cFc[t]) * (3 - d2) / 2;
            }
            if (store.charge[i] !== 0) e += q * store.charge[i] * cursorKernel.energyR2(d2);
        }
        return e;
    };

    // Pair energy, the electrode self and potentiostat terms, and the cursor's interaction with every site.
    const potentialEnergy = () => {
        const e = pairs.potentialEnergy(store, sim);
        let u = e.coulomb + e.lj + (cpm ? cpm.energy(store) : 0) + probeEnergy();
        if (kspace) {
            const k = kspace.potentialEnergy(store, sim);
            u += k.reciprocal + k.self + k.background + field.energy(store);
        }
        return u;
    };

    const initVelocities = () => {
        const kBT = KB * temperature * FORCE_CONV;
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            const s = Math.sqrt(kBT / mass[i]);
            vx[i] = s * randG(); vy[i] = s * randG();
        }
        for (let b = 0; b < nW; b++) {
            bvx[b] = Math.sqrt(kBT / M) * randG();
            bvy[b] = Math.sqrt(kBT / M) * randG();
            om[b] = Math.sqrt(kBT / Iz) * randG();
        }
    };

    setElectrodeMode(electrodeMode);
    if (!cpm) setCharge(charge);
    initVelocities();
    syncSites();
    if (cpm) cpm.update(store, sim);
    computeForces();
    siteVelocities();

    const relax = (steps = 3000) => {
        bump();
        const dt0 = sim.dt, g0 = state.gamma, gi0 = thermostat.gamma, mv0 = sim.maxSpeed, mo0 = state.maxOmega, kind0 = state.thermostat;
        sim.dt = 0.5;
        state.thermostat = 'langevin';
        state.gamma = 0.1;
        thermostat.gamma = 0.1;
        sim.maxSpeed = 0.02;
        state.maxOmega = 0.1;
        try {
            for (let k = 0; k < steps; k++) advance();
        } finally {
            sim.dt = dt0;
            state.gamma = g0;
            thermostat.gamma = gi0;
            sim.maxSpeed = mv0;
            state.maxOmega = mo0;
            state.thermostat = kind0;
        }
        stats.speedCaps = stats.omegaCaps = stats.bodyResets = 0;
    };

    const step = () => {
        advance();
        timeFs += sim.dt;
    };
    sim.step = step;

    if (start) {
        const cropped = width < start.width || height < start.height;
        const steps = healSteps ?? (cropped ? 500 : 0);
        if (steps > 0) {
            relax(steps);
            initVelocities();
            siteVelocities();
        }
    }

    function kinetic() {
        let gold = 0, ions = 0, trans = 0, rot = 0, nGold = 0;
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            const e = 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
            if (i < nAu) { gold += e; nGold++; } else ions += e;
        }
        for (let b = 0; b < nW; b++) {
            trans += 0.5 * M * (bvx[b] * bvx[b] + bvy[b] * bvy[b]);
            rot += 0.5 * Iz * om[b] * om[b];
        }
        const c = 1 / FORCE_CONV;
        return { gold: gold * c, ions: ions * c, trans: trans * c, rot: rot * c, nGold, total: (gold + ions + trans + rot) * c };
    }

    const round = v => Math.round(v * 1000) / 1000;
    const exportState = () => {
        const water = [], ions = [], ionSpecies = [];
        const roundY = v => { const r = round(v); return r < height ? r : r - height; };
        for (let b = 0; b < nW; b++) {
            water.push(round(bx[b]), roundY(by[b]), round(((th[b] % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI)));
        }
        for (let i = nAu; i < nAu + nIon; i++) { ionSpecies.push(store.species[i]); ions.push(round(x[i]), roundY(y[i])); }
        return { version: STATE_VERSION, width, height, latticeA, auLayers, charges, forceField: structuredClone(ff), electrodeMode, water, ions, ionSpecies };
    };

    return {
        sim, store, coulomb, pairs, cpm, thermostat, profiles, stats, state, forceField: ff,
        water: body, electrodes, cursor: {
            index: cur, sigma: cursorSigma,
            get active() { return cursorState.on; },
            get charge() { return cursorState.q; },
            get x() { return x[cur]; },
            get y() { return y[cur]; },
        }, surfXL, surfXR, nAu, nIon, nWater: nW,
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
        // Mean electrostatic potential across x over the sampling window, averaged over y, in kcal/(mol e) per
        // charge-profile bin; it is the model's own DSF potential, so it is exact up to the binning.
        // Under a long-range solver: the real-space part convolved periodically, plus the y-averaged reciprocal part
        // (its k_y = 0 terms), minus the mean field times x, offset so the gold halves read about +dV/2 and -dV/2.
        potentialProfile() {
            potentialTable ??= yAveragedKernel(coulomb, { bin: waterBin, height });
            const q = profiles.charge.mean('q');
            const phi = convolve(q, potentialTable, { periodic: longRange });
            if (!longRange) return phi;
            const nb = q.length, n = Math.min(chargeSampled, window);
            let E = 0;
            for (let k = 0; k < n; k++) E += fieldSamples[k];
            E = n ? E / n : field.field;
            const kmax = 2 * coulomb.alpha * Math.sqrt(-Math.log(1e-12)), area = width * height;
            for (let m = 1; m * 2 * Math.PI / width <= kmax; m++) {
                const kx = m * 2 * Math.PI / width, g = 2 * greens(kx, 0, coulomb.alpha, coulomb.C, area);
                const s = Math.sin(kx * waterBin / 2) / (kx * waterBin / 2), w = g * s * s;
                let cr = 0, ci = 0;
                for (let j = 0; j < nb; j++) { const xj = (j + 0.5) * waterBin; cr += q[j] * Math.cos(kx * xj); ci += q[j] * Math.sin(kx * xj); }
                for (let i = 0; i < nb; i++) { const xi = (i + 0.5) * waterBin; phi[i] += w * (cr * Math.cos(kx * xi) + ci * Math.sin(kx * xi)); }
            }
            // Gauge: bins wholly inside the gold between its back two layers (clear of the charged surface plane),
            // centred on zero between the halves.
            const [lo, hi] = auLayers > 1 ? [layerX[0], layerX[1]] : [0, surfXL];
            let left = 0, nl = 0, right = 0, nr = 0;
            for (let i = 0; i < nb; i++) {
                const x0 = i * waterBin, x1 = x0 + waterBin;
                phi[i] -= E * (x0 + 0.5 * waterBin);
                if (x0 >= lo && x1 <= hi) { left += phi[i]; nl++; }
                if (x0 >= width - hi && x1 <= width - lo) { right += phi[i]; nr++; }
            }
            const offset = nl && nr ? -0.5 * (left / nl + right / nr) : 0;
            for (let i = 0; i < nb; i++) phi[i] += offset;
            return phi;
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
            return sq / n / (KB * thermostat.temperature);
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
            const k = kinetic().total, u = potentialEnergy();
            return { kinetic: k, potential: u, heat: account.heat, work: account.work, conserved: k + u - account.heat - account.work, epoch: account.epoch };
        },
        get timeFs() { return timeFs; },
    };
}
