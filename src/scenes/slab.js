// Electrode code shared by the slab scenes (createWaterSlab, createElectrodeSlab): force-field checks, gold layers,
// fluid placement, electrode modes and charge control.
import { GroupRecenter } from '../constrain/GroupRecenter.js';
import { resolvePairs }  from '../utils/mixingRules.js';
import { finite, oneOf, positiveInt } from '../utils/validate.js';

export const ELECTRODE_MODES = ['anchored', 'frozen', 'recenter'];

export function checkElectrodeOptions({ auLayers, electrodeMode, charge, chargeMode, chargeModes, potential, cpmEvery, cpmSites }) {
    positiveInt('auLayers', auLayers);
    oneOf('electrode mode', electrodeMode, ELECTRODE_MODES);
    finite('charge', charge);
    oneOf('charge mode', chargeMode, chargeModes);
    finite('potential', potential);
    positiveInt('cpmEvery', cpmEvery);
    oneOf('cpmSites', cpmSites, ['surface', 'all']);
}

// defaults with whole entries replaced by those given and pairs merged key by key, checked: fields lists the
// required fields of each entry, pairSpecies the names pair keys may use.
export function resolveSlabForceField(defaults, given = {}, { fields, pairSpecies }) {
    if (!given || typeof given !== 'object') throw new RangeError('forceField must be an object');
    const { pairs: givenPairs = {}, ...entries } = given;
    const ff = { ...defaults, ...entries };
    for (const key of Object.keys(ff)) if (key !== 'pairs' && !fields[key]) throw new RangeError(`Unknown forceField entry: ${key}`);
    for (const [key, required] of Object.entries(fields)) {
        const e = ff[key];
        if (!e || typeof e !== 'object') throw new RangeError(`forceField.${key} must be an object`);
        for (const f of Object.keys(e)) if (!required.includes(f)) throw new RangeError(`Unknown field forceField.${key}.${f}`);
        for (const f of required) {
            const v = e[f];
            if (!Number.isFinite(v)) throw new RangeError(`forceField.${key}.${f} must be finite`);
            if ((f === 'sigma' || f === 'mass') && v <= 0) throw new RangeError(`forceField.${key}.${f} must be positive`);
            if (f === 'epsilon' && v < 0) throw new RangeError(`forceField.${key}.epsilon must be non-negative`);
        }
    }
    ff.pairs = resolvePairs(defaults.pairs, givenPairs, pairSpecies);
    return ff;
}

// auLayers layers of nRows gold atoms per side, left side first, back layer (0) outermost; layerX(layer, side) is the
// layer's x and staggered(layer, side) shifts its rows by half a spacing.
export function addElectrodes(store, { auLayers, nRows, ySp, layerX, staggered, gold, charge }) {
    const electrodes = { left: [], right: [] };
    const surfL = [], surfR = [], backL = [], backR = [];
    for (const side of ['left', 'right']) {
        for (let layer = 0; layer < auLayers; layer++) {
            const xpos = layerX(layer, side), shift = staggered(layer, side) ? 0.5 : 0;
            for (let row = 0; row < nRows; row++) {
                const i = store.add({
                    x: xpos, y: (row + shift) * ySp,
                    mass: gold.mass, species: 'Au', radius: gold.sigma / 2, charge, fixed: false,
                });
                electrodes[side].push(i);
                if (layer === 0) (side === 'left' ? backL : backR).push(i);
                if (layer === auLayers - 1) (side === 'left' ? surfL : surfR).push(i);
            }
        }
    }
    return { electrodes, surfL, surfR, backL, backR };
}

// Water ('W') and ion pairs ('Na', 'Cl') shuffled over a jittered grid between xMin and xMax, in placement order.
export function fluidSlots({ xMin, xMax, height, waterDensity, pairsPerWater, rng }) {
    const nW = Math.round((xMax - xMin) * height * waterDensity), nPair = Math.round(nW * pairsPerWater);
    const kinds = [];
    for (let i = 0; i < nPair; i++) kinds.push('Na', 'Cl');
    for (let i = 0; i < nW; i++) kinds.push('W');
    for (let i = kinds.length - 1; i > 0; i--) {
        const j = (rng.random() * (i + 1)) | 0;
        [kinds[i], kinds[j]] = [kinds[j], kinds[i]];
    }
    const cols = Math.ceil(Math.sqrt(kinds.length * (xMax - xMin) / height));
    const rows = Math.ceil(kinds.length / cols);
    return kinds.map((kind, n) => ({
        kind,
        x: xMin + ((n % cols) + 0.5 + (rng.random() - 0.5) * 0.3) * (xMax - xMin) / cols,
        y: (((n / cols) | 0) + 0.5 + (rng.random() - 0.5) * 0.3) * height / rows,
    }));
}

// 'anchored' fixes the back layers, 'frozen' all gold, 'recenter' none but holds each electrode's centre of mass
// with a GroupRecenter constraint added to sim. anchored, when given, flags the fixed gold for the pair force.
export function electrodeModes({ sim, store, electrodes, back, anchored = null }) {
    let constraints = [];
    const gold = [...electrodes.left, ...electrodes.right];
    return {
        get constraints() { return constraints; },
        set(mode) {
            oneOf('electrode mode', mode, ELECTRODE_MODES);
            for (const constraint of constraints) sim.removeConstraint(constraint);
            constraints = [];
            for (const i of gold) { store.fixed[i] = 0; if (anchored) anchored[i] = 0; }
            if (mode === 'recenter') {
                for (const indices of [electrodes.left, electrodes.right]) {
                    const constraint = new GroupRecenter({ indices });
                    constraints.push(constraint);
                    sim.addConstraint(constraint);
                }
                return;
            }
            for (const i of mode === 'frozen' ? gold : back) {
                store.fixed[i] = 1; store.vx[i] = 0; store.vy[i] = 0;
                if (anchored) anchored[i] = 1;
            }
        },
    };
}

// Surface charges in 'uniform' mode, the constant-potential solver cpm otherwise; onChange runs first on every call.
export function electrodeCharges({ sim, store, cpm, surfL, surfR, onChange = () => {} }) {
    return {
        setCharge(q) {
            onChange();
            if (cpm) throw new Error(`setCharge needs chargeMode 'uniform'; use ${cpm.mode === 'charge' ? 'setElectrodeCharge' : 'setPotential'}`);
            finite('charge', q);
            for (const i of surfL) store.charge[i] = q;
            for (const i of surfR) store.charge[i] = -q;
        },
        setPotential(dV) {
            onChange();
            if (!cpm || cpm.mode === 'charge') throw new Error(`setPotential needs a constant-potential chargeMode; use ${cpm ? 'setElectrodeCharge' : 'setCharge'}`);
            cpm.setPotential(dV);
            cpm.update(store, sim);
        },
        setElectrodeCharge(Q) {
            onChange();
            if (!cpm || cpm.mode !== 'charge') throw new Error("setElectrodeCharge needs chargeMode 'charge'");
            cpm.setCharge(Q);
            cpm.update(store, sim);
        },
        setCpmSites(mode) {
            onChange();
            if (!cpm) throw new Error("setCpmSites needs a chargeMode other than 'uniform'");
            cpm.setSites(mode);
            cpm.update(store, sim);
        },
    };
}

// Runs advance() steps times with each [object, key, value] of overrides applied, restoring them even if a step throws.
export function relaxWith(overrides, steps, advance) {
    const saved = overrides.map(([obj, key]) => obj[key]);
    for (const [obj, key, value] of overrides) obj[key] = value;
    try {
        for (let k = 0; k < steps; k++) advance();
    } finally {
        overrides.forEach(([obj, key], n) => { obj[key] = saved[n]; });
    }
}
