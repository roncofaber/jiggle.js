import { Simulation }          from '../core/Simulation.js';
import { PeriodicBoundary }    from '../boundary/PeriodicBoundary.js';
import { SlabBoundary }        from '../boundary/SlabBoundary.js';
import { ReflectiveBoundary }  from '../boundary/ReflectiveBoundary.js';
import { LJForce }             from '../pair/LJForce.js';
import { DSFKernel }           from '../pair/DSFKernel.js';
import { CoulombPairForce }    from '../pair/CoulombPairForce.js';
import { ThermalForce }        from '../fix/ThermalForce.js';
import { NoseHooverForce }     from '../fix/NoseHooverForce.js';
import { BerendsenForce }      from '../fix/BerendsenForce.js';
import { AndersenForce }       from '../fix/AndersenForce.js';
import { jitteredGrid }        from '../utils/placement.js';
import { resolvePairs }        from '../utils/mixingRules.js';
import { createRng }           from '../utils/random.js';
import { rejectUnknown }       from '../utils/validate.js';
import { createUnits }         from '../utils/units.js';

const TOP = ['units', 'box', 'boundary', 'timestep', 'forceField', 'atoms', 'pair', 'neighbor', 'velocity', 'fixes', 'seed'];
const SPECIES_FIELDS = ['mass', 'q', 'epsilon', 'sigma'];
const ATOM_FIELDS = ['species', 'x', 'y', 'vx', 'vy'];
const BOUNDARIES = { 'p p': PeriodicBoundary, 'f p': SlabBoundary, 'f f': ReflectiveBoundary };

const PAIR_STYLES = {
    'lj/cut':          { keys: ['style', 'cutoff'], coulomb: false },
    'lj/cut/coul/dsf': { keys: ['style', 'cutoff', 'coulCutoff', 'alpha'], coulomb: true },
};

const FIXES = {
    langevin:         { keys: ['temperature', 'damp'], make: (f, rng) => new ThermalForce({ temperature: f.temperature, gamma: 1 / f.damp, rng }) },
    nvt:              { keys: ['temperature', 'damp'], make: f => new NoseHooverForce({ temperature: f.temperature, tau: f.damp }) },
    'temp/berendsen': { keys: ['temperature', 'damp'], make: f => new BerendsenForce({ temperature: f.temperature, tau: f.damp }) },
    andersen:         { keys: ['temperature', 'nu'],   make: (f, rng) => new AndersenForce({ temperature: f.temperature, nu: f.nu, rng }) },
};

const positive = (where, v) => {
    if (!Number.isFinite(v) || v <= 0) throw new RangeError(`createSystem: ${where} must be finite and positive`);
};

function makeBoundary(boundary) {
    if (typeof boundary !== 'string') {
        if (boundary && typeof boundary.applyPosition === 'function') return boundary;
        throw new RangeError(`createSystem: boundary must be one of '${Object.keys(BOUNDARIES).join("', '")}' or a boundary object`);
    }
    const Boundary = BOUNDARIES[boundary];
    if (!Boundary) throw new RangeError(`createSystem: unknown boundary '${boundary}'; known: ${Object.keys(BOUNDARIES).join(', ')}`);
    return new Boundary();
}

function readForceField(forceField) {
    if (!forceField || typeof forceField !== 'object') throw new RangeError('createSystem: forceField is required');
    const { pairs = {}, ...species } = forceField;
    const names = Object.keys(species);
    if (!names.length) throw new RangeError('createSystem: forceField needs at least one species');
    for (const [name, sp] of Object.entries(species)) {
        rejectUnknown(`createSystem forceField species '${name}'`, sp, SPECIES_FIELDS);
        positive(`forceField '${name}' mass`, sp.mass);
        positive(`forceField '${name}' sigma`, sp.sigma);
        if (!Number.isFinite(sp.epsilon) || sp.epsilon < 0) throw new RangeError(`createSystem: forceField '${name}' epsilon must be finite and non-negative`);
        if (sp.q !== undefined && !Number.isFinite(sp.q)) throw new RangeError(`createSystem: forceField '${name}' q must be finite`);
    }
    return { species, names, pairs: resolvePairs({}, pairs, names) };
}

function placeAtoms(sim, atoms, species, box, rng) {
    const add = (name, x, y, vx = 0, vy = 0) => {
        const sp = species[name];
        sim.store.add({ x, y, vx, vy, species: name, mass: sp.mass, charge: sp.q ?? 0, radius: sp.sigma / 2 });
    };
    if (Array.isArray(atoms)) {
        for (const a of atoms) {
            rejectUnknown('createSystem atom', a, ATOM_FIELDS);
            if (!(a.species in species)) throw new RangeError(`createSystem: atom species '${a.species}' is not in forceField`);
            if (!Number.isFinite(a.x) || !Number.isFinite(a.y)) throw new RangeError('createSystem: atoms need finite x and y');
            add(a.species, a.x, a.y, a.vx, a.vy);
        }
        return;
    }
    if (!atoms || typeof atoms !== 'object') throw new RangeError('createSystem: atoms must be counts per species or an array of atoms');
    const entries = Object.entries(atoms);
    for (const [name, n] of entries) {
        if (!(name in species)) throw new RangeError(`createSystem: atoms species '${name}' is not in forceField`);
        if (!Number.isInteger(n) || n < 0) throw new RangeError(`createSystem: atoms '${name}' must be a non-negative integer count`);
    }
    const total = entries.reduce((s, [, n]) => s + n, 0);
    const positions = jitteredGrid(total, box.width, box.height, rng.random);
    let k = 0;
    for (const [name, n] of entries) for (let i = 0; i < n; i++, k++) add(name, positions[k][0], positions[k][1]);
}

function addPair(sim, pair, species, pairs, neighbor) {
    if (pair === undefined) throw new RangeError(`createSystem: pair is required; use a style (${Object.keys(PAIR_STYLES).join(', ')}) or null for none`);
    const charged = Object.values(species).some(sp => sp.q);
    if (pair === null) {
        if (charged) throw new RangeError('createSystem: charged species need pair style lj/cut/coul/dsf (charge without a Coulomb pair style)');
        return;
    }
    const spec = PAIR_STYLES[pair.style];
    if (!spec) throw new RangeError(`createSystem: unknown pair style '${pair.style}'; known: ${Object.keys(PAIR_STYLES).join(', ')}`);
    rejectUnknown(`createSystem pair '${pair.style}'`, pair, spec.keys);
    positive('pair cutoff', pair.cutoff);
    if (charged && !spec.coulomb) throw new RangeError(`createSystem: charged species need pair style lj/cut/coul/dsf, not '${pair.style}' (charge without a Coulomb pair style)`);
    const ljSpecies = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, { epsilon: sp.epsilon, sigma: sp.sigma }]));
    sim.addForce(new LJForce({ species: ljSpecies, cutoff: pair.cutoff, overrides: pairs, ...(neighbor.skin !== undefined && { skin: neighbor.skin }) }));
    // Pairs see only the nearest image, so a cutoff must stay under half of every periodic length.
    const periodic = [sim.boundary.periodicX && sim.width, sim.boundary.periodicY && sim.height].filter(Boolean);
    const half = Math.min(...periodic) / 2;
    const checkCutoff = (name, rc) => { if (rc + (neighbor.skin ?? 0) >= half) { const L = sim.units, len = v => `${L.toUser('length', v)} ${L.label('length')}`; throw new RangeError(`createSystem: ${name} plus neighbor skin (${len(rc + (neighbor.skin ?? 0))}) must be less than half the periodic box length (${len(half)})`); } };
    checkCutoff('pair cutoff', pair.cutoff);
    if (spec.coulomb) {
        const cutoff = pair.coulCutoff ?? pair.cutoff;
        positive('pair coulCutoff', cutoff);
        checkCutoff('pair coulCutoff', cutoff);
        sim.addForce(new CoulombPairForce({ kernel: new DSFKernel({ cutoff, ...(pair.alpha !== undefined && { alpha: pair.alpha }) }) }));
    }
}

function setTemperature(sim, { temperature, seed }) {
    positive('velocity temperature', temperature);
    sim.initVelocities(temperature, seed === undefined ? sim.rng : createRng(seed));
    const t = sim.units.toInternal('temperature', sim.temperature());
    if (t <= 0) return;
    const s = Math.sqrt(temperature / t), { vx, vy, count } = sim.store;
    for (let i = 0; i < count; i++) { vx[i] *= s; vy[i] *= s; }
}

const DIMS = {
    species: { mass: 'mass', q: 'charge', epsilon: 'energy', sigma: 'length' },
    atom:    { x: 'length', y: 'length', vx: 'velocity', vy: 'velocity' },
    pair:    { cutoff: 'length', coulCutoff: 'length', alpha: 'inverseLength' },
    fix:     { temperature: 'temperature', damp: 'time', nu: 'frequency' },
};

// Converts every dimensioned number of an input from its units style to the internal real units, once; anything
// else passes through for the checks below to judge.
function toInternal(input, u) {
    const isObj = v => v && typeof v === 'object' && !Array.isArray(v);
    const map = (o, dims) => isObj(o) ? Object.fromEntries(Object.entries(o).map(([k, v]) => [k, dims[k] && typeof v === 'number' ? u.toInternal(dims[k], v) : v])) : o;
    const { forceField, atoms, box, timestep, pair, neighbor, velocity, fixes } = input;
    let ff = forceField;
    if (isObj(forceField)) {
        const { pairs, ...species } = forceField;
        ff = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, map(sp, DIMS.species)]));
        if (pairs !== undefined) ff.pairs = isObj(pairs) ? Object.fromEntries(Object.entries(pairs).map(([k, p]) => [k, map(p, DIMS.species)])) : pairs;
    }
    return {
        ...input,
        forceField: ff,
        atoms: Array.isArray(atoms) ? atoms.map(a => map(a, DIMS.atom)) : atoms,
        box: map(box, { width: 'length', height: 'length' }),
        timestep: typeof timestep === 'number' ? u.toInternal('time', timestep) : timestep,
        pair: map(pair, DIMS.pair),
        neighbor: map(neighbor, { skin: 'length' }),
        velocity: map(velocity, { temperature: 'temperature' }),
        fixes: Array.isArray(fixes) ? fixes.map(f => map(f, DIMS.fix)) : fixes,
    };
}

// Builds a Simulation from one LAMMPS-style input object in the given units style (default real: Å, fs, amu,
// kcal/mol, e, K); see the README.
export function createSystem(input = {}) {
    rejectUnknown('createSystem', input, TOP);
    const u = createUnits(input.units);
    const { units = 'real', box, boundary = 'p p', timestep, forceField, atoms, pair, neighbor = {}, velocity, fixes = [], seed } = toInternal(input, u);
    if (!box || typeof box !== 'object') throw new RangeError('createSystem: box { width, height } is required');
    rejectUnknown('createSystem box', box, ['width', 'height']);
    positive('box width', box.width);
    positive('box height', box.height);
    rejectUnknown('createSystem neighbor', neighbor, ['skin']);
    if (velocity !== undefined) rejectUnknown('createSystem velocity', velocity, ['temperature', 'seed']);
    if (!Array.isArray(fixes)) throw new RangeError('createSystem: fixes must be an array');
    if (timestep !== undefined) positive('timestep', timestep);

    const { species, pairs } = readForceField(forceField);
    const rng = createRng(seed);
    const sim = new Simulation({ width: box.width, height: box.height, boundary: makeBoundary(boundary), rng, units, ...(timestep !== undefined && { dt: timestep }) });
    placeAtoms(sim, atoms, species, box, rng);
    addPair(sim, pair, species, pairs, neighbor);

    for (const fix of fixes) {
        const spec = FIXES[fix?.style];
        if (!spec) throw new RangeError(`createSystem: unknown fix style '${fix?.style}'; known: ${Object.keys(FIXES).join(', ')}`);
        rejectUnknown(`createSystem fix '${fix.style}'`, fix, ['style', ...spec.keys]);
        for (const k of spec.keys) positive(`fix '${fix.style}' ${k}`, fix[k]);
        const force = spec.make(fix, rng);
        force.enabled = true;
        sim.addForce(force);
    }

    if (velocity) setTemperature(sim, velocity);
    return sim;
}
