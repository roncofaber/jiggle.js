import { Simulation }          from '../core/Simulation.js';
import { PeriodicBoundary }    from '../boundary/PeriodicBoundary.js';
import { SlabBoundary }        from '../boundary/SlabBoundary.js';
import { ReflectiveBoundary }  from '../boundary/ReflectiveBoundary.js';
import { jitteredGrid }        from '../utils/placement.js';
import { resolvePairs }        from '../utils/mixingRules.js';
import { createRng }           from '../utils/random.js';
import { rejectUnknown }       from '../utils/validate.js';
import { createUnits }         from '../utils/units.js';
import { pairStyle, fixStyle, pairStyleNames, fixStyleNames, positive } from './registry.js';
import './builtinStyles.js';

const TOP = ['units', 'box', 'boundary', 'timestep', 'forceField', 'atoms', 'pair', 'neighbor', 'velocity', 'fixes', 'seed'];
const BASE_SPECIES = { mass: 'mass', q: 'charge' };
const ATOM_FIELDS = { x: 'length', y: 'length', vx: 'velocity', vy: 'velocity' };
const BOUNDARIES = { 'p p': PeriodicBoundary, 'f p': SlabBoundary, 'f f': ReflectiveBoundary };
const DEFAULT_RADIUS = 1; // Å, for drawing and placement when the pair style has no sigma

function makeBoundary(boundary) {
    if (typeof boundary !== 'string') {
        if (boundary && typeof boundary.applyPosition === 'function') return boundary;
        throw new RangeError(`createSystem: boundary must be one of '${Object.keys(BOUNDARIES).join("', '")}' or a boundary object`);
    }
    const Boundary = BOUNDARIES[boundary];
    if (!Boundary) throw new RangeError(`createSystem: unknown boundary '${boundary}'; known: ${Object.keys(BOUNDARIES).join(', ')}`);
    return new Boundary();
}

function findPairStyle(pair) {
    if (pair === undefined) throw new RangeError(`createSystem: pair is required; use a style (${pairStyleNames().join(', ')}) or null for none`);
    if (pair === null) return null;
    const spec = pairStyle(pair.style);
    if (!spec) throw new RangeError(`createSystem: unknown pair style '${pair.style}'; known: ${pairStyleNames().join(', ')}`);
    return spec;
}

function readForceField(forceField, coeffs) {
    if (!forceField || typeof forceField !== 'object') throw new RangeError('createSystem: forceField is required');
    const { pairs = {}, ...species } = forceField;
    const names = Object.keys(species);
    if (!names.length) throw new RangeError('createSystem: forceField needs at least one species');
    const allowed = [...Object.keys(BASE_SPECIES), ...Object.keys(coeffs)];
    for (const [name, sp] of Object.entries(species)) {
        rejectUnknown(`createSystem forceField species '${name}'`, sp, allowed);
        positive(`forceField '${name}' mass`, sp.mass);
        if (sp.q !== undefined && !Number.isFinite(sp.q)) throw new RangeError(`createSystem: forceField '${name}' q must be finite`);
    }
    const checkEntry = (key, p) => {
        if (!p || typeof p !== 'object') throw new RangeError(`createSystem: forceField.pairs ${key} must be an object of pair coefficients or 'mix'`);
        rejectUnknown(`forceField.pairs ${key}`, p, Object.keys(coeffs));
    };
    return { species, pairs: resolvePairs({}, pairs, names, checkEntry) };
}

function placeAtoms(sim, atoms, species, box, rng) {
    const add = (name, x, y, vx = 0, vy = 0) => {
        const sp = species[name];
        sim.store.add({ x, y, vx, vy, species: name, mass: sp.mass, charge: sp.q ?? 0, radius: Number.isFinite(sp.sigma) ? sp.sigma / 2 : DEFAULT_RADIUS });
    };
    if (Array.isArray(atoms)) {
        for (const a of atoms) {
            rejectUnknown('createSystem atom', a, ['species', ...Object.keys(ATOM_FIELDS)]);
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

function addPair(sim, pair, spec, species, pairs, neighbor) {
    const charged = Object.values(species).some(sp => sp.q);
    const coulombStyles = () => pairStyleNames(s => s.coulomb).join(', ');
    if (spec === null) {
        if (charged) throw new RangeError(`createSystem: charged species need a pair style with Coulomb (${coulombStyles()}) (charge without a Coulomb pair style)`);
        return;
    }
    const { style, ...params } = pair;
    rejectUnknown(`createSystem pair '${style}'`, params, Object.keys(spec.keys));
    if (charged && !spec.coulomb) throw new RangeError(`createSystem: charged species need a pair style with Coulomb (${coulombStyles()}), not '${style}' (charge without a Coulomb pair style)`);
    // Pairs see only the nearest image, so a cutoff must stay under half of every periodic length.
    const periodic = [sim.boundary.periodicX && sim.width, sim.boundary.periodicY && sim.height].filter(Boolean);
    const half = Math.min(...periodic) / 2;
    const checkCutoff = (name, rc) => {
        const reach = rc + (neighbor.skin ?? 0);
        if (reach < half) return;
        const L = sim.units, len = v => `${L.toUser('length', v)} ${L.label('length')}`;
        throw new RangeError(`createSystem: ${name} plus neighbor skin (${len(reach)}) must be less than half the periodic box length (${len(half)})`);
    };
    const forces = spec.make(params, { sim, species, pairs, neighbor, checkCutoff });
    for (const force of [forces].flat()) if (force) sim.addForce(force);
}

function setTemperature(sim, { temperature, seed }) {
    positive('velocity temperature', temperature);
    sim.initVelocities(temperature, seed === undefined ? sim.rng : createRng(seed));
    const t = sim.units.toInternal('temperature', sim.temperature());
    if (t <= 0) return;
    const s = Math.sqrt(temperature / t), { vx, vy, count } = sim.store;
    for (let i = 0; i < count; i++) { vx[i] *= s; vy[i] *= s; }
}

// Converts every dimensioned number of an input from its units style to the internal real units, once, using the
// dimensions the pair and fix styles declare; anything else passes through for the checks below to judge.
function toInternal(input, u, pairSpec) {
    const isObj = v => v && typeof v === 'object' && !Array.isArray(v);
    const map = (o, dims) => isObj(o) ? Object.fromEntries(Object.entries(o).map(([k, v]) => [k, dims[k] && typeof v === 'number' ? u.toInternal(dims[k], v) : v])) : o;
    const { forceField, atoms, box, timestep, pair, neighbor, velocity, fixes } = input;
    const coeffs = pairSpec?.species ?? {}, speciesDims = { ...BASE_SPECIES, ...coeffs };
    let ff = forceField;
    if (isObj(forceField)) {
        const { pairs, ...species } = forceField;
        ff = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, map(sp, speciesDims)]));
        if (pairs !== undefined) ff.pairs = isObj(pairs) ? Object.fromEntries(Object.entries(pairs).map(([k, p]) => [k, map(p, coeffs)])) : pairs;
    }
    return {
        ...input,
        forceField: ff,
        atoms: Array.isArray(atoms) ? atoms.map(a => map(a, ATOM_FIELDS)) : atoms,
        box: map(box, { width: 'length', height: 'length' }),
        timestep: typeof timestep === 'number' ? u.toInternal('time', timestep) : timestep,
        pair: map(pair, pairSpec?.keys ?? {}),
        neighbor: map(neighbor, { skin: 'length' }),
        velocity: map(velocity, { temperature: 'temperature' }),
        fixes: Array.isArray(fixes) ? fixes.map(f => map(f, fixStyle(f?.style)?.keys ?? {})) : fixes,
    };
}

// Builds a Simulation from one LAMMPS-style input object in the given units style (default real: Å, fs, amu,
// kcal/mol, e, K), with pair and fix styles from the registries; see the README.
export function createSystem(input = {}) {
    rejectUnknown('createSystem', input, TOP);
    const u = createUnits(input.units);
    const pairSpec = findPairStyle(input.pair);
    const { units = 'real', box, boundary = 'p p', timestep, forceField, atoms, pair, neighbor = {}, velocity, fixes = [], seed } = toInternal(input, u, pairSpec);
    if (!box || typeof box !== 'object') throw new RangeError('createSystem: box { width, height } is required');
    rejectUnknown('createSystem box', box, ['width', 'height']);
    positive('box width', box.width);
    positive('box height', box.height);
    rejectUnknown('createSystem neighbor', neighbor, ['skin']);
    if (velocity !== undefined) rejectUnknown('createSystem velocity', velocity, ['temperature', 'seed']);
    if (!Array.isArray(fixes)) throw new RangeError('createSystem: fixes must be an array');
    if (timestep !== undefined) positive('timestep', timestep);

    const { species, pairs } = readForceField(forceField, pairSpec?.species ?? {});
    const rng = createRng(seed);
    const sim = new Simulation({ width: box.width, height: box.height, boundary: makeBoundary(boundary), rng, units, ...(timestep !== undefined && { dt: timestep }) });
    placeAtoms(sim, atoms, species, box, rng);
    addPair(sim, pair, pairSpec, species, pairs, neighbor);

    for (const fix of fixes) {
        const spec = fixStyle(fix?.style);
        if (!spec) throw new RangeError(`createSystem: unknown fix style '${fix?.style}'; known: ${fixStyleNames().join(', ')}`);
        const { style, ...params } = fix;
        rejectUnknown(`createSystem fix '${style}'`, params, Object.keys(spec.keys));
        const force = spec.make(params, { sim, rng, style });
        force.enabled = true;
        sim.addForce(force);
    }

    if (velocity) setTemperature(sim, velocity);
    return sim;
}
