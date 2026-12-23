import { Simulation }          from '../core/Simulation.js';
import { PeriodicBoundary }    from '../boundary/PeriodicBoundary.js';
import { SlabBoundary }        from '../boundary/SlabBoundary.js';
import { ReflectiveBoundary }  from '../boundary/ReflectiveBoundary.js';
import { jitteredGrid }        from '../utils/placement.js';
import { resolvePairs }        from '../utils/mixingRules.js';
import { createRng }           from '../utils/random.js';
import { rejectUnknown }       from '../utils/validate.js';
import { createUnits, COULOMB_K } from '../utils/units.js';
import { pairStyle, fixStyle, pairStyleNames, fixStyleNames, positive } from './registry.js';
import './builtinStyles.js';
import { Thermostat }          from '../thermostat/Thermostat.js';
import { BAOABIntegrator }     from '../integrate/BAOABIntegrator.js';
import { VelocityVerletIntegrator } from '../integrate/VelocityVerletIntegrator.js';
import { RattleConstraint }    from '../constrain/RattleConstraint.js';
import { GroupRecenter }       from '../constrain/GroupRecenter.js';
import { SlabCorrection } from '../kspace/SlabCorrection.js';
import { EwaldForce }          from '../kspace/EwaldForce.js';
import { PPPMForce }           from '../kspace/PPPMForce.js';
import { ConstantPotential }   from '../fix/ConstantPotential.js';
const KSPACE_STYLES = ['ewald', 'pppm'];
import { RigidBodySet }        from '../integrate/RigidBodySet.js';
import { TERMS, findTermStyle, readTerms, readSpecial } from './topology.js';
import { speciesRadius }       from '../core/Topology.js';

const TOP = ['units', 'box', 'boundary', 'timestep', 'forceField', 'atoms', 'pair', 'bond', 'angle', 'trigonal', 'bonds', 'angles', 'trigonals', 'special', 'neighbor', 'velocity', 'fixes', 'seed', 'properties', 'integrator', 'groups', 'constraints', 'rigid', 'limit', 'kspace', 'dielectric'];
const INTEGRATORS = { baoab: BAOABIntegrator, verlet: VelocityVerletIntegrator };
const BASE_SPECIES = { mass: 'mass', q: 'charge' };
const ATOM_FIELDS = { x: 'length', y: 'length', vx: 'velocity', vy: 'velocity', q: 'charge' };
const IMAGE_FIELDS = ['ix', 'iy'];
const BOUNDARIES = { 'p p': PeriodicBoundary, 'f p': SlabBoundary, 'f f': ReflectiveBoundary };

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
    if (typeof pair !== 'object') throw new RangeError(`createSystem: pair must be { style, ... } or null, got ${JSON.stringify(pair)}`);
    const spec = pairStyle(pair.style);
    if (!spec) throw new RangeError(`createSystem: unknown pair style '${pair.style}'; known: ${pairStyleNames().join(', ')}`);
    return spec;
}

function readForceField(forceField, coeffs) {
    if (!forceField || typeof forceField !== 'object') throw new RangeError('createSystem: forceField is required');
    const { pairs = {}, bonds, angles, trigonals, ...species } = forceField;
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

function addProperties(store, properties) {
    if (properties === undefined) return [];
    if (!properties || typeof properties !== 'object' || Array.isArray(properties)) throw new RangeError('createSystem: properties must be an object of { type, value } per property name');
    for (const [name, spec] of Object.entries(properties)) {
        rejectUnknown(`createSystem property '${name}'`, spec ?? {}, ['type', 'value']);
        store.addProperty(name, spec ?? {});
    }
    return Object.keys(properties);
}

function placeAtoms(sim, atoms, species, box, rng, props) {
    const add = (name, x, y, vx = 0, vy = 0, values, q) => {
        const sp = species[name];
        return sim.store.add({ ...values, x, y, vx, vy, species: name, mass: sp.mass, charge: q ?? sp.q ?? 0, radius: speciesRadius(sp) });
    };
    if (Array.isArray(atoms)) {
        const allowed = ['species', ...Object.keys(ATOM_FIELDS), ...IMAGE_FIELDS, ...props];
        for (const a of atoms) {
            rejectUnknown('createSystem atom', a, allowed);
            if (!(a.species in species)) throw new RangeError(`createSystem: atom species '${a.species}' is not in forceField`);
            if (!Number.isFinite(a.x) || !Number.isFinite(a.y)) throw new RangeError('createSystem: atoms need finite x and y');
            for (const p of props) {
                if (a[p] === undefined) continue;
                const int = sim.store.properties[p] instanceof Int32Array;
                if (!Number.isFinite(a[p]) || (int && !Number.isInteger(a[p]))) throw new RangeError(`createSystem: atom property '${p}' must be a finite ${int ? 'integer' : 'number'}`);
            }
            for (const f of IMAGE_FIELDS) if (a[f] !== undefined && !Number.isInteger(a[f])) throw new RangeError(`createSystem: atom ${f} must be an integer image flag`);
            if (a.q !== undefined && !Number.isFinite(a.q)) throw new RangeError('createSystem: atom q must be finite');
            const i = add(a.species, a.x, a.y, a.vx, a.vy, props.length ? a : undefined, a.q);
            sim.store.imageX[i] = a.ix ?? 0;
            sim.store.imageY[i] = a.iy ?? 0;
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

function addPair(sim, pair, spec, species, pairs, neighbor, weighted, build) {
    const charged = Object.values(species).some(sp => sp.q) || sim.store.charge.subarray(0, sim.store.count).some(q => q !== 0);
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
    const context = { ...build, sim, pairs, neighbor, checkCutoff }, make = sp => [spec.make(params, { ...context, species: sp })].flat().filter(Boolean);
    const forces = make(species);
    for (const force of forces) {
        if (typeof force.setSpecial === 'function') force.setSpecial(sim.topology);
        else if (weighted) throw new RangeError(`createSystem: pair style '${style}' made a force without setSpecial, so it cannot weight bonded pairs`);
    }
    for (const force of forces) sim.addForce(force);
    build.coulomb = forces.map(f => f.kernel ?? f.k).find(Boolean) ?? null;
    return { style, spec, forces, remake: make };
}

function setTemperature(sim, { temperature, seed }) {
    positive('velocity temperature', temperature);
    sim.initVelocities(temperature, seed === undefined ? sim.rng : createRng(seed));
    const t = sim.units.toInternal('temperature', sim.temperature());
    if (t <= 0) return;
    const s = Math.sqrt(temperature / t);
    for (const set of sim.sets) {
        for (const { slot, v } of set.channels()) for (const comp of v) for (const j of slot) comp[j] *= s;
        set.afterKick(sim);
    }
}

// Converts every dimensioned number of an input from its units style to the internal real units, once, using the
// dimensions the pair and fix styles declare; anything else passes through for the checks below to judge.
const isObj = v => v && typeof v === 'object' && !Array.isArray(v);

function toInternal(input, u, pairSpec, termSpecs) {
    const map = (o, dims) => isObj(o) ? Object.fromEntries(Object.entries(o).map(([k, v]) => [k, dims[k] && typeof v === 'number' ? u.toInternal(dims[k], v) : v])) : o;
    const { forceField, atoms, box, timestep, pair, neighbor, velocity, fixes, bond, angle, trigonal } = input;
    const coeffs = pairSpec?.species ?? {}, speciesDims = { ...BASE_SPECIES, ...coeffs };
    let ff = forceField;
    if (isObj(forceField)) {
        const { pairs, bonds, angles, trigonals, ...species } = forceField;
        const byType = (types, dims) => isObj(types) ? Object.fromEntries(Object.entries(types).map(([k, c]) => [k, map(c, dims)])) : types;
        ff = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, map(sp, speciesDims)]));
        if (pairs !== undefined) ff.pairs = byType(pairs, coeffs);
        if (bonds !== undefined) ff.bonds = byType(bonds, termSpecs.bond?.coeffs ?? {});
        if (angles !== undefined) ff.angles = byType(angles, termSpecs.angle?.coeffs ?? {});
        if (trigonals !== undefined) ff.trigonals = byType(trigonals, termSpecs.trigonal?.coeffs ?? {});
    }
    return {
        ...input,
        forceField: ff,
        atoms: Array.isArray(atoms) ? atoms.map(a => map(a, ATOM_FIELDS)) : atoms,
        box: map(box, { width: 'length', height: 'length' }),
        timestep: typeof timestep === 'number' ? u.toInternal('time', timestep) : timestep,
        pair: map(pair, pairSpec?.keys ?? {}),
        bond: map(bond, termSpecs.bond?.keys ?? {}),
        angle: map(angle, termSpecs.angle?.keys ?? {}),
        trigonal: map(trigonal, termSpecs.trigonal?.keys ?? {}),
        neighbor: map(neighbor, { skin: 'length' }),
        velocity: map(velocity, { temperature: 'temperature' }),
        limit: map(input.limit, { speed: 'velocity', omega: 'frequency' }),
        fixes: Array.isArray(fixes) ? fixes.map(f => map(f, fixStyle(f?.style)?.keys ?? {})) : fixes,
        rigid: isObj(input.rigid) ? {
            ...input.rigid,
            templates: isObj(input.rigid.templates) ? Object.fromEntries(Object.entries(input.rigid.templates).map(([k, t]) => [k, Array.isArray(t) ? t.map(m => map(m, { dx: 'length', dy: 'length' })) : t])) : input.rigid.templates,
            molecules: Array.isArray(input.rigid.molecules) ? input.rigid.molecules.map(m => map(m, { x: 'length', y: 'length' })) : input.rigid.molecules,
        } : input.rigid,
    };
}

// Builds a Simulation from one LAMMPS-style input object in the given units style (default real: Å, fs, amu,
// kcal/mol, e, K), with pair and fix styles from the registries; see the README.
export function createSystem(input = {}) {
    rejectUnknown('createSystem', input, TOP);
    const u = createUnits(input.units);
    const pairSpec = findPairStyle(input.pair);
    const termSpecs = Object.fromEntries(Object.entries(TERMS).map(([kind, t]) => [kind, findTermStyle(kind, input[kind], input[t.list])]));
    const {
        units = 'real', box, boundary = 'p p', timestep, forceField, atoms, pair, neighbor = {}, velocity, fixes = [], seed, bond, angle, trigonal, bonds, angles, trigonals, special, properties, integrator = 'baoab', groups = {}, constraints = [], rigid, limit, kspace, dielectric = 1,
    } = toInternal(input, u, pairSpec, termSpecs);
    if (!box || typeof box !== 'object') throw new RangeError('createSystem: box { width, height } is required');
    rejectUnknown('createSystem box', box, ['width', 'height']);
    positive('box width', box.width);
    positive('box height', box.height);
    rejectUnknown('createSystem neighbor', neighbor, ['skin']);
    if (velocity !== undefined) rejectUnknown('createSystem velocity', velocity, ['temperature', 'seed']);
    if (!Array.isArray(fixes)) throw new RangeError('createSystem: fixes must be an array');
    if (timestep !== undefined) positive('timestep', timestep);
    positive('dielectric', dielectric);
    if (limit !== undefined) {
        if (!isObj(limit)) throw new RangeError('createSystem: limit must be { speed, omega }');
        rejectUnknown('createSystem limit', limit, ['speed', 'omega']);
        for (const k of ['speed', 'omega']) if (limit[k] !== undefined) positive(`limit ${k}`, limit[k]);
    }

    const { species, pairs } = readForceField(forceField, pairSpec?.species ?? {});
    if (kspace !== undefined) {
        if (!isObj(kspace)) throw new RangeError("createSystem: kspace must be { style: 'ewald' | 'pppm', accuracy?, order?, mesh?, slab? }");
        rejectUnknown('createSystem kspace', kspace, ['style', 'accuracy', 'order', 'mesh', 'slab']);
        if (!KSPACE_STYLES.includes(kspace.style)) throw new RangeError(`createSystem: unknown kspace style '${kspace.style}'; known: ${KSPACE_STYLES.join(', ')}`);
        if (kspace.slab !== undefined && typeof kspace.slab !== 'boolean') throw new RangeError('createSystem: kspace slab must be true or false');
    }
    if (kspace && !pairSpec?.longRange) throw new RangeError(`createSystem: kspace needs a coul/long pair style, not '${pair?.style}'`);
    if (pairSpec?.longRange && !kspace) throw new RangeError(`createSystem: pair style '${pair.style}' needs kspace { style: 'ewald' | 'pppm' }`);
    const rng = createRng(seed);
    const Integrator = INTEGRATORS[integrator];
    if (!Integrator) throw new RangeError(`createSystem: unknown integrator '${integrator}'; known: ${Object.keys(INTEGRATORS).join(', ')}`);
    const boundaryObject = makeBoundary(boundary);
    if (kspace && !(boundaryObject.periodicX && boundaryObject.periodicY)) throw new RangeError("createSystem: kspace needs boundary 'p p'");
    const sim = new Simulation({ width: box.width, height: box.height, boundary: boundaryObject, rng, units, integrator: new Integrator(), ...(timestep !== undefined && { dt: timestep }), ...(limit?.speed !== undefined && { maxSpeed: limit.speed }) });
    placeAtoms(sim, atoms, species, box, rng, addProperties(sim.store, properties));
    if ((bonds?.length || angles?.length || trigonals?.length) && !Array.isArray(atoms)) throw new RangeError('createSystem: bonds, angles and trigonals need explicit atoms (an array), whose order gives the indices');
    const terms = {
        bond: readTerms('bond', termSpecs.bond, bond, forceField.bonds ?? undefined, bonds, sim.store.count),
        angle: readTerms('angle', termSpecs.angle, angle, forceField.angles ?? undefined, angles, sim.store.count),
        trigonal: readTerms('trigonal', termSpecs.trigonal, trigonal, forceField.trigonals ?? undefined, trigonals, sim.store.count),
    };
    const molecules = addRigid(sim, rigid, species, limit?.omega);
    for (const members of molecules) sim.topology._setRigid(members, members);

    if (!groups || typeof groups !== 'object' || Array.isArray(groups)) throw new RangeError('createSystem: groups must be { name: [atom indices] }');
    for (const [name, indices] of Object.entries(groups)) {
        if (!Array.isArray(indices) || !indices.every(i => Number.isInteger(i) && i >= 0 && i < sim.store.count)) {
            throw new RangeError(`createSystem: group '${name}' must list atom indices from 0 to ${sim.store.count - 1}`);
        }
        sim.addGroup(name, indices);
    }

    // Fixes that change the topology (freeze) come before the pair style, which reads them; the rest after the forces.
    const build = { rng, frozen: new Uint8Array(sim.store.count), kspaceInput: kspace ?? null, kspace: null, slab: null, field: null, coulomb: null, coupling: COULOMB_K / dielectric };
    const fixSpecs = fixes.map(readFix);
    const makeFix = ({ spec, style, params }) => {
        const part = spec.make(params, Object.assign(build, { sim, style }));
        if (part === null || part === undefined) return;
        if (part instanceof Thermostat) { sim.addThermostat(part); return; }
        part.enabled = true;
        sim.addForce(part);
        // the electrode solver sets the charges the other forces read, so it runs first
        if (part instanceof ConstantPotential) sim.forces = [part, ...sim.forces.filter(f => f !== part)];
    };
    for (const f of fixSpecs) if (f.spec.topology) makeFix(f);

    const weights = readSpecial(special);
    // Atoms a pair force must treat as charged: charged now, or in an electrode whose solver will charge them.
    build.charged = Uint8Array.from(sim.store.charge.subarray(0, sim.store.count), q => (q !== 0 ? 1 : 0));
    for (const f of fixSpecs) {
        if (f.style !== 'electrode/conp') continue;
        for (const name of [f.params.left, f.params.right]) for (const i of sim.groups.get(name)?.indices ?? []) build.charged[i] = 1;
    }
    Object.assign(build, { molecules, weights, bonded: !!terms.bond?.entries.length });
    sim.topology._setWeights('createSystem special', weights);
    const weighted = (build.bonded || molecules.length > 0) && (molecules.length > 0 || [...weights.lj, ...weights.coul].some(w => w !== 1));
    const pairForces = addPair(sim, pair, pairSpec, species, pairs, neighbor, weighted, build);
    defineSpecies(sim.topology, pairSpec, input.forceField);
    if (pairForces) sim.topology._followPair(pairForces);
    const { shaken, others } = readConstraints(constraints, terms.bond, sim);
    if (kspace) {
        const { style, accuracy = 1e-5, order, mesh } = kspace;
        build.kspace = style === 'ewald'
            ? new EwaldForce({ kernel: build.coulomb, accuracy })
            : new PPPMForce({ kernel: build.coulomb, accuracy, ...(order !== undefined && { order }), ...(mesh !== undefined && { mesh }) });
        sim.addForce(build.kspace);
        if (kspace.slab) sim.addForce(build.slab = new SlabCorrection({ kernel: build.coulomb }));
    }
    const top = sim.topology;
    for (const [kind, t] of Object.entries(terms)) {
        if (!t) continue;
        const list = TERMS[kind].list;
        top.defineStyle(kind, termSpecs[kind]);
        const entries = kind === 'bond' ? t.entries.filter(b => !shaken.types.has(b.type)) : t.entries;
        const force = termSpecs[kind].make(t.params, { sim, types: t.types, [list]: entries, topology: top, ...(kind === 'bond' && { skipTypes: shaken.types }) });
        for (const [name, coeffs] of Object.entries(input.forceField[list] ?? {})) top._defineType(kind, `createSystem forceField.${list}`, name, coeffs);
        for (const e of t.entries) top._addTerm(kind, top.typeIndex(kind, e.type), TERMS[kind].atoms.map(a => e[a]));
        if (force && force.topology !== top) top._keepsList(kind, input[kind].style, force);
        else if (force) top._readsTable(kind, input[kind].style, force);
        if (force) sim.addForce(force);
    }

    // efield first, so a later fix (electrode/conp) finds it in the build context as field
    for (const f of fixSpecs) if (!f.spec.topology && f.style === 'efield') makeFix(f);
    for (const f of fixSpecs) if (!f.spec.topology && f.style !== 'efield') makeFix(f);

    for (const c of shaken.constraints) sim.addConstraint(c);
    for (const c of others) sim.addConstraint(c);

    if (velocity) setTemperature(sim, velocity);
    // Places the rigid members, so that positions read before the first step (sim.query, store.x) are the bodies'.
    sim.refresh();
    return sim;
}

// rigid: { templates: { name: [{ species, dx, dy }] }, molecules: [{ template, x, y, theta }] }: each molecule is a
// rigid body of its template's members, appended after the atoms; offsets are taken from the template's centre of mass.
// Returns the member index lists, whose pairs the pair force leaves out.
function addRigid(sim, rigid, species, maxOmega = Infinity) {
    if (rigid === undefined) return [];
    if (!isObj(rigid)) throw new RangeError('createSystem: rigid must be { templates, molecules }');
    rejectUnknown('createSystem rigid', rigid, ['templates', 'molecules']);
    const { templates, molecules = [] } = rigid;
    if (!isObj(templates)) throw new RangeError('createSystem rigid: templates must be { name: [{ species, dx, dy }] }');
    if (!Array.isArray(molecules)) throw new RangeError('createSystem rigid: molecules must be an array');
    const sets = {};
    for (const [name, members] of Object.entries(templates)) {
        if (!Array.isArray(members) || !members.length) throw new RangeError(`createSystem rigid: template '${name}' must list its members`);
        let M = 0, cx = 0, cy = 0;
        for (const m of members) {
            rejectUnknown(`createSystem rigid template '${name}' member`, m, ['species', 'dx', 'dy']);
            if (!(m.species in species)) throw new RangeError(`createSystem rigid: template '${name}' species '${m.species}' is not in forceField`);
            if (!Number.isFinite(m.dx) || !Number.isFinite(m.dy)) throw new RangeError(`createSystem rigid: template '${name}' members need finite dx and dy`);
            const mass = species[m.species].mass;
            M += mass; cx += mass * m.dx; cy += mass * m.dy;
        }
        cx /= M; cy /= M;
        sets[name] = new RigidBodySet({
            template: members.map(m => {
                const sp = species[m.species];
                return { species: m.species, mass: sp.mass, charge: sp.q ?? 0, radius: speciesRadius(sp), dx: m.dx - cx, dy: m.dy - cy };
            }),
            maxOmega,
            name,
        });
    }
    const lists = [];
    for (const mol of molecules) {
        if (!isObj(mol)) throw new RangeError('createSystem rigid: each molecule must be { template, x, y, theta }');
        rejectUnknown('createSystem rigid molecule', mol, ['template', 'x', 'y', 'theta']);
        const set = sets[mol.template];
        if (!set) throw new RangeError(`createSystem rigid: unknown template '${mol.template}'; known: ${Object.keys(sets).join(', ')}`);
        if (!Number.isFinite(mol.x) || !Number.isFinite(mol.y) || !Number.isFinite(mol.theta ?? 0)) throw new RangeError('createSystem rigid: molecules need finite x, y and theta');
        const b = set.add(sim.store, { x: mol.x, y: mol.y, theta: mol.theta ?? 0 });
        const t = set.template.length;
        lists.push(Array.from(set.members.subarray(b * t, b * t + t)));
    }
    for (const set of Object.values(sets)) if (set.count) sim.addRigidBodies(set);
    return lists;
}

function readFix(fix) {
    if (!fix || typeof fix !== 'object') throw new RangeError(`createSystem: each fix must be { style, ... }, got ${JSON.stringify(fix)}`);
    const spec = fixStyle(fix.style);
    if (!spec) throw new RangeError(`createSystem: unknown fix style '${fix?.style}'; known: ${fixStyleNames().join(', ')}`);
    const { style, ...params } = fix;
    rejectUnknown(`createSystem fix '${style}'`, params, Object.keys(spec.keys));
    return { spec, style, params };
}

// The species table, from the input's own values: the topology converts them from the units style as toInternal does.
function defineSpecies(topology, pairSpec, forceField) {
    if (pairSpec) topology.defineStyle('pair', pairSpec);
    const { pairs, bonds, angles, trigonals, ...species } = forceField;
    for (const [name, values] of Object.entries(species)) {
        topology.defineSpecies(name, Object.fromEntries(Object.entries(values).filter(([, v]) => v !== undefined)));
    }
}

// constraints: [{ style: 'shake', bonds: [type, ...], tolerance?, maxIter? }]: the bonds of those types become fixed
// distances at their r0, held by SHAKE and RATTLE, and leave the bond force; they still count as bonds for the special
// pair weights. [{ style: 'recenter', group }]: the group's centre of mass is held where it is after the first drift.
function readConstraints(constraints, bonds, sim) {
    if (!Array.isArray(constraints)) throw new RangeError('createSystem: constraints must be an array');
    const others = [];
    for (const c of constraints) {
        if (c?.style !== 'recenter') continue;
        rejectUnknown("createSystem constraint 'recenter'", c, ['style', 'group']);
        const group = sim.groups.get(c.group);
        if (!group) throw new RangeError(`createSystem constraint 'recenter': unknown group '${c.group}'`);
        others.push(new GroupRecenter({ indices: Array.from(group.indices) }));
    }
    return { shaken: readShake(constraints.filter(c => c?.style !== 'recenter'), bonds, sim.topology), others };
}

function readShake(constraints, bonds, topology) {
    const types = new Set(), out = [];
    for (const c of constraints) {
        if (!c || c.style !== 'shake') throw new RangeError(`createSystem: unknown constraint style '${c?.style}'; known: shake, recenter`);
        rejectUnknown("createSystem constraint 'shake'", c, ['style', 'bonds', 'tolerance', 'maxIter']);
        if (!Array.isArray(c.bonds) || !c.bonds.length) throw new RangeError("createSystem constraint 'shake': bonds must list bond types");
        for (const type of c.bonds) {
            if (!bonds || !(type in bonds.types)) throw new RangeError(`createSystem constraint 'shake': bond type '${type}' is not in forceField.bonds`);
            const c = bonds.types[type];
            if (!('r0' in c)) throw new RangeError(`createSystem constraint 'shake': bond type '${type}' has ${Object.keys(c).join(', ')}, without the r0 SHAKE holds a bond at; use a bond style with r0, such as harmonic`);
            if (!(c.r0 > 0)) throw new RangeError(`createSystem constraint 'shake': bond type '${type}' needs a positive r0`);
            types.add(type);
        }
        out.push(RattleConstraint.fromTopology(topology, new Set(c.bonds), { tolerance: c.tolerance, maxIter: c.maxIter }));
    }
    return { types, constraints: out };
}
