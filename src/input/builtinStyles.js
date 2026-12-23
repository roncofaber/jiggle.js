import { LJForce }          from '../pair/LJForce.js';
import { MorseForce }       from '../pair/MorseForce.js';
import { BuckinghamForce }  from '../pair/BuckinghamForce.js';
import { YukawaForce }      from '../pair/YukawaForce.js';
import { SoftForce }        from '../pair/SoftForce.js';
import { DSFKernel }        from '../pair/DSFKernel.js';
import { CoulombPairForce } from '../pair/CoulombPairForce.js';
import { LangevinThermostat } from '../thermostat/LangevinThermostat.js';
import { CSVRThermostat }     from '../thermostat/CSVRThermostat.js';
import { RegionalCSVRThermostat } from '../thermostat/RegionalCSVRThermostat.js';
import { NoseHooverChainThermostat } from '../thermostat/NoseHooverChainThermostat.js';
import { BerendsenThermostat } from '../thermostat/BerendsenThermostat.js';
import { AndersenThermostat } from '../thermostat/AndersenThermostat.js';
import { HarmonicBondForce } from '../bond/HarmonicBondForce.js';
import { FENEBondForce }    from '../bond/FENEBondForce.js';
import { HarmonicAngleForce } from '../angle/HarmonicAngleForce.js';
import { TrigonalForce }    from '../angle/TrigonalForce.js';
import { PackedPairForce }   from '../pair/PackedPairForce.js';
import { EwaldKernel }       from '../pair/EwaldKernel.js';
import { FiniteFieldForce }  from '../fix/FiniteFieldForce.js';
import { RestraintForce }    from '../fix/RestraintForce.js';
import { ConstantPotential } from '../fix/ConstantPotential.js';
import { VelocityLimit }     from '../fix/VelocityLimit.js';
import { registerPairStyle, registerFixStyle, registerBondStyle, registerAngleStyle, registerTrigonalStyle, positive, nonNegative } from './registry.js';
import { positive as checkPositive, nonNegative as checkNonNegative } from '../utils/validate.js';

function checkLJ(species, pairs) {
    for (const [name, sp] of Object.entries(species)) {
        positive(`forceField '${name}' sigma`, sp.sigma);
        nonNegative(`forceField '${name}' epsilon`, sp.epsilon);
    }
    for (const [key, p] of Object.entries(pairs)) {
        if (!(Number.isFinite(p.sigma) && p.sigma > 0) || !(Number.isFinite(p.epsilon) && p.epsilon >= 0))
            throw new RangeError(`forceField.pairs ${key} needs a finite positive sigma and a non-negative epsilon, or 'mix'`);
    }
}

function ljForce({ cutoff }, { species, pairs, neighbor, checkCutoff }) {
    positive('pair cutoff', cutoff);
    checkLJ(species, pairs);
    checkCutoff('pair cutoff', cutoff);
    const ljSpecies = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, { epsilon: sp.epsilon, sigma: sp.sigma }]));
    return new LJForce({ species: ljSpecies, cutoff, overrides: pairs, ...(neighbor.skin !== undefined && { skin: neighbor.skin }) });
}

const LJ_SPECIES = { epsilon: 'energy', sigma: 'length' };

registerPairStyle('lj/cut', { keys: { cutoff: 'length' }, species: LJ_SPECIES, make: ljForce });

registerPairStyle('lj/cut/coul/dsf', {
    keys: { cutoff: 'length', coulCutoff: 'length', alpha: 'inverseLength' }, species: LJ_SPECIES, coulomb: true,
    make(params, context) {
        const lj = ljForce(params, context);
        const cutoff = params.coulCutoff ?? params.cutoff;
        positive('pair coulCutoff', cutoff);
        context.checkCutoff('pair coulCutoff', cutoff);
        return [lj, new CoulombPairForce({ skin: context.neighbor.skin ?? 0, kernel: new DSFKernel({ cutoff, coupling: context.coupling, ...(params.alpha !== undefined && { alpha: params.alpha }) }) })];
    },
});

// Shifted-force LJ (the exact derivative of U(r) - U(rc) + fc (r^2 - rc^2) / 2, with fc the force over r at rc; LAMMPS
// lj/smooth/linear shifts the force itself, so the two differ by a few percent inside the cutoff) and Coulomb
// on one PackedPairForce, which needs a box periodic in y and leaves out pairs within a rigid molecule and bonded pairs
// of special weight 0; species with no epsilon and sigma carry no LJ site. Pairs between two frozen atoms are skipped.
function packedPair(style, params, { sim, species, pairs, neighbor, checkCutoff, frozen, charged, weights }, makeKernel) {
    const { cutoff, coulCutoff = cutoff, shellEvery = 1, clamp } = params;
    positive('pair cutoff', cutoff);
    positive('pair coulCutoff', coulCutoff);
    checkCutoff('pair cutoff', cutoff);
    checkCutoff('pair coulCutoff', coulCutoff);
    if (!Number.isInteger(shellEvery) || shellEvery < 1) throw new RangeError(`createSystem pair '${style}': shellEvery must be a positive integer`);
    if (!sim.boundary.periodicY) throw new RangeError(`createSystem pair '${style}': needs a boundary periodic in y; use 'lj/cut/coul/dsf' for others`);
    if ([...weights.lj, ...weights.coul].some(w => w !== 0 && w !== 1)) throw new RangeError(`createSystem pair '${style}': special weights must be 0 or 1; use 'lj/cut/coul/dsf' for others`);
    const ljTypes = {};
    for (const [name, { epsilon, sigma }] of Object.entries(species)) {
        if (epsilon === undefined && sigma === undefined) continue;
        positive(`forceField '${name}' sigma`, sigma);
        nonNegative(`forceField '${name}' epsilon`, epsilon);
        ljTypes[name] = { epsilon, sigma };
    }
    const ljPairs = Object.entries(pairs).map(([key, p]) => {
        const [a, b] = key.split('-');
        if (!(a in ljTypes) || !(b in ljTypes)) throw new RangeError(`createSystem pair '${style}': forceField.pairs ${key} names a species without epsilon and sigma`);
        if (!(p.sigma > 0) || !(p.epsilon >= 0)) throw new RangeError(`forceField.pairs ${key} needs a finite positive sigma and a non-negative epsilon, or 'mix'`);
        return { types: [a, b], epsilon: p.epsilon, sigma: p.sigma };
    });
    const minSigma = Math.min(...Object.values(ljTypes).map(t => t.sigma));
    if (clamp !== undefined) positive('pair clamp', clamp);
    return new PackedPairForce({
        kernel: makeKernel(coulCutoff), ljCutoff: cutoff, skin: neighbor.skin ?? 2.0, shellEvery, ljTypes, ljPairs,
        alwaysCharged: charged, anchored: frozen, clamp: clamp ?? (Number.isFinite(minSigma) ? minSigma / 2 : null),
    });
}

registerPairStyle('lj/sf/coul/dsf', {
    keys: { cutoff: 'length', coulCutoff: 'length', alpha: 'inverseLength', shellEvery: null, clamp: 'length' }, species: LJ_SPECIES, coulomb: true,
    make: (params, context) => packedPair('lj/sf/coul/dsf', params, context,
        rc => new DSFKernel({ cutoff: rc, coupling: context.coupling, ...(params.alpha !== undefined && { alpha: params.alpha }) })),
});

// As lj/sf/coul/dsf with the real-space part of an Ewald sum; the top-level kspace adds the reciprocal part.
registerPairStyle('lj/sf/coul/long', {
    keys: { cutoff: 'length', coulCutoff: 'length', shellEvery: null, clamp: 'length' }, species: LJ_SPECIES, coulomb: true, longRange: true,
    make: (params, context) => packedPair('lj/sf/coul/long', params, context,
        rc => new EwaldKernel({ cutoff: rc, coupling: context.coupling, accuracy: context.kspaceInput.accuracy ?? 1e-5 })),
});

// Constant-potential electrodes on two groups, as LAMMPS fix electrode/conp, solved with the pair style's Coulomb
// kernel and, when present, the kspace solver and the efield fix. createSystem puts it first among the forces.
registerFixStyle('electrode/conp', {
    keys: {
        left: null, right: null, potential: 'energy/charge', mode: null, charge: 'charge', sites: null, every: null, selfRadius: 'length', eta: 'inverseLength',
        invertEvery: null, planeLeft: 'length', planeRight: 'length', temperature: 'temperature', thermoTau: 'time',
    },
    make({ left, right, planeLeft, planeRight, ...rest }, { sim, rng, coulomb, kspace, slab, field }) {
        if (!coulomb) throw new RangeError("createSystem fix 'electrode/conp': needs a pair style with Coulomb");
        const indices = name => {
            const g = sim.groups.get(name);
            if (!g) throw new RangeError(`createSystem fix 'electrode/conp': unknown group '${name}'`);
            return g.indices;
        };
        if (kspace && !field && !slab) throw new RangeError("createSystem fix 'electrode/conp': with kspace it needs the efield fix, which sets the potential drop across the periodic x boundary, or kspace slab: true with a vacuum gap at that boundary, which makes the electrodes two conductors");
        if (field && slab) throw new RangeError("createSystem fix 'electrode/conp': the efield fix and kspace slab: true exclude each other");
        if (planeLeft === undefined || planeRight === undefined) throw new RangeError("createSystem fix 'electrode/conp': needs planeLeft and planeRight");
        return new ConstantPotential({ ...rest, coulomb, left: indices(left), right: indices(right), planeLeft, planeRight, kspace, slab, field, rng });
    },
});

// A uniform field along +x on every charge, as LAMMPS fix efield (kcal/(mol Å e) in real units).
registerFixStyle('efield', {
    keys: { field: 'energy/length/charge' },
    make({ field }, context) {
        if (!Number.isFinite(field)) throw new RangeError("createSystem fix 'efield': field must be finite");
        return (context.field = new FiniteFieldForce({ field }));
    },
});

// Tethers to a point and distance restraints: entries [{ atom, point: { x, y }, k, r0, w }] and [{ atoms: [i, j], k, r0, w }]
// with k in energy/length^2 and r0 and the point in length.
registerFixStyle('restrain', {
    keys: { entries: null },
    make({ entries }, { sim }) {
        if (!Array.isArray(entries)) throw new TypeError("createSystem fix 'restrain': entries must be an array");
        const u = sim.units, length = v => (typeof v === 'number' ? u.toInternal('length', v) : v);
        return new RestraintForce({
            entries: entries.map(e => !e || typeof e !== 'object' ? e : {
                ...e,
                ...(typeof e.k === 'number' && { k: u.toInternal('energy/length^2', e.k) }),
                ...(e.r0 !== undefined && { r0: length(e.r0) }),
                ...(e.point && typeof e.point === 'object' && { point: { x: length(e.point.x), y: length(e.point.y) } }),
            }),
        });
    },
});

const skinOf = neighbor => (neighbor.skin !== undefined ? { skin: neighbor.skin } : {});
const withCutoff = build => (params, context) => {
    positive('pair cutoff', params.cutoff);
    context.checkCutoff('pair cutoff', params.cutoff);
    return build(params, context);
};

registerPairStyle('buck', {
    keys: { cutoff: 'length' }, species: { A: 'energy', rho: 'length', C: 'energy*length^6' },
    make: withCutoff(({ cutoff }, { species, pairs, neighbor }) => new BuckinghamForce({ species, overrides: pairs, cutoff, ...skinOf(neighbor) })),
});

registerPairStyle('yukawa', {
    keys: { kappa: 'inverseLength', cutoff: 'length' }, species: { A: 'energy*length' },
    make: withCutoff(({ kappa, cutoff }, { species, pairs, neighbor }) => {
        nonNegative('pair kappa', kappa);
        return new YukawaForce({ species, overrides: pairs, kappa, cutoff, ...skinOf(neighbor) });
    }),
});

registerPairStyle('soft', {
    keys: { cutoff: 'length' }, species: { A: 'energy' },
    make: withCutoff(({ cutoff }, { species, pairs, neighbor }) => new SoftForce({ species, overrides: pairs, cutoff, ...skinOf(neighbor) })),
});

registerPairStyle('wca', {
    keys: {}, species: LJ_SPECIES,
    make(params, { species, pairs, neighbor, checkCutoff }) {
        checkLJ(species, pairs);
        const ljSpecies = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, { epsilon: sp.epsilon, sigma: sp.sigma }]));
        const force = new LJForce({ species: ljSpecies, overrides: pairs, cutoffMult: 2 ** (1 / 6), ...skinOf(neighbor) });
        checkCutoff('the wca cutoff 2^(1/6) sigma', force.maxCutoff);
        return force;
    },
});

const toMorse = (where, c) => {
    nonNegative(`${where} D0`, c.D0);
    positive(`${where} alpha`, c.alpha);
    positive(`${where} r0`, c.r0);
    return { De: c.D0, a: c.alpha, re: c.r0 };
};
registerPairStyle('morse', {
    keys: { cutoff: 'length' }, species: { D0: 'energy', alpha: 'inverseLength', r0: 'length' },
    make: withCutoff(({ cutoff }, { species, pairs, neighbor }) => new MorseForce({
        species: Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, toMorse(`forceField '${n}'`, sp)])),
        overrides: Object.fromEntries(Object.entries(pairs).map(([k, p]) => [k, toMorse(`forceField.pairs ${k}`, p)])),
        cutoff, minDistMult: 0, ...skinOf(neighbor),
    })),
});

// Every thermostat style also takes an optional group (a name from the input's groups) and every (act every n steps).
const thermostat = (keys, build) => ({
    keys: { ...keys, group: null, every: null },
    make(params, context) {
        for (const k of Object.keys(keys)) (k === 'temperature' ? nonNegative : positive)(`fix '${context.style}' ${k}`, params[k]);
        const { group = null, every = 1 } = params;
        if (group !== null && !context.sim.groups.has(group)) throw new RangeError(`createSystem fix '${context.style}': unknown group '${group}'`);
        return build(params, { ...context, scope: { group, every, rng: context.rng } });
    },
});

// Fixes the group's atoms (zero velocity, not integrated), as LAMMPS fix setforce 0 0 0 on a group; it is applied before
// the pair style, which may skip pairs between two frozen atoms.
registerFixStyle('freeze', {
    keys: { group: null },
    topology: true,
    make({ group }, { sim, frozen }) {
        const g = sim.groups.get(group);
        if (!g) throw new RangeError(`createSystem fix 'freeze': unknown group '${group}'`);
        if (g.indices.some(i => sim.store.body[i] >= 0)) throw new RangeError(`createSystem fix 'freeze': group '${group}' holds rigid-body members, which the body set integrates`);
        sim.setFixed(g.indices, true);
        for (const i of g.indices) frozen[i] = 1;
        return null;
    },
});
// Caps the group's speed once a step, between the drifts, at xmax (length) per step, as LAMMPS fix nve/limit but with
// an approximate displacement bound, tallying the kinetic energy it removes as heat.
registerFixStyle('nve/limit', {
    keys: { group: null, xmax: 'length' },
    make({ group, xmax }, { sim }) {
        positive("createSystem fix 'nve/limit' xmax", xmax);
        if (!sim.groups.has(group)) throw new RangeError(`createSystem fix 'nve/limit': unknown group '${group}'`);
        sim.addVelocityLimit(new VelocityLimit({ group, maxDisplacement: xmax }));
        return null;
    },
});
registerFixStyle('langevin', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { scope }) => new LangevinThermostat({ temperature: f.temperature, gamma: 1 / f.damp, ...scope })));
registerFixStyle('nvt', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { scope }) => new NoseHooverChainThermostat({ temperature: f.temperature, tau: f.damp, ...scope })));
registerFixStyle('temp/berendsen', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { scope }) => new BerendsenThermostat({ temperature: f.temperature, tau: f.damp, ...scope })));
registerFixStyle('temp/csvr', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { scope }) => new CSVRThermostat({ temperature: f.temperature, tau: f.damp, ...scope })));
registerFixStyle('temp/csvr/regional', thermostat({ temperature: 'temperature', damp: 'time', region: 'length' }, (f, { scope }) => new RegionalCSVRThermostat({ temperature: f.temperature, tau: f.damp, region: f.region, ...scope })));
registerFixStyle('andersen', thermostat({ temperature: 'temperature', nu: 'frequency' }, (f, { scope }) => new AndersenThermostat({ temperature: f.temperature, nu: f.nu, ...scope })));

// check(coeffs, where) gets one type's coefficients in internal units, from createSystem and topology.defineBondType alike.
registerBondStyle('harmonic', {
    coeffs: { K: 'energy/length^2', r0: 'length' },
    check: (c, where) => { checkNonNegative(`${where} K`, c.K); checkNonNegative(`${where} r0`, c.r0); },
    make: (params, { topology, skipTypes }) => new HarmonicBondForce({ topology, skipTypes }),
});

registerBondStyle('fene', {
    coeffs: { K: 'energy/length^2', R0: 'length', epsilon: 'energy', sigma: 'length' },
    check: (c, where) => { checkNonNegative(`${where} K`, c.K); checkPositive(`${where} R0`, c.R0); checkNonNegative(`${where} epsilon`, c.epsilon); checkPositive(`${where} sigma`, c.sigma); },
    make: (params, { topology, skipTypes }) => new FENEBondForce({ topology, skipTypes }),
});

registerAngleStyle('harmonic', {
    coeffs: { K: 'energy', theta0: null },
    check: (c, where) => {
        checkNonNegative(`${where} K`, c.K);
        if (!Number.isFinite(c.theta0) || c.theta0 < 0 || c.theta0 > 180) throw new RangeError(`${where} theta0 must be between 0 and 180 degrees`);
    },
    make: (params, { topology }) => new HarmonicAngleForce({ topology }),
});

// E = K |u1 + u2 + u3|^2; K in energy per rad^2, as the harmonic angle's K.
registerTrigonalStyle('cosine', {
    coeffs: { K: 'energy' },
    check: (c, where) => checkNonNegative(`${where} K`, c.K),
    make: (params, { topology }) => new TrigonalForce({ topology }),
});
