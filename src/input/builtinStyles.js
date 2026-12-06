import { LJForce }          from '../pair/LJForce.js';
import { MorseForce }       from '../pair/MorseForce.js';
import { BuckinghamForce }  from '../pair/BuckinghamForce.js';
import { YukawaForce }      from '../pair/YukawaForce.js';
import { SoftForce }        from '../pair/SoftForce.js';
import { DSFKernel }        from '../pair/DSFKernel.js';
import { CoulombPairForce } from '../pair/CoulombPairForce.js';
import { ThermalForce }     from '../fix/ThermalForce.js';
import { NoseHooverForce }  from '../fix/NoseHooverForce.js';
import { BerendsenForce }   from '../fix/BerendsenForce.js';
import { AndersenForce }    from '../fix/AndersenForce.js';
import { HarmonicBondForce } from '../bond/HarmonicBondForce.js';
import { FENEBondForce }    from '../bond/FENEBondForce.js';
import { HarmonicAngleForce } from '../angle/HarmonicAngleForce.js';
import { registerPairStyle, registerFixStyle, registerBondStyle, registerAngleStyle, positive } from './registry.js';

function checkLJ(species, pairs) {
    for (const [name, sp] of Object.entries(species)) {
        positive(`forceField '${name}' sigma`, sp.sigma);
        if (!Number.isFinite(sp.epsilon) || sp.epsilon < 0) throw new RangeError(`createSystem: forceField '${name}' epsilon must be finite and non-negative`);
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
        return [lj, new CoulombPairForce({ kernel: new DSFKernel({ cutoff, ...(params.alpha !== undefined && { alpha: params.alpha }) }) })];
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
    make: withCutoff(({ kappa, cutoff }, { species, pairs, neighbor }) => new YukawaForce({ species, overrides: pairs, kappa, cutoff, ...skinOf(neighbor) })),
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
    if (!Number.isFinite(c.D0) || c.D0 < 0) throw new RangeError(`createSystem: ${where} D0 must be finite and non-negative`);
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

const thermostat = (keys, build) => ({
    keys,
    make(params, context) {
        for (const k of Object.keys(keys)) positive(`fix '${context.style}' ${k}`, params[k]);
        return build(params, context);
    },
});

registerFixStyle('langevin', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { rng }) => new ThermalForce({ temperature: f.temperature, gamma: 1 / f.damp, rng })));
registerFixStyle('nvt', thermostat({ temperature: 'temperature', damp: 'time' }, f => new NoseHooverForce({ temperature: f.temperature, tau: f.damp })));
registerFixStyle('temp/berendsen', thermostat({ temperature: 'temperature', damp: 'time' }, f => new BerendsenForce({ temperature: f.temperature, tau: f.damp })));
registerFixStyle('andersen', thermostat({ temperature: 'temperature', nu: 'frequency' }, (f, { rng }) => new AndersenForce({ temperature: f.temperature, nu: f.nu, rng })));

const nonNegative = (where, v) => {
    if (!Number.isFinite(v) || v < 0) throw new RangeError(`createSystem: ${where} must be finite and non-negative`);
};
const eachType = (types, kind, check) => { for (const [name, c] of Object.entries(types)) check(`forceField.${kind} '${name}'`, c); };

registerBondStyle('harmonic', {
    coeffs: { K: 'energy/length^2', r0: 'length' },
    make(params, { types, bonds }) {
        eachType(types, 'bonds', (where, c) => { nonNegative(`${where} K`, c.K); nonNegative(`${where} r0`, c.r0); });
        return new HarmonicBondForce({ bonds });
    },
});

registerBondStyle('fene', {
    coeffs: { K: 'energy/length^2', R0: 'length', epsilon: 'energy', sigma: 'length' },
    make(params, { types, bonds }) {
        eachType(types, 'bonds', (where, c) => { nonNegative(`${where} K`, c.K); positive(`${where} R0`, c.R0); nonNegative(`${where} epsilon`, c.epsilon); positive(`${where} sigma`, c.sigma); });
        return new FENEBondForce({ bonds });
    },
});

registerAngleStyle('harmonic', {
    coeffs: { K: 'energy', theta0: null },
    make(params, { types, angles }) {
        eachType(types, 'angles', (where, c) => {
            nonNegative(`${where} K`, c.K);
            if (!Number.isFinite(c.theta0) || c.theta0 < 0 || c.theta0 > 180) throw new RangeError(`createSystem: ${where} theta0 must be between 0 and 180 degrees`);
        });
        return new HarmonicAngleForce({ angles: angles.map(a => ({ ...a, theta0: a.theta0 * Math.PI / 180 })) });
    },
});
