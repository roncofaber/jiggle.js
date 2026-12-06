import { LJForce }          from '../pair/LJForce.js';
import { DSFKernel }        from '../pair/DSFKernel.js';
import { CoulombPairForce } from '../pair/CoulombPairForce.js';
import { ThermalForce }     from '../fix/ThermalForce.js';
import { NoseHooverForce }  from '../fix/NoseHooverForce.js';
import { BerendsenForce }   from '../fix/BerendsenForce.js';
import { AndersenForce }    from '../fix/AndersenForce.js';
import { rejectUnknown }    from '../utils/validate.js';

const pairStyles = new Map();
const fixStyles = new Map();

function register(map, fn, name, spec, { replace = false } = {}) {
    if (typeof name !== 'string' || !name) throw new RangeError(`${fn}: the name must be a non-empty string`);
    if (typeof spec?.make !== 'function') throw new RangeError(`${fn} '${name}': make must be a function`);
    if (map.has(name) && !replace) throw new RangeError(`${fn}: '${name}' is already registered; pass { replace: true } to replace it`);
    map.set(name, spec);
}

export function registerPairStyle(name, spec, options) {
    rejectUnknown(`registerPairStyle '${name}'`, spec ?? {}, ['keys', 'species', 'coulomb', 'make']);
    register(pairStyles, 'registerPairStyle', name, spec && { keys: spec.keys ?? {}, species: spec.species ?? {}, coulomb: !!spec.coulomb, make: spec.make }, options);
}

export function registerFixStyle(name, spec, options) {
    rejectUnknown(`registerFixStyle '${name}'`, spec ?? {}, ['keys', 'make']);
    register(fixStyles, 'registerFixStyle', name, spec && { keys: spec.keys ?? {}, make: spec.make }, options);
}

export const pairStyle = name => pairStyles.get(name);
export const fixStyle = name => fixStyles.get(name);
export const pairStyleNames = (filter = () => true) => [...pairStyles].filter(([, s]) => filter(s)).map(([n]) => n);
export const fixStyleNames = () => [...fixStyles.keys()];

export const positive = (where, v) => {
    if (!Number.isFinite(v) || v <= 0) throw new RangeError(`createSystem: ${where} must be finite and positive`);
};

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
