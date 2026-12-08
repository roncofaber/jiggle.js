import { rejectUnknown, positive as checkPositive, nonNegative as checkNonNegative } from '../utils/validate.js';

const pairStyles = new Map();
const fixStyles = new Map();
const bondStyles = new Map();
const angleStyles = new Map();
const trigonalStyles = new Map();
const latticeStyles = new Map();
const modelStyles = new Map();
const sweepStyles = new Map();

function register(map, fn, name, spec, { replace = false } = {}) {
    if (typeof name !== 'string' || !name) throw new RangeError(`${fn}: the name must be a non-empty string`);
    if (typeof spec?.make !== 'function') throw new RangeError(`${fn} '${name}': make must be a function`);
    if (map.has(name) && !replace) throw new RangeError(`${fn}: '${name}' is already registered; pass { replace: true } to replace it`);
    map.set(name, spec);
}

export function registerPairStyle(name, spec, options) {
    rejectUnknown(`registerPairStyle '${name}'`, spec ?? {}, ['keys', 'species', 'coulomb', 'longRange', 'make']);
    register(pairStyles, 'registerPairStyle', name, spec && { keys: spec.keys ?? {}, species: spec.species ?? {}, coulomb: !!spec.coulomb, longRange: !!spec.longRange, make: spec.make }, options);
}

export function registerFixStyle(name, spec, options) {
    rejectUnknown(`registerFixStyle '${name}'`, spec ?? {}, ['keys', 'topology', 'make']);
    register(fixStyles, 'registerFixStyle', name, spec && { keys: spec.keys ?? {}, topology: !!spec.topology, make: spec.make }, options);
}

export function registerBondStyle(name, spec, options) {
    rejectUnknown(`registerBondStyle '${name}'`, spec ?? {}, ['keys', 'coeffs', 'check', 'make']);
    register(bondStyles, 'registerBondStyle', name, spec && { keys: spec.keys ?? {}, coeffs: spec.coeffs ?? {}, check: spec.check ?? null, make: spec.make }, options);
}

export function registerAngleStyle(name, spec, options) {
    rejectUnknown(`registerAngleStyle '${name}'`, spec ?? {}, ['keys', 'coeffs', 'check', 'make']);
    register(angleStyles, 'registerAngleStyle', name, spec && { keys: spec.keys ?? {}, coeffs: spec.coeffs ?? {}, check: spec.check ?? null, make: spec.make }, options);
}

export function registerTrigonalStyle(name, spec, options) {
    rejectUnknown(`registerTrigonalStyle '${name}'`, spec ?? {}, ['keys', 'coeffs', 'check', 'make']);
    register(trigonalStyles, 'registerTrigonalStyle', name, spec && { keys: spec.keys ?? {}, coeffs: spec.coeffs ?? {}, check: spec.check ?? null, make: spec.make }, options);
}

const simple = (map, fn) => (name, spec, options) => {
    rejectUnknown(`${fn} '${name}'`, spec ?? {}, ['keys', 'make']);
    register(map, fn, name, spec && { keys: spec.keys ?? {}, make: spec.make }, options);
};

// Lattice Monte Carlo styles for createLattice: make(params) returns a Lattice, make(params, { lattice }) a model,
// make(params, { model }) a sweep function.
export const registerLatticeStyle = simple(latticeStyles, 'registerLatticeStyle');
export const registerModelStyle = simple(modelStyles, 'registerModelStyle');
export const registerSweepStyle = simple(sweepStyles, 'registerSweepStyle');
export const latticeStyle = name => latticeStyles.get(name);
export const modelStyle = name => modelStyles.get(name);
export const sweepStyle = name => sweepStyles.get(name);
export const latticeStyleNames = () => [...latticeStyles.keys()];
export const modelStyleNames = () => [...modelStyles.keys()];
export const sweepStyleNames = () => [...sweepStyles.keys()];

export const bondStyle = name => bondStyles.get(name);
export const angleStyle = name => angleStyles.get(name);
export const bondStyleNames = () => [...bondStyles.keys()];
export const angleStyleNames = () => [...angleStyles.keys()];
export const trigonalStyle = name => trigonalStyles.get(name);
export const trigonalStyleNames = () => [...trigonalStyles.keys()];
export const pairStyle = name => pairStyles.get(name);
export const fixStyle = name => fixStyles.get(name);
export const pairStyleNames = (filter = () => true) => [...pairStyles].filter(([, s]) => filter(s)).map(([n]) => n);
export const fixStyleNames = () => [...fixStyles.keys()];

// The createSystem flavour of the shared checks, so messages say where the bad value came from.
export const positive = (where, v) => checkPositive(`createSystem: ${where}`, v);
export const nonNegative = (where, v) => checkNonNegative(`createSystem: ${where}`, v);
