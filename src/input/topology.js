import { rejectUnknown }  from '../utils/validate.js';
import { bondStyle, angleStyle, trigonalStyle, bondStyleNames, angleStyleNames, trigonalStyleNames } from './registry.js';

// The bonded terms of a createSystem input: a style per kind (bond, angle, trigonal), coefficients per type in
// forceField.bonds / .angles / .trigonals, and lists of [type, atom indices] (an angle's vertex in the middle, a
// trigonal's centre first). key names a term the same whichever order its atoms may be given in.
const sorted = atoms => [...atoms].sort((a, b) => a - b);
export const TERMS = {
    bond:     { list: 'bonds',     arity: 2, atoms: ['i', 'j'],           find: bondStyle,     names: bondStyleNames,     key: a => sorted(a).join('-') },
    angle:    { list: 'angles',    arity: 3, atoms: ['i', 'j', 'k'],      find: angleStyle,    names: angleStyleNames,    key: ([i, j, k]) => { const [a, b] = sorted([i, k]); return `${a}-${j}-${b}`; } },
    trigonal: { list: 'trigonals', arity: 4, atoms: ['i', 'j', 'k', 'l'], find: trigonalStyle, names: trigonalStyleNames, key: ([i, ...l]) => `${i}:${sorted(l).join('-')}` },
};

export function findTermStyle(kind, style, list) {
    const t = TERMS[kind];
    if (style === undefined || style === null) {
        if (Array.isArray(list) && list.length) throw new RangeError(`createSystem: ${t.list} need a ${kind} style (${t.names().join(', ')})`);
        return null;
    }
    if (typeof style !== 'object') throw new RangeError(`createSystem: ${kind} must be { style, ... }, got ${JSON.stringify(style)}`);
    const spec = t.find(style.style);
    if (!spec) throw new RangeError(`createSystem: unknown ${kind} style '${style?.style}'; known: ${t.names().join(', ')}`);
    return spec;
}

// Returns { params, types, entries } with each entry { type, i, j[, k], ...that type's coefficients }, or null.
export function readTerms(kind, spec, style, types = {}, list = [], atomCount) {
    const t = TERMS[kind];
    if (!spec) {
        if (types !== undefined && types !== null && Object.keys(types).length) throw new RangeError(`createSystem: forceField.${t.list} needs a ${kind} style (${t.names().join(', ')})`);
        return null;
    }
    const { style: name, ...params } = style;
    rejectUnknown(`createSystem ${kind} '${name}'`, params, Object.keys(spec.keys));
    if (!types || typeof types !== 'object' || Array.isArray(types)) throw new RangeError(`createSystem: forceField.${t.list} must be an object of ${kind} types`);
    for (const [type, c] of Object.entries(types)) {
        if (!c || typeof c !== 'object') throw new RangeError(`createSystem: forceField.${t.list} '${type}' must be an object of coefficients`);
        rejectUnknown(`createSystem forceField.${t.list} '${type}'`, c, Object.keys(spec.coeffs));
    }
    if (!Array.isArray(list)) throw new RangeError(`createSystem: ${t.list} must be an array of [type, ${t.atoms.join(', ')}]`);
    const seen = new Map();
    const entries = list.map((term, n) => {
        if (!Array.isArray(term) || term.length !== t.arity + 1) throw new RangeError(`createSystem: ${t.list}[${n}] must be [type, ${t.atoms.join(', ')}]`);
        const [type, ...atoms] = term;
        if (!(type in types)) throw new RangeError(`createSystem: ${t.list}[${n}] type '${type}' is not in forceField.${t.list}`);
        if (atoms.some(a => !Number.isInteger(a) || a < 0 || a >= atomCount) || new Set(atoms).size !== atoms.length)
            throw new RangeError(`createSystem: ${t.list}[${n}] needs ${t.arity} different atom indices from 0 to ${atomCount - 1}`);
        const key = t.key(atoms);
        if (seen.has(key)) throw new RangeError(`createSystem: ${t.list}[${n}] ${JSON.stringify(term)} repeats ${t.list}[${seen.get(key)}]; each ${kind} is listed once`);
        seen.set(key, n);
        return { type, ...Object.fromEntries(t.atoms.map((k, m) => [k, atoms[m]])), ...types[type] };
    });
    return { params, types, entries };
}

const SPECIAL_DEFAULT = [0, 0, 0];

// Weights of 1-2, 1-3 and 1-4 pairs as LAMMPS special_bonds, for Lennard-Jones-like and Coulomb pairs; default 0.
export function readSpecial(special = {}) {
    if (!special || typeof special !== 'object') throw new RangeError('createSystem: special must be { lj, coul }');
    rejectUnknown('createSystem special', special, ['lj', 'coul']);
    const read = key => {
        const w = special[key] ?? SPECIAL_DEFAULT;
        if (!Array.isArray(w) || w.length !== 3 || w.some(v => !Number.isFinite(v) || v < 0 || v > 1))
            throw new RangeError(`createSystem: special ${key} must be three weights from 0 to 1 (1-2, 1-3, 1-4 pairs)`);
        return w;
    };
    return { lj: read('lj'), coul: read('coul') };
}
