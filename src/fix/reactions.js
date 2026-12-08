import { Reaction } from './Reaction.js';
import { rejectUnknown } from '../utils/validate.js';

const bondType = (where, sim, type) => {
    const t = sim.topology.typeIndex('bond', type);
    if (t < 0) throw new RangeError(`${where}: unknown bond type '${type}'; defined: ${sim.topology.typeNames('bond').join(', ') || 'none'}`);
    return t;
};
const length = (where, name, v) => {
    if (!Number.isFinite(v) || v < 0) throw new RangeError(`${where}: ${name} must be a non-negative number, got ${v}`);
    return v;
};

// Each atom picks its best partner by better(r, best) (ties to the lower index), and only mutual picks remain, so every
// atom is in at most one candidate, as LAMMPS bond/break and bond/create choose.
const mutual = (pairs, better) => {
    const best = new Map(), pick = (i, j, r) => {
        const b = best.get(i);
        if (!b || better(r, b.r) || (r === b.r && j < b.j)) best.set(i, { j, r });
    };
    for (const [i, j, r] of pairs) { pick(i, j, r); pick(j, i, r); }
    const out = [];
    for (const [i, { j, r }] of best) if (i < j && best.get(j).j === i) out.push({ atoms: [i, j], r });
    return out;
};

// The angle and trigonal terms that contain the bond i-j: an angle with it as an arm, a trigonal with i or j as the
// centre and the other a ligand.
const termsOver = (top, i, j) => {
    const out = new Map();
    for (const { atoms } of top.terms('angle', i)) {
        const [a, v, c] = atoms;
        if ((v === i && (a === j || c === j)) || (v === j && (a === i || c === i))) out.set(`angle ${v} ${Math.min(a, c)} ${Math.max(a, c)}`, ['angle', atoms]);
    }
    for (const { atoms } of top.terms('trigonal', i)) {
        const [centre, ...ligands] = atoms;
        if ((centre === i && ligands.includes(j)) || (centre === j && ligands.includes(i))) out.set(`trigonal ${centre} ${[...ligands].sort((x, y) => x - y)}`, ['trigonal', atoms]);
    }
    return out.values();
};

// Breaks bonds of a type longer than rmax (length, units style), every `every` steps, as LAMMPS fix bond/break: each
// atom picks its longest such bond, a bond whose two atoms both picked it breaks with the probability, and the angle
// and trigonal terms over it go with it. The energy goes to ledger.topology.
export function bondBreak(options = {}) {
    rejectUnknown('bondBreak', options, ['type', 'rmax', 'probability', 'every', 'rng']);
    const { type, rmax, probability = 1, every = 1, rng } = options;
    if (typeof type !== 'string') throw new TypeError('bondBreak: type must be a bond type name');
    length('bondBreak', 'rmax', rmax);
    return new Reaction({
        every, probability, choose: 'all', ...(rng !== undefined && { rng }),
        candidates: (sim, query) => {
            const table = sim.topology.tables.bond, t0 = bondType('bondBreak', sim, type), long = [];
            for (let t = 0; t < table.count; t++) {
                if (table.type[t] !== t0) continue;
                const i = table.atoms[2 * t], j = table.atoms[2 * t + 1], r = query.distance(i, j);
                if (r > rmax) long.push([i, j, r]);
            }
            return mutual(long, (r, best) => r > best);
        },
        apply: (tx, { atoms: [i, j] }, sim) => {
            for (const [kind, atoms] of termsOver(sim.topology, i, j)) tx.removeTerm(kind, atoms);
            tx.removeBond(i, j);
        },
    });
}

// Bonds pairs of species a and b from rmin to rmax apart (length, units style) with a bond of the type, every `every`
// steps, as LAMMPS fix bond/create: each atom with fewer than maxBonds bonds of the type picks its nearest such
// partner it is not bonded to, and a pair that picked each other bonds with the probability. The energy goes to
// ledger.topology.
export function bondCreate(options = {}) {
    rejectUnknown('bondCreate', options, ['species', 'rmin', 'rmax', 'type', 'probability', 'maxBonds', 'every', 'rng']);
    const { species, rmin = 0, rmax, type, probability = 1, maxBonds = Infinity, every = 1, rng } = options;
    if (!Array.isArray(species) || species.length !== 2 || !species.every(s => typeof s === 'string')) throw new TypeError('bondCreate: species must be two species names, [a, b]');
    if (typeof type !== 'string') throw new TypeError('bondCreate: type must be a bond type name');
    length('bondCreate', 'rmin', rmin);
    length('bondCreate', 'rmax', rmax);
    if (rmax < rmin) throw new RangeError(`bondCreate: rmax must be at least rmin, got ${rmin} and ${rmax}`);
    if (maxBonds !== Infinity && (!Number.isInteger(maxBonds) || maxBonds < 1)) throw new RangeError(`bondCreate: maxBonds must be a positive integer, got ${maxBonds}`);
    const [a, b] = species;
    return new Reaction({
        every, probability, choose: 'all', ...(rng !== undefined && { rng }),
        candidates: (sim, query) => {
            const top = sim.topology, table = top.tables.bond, t0 = bondType('bondCreate', sim, type), near = [];
            const room = i => {
                let n = 0;
                for (const t of table.termsOf(i)) if (table.type[t] === t0) n++;
                return n < maxBonds;
            };
            const p = query.pairs(a, b, rmin, rmax);
            for (let k = 0; k < p.length; k += 2) {
                const i = p[k], j = p[k + 1];
                if (!top.has('bond', i, j) && room(i) && room(j)) near.push([i, j, query.distance(i, j)]);
            }
            return mutual(near, (r, best) => r < best);
        },
        apply: (tx, { atoms: [i, j] }) => tx.addBond(type, i, j),
    });
}
