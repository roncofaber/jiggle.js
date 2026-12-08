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

// Breaks bonds of a type longer than rmax (length, units style), each with the probability, every `every` steps, as
// LAMMPS fix bond/break: an atom loses at most one bond per round, its longest. Commits without energy accounting, so
// each round that breaks a bond starts a new ledger epoch.
export function bondBreak(options = {}) {
    rejectUnknown('bondBreak', options, ['type', 'rmax', 'probability', 'every', 'rng']);
    const { type, rmax, probability = 1, every = 1, rng } = options;
    if (typeof type !== 'string') throw new TypeError('bondBreak: type must be a bond type name');
    length('bondBreak', 'rmax', rmax);
    return new Reaction({
        every, probability, choose: 'all', ...(rng !== undefined && { rng }),
        candidates: (sim, query) => {
            const table = sim.topology.tables.bond, t0 = bondType('bondBreak', sim, type), out = [];
            for (let t = 0; t < table.count; t++) {
                if (table.type[t] !== t0) continue;
                const i = table.atoms[2 * t], j = table.atoms[2 * t + 1], r = query.distance(i, j);
                if (r > rmax) out.push({ atoms: [i, j], r });
            }
            return out.sort((a, b) => b.r - a.r);
        },
        apply: (tx, { atoms: [i, j] }) => tx.removeBond(i, j),
    });
}

// Bonds pairs of species a and b (in either order for a === b) from rmin to rmax apart (length, units style) with a
// bond of the type, each with the probability, every `every` steps, as LAMMPS fix bond/create: an atom gains at most
// one bond per round, to its nearest candidate, and none past maxBonds bonds of the type. Commits without energy
// accounting, so each round that makes a bond starts a new ledger epoch.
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
            const top = sim.topology, table = top.tables.bond, t0 = bondType('bondCreate', sim, type), out = [];
            const room = i => {
                let n = 0;
                for (const t of table.termsOf(i)) if (table.type[t] === t0) n++;
                return n < maxBonds;
            };
            const p = query.pairs(a, b, rmin, rmax);
            for (let k = 0; k < p.length; k += 2) {
                const i = p[k], j = p[k + 1];
                if (!top.has('bond', i, j) && room(i) && room(j)) out.push({ atoms: [i, j], r: query.distance(i, j) });
            }
            return out.sort((x, y) => x.r - y.r);
        },
        apply: (tx, { atoms: [i, j] }) => tx.addBond(type, i, j),
    });
}
