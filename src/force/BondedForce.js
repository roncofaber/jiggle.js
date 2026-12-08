import { Force } from './Force.js';
import { TermTable } from '../core/TermTable.js';

const ARITY = { bond: 2, angle: 3, trigonal: 4 };

// What the bonded forces share: a term table and a flat array of coefficients (keys, in that order) per term type.
// On a topology ({ topology, kind, skipTypes }) the force reads the topology's table and coefficient rows on every
// call, converting a coefficient with fromTopology[key] where the topology stores it in other units, and leaves out
// the terms whose type is in skipTypes; a style multiplies each term's energy and force by table.weight[t] and says
// so with weighted = true (topology.setWeight). A style implements applyTerms(store, sim, from, to), which apply calls
// for every term, and potentialEnergy(store, sim, from, to); with a range both take only the terms with index from to
// to - 1, which termEnergy and termForces read, and a weighted style must honour it. The built-in styles say they
// weight their terms only while their own term loops run, so a subclass that replaces one says so for itself. From an
// explicit list it holds a private table with one type per term, whose atom indices cannot follow a swap-remove, so
// removing a particle is refused.
const LOOPS = ['applyTerms', 'potentialEnergy', '_each', '_sum'];

// Whether force runs Style's own term loops, which weight each term and honour a term range.
export const runsLoopsOf = (force, Style) => LOOPS.every(k => force[k] === Style.prototype[k]);

// An assignment to an accessor property becomes a plain value on the instance, as on a class without the accessor.
export const ownValue = (object, key, value) => Object.defineProperty(object, key, { value, writable: true, enumerable: true, configurable: true });

export class BondedForce extends Force {
    constructor({ kind, keys, list, atoms, fromTopology = {} }, { topology = null, kind: given = kind, skipTypes = null } = {}) {
        super();
        this._keys = keys;
        this._fromTopology = fromTopology;
        this._skip = null;
        if (topology) {
            if (list.length) throw new RangeError(`${this.constructor.name}: give a list of terms or a topology, not both`);
            if (given !== kind) throw new RangeError(`${this.constructor.name}: kind must be '${kind}', got ${JSON.stringify(given)}`);
            if (skipTypes !== null && !(skipTypes instanceof Set)) throw new RangeError(`${this.constructor.name}: skipTypes must be a Set of ${kind} type names`);
            this.topology = topology;
            this.skipTypes = skipTypes ?? new Set();
            this._table = topology.tables[kind];
            this._coefficients = new Float64Array(0);
            this._typesSeen = 0;
            return;
        }
        this.topology = null;
        this._table = new TermTable({ kind, arity: ARITY[kind] });
        list.forEach((term, n) => this._table.add(n, atoms.map(a => term[a])));
        this._coefficients = Float64Array.from(list.flatMap(term => keys.map(k => term[k])));
    }

    // Types are only ever appended to a topology, so the rows seen so far stay valid.
    _coeffs() {
        const top = this.topology;
        if (top && top.coefficients(this._table.kind).length !== this._typesSeen) this._readTopology();
        return this._coefficients;
    }

    _readTopology() {
        const top = this.topology, kind = this._table.kind, rows = top.coefficients(kind), names = top.typeNames(kind);
        const styleKeys = top.coefficientNames(kind), columns = this._keys.map(k => styleKeys.indexOf(k));
        if (columns.includes(-1)) throw new RangeError(`${this.constructor.name}: the topology's ${kind} style has coefficients ${styleKeys.join(', ')}, not ${this._keys.join(', ')}`);
        const n = this._keys.length, c = new Float64Array(rows.length * n), skip = new Uint8Array(rows.length);
        rows.forEach((row, t) => {
            this._keys.forEach((key, k) => { const v = row[columns[k]], to = this._fromTopology[key]; c[t * n + k] = to ? to(v) : v; });
            skip[t] = this.skipTypes.has(names[t]) ? 1 : 0;
        });
        this._coefficients = c;
        this._skip = this.skipTypes.size ? skip : null;
        this._typesSeen = rows.length;
    }

    apply(store, sim) { this.applyTerms(store, sim); }

    // Adds scale times the forces of term t at weight 1 to store.fx and fy: with the weight change as scale, the force
    // change of a setWeight at fixed positions.
    termForces(store, sim, t, scale) {
        const weight = this._table.weight, w = weight[t];
        weight[t] = scale;
        try { this.applyTerms(store, sim, t, t + 1); } finally { weight[t] = w; }
    }

    // The energy of term t at weight 1 (kcal/mol, 0 for a skipped type): the derivative of the energy in the term's
    // weight, so a weight change dw at fixed positions changes the energy by dw times it.
    termEnergy(store, sim, t) {
        const weight = this._table.weight, w = weight[t];
        weight[t] = 1;
        try { return this.potentialEnergy(store, sim, t, t + 1); } finally { weight[t] = w; }
    }

    assertRemovable() {
        if (this.topology) return;
        throw new RangeError(`${this.constructor.name}: cannot remove a particle from a simulation with bonded terms, which refer to atoms by index`);
    }
}
