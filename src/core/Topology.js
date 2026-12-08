import { TermTable }    from './TermTable.js';
import { SpecialPairs, specialRow } from './SpecialPairs.js';
import { rejectUnknown } from '../utils/validate.js';
import { RigidBodySet } from '../integrate/RigidBodySet.js';
import { jointly } from '../constrain/Constraint.js';
import { FORCE_CONV } from '../utils/units.js';

const SPECIES_UNITS = { mass: 'mass', q: 'charge' };
const POSE_UNITS    = { x: 'length', y: 'length', theta: null, vx: 'velocity', vy: 'velocity', omega: 'frequency' };
const DEFAULT_RADIUS = 1; // Å, for drawing and placement when the pair style has no sigma

// The drawn radius of an atom of a species (internal units): half its sigma, or the default.
export const speciesRadius = sp => (Number.isFinite(sp.sigma) ? sp.sigma / 2 : DEFAULT_RADIUS);

// The simulation's bonded terms, rigid membership and special pairs. Special levels are kept as per-atom rows
// (partner to level) and updated locally on every edit; special() compiles them into a SpecialPairs snapshot.
export class Topology {
    constructor(sim) {
        this.sim            = sim;
        this.tables         = {
            bond: new TermTable({ kind: 'bond', arity: 2 }),
            angle: new TermTable({ kind: 'angle', arity: 3 }),
            trigonal: new TermTable({ kind: 'trigonal', arity: 4, match: 'centre' }),
        };
        this.version        = 0;
        this.specialVersion = 0;
        this.speciesVersion = 0;
        this._styles        = { bond: null, angle: null, trigonal: null, pair: null };
        this._listed        = { bond: null, angle: null, trigonal: null };
        this._readers       = { bond: null, angle: null, trigonal: null };
        this._types         = Object.fromEntries(Object.keys(this.tables).map(kind => [kind, { names: [], index: new Map(), rows: [] }]));
        this._species       = new Map();
        this._tx            = null;
        this._txCount       = 0;
        this._pair          = null;
        this._ids           = new Map();
        this._idsNext       = 0;
        this._rows          = [];
        this._rigid         = [];
        this._rigidAtoms    = 0;
        this._snapshot      = null;
        this._compiled      = { key: -1, count: -1 };
        this._find          = { bond: [0, 0], angle: [0, 0, 0], trigonal: [0, 0, 0, 0] };
        this._near1         = [];
        this._clock         = 0;
        this._specialKey    = 0;
        this._speciesKey    = 0;
        this._posKey        = 0;
        this._blends        = new Map();
        this._blendCount    = 0;
        this._blendAtoms    = new Int32Array(8);
        this._blendW        = new Float64Array(8);
        this._blendSpecies  = [];
        this._blendKey      = 0;
        this._setWeights('topology.weights', { lj: [0, 0, 0], coul: [0, 0, 0] });
    }

    get positionKey() { return this._posKey; }

    // The special weights { lj, coul } of levels 1 to 3, checked and frozen when set; a change advances specialVersion,
    // so that the forces that cache them (PackedPairForce) read them again.
    get weights() { return this._weights; }

    // A change during a run is a discrete change of the Hamiltonian: a new epoch, as LAMMPS allows special_bonds only
    // between runs, and not part of a transaction, which could not undo it.
    set weights(w) {
        const where = 'topology.weights', sim = this.sim;
        if (this._tx) throw new RangeError(`${where}: a transaction is open; change the special weights outside it`);
        this._setWeights(where, w);
        sim.markTopologyStale();
        sim._markForcesStale();
        sim.ledger.bump();
    }

    // The builders' path (the constructor, createSystem), before the run starts.
    _setWeights(where, w) {
        if (!w || typeof w !== 'object') throw new RangeError(`${where}: must be { lj, coul }`);
        rejectUnknown(where, w, ['lj', 'coul']);
        const next = Object.freeze({
            lj: Object.freeze([...SpecialPairs.checkWeights(`${where} lj`, w.lj)]),
            coul: Object.freeze([...SpecialPairs.checkWeights(`${where} coul`, w.coul)]),
        });
        if (this.tables.bond.count) this._canWeight(where, false, next);
        this._weights = next;
        this._specialChanged();
    }

    // The versions count changes. The keys name states instead: a fresh key for each change, and the key of the state
    // before begin() again after a rollback, so that a cache built for that state (a neighbour list, the special
    // snapshot) is valid again; caches keyed on them follow the special levels and weights (_specialKey) and the atoms'
    // species and charges (_speciesKey).
    _specialChanged() { this.specialVersion++; this._specialKey = ++this._clock; }

    _speciesChanged() { this.speciesVersion++; this._speciesKey = ++this._clock; }

    special() {
        if (this.tables.bond.count === 0 && this._rigidAtoms === 0) return null;
        const count = this.sim.store.count, c = this._compiled;
        if (c.key !== this._specialKey || c.count !== count) {
            this._snapshot = SpecialPairs.fromRows(count, this._rows);
            this._compiled = { key: this._specialKey, count };
        }
        return this._snapshot;
    }

    indexOf(id) {
        this._syncIds();
        return this._ids.get(id) ?? -1;
    }

    // Atoms are appended by store.add, also outside sim.addParticle, so ids past the last one mapped are at the end.
    _syncIds() {
        const { id, count, nextId } = this.sim.store;
        if (this._idsNext === nextId) return;
        for (let i = count - (nextId - this._idsNext); i < count; i++) this._ids.set(id[i], i);
        this._idsNext = nextId;
    }

    // With out, into it (emptied first), which allocates nothing.
    partners(i, out = []) {
        const b = this.tables.bond, A = b.atoms, l = b._inc[i];
        let n = 0;
        if (l) for (let k = 0; k < l.length; k++) {
            const t = l[k], j = A[2 * t] === i ? A[2 * t + 1] : A[2 * t];
            let m = 0;
            while (m < n && out[m] !== j) m++;
            if (m === n) out[n++] = j;
        }
        if (out.length !== n) out.length = n;
        return out;
    }

    bondCount(i) { return this.tables.bond.countOf(i); }

    has(kind, a, b, c, d) {
        const atoms = this._find[kind];
        if (!Object.hasOwn(this.tables, kind)) throw new RangeError(`topology.has: kind must be ${Object.keys(this.tables).map(k => `'${k}'`).join(', ')}, got ${JSON.stringify(kind)}`);
        if (arguments.length - 1 !== this.tables[kind].arity) throw new RangeError(`topology.has: a ${kind} has ${this.tables[kind].arity} atoms, got ${arguments.length - 1}`);
        if (!atoms) return this.tables[kind].find([a, b, c, d]) >= 0;
        atoms[0] = a; atoms[1] = b;
        if (atoms.length > 2) atoms[2] = c;
        if (atoms.length > 3) atoms[3] = d;
        return this.tables[kind].find(atoms) >= 0;
    }

    terms(kind, i) {
        const table = this.tables[kind], n = table.arity, names = this._types[kind].names;
        return table.termsOf(i).map(t => ({ type: names[table.type[t]], atoms: Array.from(table.atoms.subarray(t * n, t * n + n)) }));
    }

    // The special level of a pair (0 for none, 1 to 3 for 1-2 to 1-4, 4 within a rigid body), read from the per-atom rows
    // without compiling a snapshot, so it stays cheap between edits.
    level(i, j) { return this._rows[i]?.get(j) ?? 0; }

    // The species definition of atom i (mass and charge, and pair coefficients, in internal units), or undefined.
    speciesOf(i) { return this._species.get(this.sim.store.species[i]); }

    // The pair blends, { atom, species, w }, in atom order.
    blends() {
        const out = [];
        for (let k = 0; k < this._blendCount; k++) out.push({ atom: this._blendAtoms[k], species: this._blendSpecies[k], w: this._blendW[k] });
        return out;
    }

    // Sets (or with blend undefined clears) atom i's blend. The pair forces read the compact arrays, in atom order so
    // that the sum is the same whatever order the blends were set in; _blendKey changes with the atoms and species,
    // not with w, which a Switch sets every step.
    _setBlend(i, blend) {
        const old = this._blends.get(i);
        if (blend) this._blends.set(i, blend); else this._blends.delete(i);
        if (old && blend && old.species === blend.species) {
            const atoms = this._blendAtoms;
            let k = 0;
            while (atoms[k] !== i) k++;
            this._blendW[k] = blend.w;
            return;
        }
        this._blendKey = ++this._clock;
        this._packBlends();
    }

    _packBlends() {
        const m = this._blendCount = this._blends.size;
        if (this._blendAtoms.length < m) { this._blendAtoms = new Int32Array(2 * m); this._blendW = new Float64Array(2 * m); }
        const atoms = [...this._blends.keys()].sort((a, b) => a - b);
        this._blendSpecies.length = m;
        atoms.forEach((i, k) => { const b = this._blends.get(i); this._blendAtoms[k] = i; this._blendW[k] = b.w; this._blendSpecies[k] = b.species; });
    }

    // The number of atoms in rigid bodies, whose same-body pairs (level 4) the pair forces leave out.
    get rigidAtoms() { return this._rigidAtoms; }

    // Type names of a kind in type-index order, as table.type stores them.
    typeNames(kind) { return this._types[kind].names; }

    typeIndex(kind, name) { return this._types[kind].index.get(name) ?? -1; }

    // The names of the columns of coefficients(kind), from the kind's style; empty before a style is defined.
    coefficientNames(kind) { return Object.keys(this._styles[kind]?.coeffs ?? {}); }

    // ── Styles, types and species ─────────────────────────────────────

    // spec: the registered bond, angle or trigonal style (its coeffs give each coefficient's dimension, null for none),
    // or for 'pair' the pair style (its species give the per-species coefficients).
    defineStyle(kind, spec) {
        const where = 'topology.defineStyle';
        if (!Object.hasOwn(this._styles, kind)) throw new RangeError(`${where}: kind must be 'bond', 'angle', 'trigonal' or 'pair', got ${JSON.stringify(kind)}`);
        if (this._styles[kind]) throw new RangeError(`${where}: the ${kind} style is already defined`);
        if (kind === 'pair' && this._species.size) throw new RangeError(`${where}: define the pair style before any species; species ${[...this._species.keys()].join(', ')} are already defined`);
        const dims = kind === 'pair' ? spec?.species : spec?.coeffs;
        if (!dims || typeof dims !== 'object') throw new RangeError(`${where}: a ${kind} style needs ${kind === 'pair' ? 'species' : 'coeffs'} dimensions`);
        this._styles[kind] = spec;
    }

    defineBondType(name, coeffs)  { this._defineType('bond', 'topology.defineBondType', name, coeffs); }
    defineAngleType(name, coeffs) { this._defineType('angle', 'topology.defineAngleType', name, coeffs); }
    defineTrigonalType(name, coeffs) { this._defineType('trigonal', 'topology.defineTrigonalType', name, coeffs); }

    _defineType(kind, where, name, coeffs) {
        const spec = this._styles[kind], types = this._types[kind];
        if (!spec) throw new RangeError(`${where}: define a ${kind} style first`);
        if (typeof name !== 'string' || !name) throw new RangeError(`${where}: the name must be a non-empty string`);
        if (types.index.has(name)) throw new RangeError(`${where}: ${kind} type '${name}' is already defined`);
        if (!coeffs || typeof coeffs !== 'object') throw new RangeError(`${where} '${name}': coefficients must be an object`);
        rejectUnknown(`${where} '${name}'`, coeffs, Object.keys(spec.coeffs));
        const row = new Float64Array(Object.keys(spec.coeffs).length), values = {};
        Object.entries(spec.coeffs).forEach(([key, dim], k) => {
            if (!Number.isFinite(coeffs[key])) throw new RangeError(`${where} '${name}': ${key} must be a finite number`);
            values[key] = row[k] = dim ? this.sim.units.toInternal(dim, coeffs[key]) : coeffs[key];
        });
        spec.check?.(values, `${where} '${name}':`);
        types.index.set(name, types.names.length);
        types.names.push(name);
        types.rows.push(row);
    }

    coefficients(kind) { return this._types[kind].rows; }

    defineSpecies(name, values) {
        const where = 'topology.defineSpecies', pair = this._styles.pair?.species;
        if (typeof name !== 'string' || !name) throw new RangeError(`${where}: the name must be a non-empty string`);
        if (this._species.has(name)) throw new RangeError(`${where}: species '${name}' is already defined`);
        if (!values || typeof values !== 'object') throw new RangeError(`${where} '${name}': values must be an object`);
        rejectUnknown(`${where} '${name}'`, values, [...Object.keys(SPECIES_UNITS), ...Object.keys(pair ?? {})]);
        // Any subset of the pair style's per-species coefficients: which ones a species may leave out (an LJ-less site,
        // a coefficient its explicit pairs cover) is the style's own check.
        const { mass, q = 0 } = values;
        if (!Number.isFinite(mass) || mass <= 0) throw new RangeError(`${where} '${name}': mass must be finite and positive`);
        const dims = { ...pair, ...SPECIES_UNITS }, record = { ...values, q };
        for (const [key, v] of Object.entries(record)) {
            if (!Number.isFinite(v)) throw new RangeError(`${where} '${name}': ${key} must be a finite number`);
            if (dims[key]) record[key] = this.sim.units.toInternal(dims[key], v);
        }
        const adopt = this._pair && this._remakePair(`${where} '${name}'`, name, record);
        this._species.set(name, Object.freeze(record));
        adopt?.();
        this._speciesChanged();
    }

    // The forces a createSystem pair style made, followed through species defined later: the style makes them again for
    // the whole species table, which validates the new species and mixes it as at build, and each takes the new force's
    // type tables (adoptTypes). remake(species) returns the new forces.
    _followPair({ style, spec, forces, remake }) {
        this._pair = { style, spec, forces, remake };
    }

    _remakePair(where, name, record) {
        const { style, spec, forces, remake } = this._pair;
        if (!spec.coulomb && record.q !== 0) throw new RangeError(`${where}: pair style '${style}' has no Coulomb, so a species cannot be charged`);
        const fixed = forces.find(f => typeof f.adoptTypes !== 'function');
        if (fixed) throw new RangeError(`${where}: pair style '${style}' made a ${fixed.constructor.name} without adoptTypes, which cannot take species defined after the build`);
        let made;
        try { made = remake(Object.fromEntries([...this._species, [name, record]])); } catch (e) {
            throw new RangeError(`${where}: pair style '${style}' cannot take it: ${e.message}`);
        }
        if (made.length !== forces.length) throw new RangeError(`${where}: pair style '${style}' made ${made.length} forces for the new species table, not ${forces.length}`);
        return () => forces.forEach((f, k) => f.adoptTypes(made[k]));
    }

    // A bonded force a createSystem style built from its list of terms rather than on the topology (force.topology): it
    // would not see terms added or removed, so the commands refuse them.
    _keepsList(kind, style, force) { this._listed[kind] = { style, force: force.constructor.name }; }

    // The force a createSystem style made on the topology's table of a kind, which setWeight needs to weight its terms.
    _readsTable(kind, style, force) { this._readers[kind] = { style, force }; }

    _refuseListed(where, kind) {
        const l = this._listed[kind];
        if (l) throw new RangeError(`${where}: ${kind} style '${l.style}' made a ${l.force} that keeps its own list of ${kind}s, so ${kind}s cannot change during a run`);
    }

    // Bonded pairs and pairs within a rigid body need special levels, which a pair force without setSpecial ignores.
    _canWeight(where, rigid, weights = this.weights) {
        const f = this._pair?.forces.find(force => typeof force.setSpecial !== 'function');
        if (!f || (!rigid && [...weights.lj, ...weights.coul].every(w => w === 1))) return;
        throw new RangeError(`${where}: pair style '${this._pair.style}' made a ${f.constructor.name} without setSpecial, so it cannot ${rigid ? 'leave out pairs within a rigid body' : 'weight bonded pairs'}`);
    }

    species(name) { return this._species.get(name); }

    // ── Commands and transactions ─────────────────────────────────────

    get inTransaction() { return this._tx !== null; }

    // With { energy: true }, tx.dU() and the commit give the change of the potential energy in the units style. With
    // { work: true }, the caller measures the energy change of its edits and books it (tx.book), which the commit adds to
    // the ledger without evaluating the potential.
    begin(options = {}) {
        if (this._tx) throw new RangeError('topology.begin: a transaction is already open; commit or roll it back first');
        rejectUnknown('topology.begin', options, ['energy', 'work']);
        if (options.energy && options.work) throw new RangeError('topology.begin: energy and work exclude each other; the transaction measures the energy or the caller books it');
        this._txCount++;
        return (this._tx = new Transaction(this, options));
    }

    // Commits, returning what commit returns, or rolls back and rethrows if fn throws.
    edit(fn, options) {
        const tx = this.begin(options);
        try { fn(tx); } catch (e) { if (tx._open) tx.rollback(); throw e; }
        if (tx._open) return tx.commit();
    }

    addBond(type, i, j)            { this._once('addBond', tx => tx.addBond(type, i, j)); }
    removeBond(i, j)               { this._once('removeBond', tx => tx.removeBond(i, j)); }
    addAngle(type, i, j, k)        { this._once('addAngle', tx => tx.addAngle(type, i, j, k)); }
    removeAngle(i, j, k)           { this._once('removeAngle', tx => tx.removeAngle(i, j, k)); }
    addTerm(kind, atoms, type)     { this._once('addTerm', tx => tx.addTerm(kind, atoms, type)); }
    removeTerm(kind, atoms)        { this._once('removeTerm', tx => tx.removeTerm(kind, atoms)); }
    setWeight(kind, atoms, w)      { this._once('setWeight', tx => tx.setWeight(kind, atoms, w)); }
    setBlend(i, species, w)        { this._once('setBlend', tx => tx.setBlend(i, species, w)); }
    clearBlend(i)                  { this._once('clearBlend', tx => tx.clearBlend(i)); }
    setSpecies(i, name, options)   { this._once('setSpecies', tx => tx.setSpecies(i, name, options)); }
    setCharge(i, q)                { this._once('setCharge', tx => tx.setCharge(i, q)); }
    setPosition(i, x, y)           { this._once('setPosition', tx => tx.setPosition(i, x, y)); }
    setVelocity(i, vx, vy)         { this._once('setVelocity', tx => tx.setVelocity(i, vx, vy)); }
    dissolve(set, b)               { this._once('dissolve', tx => tx.dissolve(set, b)); }
    adopt(set, members, pose)      { this._once('adopt', tx => tx.adopt(set, members, pose)); }

    _once(command, fn) {
        if (this._tx) throw new RangeError(`topology.${command}: a transaction is open; call ${command} on it, or commit or roll it back first`);
        this.edit(fn);
    }

    _committed({ epoch = true } = {}) {
        this.version++;
        this.sim.topologyVersion++;
        this.sim._forcesStale = true;
        if (epoch) this.sim.ledger.bump();
    }

    // ── Atom removal (sim.removeParticle) ─────────────────────────────

    _removeAtomTerms(i) {
        if (this._rigid[i]) throw new RangeError(`topology: cannot remove atom ${i}, a member of a rigid body; dissolve the body first`);
        for (const [kind, table] of Object.entries(this.tables)) if (table.termsOf(i).length) this._refuseListed('topology', kind);
        this._syncIds();
        let removed = false;
        for (const [kind, table] of Object.entries(this.tables)) {
            for (let l; (l = table.termsOf(i)).length;) { this._removeTerm(kind, l[0]); removed = true; }
        }
        if (removed) this._committed();
    }

    // After the store moved atom `from` (its last) into the removed atom's slot `to`, which has no terms left.
    _renumber(from, to, removedId) {
        this._ids.delete(removedId);
        if (this._blends.has(to)) this._setBlend(to, undefined);
        if (from !== to && this._blends.has(from)) { const b = this._blends.get(from); this._setBlend(from, undefined); this._setBlend(to, b); }
        if (from !== to) {
            if (Object.values(this.tables).some(t => t.termsOf(from).length)) this.version++;
            for (const table of Object.values(this.tables)) table.renumber(from, to);
            const row = this._rows[from];
            this._rows[to] = row;
            for (const p of row?.keys() ?? []) {
                const r = this._rows[p], level = r.get(from);
                r.delete(from);
                r.set(to, level);
            }
            const body = this._rigid[from];
            this._rigid[to] = body;
            for (const b of body ?? []) { const m = this._rigid[b], at = m.indexOf(from); if (at >= 0) m[at] = to; }
            this._ids.set(this.sim.store.id[to], to);
            this._specialChanged();
        }
        const count = this.sim.store.count;
        if (this._rows.length > count) this._rows.length = count;
        if (this._rigid.length > count) this._rigid.length = count;
    }

    // A level an edit changes has a path of at most three bonds through the edited bond whose part before it (at most
    // two bonds) exists with or without that bond, so the rows within three bonds after the edit cover every change.
    _addTerm(kind, typeIndex, atoms) {
        const t = this.tables[kind].add(typeIndex, atoms);
        if (kind === 'bond') this._touch(atoms);
        return t;
    }

    _insertTerm(kind, t, typeIndex, atoms, weight) {
        this.tables[kind].insertAt(t, typeIndex, atoms, weight);
        if (kind === 'bond') this._touch(atoms);
    }

    _removeTerm(kind, t) {
        const table = this.tables[kind], ends = kind === 'bond' && [table.atoms[2 * t], table.atoms[2 * t + 1]];
        table.removeAt(t);
        if (ends) this._touch(ends);
    }

    _touch(atoms) { this._recompute(this._near(atoms)); }

    // members: a new rigid body, with atoms its members, or null with atoms every member of one body, which they leave
    _setRigid(members, atoms) {
        const body = members ? Array.from(members) : undefined, was = this._rigid[atoms[0]];
        const whole = members
            ? atoms.length === body.length && new Set(atoms).size === body.length && atoms.every(a => body.includes(a) && !this._rigid[a])
            : was && atoms.length === was.length && atoms.every(a => this._rigid[a] === was);
        if (!whole) throw new RangeError(`topology._setRigid: atoms must be every member of one rigid body${members ? ', none in a body yet' : ''}`);
        for (const a of atoms) {
            this._rigidAtoms += (body ? 1 : 0) - (this._rigid[a] ? 1 : 0);
            this._rigid[a] = body;
        }
        this._recompute(atoms);
    }

    _near(atoms) {
        const near = new Set(atoms);
        let front = [...near];
        for (let d = 1; d <= 3 && front.length; d++) {
            const next = [];
            for (const b of front) for (const c of this.partners(b, this._near1)) if (!near.has(c)) { near.add(c); next.push(c); }
            front = next;
        }
        return near;
    }

    _recompute(atoms) {
        for (const a of atoms) this._rows[a] = this._row(a);
        this._specialChanged();
    }

    _row(a) {
        const row = specialRow(a, b => this.partners(b, this._near1), this._rigid[a]);
        return row.size ? row : undefined;
    }
}

// A batch of topology commands, committed together or rolled back exactly. Each command validates fully, then applies
// itself and records its inverse; rollback replays the inverses in reverse order. The electrode charges are the
// solvers' output rather than a command's, so they are kept at begin and put back by rollback.
// The commands a transaction begun with { work: true } takes: those that change neither the masses, charges, positions
// nor the degrees of freedom, whose energy only a full evaluation measures.
const WORK_COMMANDS = new Set(['setWeight', 'setBlend', 'clearBlend', 'commit', 'rollback', 'onRollback', 'book', 'dU']);

class Transaction {
    constructor(topology, { energy = false, work = false }) {
        const sim = topology.sim;
        this._top  = topology;
        this._booked = work ? 0 : null;
        this._undo = [];
        this._soft = 0;
        this._hooks = [];
        this._open = true;
        this._atomsChanged = false;
        this._touched = [];
        this._placed = [];
        this._id = topology._txCount;
        // Solvers of charges the other forces read (ConstantPotential): forces with resolve(store, sim) and gold.
        this._solvers = sim.forces.filter(f => typeof f.resolve === 'function' && f.enabled !== false);
        this._electrodes = this._solvers.map(s => ({ charge: this._gold(s, new Float64Array(s.gold.length)), field: s.field?.field }));
        this._states = energy ? this._solvers.map(s => s.saveState?.() ?? null) : null;
        this._forces = { stale: sim._forcesStale, evaluations: sim._forceEvaluations, marks: sim._staleMarks };
        this._keys = { special: topology._specialKey, species: topology._speciesKey, pos: topology._posKey, snapshot: topology._snapshot, compiled: topology._compiled };
        this._before = energy ? this._energy(true) : null;
    }

    // Potential energy with the electrode charges solved for the current topology, and total energy (kinetic, potential
    // and the thermostat reservoirs) before that solve, so that the ledger also takes in a jump of the solve itself;
    // kcal/mol. A solve that leaves the charges as they were, as one right after a step does, leaves the potential too.
    _energy(solve) {
        const sim = this._top.sim, kinetic = sim.kineticEnergy() / FORCE_CONV;
        let potential = sim._potentialEnergy();
        const total = kinetic + potential + sim.ledger.reservoir(sim.thermostats);
        if (solve && this._solvers.length) {
            for (const s of this._solvers) s.resolve(sim.store, sim);
            sim._forcesStale = true;
            if (this._solvers.some((s, n) => !this._kept(s, n))) potential = sim._potentialEnergy();
        }
        return { potential, total };
    }

    // The electrode charges of solver s, into out.
    _gold(s, out) {
        const charge = this._top.sim.store.charge, gold = s.gold;
        for (let a = 0; a < gold.length; a++) out[a] = charge[gold[a]];
        return out;
    }

    // Whether solver n's electrode charges and field are those kept at begin.
    _kept(s, n) {
        const charge = this._top.sim.store.charge, gold = s.gold, kept = this._electrodes[n];
        for (let a = 0; a < gold.length; a++) if (charge[gold[a]] !== kept.charge[a]) return false;
        return !s.field || s.field.field === kept.field;
    }

    _where(command) {
        if (!this._open) throw new RangeError(`topology.${command}: the transaction is closed`);
        if (this._booked !== null && !WORK_COMMANDS.has(command)) {
            throw new RangeError(`topology.${command}: a transaction begun with { work: true } takes only setWeight, setBlend, clearBlend and force edits (RestraintForce.set); begin({ energy: true }) measures the others`);
        }
        return `topology.${command}`;
    }

    _atoms(where, atoms) {
        const count = this._top.sim.store.count;
        for (const a of atoms) if (!Number.isInteger(a) || a < 0 || a >= count) throw new RangeError(`${where}: atom index ${a} is out of range 0 to ${count - 1}`);
        if (new Set(atoms).size !== atoms.length) throw new RangeError(`${where}: atoms must be different, got ${atoms.join(', ')}`);
    }

    _type(where, kind, type) {
        const t = this._top._types[kind].index.get(type);
        if (t === undefined) throw new RangeError(`${where}: unknown ${kind} type '${type}'; defined: ${this._top._types[kind].names.join(', ') || 'none'}`);
        return t;
    }

    _add(command, kind, type, atoms, exists) {
        const where = this._where(command), top = this._top;
        this._atoms(where, atoms);
        top._refuseListed(where, kind);
        const typeIndex = this._type(where, kind, type);
        if (top.tables[kind].find(atoms) >= 0) throw new RangeError(`${where}: ${exists}`);
        const body = this._body(atoms[0]);
        if (body && atoms.every(a => body.set.owns(a) && top.sim.store.body[a] === body.b)) {
            throw new RangeError(`${where}: atoms ${atoms.join(', ')} are members of ${this._bodyName(body)}, which keeps them rigid`);
        }
        if (kind === 'bond') top._canWeight(where, false);
        const t = top._addTerm(kind, typeIndex, atoms);
        this._undo.push(() => top._removeTerm(kind, t));
        this._touch(atoms);
        this._changed();
    }

    // What a command changed is seen at once by every cache keyed on the versions, so energies inside the transaction
    // are those of the edited state. The integrated sets change only with a set's membership, which refresh follows.
    _changed(atoms = false) {
        const sim = this._top.sim;
        if (atoms) this._top._speciesChanged();
        sim.topologyVersion++;
        sim._forcesStale = true;
    }

    _remove(command, kind, atoms, missing) {
        const where = this._where(command), top = this._top, table = top.tables[kind], n = table.arity;
        this._atoms(where, atoms);
        top._refuseListed(where, kind);
        if (table.find(atoms) < 0) throw new RangeError(`${where}: ${missing}`);
        for (let t; (t = table.find(atoms)) >= 0;) {
            const type = table.type[t], weight = table.weight[t], stored = Array.from(table.atoms.subarray(t * n, t * n + n));
            top._removeTerm(kind, t);
            this._undo.push(() => top._insertTerm(kind, t, type, stored, weight));
        }
        this._touch(atoms);
        this._changed();
    }

    addBond(type, i, j)      { this._add('addBond', 'bond', type, [i, j], `atoms ${i} and ${j} are already bonded`); }
    removeBond(i, j)         { this._remove('removeBond', 'bond', [i, j], `atoms ${i} and ${j} are not bonded`); }
    addAngle(type, i, j, k)  { this._add('addAngle', 'angle', type, [i, j, k], `angle ${i}-${j}-${k} already exists`); }
    removeAngle(i, j, k)     { this._remove('removeAngle', 'angle', [i, j, k], `there is no angle ${i}-${j}-${k}`); }

    // The general form for any kind, atoms in the kind's order (a trigonal's centre first).
    addTerm(kind, atoms, type) {
        this._termAtoms('addTerm', kind, atoms);
        this._add('addTerm', kind, type, atoms, `${kind} ${atoms.join('-')} already exists`);
    }

    removeTerm(kind, atoms) {
        this._termAtoms('removeTerm', kind, atoms);
        this._remove('removeTerm', kind, atoms, `there is no ${kind} ${atoms.join('-')}`);
    }

    // The weight of a term (dimensionless, 0 to 1), by which its bonded force multiplies its energy and force.
    setWeight(kind, atoms, w) {
        const where = this._where('setWeight'), top = this._top, sim = top.sim;
        this._termAtoms('setWeight', kind, atoms);
        this._atoms(where, atoms);
        this._fraction(where, w);
        top._refuseListed(where, kind);
        const table = top.tables[kind], t = table.find(atoms);
        if (t < 0) throw new RangeError(`${where}: there is no ${kind} ${atoms.join('-')}`);
        const made = top._readers[kind], type = top._types[kind].names[table.type[t]];
        for (const f of sim.forces) {
            if (f !== made?.force && f._table !== table) continue;
            if (!f.weighted) throw new RangeError(`${where}: ${made?.force === f ? `${kind} style '${made.style}' made` : 'the simulation has'} a ${f.constructor.name} that does not weight its terms (force.weighted), so ${kind} weights cannot change`);
            if (f.skipTypes?.has(type)) throw new RangeError(`${where}: ${kind} type '${type}' is held by a constraint, so its terms have no energy to weight`);
        }
        const old = table.weight[t];
        table.weight[t] = w;
        this._undo.push(() => { table.weight[t] = old; });
        this._touch(atoms);
        this._softChanged();
    }

    // Atom i interacts in the pair forces as (1 - w) times its species plus w times species (bilinear with a blended
    // partner), for everything but Coulomb; its charge is its own.
    setBlend(i, species, w) {
        const where = this._where('setBlend'), top = this._top, store = top.sim.store;
        this._atoms(where, [i]);
        if (!top._species.has(species)) throw new RangeError(`${where}: unknown species '${species}'; defined: ${[...top._species.keys()].join(', ') || 'none'}`);
        if (store.species[i] === species) throw new RangeError(`${where}: atom ${i} is species '${species}' already`);
        this._fraction(where, w);
        const pair = top._pair, f = pair?.forces.find(force => typeof force.blendCorrection !== 'function');
        if (f) throw new RangeError(`${where}: pair style '${pair.style}' made a ${f.constructor.name} without blendCorrection, so it cannot blend species`);
        if (!top.sim.forces.some(force => typeof force.blendCorrection === 'function' && force.blendsSpecies !== false)) {
            throw new RangeError(`${where}: no pair force of the simulation blends species (none has blendCorrection), so a blend would change nothing`);
        }
        this._blend(i, { species, w });
    }

    clearBlend(i) {
        const where = this._where('clearBlend');
        this._atoms(where, [i]);
        if (!this._top._blends.has(i)) throw new RangeError(`${where}: atom ${i} has no blend`);
        this._blend(i, undefined);
    }

    _blend(i, blend) {
        const top = this._top, old = top._blends.get(i);
        top._setBlend(i, blend);
        this._undo.push(() => top._setBlend(i, old));
        this._touched.push(i);
        this._softChanged();
    }

    _fraction(where, w) {
        if (typeof w !== 'number' || !(w >= 0 && w <= 1)) throw new RangeError(`${where}: w must be a number from 0 to 1, got ${w}`);
    }

    // A weight or blend changes the energy but not the topology the caches are built for: no version, no key.
    _softChanged() {
        this._soft++;
        this._top.sim._forcesStale = true;
    }

    // Whether a command other than setWeight, setBlend and clearBlend (or a projection) is to be undone.
    get _structural() { return this._undo.length > this._soft; }

    _termAtoms(command, kind, atoms) {
        const where = this._where(command), tables = this._top.tables;
        if (!Object.hasOwn(tables, kind)) throw new RangeError(`${where}: kind must be 'bond', 'angle' or 'trigonal', got ${JSON.stringify(kind)}`);
        const n = tables[kind].arity;
        if (!Array.isArray(atoms) || atoms.length !== n) throw new RangeError(`${where}: a ${kind} needs an array of ${n} atom indices, got ${JSON.stringify(atoms)}`);
    }

    setSpecies(i, name, options = {}) {
        const where = this._where('setSpecies'), store = this._top.sim.store;
        if (!options || typeof options !== 'object') throw new RangeError(`${where}: options must be { keepCharge }`);
        rejectUnknown(where, options, ['keepCharge']);
        const { keepCharge = false } = options;
        this._atoms(where, [i]);
        const sp = this._top._species.get(name);
        if (!sp) throw new RangeError(`${where}: unknown species '${name}'; defined: ${[...this._top._species.keys()].join(', ') || 'none'}`);
        const body = this._body(i);
        if (body && sp.mass !== store.mass[i]) throw new RangeError(`${where}: atom ${i} is a member of ${this._bodyName(body)}, whose mass the new species would change; dissolve the body first`);
        const old = { species: store.species[i], mass: store.mass[i], charge: store.charge[i], radius: store.radius[i] };
        store.species[i] = name;
        store.mass[i] = sp.mass;
        store.radius[i] = speciesRadius(sp);
        if (!keepCharge) store.charge[i] = sp.q;
        this._atomsChanged = true;
        this._undo.push(() => { store.species[i] = old.species; store.mass[i] = old.mass; store.charge[i] = old.charge; store.radius[i] = old.radius; });
        this._touched.push(i);
        this._changed(true);
    }

    setCharge(i, q) {
        const where = this._where('setCharge'), sim = this._top.sim, store = sim.store;
        this._atoms(where, [i]);
        if (!Number.isFinite(q)) throw new RangeError(`${where}: charge must be a finite number`);
        const pair = this._top._pair;
        if (q !== 0 && pair && !pair.spec.coulomb) throw new RangeError(`${where}: pair style '${pair.style}' has no Coulomb, so atom ${i} cannot be charged`);
        const old = store.charge[i];
        store.charge[i] = sim.units.toInternal('charge', q);
        this._atomsChanged = true;
        this._undo.push(() => { store.charge[i] = old; });
        this._touched.push(i);
        this._changed(true);
    }

    // Moves atom i to (x, y) in the units style, folded by the boundary as a step folds a position (reflecting the
    // velocity where the boundary does). Along a periodic axis the image counters take the shortest displacement from
    // the old position, so a hop across the seam keeps the unwrapped trajectory continuous whether the target is given
    // folded or not. An energy transaction's constraint projection leaves the atom where it was put. Rigid members move
    // with their body.
    setPosition(i, x, y) {
        const where = this._where('setPosition'), top = this._top, sim = top.sim, store = sim.store;
        this._atoms(where, [i]);
        this._notMember(where, i);
        if (store.kinematic[i]) throw new RangeError(`${where}: atom ${i} is moved by a KinematicSite; set the site's target instead`);
        if (this._solvers.some(s => s.gold.includes(i))) throw new RangeError(`${where}: atom ${i} is an electrode atom of a ConstantPotential, whose charges are solved for its position`);
        if (!Number.isFinite(x) || !Number.isFinite(y)) throw new RangeError(`${where}: x and y must be finite numbers, got ${x}, ${y}`);
        const restore = this._keep([i]), x0 = store.x[i], y0 = store.y[i], ix = store.imageX[i], iy = store.imageY[i];
        store.x[i] = sim.units.toInternal('length', x);
        store.y[i] = sim.units.toInternal('length', y);
        const boundary = sim.boundary;
        if (boundary && !boundary.contains(store.x[i], store.y[i], sim)) boundary.applyPosition(store, i, sim);
        if (boundary?.periodicX || boundary?.periodicY) {
            const [dx, dy] = boundary.minImage(store.x[i] - x0, store.y[i] - y0, sim);
            if (boundary.periodicX) store.imageX[i] = ix + Math.round((x0 + dx - store.x[i]) / sim.width);
            if (boundary.periodicY) store.imageY[i] = iy + Math.round((y0 + dy - store.y[i]) / sim.height);
        }
        this._undo.push(restore);
        this._touched.push(i);
        this._placed.push(i);
        top._posKey = top._speciesKey = ++top._clock;
        sim._forcesStale = true;
    }

    // Sets atom i's velocity in the units style. The kinetic energy it changes is part of the energy commit's change.
    setVelocity(i, vx, vy) {
        const where = this._where('setVelocity'), store = this._top.sim.store;
        this._atoms(where, [i]);
        this._notMember(where, i);
        if (store.fixed[i]) throw new RangeError(`${where}: atom ${i} is fixed and does not move`);
        if (!Number.isFinite(vx) || !Number.isFinite(vy)) throw new RangeError(`${where}: vx and vy must be finite numbers, got ${vx}, ${vy}`);
        const units = this._top.sim.units, restore = this._keep([i]);
        store.vx[i] = units.toInternal('velocity', vx);
        store.vy[i] = units.toInternal('velocity', vy);
        this._undo.push(restore);
        this._touched.push(i);
    }

    // The atoms the commands so far edited, in index order (constraint projections are not commands).
    touched() { return [...new Set(this._touched)].sort((a, b) => a - b); }

    _touch(atoms) { for (const a of atoms) this._touched.push(a); }

    _notMember(where, i) {
        const store = this._top.sim.store, b = store.body[i];
        if (b < 0) return;
        const body = this._body(i);
        throw new RangeError(`${where}: atom ${i} is a member of ${body ? this._bodyName(body) : `rigid body ${b}`}, which moves it; move the body instead`);
    }

    // The rigid body atom i belongs to, as { set, b }, or null.
    _body(i) {
        const b = this._top.sim.store.body[i];
        if (b < 0) return null;
        const set = this._top.sim._userSets.find(s => s instanceof RigidBodySet && s.owns(i));
        return set ? { set, b } : null;
    }

    // Body b of a set, named by the set's name or its place among the simulation's rigid-body sets.
    _bodyName({ set, b }) {
        const sets = this._top.sim._userSets.filter(s => s instanceof RigidBodySet);
        return `rigid body ${b} of ${set.name ? `set '${set.name}'` : `rigid-body set ${sets.indexOf(set)}`}`;
    }

    // A body whose mass and inertia are the template's sums carries exactly its members' momentum, angular momentum and
    // kinetic energy, which dissolve and adopt rely on.
    _rigidSet(where, set) {
        if (!(set instanceof RigidBodySet) || !this._top.sim._userSets.includes(set)) throw new RangeError(`${where}: set must be a RigidBodySet added to the simulation (sim.addRigidBodies)`);
        let M = 0, I = 0;
        for (const m of set.template) { M += m.mass; I += m.mass * (m.dx * m.dx + m.dy * m.dy); }
        const differs = (a, b) => Math.abs(a - b) > 1e-12 * b;
        if (differs(set.bodyMass, M) || differs(set.bodyInertia, I)) throw new RangeError(`${where}: the set's body mass or inertia differs from its template's sums, so its bodies cannot pass their momentum and energy to free atoms exactly`);
    }

    _templateMass(where, set, i, p) {
        const m = this._top.sim.store.mass[i], want = set.template[p].mass;
        if (Math.abs(m - want) > 1e-12 * want) throw new RangeError(`${where}: atom ${i} has mass ${m}, template member ${p} has ${want}`);
    }

    _keep(atoms) {
        const store = this._top.sim.store, keys = ['x', 'y', 'vx', 'vy', 'imageX', 'imageY', 'fixed'];
        const old = keys.map(k => atoms.map(i => store[k][i]));
        return () => keys.forEach((k, n) => atoms.forEach((i, p) => { store[k][i] = old[n][p]; }));
    }

    // Body b's members become free atoms with the velocities they have in the body, v = V + omega x r, so the momentum,
    // angular momentum and kinetic energy stay the body's; they join the free atoms at the next refresh.
    dissolve(set, b) {
        const where = this._where('dissolve'), top = this._top, t = set?.template?.length;
        this._rigidSet(where, set);
        if (!Number.isInteger(b) || b < 0 || b >= set.count) throw new RangeError(`${where}: body ${b} is out of range 0 to ${set.count - 1}`);
        const members = Array.from(set.members.subarray(b * t, b * t + t)), rows = members.map(i => top._rigid[i]), rigid = !!rows[0];
        if (rows.some(r => r !== rows[0]) || (rigid && (rows[0].length !== t || !rows[0].every(a => members.includes(a))))) {
            throw new RangeError(`${where}: the topology's same-body pairs do not match the members of body ${b}`);
        }
        members.forEach((i, p) => this._templateMass(where, set, i, p));
        const restore = this._keep(members);
        set._place(b, top.sim);
        const removed = set.remove(b);
        if (rigid) top._setRigid(null, members);
        this._undo.push(() => {
            if (rigid) top._setRigid(members, members);
            set._restore(b, removed);
            restore();
        });
        this._touch(members);
        this._changed();
    }

    // Free atoms (in template order, matching its species) become a new body of set at pose { x, y, theta, vx, vy,
    // omega } (units style), or without a pose at the one fitted to their positions and velocities (RigidBodySet.fit).
    // The members snap onto the template about the pose.
    adopt(set, members, pose) {
        const where = this._where('adopt'), top = this._top, sim = top.sim, store = sim.store;
        this._rigidSet(where, set);
        const template = set.template;
        if (!Array.isArray(members) || members.length !== template.length) throw new RangeError(`${where}: members must list the template's ${template.length} atoms`);
        this._atoms(where, members);
        members.forEach((i, p) => {
            const owner = sim._userSets.find(s => s.owns(i));
            if (owner) throw new RangeError(`${where}: atom ${i} already belongs to ${owner instanceof RigidBodySet ? this._bodyName({ set: owner, b: store.body[i] }) : `a ${owner.constructor.name}`}`);
            const want = template[p].species;
            if (want !== undefined && store.species[i] !== want) throw new RangeError(`${where}: atom ${i} is species '${store.species[i]}', template member ${p} is '${want}'`);
            this._templateMass(where, set, i, p);
            if (store.fixed[i]) throw new RangeError(`${where}: atom ${i} is fixed; free it before adopting it`);
            if (top._rigid[i]) throw new RangeError(`${where}: atom ${i} still has the same-body pairs of a rigid body; remove bodies with topology.dissolve`);
        });
        for (const [kind, table] of Object.entries(top.tables)) for (const i of members) for (const term of table.termsOf(i)) {
            const atoms = Array.from(table.atoms.subarray(term * table.arity, (term + 1) * table.arity));
            if (atoms.every(a => members.includes(a))) throw new RangeError(`${where}: atoms ${atoms.join(kind === 'bond' ? ' and ' : '-')} are ${{ bond: 'bonded', angle: 'in an angle' }[kind] ?? `in a ${kind} term`}; remove the ${kind} before making them one rigid body`);
        }
        top._canWeight(where, true);
        const at = pose === undefined ? null : this._pose(where, pose), restore = this._keep(members);
        const b = set.add(store, at ?? set.fit(sim, members), members);
        set._snap(b, sim);
        top._setRigid(members, members);
        this._undo.push(() => {
            top._setRigid(null, members);
            set.remove(b);
            restore();
        });
        this._touch(members);
        this._changed();
    }

    _pose(where, pose) {
        if (!pose || typeof pose !== 'object') throw new RangeError(`${where}: pose must be { x, y, theta, vx, vy, omega }`);
        rejectUnknown(`${where} pose`, pose, Object.keys(POSE_UNITS));
        const units = this._top.sim.units, out = {};
        for (const [key, dim] of Object.entries(POSE_UNITS)) {
            const v = pose[key] ?? (key === 'x' || key === 'y' ? undefined : 0);
            if (!Number.isFinite(v)) throw new RangeError(`${where}: pose ${key} must be a finite number`);
            out[key] = dim ? units.toInternal(dim, v) : v;
        }
        return out;
    }

    // Without { energy: true } at begin, a new epoch. With it, as dU, and the change of the energy the integrator conserves
    // (the potential, plus the kinetic energy that mass changes, adopt, dissolve and the projection move, and the
    // Nose-Hoover reservoirs, which follow the degrees of freedom) goes to the ledger's topology term; if the constraints cannot be applied, the commit rolls back.
    commit(...args) {
        const where = this._where('commit');
        this._noArguments(where, args);
        if (this._booked !== null) {
            this._close();
            const sim = this._top.sim;
            sim.ledger.topology += this._booked;
            return { dU: sim.units.toUser('energy', this._booked) };
        }
        if (this._before) {
            try { this._project(); } catch (e) {
                this.rollback();
                throw new RangeError(`${where}: the constraints cannot be applied to the edited topology, so the transaction was rolled back: ${e.message}`);
            }
        }
        this._close();
        if (!this._before) {
            if (!this._structural) { if (this._hooks.length || this._soft) this._top.sim.ledger.bump(); return; }
            // The new epoch starts from the reservoirs at the new degrees of freedom.
            for (const t of this._top.sim.thermostats) t.followDof?.(this._top.sim);
            this._top._committed();
            return;
        }
        if (this._structural) this._top._committed({ epoch: false });
        const sim = this._top.sim;
        for (const t of sim.thermostats) t.followDof?.(sim);
        const after = this._after();
        sim.ledger.topology += after.total - this._before.total;
        return { dU: after.dU };
    }

    // The change of the potential energy since begin({ energy: true }), in the units style, with the transaction left
    // open: the electrode charges are solved for the edited topology (dU includes the constant-potential term), and
    // constraints the edit added act at once; rollback undoes the atoms their projection moved.
    dU() {
        const where = this._where('dU');
        if (!this._before) throw new RangeError(`${where}: needs a transaction begun with { energy: true }`);
        try { this._project(); } catch (e) {
            throw new RangeError(`${where}: the constraints cannot be applied to the edited topology; roll the transaction back: ${e.message}`);
        }
        return this._after().dU;
    }

    // On a transaction begun with { work: true }: adds dU (units style), the energy change at fixed positions the caller
    // measured for its edits, to what the commit puts in the ledger's topology term.
    book(dU) {
        const where = this._where('book');
        if (this._booked === null) throw new RangeError(`${where}: needs a transaction begun with { work: true }`);
        if (!Number.isFinite(dU)) throw new RangeError(`${where}: dU must be a finite number, got ${dU}`);
        this._booked += this._top.sim.units.toInternal('energy', dU);
    }

    _after() {
        const sim = this._top.sim;
        for (const s of this._solvers) s.resolve(sim.store, sim);
        if (this._solvers.length) sim._forcesStale = true;
        const after = this._energy(false);
        return { dU: sim.units.toUser('energy', after.potential - this._before.potential), total: after.total };
    }

    rollback(...args) {
        const where = this._where('rollback');
        this._noArguments(where, args);
        this._close(true);
        for (let k = this._undo.length - 1; k >= 0; k--) this._undo[k]();
        for (let k = this._hooks.length - 1; k >= 0; k--) this._hooks[k]();
        const top = this._top, sim = top.sim, invalidated = this._restoreElectrodes();
        // The forces of the state before begin() still hold unless they were evaluated since or something else (a force
        // added) marked them stale. Caches built while the transaction was open saw its edits. No new epoch: the state is
        // the one before begin().
        const f = this._forces;
        sim._forcesStale = f.stale || invalidated || sim._forceEvaluations !== f.evaluations || sim._staleMarks !== f.marks;
        if (!this._structural) return;
        top.version++;
        if (this._atomsChanged) top.speciesVersion++;
        const k = this._keys;
        top._specialKey = k.special; top._speciesKey = k.species; top._posKey = k.pos; top._snapshot = k.snapshot; top._compiled = k.compiled;
        sim.topologyVersion++;
    }

    // Runs fn when the transaction rolls back, after the commands made before it are undone; for state a force keeps
    // (RestraintForce.set). It is not a topology change: commit and rollback leave the topology versions alone.
    onRollback(fn) {
        this._where('onRollback');
        this._hooks.push(fn);
    }

    _noArguments(where, args) {
        if (args.length) throw new RangeError(`${where}: takes no arguments; ask for the energy change with begin({ energy: true }), then tx.dU() or tx.commit()`);
    }

    // The atoms setPosition put are held in the position pass as fixed atoms are (RattleConstraint gives them no share
    // of a correction), but where a constraint joins one to another set or fixed atom, which it could then not satisfy,
    // the set atoms take their mass-weighted share. The velocities are then projected from where they were, every atom
    // taking its mass-weighted share. An atom the projection moves out of the box is folded along the periodic axes
    // only, its velocity kept: a wall would reflect it as a step's drift does and flip its velocity, which the next
    // step's wall does anyway.
    _project() {
        const sim = this._top.sim, holonomic = sim._holonomic();
        if (!holonomic.length) return;
        const store = sim.store, keys = ['x', 'y', 'vx', 'vy', 'imageX', 'imageY'], kept = keys.map(k => store[k].slice(0, store.count));
        const put = () => keys.forEach((k, n) => store[k].set(kept[n]));
        const pinned = this._pins(holonomic), fixed = store.fixed;
        try {
            if (!pinned.length) jointly(holonomic, c => c.project(sim));
            else {
                for (const i of pinned) fixed[i] = 1;
                try { jointly(holonomic, c => c.project(sim)); } finally { for (const i of pinned) fixed[i] = 0; }
                store.vx.set(kept[2]); store.vy.set(kept[3]);
                jointly(holonomic, c => c.velocities(sim));
            }
        } catch (e) { put(); throw e; }
        if (keys.every((k, n) => kept[n].every((v, i) => store[k][i] === v))) return;
        const { x, y, vx, vy, count } = store, boundary = sim.boundary, px = !!boundary?.periodicX, py = !!boundary?.periodicY;
        if (px || py) for (let i = 0; i < count; i++) {
            if ((x[i] === kept[0][i] && y[i] === kept[1][i]) || boundary.contains(x[i], y[i], sim)) continue;
            const xi = x[i], yi = y[i], vxi = vx[i], vyi = vy[i];
            boundary.applyPosition(store, i, sim);
            vx[i] = vxi; vy[i] = vyi;
            if (!px) x[i] = xi;
            if (!py) y[i] = yi;
        }
        sim._forcesStale = true;
        this._undo.push(put);
    }

    // The free atoms setPosition put, less those a constraint's pairs join to another of them or to a fixed atom.
    _pins(holonomic) {
        if (!this._placed.length) return [];
        const fixed = this._top.sim.store.fixed, placed = new Set(this._placed.filter(i => !fixed[i])), shared = new Set();
        const held = a => placed.has(a) || fixed[a];
        for (const c of holonomic) if (Array.isArray(c.pairs)) for (const [i, j] of c.pairs) if (held(i) && held(j)) { shared.add(i); shared.add(j); }
        return [...placed].filter(i => !shared.has(i));
    }

    // Forces that keep state aside for the transaction (PairForce's Verlet list) hear how it ended.
    _close(rolledBack = false) {
        this._open = false;
        this._top._tx = null;
        for (const f of this._top.sim.forces) f._transactionClosed?.(this._id, rolledBack);
    }

    // A solver that ran while the transaction was open (begin({ energy: true }) solves them) gets back the state it had
    // at begin, or without saveState solves again at the next step from the restored charges.
    _restoreElectrodes() {
        const charge = this._top.sim.store.charge;
        let invalidated = false;
        this._solvers.forEach((s, n) => {
            const kept = this._electrodes[n], state = this._states?.[n];
            let changed = !!this._before;
            const gold = s.gold;
            for (let a = 0; a < gold.length; a++) if (charge[gold[a]] !== kept.charge[a]) { charge[gold[a]] = kept.charge[a]; changed = true; }
            if (s.field && s.field.field !== kept.field) { s.field.field = kept.field; changed = true; }
            if (state) s.restoreState(state);
            else if (changed) { s.invalidate(); invalidated = true; }
        });
        return invalidated;
    }
}
