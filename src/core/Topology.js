import { TermTable }    from './TermTable.js';
import { SpecialPairs } from './SpecialPairs.js';
import { rejectUnknown } from '../utils/validate.js';

const SPECIES_UNITS = { mass: 'mass', q: 'charge' };

// The simulation's bonded terms, rigid membership and special pairs. Special levels are kept as per-atom rows
// (partner to level) and updated locally on every edit; special() compiles them into a SpecialPairs snapshot.
export class Topology {
    constructor(sim) {
        this.sim            = sim;
        this.tables         = { bond: new TermTable({ kind: 'bond', arity: 2 }), angle: new TermTable({ kind: 'angle', arity: 3 }) };
        this.weights        = { lj: [0, 0, 0], coul: [0, 0, 0] };
        this.version        = 0;
        this.specialVersion = 0;
        this.speciesVersion = 0;
        this._styles        = { bond: null, angle: null, pair: null };
        this._types         = { bond: { names: [], index: new Map(), rows: [] }, angle: { names: [], index: new Map(), rows: [] } };
        this._species       = new Map();
        this._tx            = null;
        this._ids           = new Map();
        this._idsNext       = 0;
        this._rows          = [];
        this._rigid         = [];
        this._rigidAtoms    = 0;
        this._snapshot      = null;
        this._compiled      = { version: -1, count: -1 };
    }

    special() {
        if (this.tables.bond.count === 0 && this._rigidAtoms === 0) return null;
        const count = this.sim.store.count, c = this._compiled;
        if (c.version !== this.specialVersion || c.count !== count) {
            this._snapshot = SpecialPairs.fromRows(count, this._rows);
            this._compiled = { version: this.specialVersion, count };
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

    partners(i) {
        const b = this.tables.bond, out = [];
        for (const t of b.termsOf(i)) {
            const j = b.atoms[2 * t] === i ? b.atoms[2 * t + 1] : b.atoms[2 * t];
            if (!out.includes(j)) out.push(j);
        }
        return out;
    }

    bondCount(i) { return this.tables.bond.termsOf(i).length; }

    has(kind, ...atoms) { return this.tables[kind].find(atoms) >= 0; }

    terms(kind, i) {
        const table = this.tables[kind], n = table.arity, names = this._types[kind].names;
        return table.termsOf(i).map(t => ({ type: names[table.type[t]], atoms: Array.from(table.atoms.subarray(t * n, t * n + n)) }));
    }

    // ── Styles, types and species ─────────────────────────────────────

    // spec: the registered bond or angle style (its coeffs give each coefficient's dimension, null for none), or for
    // 'pair' the pair style (its species give the per-species coefficients).
    defineStyle(kind, spec) {
        const where = 'topology.defineStyle';
        if (!(kind in this._styles)) throw new RangeError(`${where}: kind must be 'bond', 'angle' or 'pair', got ${JSON.stringify(kind)}`);
        if (this._styles[kind]) throw new RangeError(`${where}: the ${kind} style is already defined`);
        if (kind === 'pair' && this._species.size) throw new RangeError(`${where}: define the pair style before any species; species ${[...this._species.keys()].join(', ')} are already defined`);
        const dims = kind === 'pair' ? spec?.species : spec?.coeffs;
        if (!dims || typeof dims !== 'object') throw new RangeError(`${where}: a ${kind} style needs ${kind === 'pair' ? 'species' : 'coeffs'} dimensions`);
        this._styles[kind] = spec;
    }

    defineBondType(name, coeffs)  { this._defineType('bond', 'topology.defineBondType', name, coeffs); }
    defineAngleType(name, coeffs) { this._defineType('angle', 'topology.defineAngleType', name, coeffs); }

    _defineType(kind, where, name, coeffs) {
        const spec = this._styles[kind], types = this._types[kind];
        if (!spec) throw new RangeError(`${where}: define a ${kind} style first`);
        if (typeof name !== 'string' || !name) throw new RangeError(`${where}: the name must be a non-empty string`);
        if (types.index.has(name)) throw new RangeError(`${where}: ${kind} type '${name}' is already defined`);
        if (!coeffs || typeof coeffs !== 'object') throw new RangeError(`${where} '${name}': coefficients must be an object`);
        rejectUnknown(`${where} '${name}'`, coeffs, Object.keys(spec.coeffs));
        const row = new Float64Array(Object.keys(spec.coeffs).length);
        Object.entries(spec.coeffs).forEach(([key, dim], k) => {
            if (!Number.isFinite(coeffs[key])) throw new RangeError(`${where} '${name}': ${key} must be a finite number`);
            row[k] = dim ? this.sim.units.toInternal(dim, coeffs[key]) : coeffs[key];
        });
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
        // All of a style's per-species coefficients or none, as createSystem's styles read them: none is a species
        // without that interaction (an LJ-less site under lj/sf), and whether the style allows one is its own check.
        const given = Object.keys(pair ?? {}).filter(k => values[k] !== undefined);
        if (given.length && given.length < Object.keys(pair).length) throw new RangeError(`${where} '${name}': give all of the pair style's coefficients (${Object.keys(pair).join(', ')}) or none`);
        const { mass, q = 0 } = values;
        if (!Number.isFinite(mass) || mass <= 0) throw new RangeError(`${where} '${name}': mass must be finite and positive`);
        const dims = { ...pair, ...SPECIES_UNITS }, record = { ...values, q };
        for (const [key, v] of Object.entries(record)) {
            if (!Number.isFinite(v)) throw new RangeError(`${where} '${name}': ${key} must be a finite number`);
            if (dims[key]) record[key] = this.sim.units.toInternal(dims[key], v);
        }
        this._species.set(name, Object.freeze(record));
        this.speciesVersion++;
    }

    species(name) { return this._species.get(name); }

    // ── Commands and transactions ─────────────────────────────────────

    begin() {
        if (this._tx) throw new RangeError('topology.begin: a transaction is already open; commit or roll it back first');
        return (this._tx = new Transaction(this));
    }

    // Commits, or rolls back and rethrows if fn throws.
    edit(fn) {
        const tx = this.begin();
        try { fn(tx); } catch (e) { if (tx._open) tx.rollback(); throw e; }
        if (tx._open) tx.commit();
    }

    addBond(type, i, j)            { this._once('addBond', tx => tx.addBond(type, i, j)); }
    removeBond(i, j)               { this._once('removeBond', tx => tx.removeBond(i, j)); }
    addAngle(type, i, j, k)        { this._once('addAngle', tx => tx.addAngle(type, i, j, k)); }
    removeAngle(i, j, k)           { this._once('removeAngle', tx => tx.removeAngle(i, j, k)); }
    setSpecies(i, name, options)   { this._once('setSpecies', tx => tx.setSpecies(i, name, options)); }
    setCharge(i, q)                { this._once('setCharge', tx => tx.setCharge(i, q)); }

    _once(command, fn) {
        if (this._tx) throw new RangeError(`topology.${command}: a transaction is open; call ${command} on it, or commit or roll it back first`);
        this.edit(fn);
    }

    _committed() {
        this.version++;
        this.sim.markTopologyStale();
        this.sim.ledger.bump();
    }

    // ── Atom removal (sim.removeParticle) ─────────────────────────────

    _removeAtomTerms(i) {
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
            this.specialVersion++;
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

    _insertTerm(kind, t, typeIndex, atoms) {
        this.tables[kind].insertAt(t, typeIndex, atoms);
        if (kind === 'bond') this._touch(atoms);
    }

    _removeTerm(kind, t) {
        const table = this.tables[kind], ends = kind === 'bond' && [table.atoms[2 * t], table.atoms[2 * t + 1]];
        table.removeAt(t);
        if (ends) this._touch(ends);
    }

    _touch(atoms) { this._recompute(this._near(atoms)); }

    // members: the rigid body the given atoms now belong to, or null to leave their body
    _setRigid(members, atoms) {
        const body = members ? Array.from(members) : undefined;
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
            for (const b of front) for (const c of this.partners(b)) if (!near.has(c)) { near.add(c); next.push(c); }
            front = next;
        }
        return near;
    }

    _recompute(atoms) {
        for (const a of atoms) this._rows[a] = this._row(a);
        this.specialVersion++;
    }

    // As the SpecialPairs constructor: rigid partners first at level 4, then bond levels 1-3 that do not pass through them.
    _row(a) {
        const row = new Map([[a, 0]]);
        for (const b of this._rigid[a] ?? []) if (b !== a) row.set(b, 4);
        let front = [a];
        for (let level = 1; level <= 3 && front.length; level++) {
            const next = [];
            for (const b of front) for (const c of this.partners(b)) if (!row.has(c)) { row.set(c, level); next.push(c); }
            front = next;
        }
        row.delete(a);
        return row.size ? row : undefined;
    }
}

// A batch of topology commands, committed together or rolled back exactly. Each command validates fully, then applies
// itself and records its inverse; rollback replays the inverses in reverse order.
class Transaction {
    constructor(topology) {
        this._top  = topology;
        this._undo = [];
        this._open = true;
        this._atomsChanged = false;
    }

    _where(command) {
        if (!this._open) throw new RangeError(`topology.${command}: the transaction is closed`);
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
        const typeIndex = this._type(where, kind, type);
        if (top.tables[kind].find(atoms) >= 0) throw new RangeError(`${where}: ${exists}`);
        const t = top._addTerm(kind, typeIndex, atoms);
        this._undo.push(() => top._removeTerm(kind, t));
    }

    _remove(command, kind, atoms, missing) {
        const where = this._where(command), top = this._top, table = top.tables[kind], n = table.arity;
        this._atoms(where, atoms);
        if (table.find(atoms) < 0) throw new RangeError(`${where}: ${missing}`);
        for (let t; (t = table.find(atoms)) >= 0;) {
            const type = table.type[t], stored = Array.from(table.atoms.subarray(t * n, t * n + n));
            top._removeTerm(kind, t);
            this._undo.push(() => top._insertTerm(kind, t, type, stored));
        }
    }

    addBond(type, i, j)      { this._add('addBond', 'bond', type, [i, j], `atoms ${i} and ${j} are already bonded`); }
    removeBond(i, j)         { this._remove('removeBond', 'bond', [i, j], `atoms ${i} and ${j} are not bonded`); }
    addAngle(type, i, j, k)  { this._add('addAngle', 'angle', type, [i, j, k], `angle ${i}-${j}-${k} already exists`); }
    removeAngle(i, j, k)     { this._remove('removeAngle', 'angle', [i, j, k], `there is no angle ${i}-${j}-${k}`); }

    setSpecies(i, name, { keepCharge = false } = {}) {
        const where = this._where('setSpecies'), store = this._top.sim.store;
        this._atoms(where, [i]);
        const sp = this._top._species.get(name);
        if (!sp) throw new RangeError(`${where}: unknown species '${name}'; defined: ${[...this._top._species.keys()].join(', ') || 'none'}`);
        const old = { species: store.species[i], mass: store.mass[i], charge: store.charge[i] };
        store.species[i] = name;
        store.mass[i] = sp.mass;
        if (!keepCharge) store.charge[i] = sp.q;
        this._atomsChanged = true;
        this._undo.push(() => { store.species[i] = old.species; store.mass[i] = old.mass; store.charge[i] = old.charge; });
    }

    setCharge(i, q) {
        const where = this._where('setCharge'), sim = this._top.sim, store = sim.store;
        this._atoms(where, [i]);
        if (!Number.isFinite(q)) throw new RangeError(`${where}: charge must be a finite number`);
        const old = store.charge[i];
        store.charge[i] = sim.units.toInternal('charge', q);
        this._atomsChanged = true;
        this._undo.push(() => { store.charge[i] = old; });
    }

    commit() {
        this._where('commit');
        this._close();
        if (this._undo.length) this._top._committed();
    }

    rollback() {
        this._where('rollback');
        this._close();
        for (let k = this._undo.length - 1; k >= 0; k--) this._undo[k]();
        // Caches built while the transaction was open saw its edits. No new epoch: the state is the one before begin().
        if (!this._undo.length) return;
        const top = this._top;
        top.version++;
        if (this._atomsChanged) top.speciesVersion++;
        top.sim.markTopologyStale();
    }

    _close() {
        this._open = false;
        this._top._tx = null;
    }
}
