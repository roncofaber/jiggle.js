import { TermTable }    from './TermTable.js';
import { SpecialPairs, specialRow } from './SpecialPairs.js';
import { rejectUnknown } from '../utils/validate.js';
import { RigidBodySet } from '../integrate/RigidBodySet.js';

const SPECIES_UNITS = { mass: 'mass', q: 'charge' };
const POSE_UNITS    = { x: 'length', y: 'length', theta: null, vx: 'velocity', vy: 'velocity', omega: 'frequency' };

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
        // Any subset of the pair style's per-species coefficients: which ones a species may leave out (an LJ-less site,
        // a coefficient its explicit pairs cover) is the style's own check.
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
    dissolve(set, b)               { this._once('dissolve', tx => tx.dissolve(set, b)); }
    adopt(set, members, pose)      { this._once('adopt', tx => tx.adopt(set, members, pose)); }

    _once(command, fn) {
        if (this._tx) throw new RangeError(`topology.${command}: a transaction is open; call ${command} on it, or commit or roll it back first`);
        this.edit(fn);
    }

    _committed() {
        this.version++;
        this.sim.markTopologyStale();
        this.sim._forcesStale = true;
        this.sim.ledger.bump();
    }

    // ── Atom removal (sim.removeParticle) ─────────────────────────────

    _removeAtomTerms(i) {
        if (this._rigid[i]) throw new RangeError(`topology: cannot remove atom ${i}, a member of a rigid body; dissolve the body first`);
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
            for (const b of front) for (const c of this.partners(b)) if (!near.has(c)) { near.add(c); next.push(c); }
            front = next;
        }
        return near;
    }

    _recompute(atoms) {
        for (const a of atoms) this._rows[a] = this._row(a);
        this.specialVersion++;
    }

    _row(a) {
        const row = specialRow(a, b => this.partners(b), this._rigid[a]);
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
        const body = this._body(atoms[0]);
        if (body && atoms.every(a => body.set.owns(a) && top.sim.store.body[a] === body.b)) {
            throw new RangeError(`${where}: atoms ${atoms.join(', ')} are members of rigid body ${body.b}, which keeps them rigid`);
        }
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
        const body = this._body(i);
        if (body && sp.mass !== store.mass[i]) throw new RangeError(`${where}: atom ${i} is a member of rigid body ${body.b}, whose mass the new species would change; dissolve the body first`);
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

    // The rigid body atom i belongs to, as { set, b }, or null.
    _body(i) {
        const b = this._top.sim.store.body[i];
        if (b < 0) return null;
        const set = this._top.sim._userSets.find(s => s instanceof RigidBodySet && s.owns(i));
        return set ? { set, b } : null;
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
            if (owner) throw new RangeError(`${where}: atom ${i} already belongs to ${store.body[i] >= 0 ? `rigid body ${store.body[i]}` : `a ${owner.constructor.name}`}`);
            const want = template[p].species;
            if (want !== undefined && store.species[i] !== want) throw new RangeError(`${where}: atom ${i} is species '${store.species[i]}', template member ${p} is '${want}'`);
            this._templateMass(where, set, i, p);
            if (store.fixed[i]) throw new RangeError(`${where}: atom ${i} is fixed; free it before adopting it`);
            if (top._rigid[i]) throw new RangeError(`${where}: atom ${i} still has the same-body pairs of a rigid body; remove bodies with topology.dissolve`);
        });
        for (const [kind, table] of Object.entries(top.tables)) for (const i of members) for (const term of table.termsOf(i)) {
            const atoms = Array.from(table.atoms.subarray(term * table.arity, (term + 1) * table.arity));
            if (atoms.every(a => members.includes(a))) throw new RangeError(`${where}: atoms ${atoms.join(kind === 'bond' ? ' and ' : '-')} are ${kind === 'bond' ? 'bonded' : 'in an angle'}; remove the ${kind} before making them one rigid body`);
        }
        const at = pose === undefined ? null : this._pose(where, pose), restore = this._keep(members);
        const b = set.add(store, at ?? set.fit(sim, members), members);
        set._snap(b, sim);
        top._setRigid(members, members);
        this._undo.push(() => {
            top._setRigid(null, members);
            set.remove(b);
            restore();
        });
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
        top.sim._forcesStale = true;
    }

    _close() {
        this._open = false;
        this._top._tx = null;
    }
}
