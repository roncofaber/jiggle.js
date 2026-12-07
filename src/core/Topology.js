import { TermTable }    from './TermTable.js';
import { SpecialPairs } from './SpecialPairs.js';

// The simulation's bonded terms, rigid membership and special pairs. Special levels are kept as per-atom rows
// (partner to level) and updated locally on every edit; special() compiles them into a SpecialPairs snapshot.
export class Topology {
    constructor(sim) {
        this.sim            = sim;
        this.tables         = { bond: new TermTable({ kind: 'bond', arity: 2 }), angle: new TermTable({ kind: 'angle', arity: 3 }) };
        this.weights        = { lj: [0, 0, 0], coul: [0, 0, 0] };
        this.version        = 0;
        this.specialVersion = 0;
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
        const { id: ids, count } = this.sim.store;
        for (let i = 0; i < count; i++) if (ids[i] === id) return i;
        return -1;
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

    // type is the type index until types are named
    terms(kind, i) {
        const table = this.tables[kind], n = table.arity;
        return table.termsOf(i).map(t => ({ type: table.type[t], atoms: Array.from(table.atoms.subarray(t * n, t * n + n)) }));
    }

    // A level an edit changes has a path of at most three bonds through the edited bond whose part before it (at most
    // two bonds) exists with or without that bond, so the rows within three bonds after the edit cover every change.
    _addTerm(kind, typeIndex, atoms) {
        const t = this.tables[kind].add(typeIndex, atoms);
        if (kind === 'bond') this._touch(atoms);
        return t;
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
