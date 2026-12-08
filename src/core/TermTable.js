const MATCHES = ['reversed', 'centre'];

// Bonded terms of one kind (bonds: arity 2, angles: arity 3 with the vertex in the middle, dihedrals: 4, trigonals: 4
// with the centre first) as flat typed arrays, with per-atom incidence in term order, so that a layout restored
// (insertAt after removeAt) restores the order termsOf and partners list too. Holds type indices and per-term weights
// (1 unless set; the bonded forces multiply each term's energy and force by it); coefficients live with the force
// field. match is the rule find() names the same term by.
export class TermTable {
    constructor({ kind, arity, match = 'reversed' }) {
        if (!Number.isInteger(arity) || arity < 2) throw new RangeError(`TermTable: arity must be an integer of at least 2, got ${arity}`);
        if (!MATCHES.includes(match)) throw new RangeError(`TermTable: match must be ${MATCHES.map(m => `'${m}'`).join(' or ')}, got ${JSON.stringify(match)}`);
        this.kind    = kind;
        this.arity   = arity;
        this.match   = match;
        this.count   = 0;
        this.version = 0;
        this.atoms   = new Int32Array(64 * arity);
        this.type    = new Int32Array(64);
        this.weight  = new Float64Array(64);
        this._inc    = [];
    }

    add(type, atoms, weight = 1) {
        const n = this.arity;
        if (atoms.length !== n) throw new RangeError(`TermTable '${this.kind}': expected ${n} atoms, got ${atoms.length}`);
        if (this.count * n >= this.atoms.length) {
            const a = new Int32Array(this.atoms.length * 2); a.set(this.atoms); this.atoms = a;
            const t = new Int32Array(this.type.length * 2);  t.set(this.type);  this.type  = t;
            const w = new Float64Array(this.weight.length * 2); w.set(this.weight); this.weight = w;
        }
        const t = this.count++;
        this.type[t] = type;
        this.weight[t] = weight;
        for (let k = 0; k < n; k++) { this.atoms[t * n + k] = atoms[k]; this._link(atoms[k], t); }
        this.version++;
        return t;
    }

    _link(i, t) {
        const l = this._inc[i] ??= [];
        let at = l.length;
        while (at > 0 && l[at - 1] > t) at--;
        l.splice(at, 0, t);
    }

    _unlink(i, t) {
        const l = this._inc[i];
        l.splice(l.indexOf(t), 1);
    }

    removeAt(t) {
        const n = this.arity, last = --this.count;
        for (let k = 0; k < n; k++) this._unlink(this.atoms[t * n + k], t);
        if (t !== last) {
            for (let k = 0; k < n; k++) {
                const a = this.atoms[last * n + k];
                this.atoms[t * n + k] = a;
                this._unlink(a, last);
                this._link(a, t);
            }
            this.type[t] = this.type[last];
            this.weight[t] = this.weight[last];
        }
        this.version++;
    }

    // Puts a term at index t and moves the term there to the end: the inverse of removeAt(t), restoring the layout.
    insertAt(t, type, atoms, weight = 1) {
        const n = this.arity;
        if (t === this.count) return this.add(type, atoms, weight);
        this.add(this.type[t], Array.from(this.atoms.subarray(t * n, t * n + n)), this.weight[t]);
        for (let k = 0; k < n; k++) this._unlink(this.atoms[t * n + k], t);
        this.type[t] = type;
        this.weight[t] = weight;
        for (let k = 0; k < n; k++) { this.atoms[t * n + k] = atoms[k]; this._link(atoms[k], t); }
        return t;
    }

    // With match 'reversed', a term matches its atoms in order or reversed (a bond either way, an angle with its ends
    // swapped); with 'centre', its first atom and the others in any order.
    find(atoms) {
        const n = this.arity, A = this.atoms, l = this._inc[atoms[0]];
        if (!l) return -1;
        const centre = this.match === 'centre';
        for (const t of l) {
            const o = t * n;
            if (centre ? this._matchesCentre(o, atoms)
                : n === 2 ? (A[o] === atoms[0] && A[o + 1] === atoms[1]) || (A[o] === atoms[1] && A[o + 1] === atoms[0])
                : n === 3 ? A[o + 1] === atoms[1] && ((A[o] === atoms[0] && A[o + 2] === atoms[2]) || (A[o] === atoms[2] && A[o + 2] === atoms[0]))
                : this._matches(o, atoms)) return t;
        }
        return -1;
    }

    _matches(o, atoms) {
        const n = this.arity, A = this.atoms;
        let forward = true, reversed = true;
        for (let k = 0; k < n; k++) {
            if (A[o + k] !== atoms[k]) forward = false;
            if (A[o + k] !== atoms[n - 1 - k]) reversed = false;
        }
        return forward || reversed;
    }

    _matchesCentre(o, atoms) {
        const n = this.arity, A = this.atoms;
        if (A[o] !== atoms[0]) return false;
        for (let k = 1; k < n; k++) {
            let m = 1;
            while (m < n && A[o + m] !== atoms[k]) m++;
            if (m === n) return false;
            for (m = 1; m < k; m++) if (atoms[m] === atoms[k]) return false;
        }
        return true;
    }

    termsOf(i) { return (this._inc[i] ?? []).slice(); }

    countOf(i) { return this._inc[i]?.length ?? 0; }

    // Atom index `from` becomes `to`; atom `to` must have no terms left.
    renumber(from, to) {
        if (from === to) return;
        if (this._inc[to]?.length) throw new RangeError(`TermTable '${this.kind}': renumber target atom ${to} still has terms`);
        const l = this._inc[from];
        if (!l) return;
        for (const t of l) for (let k = 0; k < this.arity; k++) if (this.atoms[t * this.arity + k] === from) this.atoms[t * this.arity + k] = to;
        this._inc[to] = l;
        this._inc[from] = [];
        this.version++;
    }

    removeAtom(i) {
        const out = [], n = this.arity;
        for (const t of this.termsOf(i)) out.push({ type: this.type[t], atoms: Array.from(this.atoms.subarray(t * n, t * n + n)) });
        // indices shift under swap-removal, so re-query until the atom is clear
        let l;
        while ((l = this._inc[i]) && l.length) this.removeAt(l[0]);
        return out;
    }
}
