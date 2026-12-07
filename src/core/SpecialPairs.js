// Partner to level for atom a, as LAMMPS builds its special list from the bond graph alone: 1, 2 or 3 for the
// shortest path of bonds (through any atom, rigid or not), then 4 for the other members of a's rigid body (body),
// whatever their bond level. neighbours(b) gives the atoms bonded to b.
export function specialRow(a, neighbours, body) {
    const row = new Map([[a, 0]]);
    let front = [a];
    for (let level = 1; level <= 3 && front.length; level++) {
        const next = [];
        for (const b of front) for (const c of neighbours(b)) if (!row.has(c)) { row.set(c, level); next.push(c); }
        front = next;
    }
    row.delete(a);
    for (const b of body ?? []) if (b !== a) row.set(b, 4);
    return row;
}

// The 1-2, 1-3 and 1-4 neighbours of every atom along the bond graph, as LAMMPS's special list: level(i, j) is 1, 2 or
// 3 for those pairs (the shortest bond path) and 0 for any other pair. Pairs inside one rigid molecule (rigid: lists of
// member indices) are level 4, which pair forces always leave out. Pair forces scale special pairs by weights.
export class SpecialPairs {
    constructor(count, bonds, rigid = []) {
        const adj = Array.from({ length: count }, () => []);
        for (const [i, j] of bonds) { adj[i].push(j); adj[j].push(i); }
        const molecule = new Map();
        for (const members of rigid) for (const i of members) molecule.set(i, members);
        const rows = Array.from({ length: count }, (_, a) => specialRow(a, b => adj[b], molecule.get(a)));
        this._layout(count, rows);
    }

    // The same layout from per-atom rows: rows[i] a Map from partner to level, or empty for atoms with none.
    static fromRows(count, rows) {
        const s = Object.create(SpecialPairs.prototype);
        s._layout(count, rows);
        return s;
    }

    _layout(count, rows) {
        const start = new Int32Array(count + 1);
        for (let a = 0; a < count; a++) start[a + 1] = start[a] + (rows[a]?.size ?? 0);
        const partners = new Int32Array(start[count]), levels = new Uint8Array(start[count]);
        for (let a = 0; a < count; a++) {
            let k = start[a];
            for (const [b, level] of rows[a] ?? []) { partners[k] = b; levels[k++] = level; }
        }
        this.count = count; this.start = start; this.partners = partners; this.levels = levels;
    }

    // Three weights from 0 to 1 for the 1-2, 1-3 and 1-4 levels.
    static checkWeights(where, w) {
        if (!Array.isArray(w) || w.length !== 3 || w.some(v => !Number.isFinite(v) || v < 0 || v > 1))
            throw new RangeError(`${where}: special weights must be three numbers from 0 to 1 (1-2, 1-3, 1-4 pairs)`);
        return w;
    }

    // Special pairs are atom indices, so a force holding them cannot follow a swap-remove.
    static refuseRemoval(force) {
        throw new RangeError(`${force.constructor.name}: cannot remove a particle while special pairs are set, since they refer to atoms by index`);
    }

    level(i, j) {
        if (i >= this.count) return 0;
        const { start, partners, levels } = this;
        for (let k = start[i], e = start[i + 1]; k < e; k++) if (partners[k] === j) return levels[k];
        return 0;
    }
}
