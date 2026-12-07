// The 1-2, 1-3 and 1-4 neighbours of every atom along the bond graph, as LAMMPS's special list: level(i, j) is 1, 2 or
// 3 for those pairs (the shortest bond path) and 0 for any other pair. Pairs inside one rigid molecule (rigid: lists of
// member indices) are level 4, which pair forces always leave out. Pair forces scale special pairs by weights.
export class SpecialPairs {
    constructor(count, bonds, rigid = []) {
        const adj = Array.from({ length: count }, () => []);
        for (const [i, j] of bonds) { adj[i].push(j); adj[j].push(i); }
        const molecule = new Map();
        for (const members of rigid) for (const i of members) molecule.set(i, members);
        const start = new Int32Array(count + 1), partners = [], levels = [];
        for (let a = 0; a < count; a++) {
            start[a] = partners.length;
            const seen = new Map([[a, 0]]);
            for (const b of molecule.get(a) ?? []) if (b !== a) { seen.set(b, 4); partners.push(b); levels.push(4); }
            let front = [a];
            for (let level = 1; level <= 3 && front.length; level++) {
                const next = [];
                for (const b of front) for (const c of adj[b]) if (!seen.has(c)) { seen.set(c, level); next.push(c); partners.push(c); levels.push(level); }
                front = next;
            }
        }
        start[count] = partners.length;
        this.count    = count;
        this.start    = start;
        this.partners = Int32Array.from(partners);
        this.levels   = Uint8Array.from(levels);
    }

    // The same layout from per-atom rows: rows[i] a Map from partner to level, or empty for atoms with none.
    static fromRows(count, rows) {
        const start = new Int32Array(count + 1);
        for (let a = 0; a < count; a++) start[a + 1] = start[a] + (rows[a]?.size ?? 0);
        const partners = new Int32Array(start[count]), levels = new Uint8Array(start[count]);
        for (let a = 0; a < count; a++) {
            let k = start[a];
            for (const [b, level] of rows[a] ?? []) { partners[k] = b; levels[k++] = level; }
        }
        const s = Object.create(SpecialPairs.prototype);
        s.count = count; s.start = start; s.partners = partners; s.levels = levels;
        return s;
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
