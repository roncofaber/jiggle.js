// The 1-2, 1-3 and 1-4 neighbours of every atom along the bond graph, as LAMMPS's special list: level(i, j) is 1, 2 or
// 3 for those pairs (the shortest bond path) and 0 for any other pair. Pair forces scale special pairs by weights.
export class SpecialPairs {
    constructor(count, bonds) {
        const adj = Array.from({ length: count }, () => []);
        for (const [i, j] of bonds) { adj[i].push(j); adj[j].push(i); }
        const start = new Int32Array(count + 1), partners = [], levels = [];
        for (let a = 0; a < count; a++) {
            start[a] = partners.length;
            const seen = new Map([[a, 0]]);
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

    level(i, j) {
        if (i >= this.count) return 0;
        const { start, partners, levels } = this;
        for (let k = start[i], e = start[i + 1]; k < e; k++) if (partners[k] === j) return levels[k];
        return 0;
    }
}
