// v folded into [0, L): unchanged when already inside, and 0 if rounding lands on L
export function wrapCoordinate(v, L) {
    if (v >= 0 && v < L) return v;
    const r = v % L + (v < 0 ? L : 0);
    return r < L || r !== r ? r : 0;
}

// The cell, 0 to n - 1, that holds coordinate v when a box length L is cut into n. A periodic v is folded into the box
// first: a rigid-body member past the edge does not wrap on its own, and belongs to its image's cell. Otherwise the
// first and last cells take what lies outside.
export function cellIndex(v, L, n, periodic) {
    if (periodic && (v < 0 || v >= L)) v -= L * Math.floor(v / L);
    return Math.max(0, Math.min(n - 1, v / (L / n))) | 0;
}

// Pair loops take one image of each pair, which misses the second one when a periodic length is under twice the cutoff.
export function checkCutoff(sim, rc, who) {
    const bc = sim.boundary, periodic = bc?.isPeriodic ?? false;
    if (((bc?.periodicX ?? periodic) && rc > sim.width / 2) || ((bc?.periodicY ?? periodic) && rc > sim.height / 2)) {
        throw new RangeError(`${who}: the cutoff (${rc} Å) must be at most half of each periodic box length (${sim.width} x ${sim.height} Å)`);
    }
}
