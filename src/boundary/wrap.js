// v folded into [0, L): unchanged when already inside, and 0 if rounding lands on L
export function wrapCoordinate(v, L) {
    if (v >= 0 && v < L) return v;
    const r = v % L + (v < 0 ? L : 0);
    return r < L || r !== r ? r : 0;
}

// Pair loops take one image of each pair, which misses the second one when a periodic length is under twice the cutoff.
export function checkCutoff(sim, rc, who) {
    const bc = sim.boundary, periodic = bc?.isPeriodic ?? false;
    if (((bc?.periodicX ?? periodic) && rc > sim.width / 2) || ((bc?.periodicY ?? periodic) && rc > sim.height / 2)) {
        throw new RangeError(`${who}: the cutoff (${rc} Å) must be at most half of each periodic box length (${sim.width} x ${sim.height} Å)`);
    }
}
