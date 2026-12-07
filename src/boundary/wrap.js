// v folded into [0, L): unchanged when already inside, and 0 if rounding lands on L
export function wrapCoordinate(v, L) {
    if (v >= 0 && v < L) return v;
    const r = v % L + (v < 0 ? L : 0);
    return r < L || r !== r ? r : 0;
}
