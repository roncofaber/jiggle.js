// Weighted histogram analysis (Kumar et al., J. Comput. Chem. 13, 1011, 1992) of umbrella windows with
// harmonic biases 0.5 k (x - center)^2. Each window is { samples, center, k }; returns the bin centres x,
// the free energy F (minimum 0, NaN where no window sampled) and the window offsets f, in the units of kT.
export function wham(windows, { min, max, bin, kT, tol = 1e-7, maxIter = 100000 }) {
    const nb = Math.round((max - min) / bin), nw = windows.length;
    const x = Float64Array.from({ length: nb }, (_, b) => min + (b + 0.5) * bin);
    const counts = new Float64Array(nb), n = new Float64Array(nw), boltz = new Float64Array(nw * nb);
    windows.forEach(({ samples, center, k }, w) => {
        for (const s of samples) {
            const b = Math.floor((s - min) / bin);
            if (b >= 0 && b < nb) { counts[b]++; n[w]++; }
        }
        for (let b = 0; b < nb; b++) boltz[w * nb + b] = Math.exp(-0.5 * k * (x[b] - center) ** 2 / kT);
    });
    const ef = new Float64Array(nw).fill(1), p = new Float64Array(nb);
    let iterations = 0;
    for (; iterations < maxIter; iterations++) {
        for (let b = 0; b < nb; b++) {
            let den = 0;
            for (let w = 0; w < nw; w++) den += n[w] * ef[w] * boltz[w * nb + b];
            p[b] = den > 0 ? counts[b] / den : 0;
        }
        let change = 0;
        for (let w = 0; w < nw; w++) {
            let z = 0;
            for (let b = 0; b < nb; b++) z += p[b] * boltz[w * nb + b];
            const next = 1 / z;
            change = Math.max(change, Math.abs(Math.log(next / ef[w])));
            ef[w] = next;
        }
        if (change * kT < tol) break;
    }
    const F = Float64Array.from(p, v => (v > 0 ? -kT * Math.log(v) : NaN));
    let lowest = Infinity;
    for (const v of F) if (v < lowest) lowest = v;
    for (let b = 0; b < nb; b++) F[b] -= lowest;
    const f = Float64Array.from(ef, v => kT * Math.log(v));
    for (let w = nw - 1; w >= 0; w--) f[w] -= f[0];
    return { x, F, f, iterations };
}

// A bias for setBias: a harmonic spring 0.5 k (r - center)^2 on one particle's coordinate along axis.
// center can be changed between steps (to steer it); energy(store) gives the spring energy.
export function harmonicRestraint({ index, center, k, axis = 'x' }) {
    const pos = axis === 'x' ? 'x' : 'y', force = axis === 'x' ? 'fx' : 'fy';
    const bias = store => { store[force][index] -= bias.k * (store[pos][index] - bias.center); };
    bias.center = center;
    bias.k = k;
    bias.energy = store => 0.5 * bias.k * (store[pos][index] - bias.center) ** 2;
    return bias;
}
