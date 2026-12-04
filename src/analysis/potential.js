// Electrostatic potential across a slab, averaged over the periodic y, for charges binned along x.
// table[m] is the potential (energy per unit charge, the kernel's units) of a unit charge spread
// uniformly over one bin, averaged over a bin m bins away and over the box height: the y-average of the
// model's own pair energy, so a charge profile convolved with it gives the model's mean potential.
export function yAveragedKernel(kernel, { bin, height }) {
    const rc = kernel.rc, M = Math.ceil(rc / bin), table = new Float64Array(M + 1);
    const nt = 1500, nu = 400;
    // g(d): the pair energy integrated over all y offsets at x distance d (Simpson's rule).
    const g = d => {
        const span2 = rc * rc - d * d;
        if (span2 <= 0) return 0;
        const T = Math.sqrt(span2), h = T / nt;
        let sum = kernel.energyR2(d * d) + kernel.energyR2(rc * rc);
        for (let i = 1; i < nt; i++) sum += (i % 2 ? 4 : 2) * kernel.energyR2(d * d + (i * h) ** 2);
        return 2 * sum * h / 3;
    };
    // Two bins uniformly filled are (m + u) bins apart with weight 1 - |u|, u in (-1, 1).
    for (let m = 0; m <= M; m++) {
        let sum = 0;
        for (let k = 0; k < nu; k++) {
            const u = -1 + (k + 0.5) * 2 / nu;
            sum += (1 - Math.abs(u)) * g(Math.abs(m + u) * bin);
        }
        table[m] = sum * 2 / nu / height;
    }
    return table;
}

// charge[j] is the charge in bin j (a mean over samples, say); returns the potential in each bin. periodic wraps
// the bins (a box periodic along the profile, with a whole number of bins across it).
export function potentialProfile(charge, table, { periodic = false } = {}) {
    const n = charge.length, M = table.length - 1, out = new Float64Array(n);
    for (let j = 0; j < n; j++) {
        const q = charge[j];
        if (q === 0) continue;
        if (periodic) {
            for (let d = -M; d <= M; d++) out[((j + d) % n + n) % n] += q * table[Math.abs(d)];
            continue;
        }
        for (let i = Math.max(0, j - M), e = Math.min(n - 1, j + M); i <= e; i++) out[i] += q * table[Math.abs(i - j)];
    }
    return out;
}
