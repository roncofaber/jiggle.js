import { greens } from '../kspace/ewald2d.js';

// Completes a slab's potential profile under a quasi-2D Ewald sum, in place: phi holds the real-space part convolved
// periodically; this adds the y-averaged reciprocal part (its k_y = 0 terms), subtracts the mean field E times x, and
// offsets phi so the bins wholly inside [lo, hi] and inside its mirror [width - hi, width - lo] centre on zero.
export function longRangeProfile(phi, charge, { kernel, field, width, height, bin, lo, hi, slab = null }) {
    const nb = charge.length;
    const kmax = 2 * kernel.alpha * Math.sqrt(-Math.log(1e-12)), area = width * height;
    for (let m = 1; m * 2 * Math.PI / width <= kmax; m++) {
        const kx = m * 2 * Math.PI / width, g = 2 * greens(kx, 0, kernel.alpha, kernel.C, area);
        const s = Math.sin(kx * bin / 2) / (kx * bin / 2), w = g * s * s;
        let cr = 0, ci = 0;
        for (let j = 0; j < nb; j++) { const xj = (j + 0.5) * bin; cr += charge[j] * Math.cos(kx * xj); ci += charge[j] * Math.sin(kx * xj); }
        for (let i = 0; i < nb; i++) { const xi = (i + 0.5) * bin; phi[i] += w * (cr * Math.cos(kx * xi) + ci * Math.sin(kx * xi)); }
    }
    if (slab) {
        for (let i = 0; i < nb; i++) for (let j = 0; j < nb; j++) if (charge[j] !== 0 && i !== j) phi[i] += charge[j] * slab((i - j) * bin);
    }
    let left = 0, nl = 0, right = 0, nr = 0;
    for (let i = 0; i < nb; i++) {
        const x0 = i * bin, x1 = x0 + bin;
        phi[i] -= field * (x0 + 0.5 * bin);
        if (x0 >= lo && x1 <= hi) { left += phi[i]; nl++; }
        if (x0 >= width - hi && x1 <= width - lo) { right += phi[i]; nr++; }
    }
    const offset = nl && nr ? -0.5 * (left / nl + right / nr) : 0;
    for (let i = 0; i < nb; i++) phi[i] += offset;
    return phi;
}
