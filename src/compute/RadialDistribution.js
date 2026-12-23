// Radial distribution function in a slab: x is bounded, y periodic with the given height. Only origins at
// least rMax inside the region [x0, x1] count, so every shell lies in it, and the reference density is the
// number of partners in the region per unit area, sampled per frame.
export class RadialDistribution {
    constructor({ rMax, bin, height, region }) {
        if (rMax > height / 2) throw new RangeError(`RadialDistribution: rMax (${rMax}) must be at most half the periodic height (${height})`);
        this.rMax = rMax;
        this.bin = bin;
        this.height = height;
        this.region = region;
        this.bins = Math.ceil(rMax / bin);
        this.hist = new Float64Array(this.bins);
        this.frames = 0;
    }

    // a and b are index lists; a pair of the same index is skipped, and exclude(i, j), if given, skips others
    // (the same molecule, say).
    sample(store, a, b, exclude = null) {
        const { x, y } = store, { rMax, bin, height, hist } = this, [x0, x1] = this.region;
        const hh = 0.5 * height, r2max = rMax * rMax;
        let nb = 0, no = 0;
        for (const j of b) if (x[j] >= x0 && x[j] <= x1) nb++;
        const counts = new Float64Array(this.bins);
        for (const i of a) {
            const xi = x[i];
            if (xi < x0 + rMax || xi > x1 - rMax) continue;
            no++;
            const yi = y[i];
            for (const j of b) {
                if (j === i) continue;
                const dx = x[j] - xi;
                if (dx * dx >= r2max) continue;
                let dy = y[j] - yi;
                if (dy > hh) dy -= height; else if (dy < -hh) dy += height;
                const d2 = dx * dx + dy * dy;
                if (d2 >= r2max || (exclude && exclude(i, j))) continue;
                counts[Math.floor(Math.sqrt(d2) / bin)]++;
            }
        }
        if (!no) return;
        const self = a === b ? 1 : 0, density = (nb - self) / ((x1 - x0) * height);
        if (density <= 0) return;
        for (let k = 0; k < this.bins; k++) hist[k] += counts[k] / (no * density);
        this.frames++;
    }

    get r() { return Float64Array.from({ length: this.bins }, (_, k) => (k + 0.5) * this.bin); }

    get g() {
        const out = new Float64Array(this.bins);
        for (let k = 0; k < this.bins; k++) {
            const area = Math.PI * this.bin * this.bin * (2 * k + 1);
            out[k] = this.frames ? this.hist[k] / (this.frames * area) : 0;
        }
        return out;
    }
}
