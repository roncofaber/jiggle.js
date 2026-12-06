// Mean squared displacement over every sample as an origin, up to maxLag samples. Positions are unwrapped
// against the periods given (Infinity for a bounded axis), so a sample must come before any particle has
// moved half a period.
export class MeanSquaredDisplacement {
    constructor({ maxLag, width = Infinity, height = Infinity }) {
        this.maxLag = maxLag;
        this.width = width;
        this.height = height;
        this.sum = new Float64Array(maxLag + 1);
        this.count = new Float64Array(maxLag + 1);
        this.n = -1;
        this.samples = 0;
    }

    sample(store, indices) {
        const n = indices.length, L = this.maxLag + 1;
        if (this.n !== n) {
            this.n = n;
            this.samples = 0;
            this.sum.fill(0); this.count.fill(0);
            this.ux = new Float64Array(n); this.uy = new Float64Array(n);
            this.px = new Float64Array(n); this.py = new Float64Array(n);
            this.hx = new Float64Array(L * n); this.hy = new Float64Array(L * n);
        }
        const { ux, uy, px, py, hx, hy, width, height } = this;
        const unwrap = (d, p) => (Number.isFinite(p) ? d - p * Math.round(d / p) : d);
        for (let k = 0; k < n; k++) {
            const i = indices[k], xi = store.x[i], yi = store.y[i];
            if (this.samples === 0) { ux[k] = xi; uy[k] = yi; }
            else { ux[k] += unwrap(xi - px[k], width); uy[k] += unwrap(yi - py[k], height); }
            px[k] = xi; py[k] = yi;
        }
        const slot = this.samples % L;
        hx.set(ux, slot * n); hy.set(uy, slot * n);
        for (let lag = 1; lag <= Math.min(this.samples, this.maxLag); lag++) {
            const o = ((this.samples - lag) % L) * n;
            let s = 0;
            for (let k = 0; k < n; k++) { const dx = ux[k] - hx[o + k], dy = uy[k] - hy[o + k]; s += dx * dx + dy * dy; }
            this.sum[lag] += s / n;
            this.count[lag]++;
        }
        this.samples++;
    }

    get msd() {
        const out = new Float64Array(this.maxLag + 1);
        for (let lag = 1; lag <= this.maxLag; lag++) out[lag] = this.count[lag] ? this.sum[lag] / this.count[lag] : 0;
        return out;
    }
}
