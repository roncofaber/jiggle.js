import { greens, backgroundEnergy, kCutoff, checkPeriodicBox } from './ewald2d.js';
import { Force } from '../force/Force.js';

const TWO_PI = 2 * Math.PI;

// Reciprocal, self and background terms of the quasi-2D Ewald sum by direct summation over k-vectors, the
// reference solver (cost N times the number of k-vectors). The real-space part is a pair force with the same
// EwaldKernel. kernel.probe ({ x, y, q }), if set, is a charge outside the store; its force is added to probe.fx, probe.fy.
export class EwaldForce extends Force {
    constructor({ kernel, accuracy = kernel.accuracy ?? 1e-5 }) {
        super();
        if (!Number.isFinite(accuracy) || accuracy <= 0 || accuracy >= 1) throw new RangeError('accuracy must be in (0, 1)');
        this.kernel = kernel;
        this.accuracy = accuracy;
        this._W = NaN;
        this._H = NaN;
        this.madelung = 0;
    }

    setup(sim) {
        if (sim.width === this._W && sim.height === this._H) return;
        checkPeriodicBox(sim, this.kernel.rc);
        const W = sim.width, H = sim.height, { alpha, C } = this.kernel, A = W * H;
        const kmax = kCutoff(alpha, this.accuracy);
        const mmax = Math.floor(kmax * W / TWO_PI), nmax = Math.floor(kmax * H / TWO_PI);
        const km = [], kn = [], kx = [], ky = [], g = [];
        for (let m = 0; m <= mmax; m++) {
            for (let n = m === 0 ? 1 : -nmax; n <= nmax; n++) {
                const x = TWO_PI * m / W, y = TWO_PI * n / H;
                if (x * x + y * y > kmax * kmax) continue;
                km.push(m); kn.push(n); kx.push(x); ky.push(y); g.push(greens(x, y, alpha, C, A));
            }
        }
        this.nk = g.length;
        this.km = Int32Array.from(km);
        this.kn = Int32Array.from(kn);
        this.kx = Float64Array.from(kx);
        this.ky = Float64Array.from(ky);
        this.g = Float64Array.from(g);
        this.mmax = mmax;
        this.nmax = nmax;
        this.Sr = new Float64Array(this.nk);
        this.Si = new Float64Array(this.nk);
        this._exr = new Float64Array(mmax + 1);
        this._exi = new Float64Array(mmax + 1);
        this._eyr = new Float64Array(2 * nmax + 1);
        this._eyi = new Float64Array(2 * nmax + 1);
        this._W = W;
        this._H = H;
        this._area = A;
        this.madelung = this.pairPotential(0, 0) - 2 * C * alpha / Math.sqrt(Math.PI);
    }

    _phases(x, y) {
        const { mmax, nmax, _exr: xr, _exi: xi, _eyr: yr, _eyi: yi } = this;
        const ax = TWO_PI * x / this._W, ay = TWO_PI * y / this._H;
        const c1 = Math.cos(ax), s1 = Math.sin(ax);
        xr[0] = 1; xi[0] = 0;
        for (let m = 1; m <= mmax; m++) { xr[m] = xr[m - 1] * c1 - xi[m - 1] * s1; xi[m] = xr[m - 1] * s1 + xi[m - 1] * c1; }
        const c2 = Math.cos(ay), s2 = Math.sin(ay);
        yr[nmax] = 1; yi[nmax] = 0;
        for (let n = 1; n <= nmax; n++) {
            const r = yr[nmax + n - 1] * c2 - yi[nmax + n - 1] * s2, i = yr[nmax + n - 1] * s2 + yi[nmax + n - 1] * c2;
            yr[nmax + n] = r; yi[nmax + n] = i;
            yr[nmax - n] = r; yi[nmax - n] = -i;
        }
    }

    // S(k) over charged particles not skipped, plus the probe; returns their total charge.
    _structure(store, skip = null) {
        const { nk, km, kn, nmax, Sr, Si, _exr: xr, _exi: xi, _eyr: yr, _eyi: yi } = this;
        Sr.fill(0); Si.fill(0);
        const { x, y, charge, count } = store;
        let Q = 0;
        const add = (px, py, q) => {
            this._phases(px, py);
            Q += q;
            for (let k = 0; k < nk; k++) {
                const m = km[k], n = kn[k] + nmax;
                Sr[k] += q * (xr[m] * yr[n] - xi[m] * yi[n]);
                Si[k] += q * (xr[m] * yi[n] + xi[m] * yr[n]);
            }
        };
        for (let i = 0; i < count; i++) if (charge[i] !== 0 && !(skip && skip[i])) add(x[i], y[i], charge[i]);
        const p = this.kernel.probe;
        if (p && p.q) add(p.x, p.y, p.q);
        return Q;
    }

    // Force on a charge q at (px, py) from the current S(k), written to out[0], out[1].
    _force(px, py, q, out) {
        const { nk, km, kn, nmax, kx, ky, g, Sr, Si, _exr: xr, _exi: xi, _eyr: yr, _eyi: yi } = this;
        this._phases(px, py);
        let fx = 0, fy = 0;
        for (let k = 0; k < nk; k++) {
            const m = km[k], n = kn[k] + nmax;
            const c = xr[m] * yr[n] - xi[m] * yi[n], s = xr[m] * yi[n] + xi[m] * yr[n];
            const f = 2 * g[k] * q * (Sr[k] * s - Si[k] * c);
            fx += f * kx[k]; fy += f * ky[k];
        }
        out[0] = fx; out[1] = fy;
    }

    apply(store, sim) {
        this.setup(sim);
        this._structure(store);
        const { x, y, charge, count, fx, fy } = store, f = [0, 0];
        for (let i = 0; i < count; i++) {
            if (charge[i] === 0) continue;
            this._force(x[i], y[i], charge[i], f);
            fx[i] += f[0]; fy[i] += f[1];
        }
        const p = this.kernel.probe;
        if (p && p.q) {
            this._force(p.x, p.y, p.q, f);
            p.fx = (p.fx ?? 0) + f[0];
            p.fy = (p.fy ?? 0) + f[1];
        }
    }

    potentialEnergy(store, sim) {
        this.setup(sim);
        const Q = this._structure(store);
        let reciprocal = 0, q2 = 0;
        for (let k = 0; k < this.nk; k++) reciprocal += this.g[k] * (this.Sr[k] ** 2 + this.Si[k] ** 2);
        const { charge, count } = store;
        for (let i = 0; i < count; i++) q2 += charge[i] * charge[i];
        const p = this.kernel.probe;
        if (p && p.q) q2 += p.q * p.q;
        const { alpha, C, selfCoefficient } = this.kernel;
        return { reciprocal, self: selfCoefficient * q2, background: backgroundEnergy(Q, alpha, C, this._area) };
    }

    // Reciprocal and background potential at each site from the charges not skipped (and the probe): the
    // derivative of those energy terms with respect to the site's charge, excluding its own.
    potentialAt(store, sim, sites, out, skip) {
        this.setup(sim);
        const Q = this._structure(store, skip);
        const { nk, km, kn, nmax, g, Sr, Si, _exr: xr, _exi: xi, _eyr: yr, _eyi: yi } = this;
        const { alpha, C } = this.kernel, bg = -2 * C * Math.sqrt(Math.PI) * Q / (this._area * alpha);
        const { x, y } = store;
        for (let a = 0; a < sites.length; a++) {
            this._phases(x[sites[a]], y[sites[a]]);
            let v = 0;
            for (let k = 0; k < nk; k++) {
                const m = km[k], n = kn[k] + nmax;
                v += g[k] * ((xr[m] * yr[n] - xi[m] * yi[n]) * Sr[k] + (xr[m] * yi[n] + xi[m] * yr[n]) * Si[k]);
            }
            out[a] = 2 * v + bg;
        }
    }

    // Reciprocal pair potential sum_{k != 0} greens(k) cos(k.d); setup(sim) must have run.
    pairPotential(dx, dy) {
        let v = 0;
        for (let k = 0; k < this.nk; k++) v += this.g[k] * Math.cos(this.kx[k] * dx + this.ky[k] * dy);
        return 2 * v;
    }
}
