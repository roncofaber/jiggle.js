import { greens, backgroundEnergy, checkPeriodicBox, reciprocalPairTable } from './ewald2d.js';
import { fft2d } from '../utils/fft.js';

const TWO_PI = 2 * Math.PI;
const ALIASES = 2;
const MIN_MESH = 8;
const MAX_POINTS = 1 << 18;

const sinc = x => (Math.abs(x) < 1e-12 ? 1 : Math.sin(x) / x);
const signed = (i, n) => (i < n / 2 ? i : i - n);

// Particle-particle particle-mesh for the reciprocal part of the quasi-2D Ewald sum (Hockney and Eastwood):
// B-spline charge assignment of order P, the influence function optimal for ik-differentiation, and the
// same weights to interpolate the mesh field back, so total momentum is conserved. Accuracy is the RMS force
// error relative to the force between two unit charges 1 A apart, as LAMMPS: by default the mesh is the coarsest
// power-of-two mesh, refined along the coarser spacing, whose Hockney-Eastwood error estimate meets it.
export class PPPMForce {
    constructor({ kernel, accuracy = 1e-5, order = 5, mesh = null }) {
        if (!Number.isFinite(accuracy) || accuracy <= 0 || accuracy >= 1) throw new RangeError('accuracy must be in (0, 1)');
        if (!Number.isInteger(order) || order < 2 || order > 7) throw new RangeError('order must be an integer from 2 to 7');
        if (mesh !== null && !(Array.isArray(mesh) && mesh.length === 2)) throw new RangeError('mesh must be [mx, my] or null');
        this.kernel = kernel;
        this.accuracy = accuracy;
        this.order = order;
        this.mesh = mesh;
        this._W = NaN;
        this._H = NaN;
        this._table = null;
    }

    // The mesh is chosen once per box from the charges present then (as LAMMPS does at init).
    setup(sim, store = null) {
        if (sim.width === this._W && sim.height === this._H) return;
        let q2 = 0, nq = 0;
        if (store) for (let i = 0; i < store.count; i++) if (store.charge[i] !== 0) { q2 += store.charge[i] ** 2; nq++; }
        this._qScale = nq ? q2 / Math.sqrt(nq) : 1;
        checkPeriodicBox(sim, this.kernel.rc);
        const W = sim.width, H = sim.height;
        this._W = W; this._H = H; this._area = W * H;
        this._table = null;
        let mx, my;
        if (this.mesh) {
            [mx, my] = this.mesh;
            this._influence(mx, my);
        } else {
            mx = MIN_MESH; my = MIN_MESH;
            for (;;) {
                this._influence(mx, my);
                if (this.estimatedError <= this.accuracy) break;
                if (mx * my >= MAX_POINTS) {
                    throw new RangeError(`no PPPM mesh up to ${MAX_POINTS} points meets accuracy ${this.accuracy} `
                        + `(estimate ${this.estimatedError.toExponential(1)}); raise the cutoff or the order, or pass mesh`);
                }
                if (W / mx >= H / my) mx *= 2; else my *= 2;
            }
        }
        const N = mx * my;
        this._re = new Float64Array(N); this._im = new Float64Array(N);
        this._ex = new Float64Array(N); this._exi = new Float64Array(N);
        this._ey = new Float64Array(N); this._eyi = new Float64Array(N);
        this._wx = new Float64Array(this.order); this._wy = new Float64Array(this.order);
    }

    // Optimal influence function G(k) and the RMS force error estimate: sqrt(Q) per unit charge pair times sum q^2 / sqrt(N).
    _influence(mx, my) {
        const W = this._W, H = this._H, A = this._area, { alpha, C } = this.kernel, P = this.order;
        const hx = W / mx, hy = H / my, G = new Float64Array(mx * my);
        let Q = 0;
        for (let i = 0; i < mx; i++) {
            const si = signed(i, mx), kx = TWO_PI * si / W;
            for (let j = 0; j < my; j++) {
                const sj = signed(j, my), ky = TWO_PI * sj / H, k2 = kx * kx + ky * ky;
                if (k2 === 0) continue;
                let sumU2 = 0, num = 0, ref = 0;
                for (let a = -ALIASES; a <= ALIASES; a++) {
                    const kxm = kx + TWO_PI * a / hx, ux = sinc(kxm * hx / 2) ** P;
                    for (let b = -ALIASES; b <= ALIASES; b++) {
                        const kym = ky + TWO_PI * b / hy, u2 = (ux * sinc(kym * hy / 2) ** P) ** 2, g = greens(kxm, kym, alpha, C, A);
                        sumU2 += u2;
                        num += u2 * (kx * kxm + ky * kym) * g;
                        ref += (kxm * kxm + kym * kym) * g * g;
                    }
                }
                const nyquist = 2 * si === -mx || 2 * sj === -my;
                const Gk = nyquist ? 0 : num / (k2 * sumU2 * sumU2);
                G[i * my + j] = Gk;
                Q += ref - (nyquist ? 0 : num * num / (k2 * sumU2 * sumU2));
            }
        }
        this.mx = mx; this.my = my; this.hx = hx; this.hy = hy;
        this.G = G;
        this.estimatedError = Math.sqrt(Math.max(0, Q)) * this._qScale / C;
    }

    // Cardinal B-spline weights M_P(f + j), j = 0..P-1, raised from order 2 by the Cox-de Boor recurrence.
    _weights(u, w) {
        const P = this.order, f = u - Math.floor(u);
        w[0] = f; w[1] = 1 - f;
        for (let k = 2; k < P; k++) {
            w[k] = 0;
            for (let j = k; j >= 0; j--) w[j] = ((f + j) * w[j] + (k + 1 - f - j) * (j > 0 ? w[j - 1] : 0)) / k;
        }
    }

    // Visits the P x P mesh points of a charge at (x, y): cb(index, weight).
    _stencil(x, y, cb) {
        const { mx, my, hx, hy, order: P, _wx: wx, _wy: wy } = this;
        const u = x / hx, v = y / hy, gu = Math.floor(u), gv = Math.floor(v);
        this._weights(u, wx); this._weights(v, wy);
        for (let a = 0; a < P; a++) {
            let gx = (gu - a) % mx; if (gx < 0) gx += mx;
            for (let b = 0; b < P; b++) {
                let gy = (gv - b) % my; if (gy < 0) gy += my;
                cb(gx * my + gy, wx[a] * wy[b]);
            }
        }
    }

    // Mesh charge of the charged particles not skipped, plus the probe, transformed in place; returns their total charge.
    _spread(store, skip = null) {
        const re = this._re.fill(0), im = this._im.fill(0);
        const { x, y, charge, count } = store;
        let Q = 0;
        const add = (px, py, q) => { Q += q; this._stencil(px, py, (k, w) => { re[k] += q * w; }); };
        for (let i = 0; i < count; i++) if (charge[i] !== 0 && !(skip && skip[i])) add(x[i], y[i], charge[i]);
        const p = this.kernel.probe;
        if (p && p.q) add(p.x, p.y, p.q);
        fft2d(re, im, this.mx, this.my);
        return Q;
    }

    _interpolate(px, py, grid) {
        let v = 0;
        this._stencil(px, py, (k, w) => { v += w * grid[k]; });
        return v;
    }

    apply(store, sim) {
        this.setup(sim, store);
        this._spread(store);
        const { mx, my, G, _re: re, _im: im, _ex: ex, _exi: exi, _ey: ey, _eyi: eyi, _W: W, _H: H } = this, N = mx * my;
        for (let i = 0; i < mx; i++) {
            const kx = TWO_PI * signed(i, mx) / W;
            for (let j = 0; j < my; j++) {
                const k = i * my + j, ky = TWO_PI * signed(j, my) / H, g = G[k] * N;
                // E(k) = -i k G rho(k)
                ex[k] = kx * g * im[k]; exi[k] = -kx * g * re[k];
                ey[k] = ky * g * im[k]; eyi[k] = -ky * g * re[k];
            }
        }
        fft2d(ex, exi, mx, my, true);
        fft2d(ey, eyi, mx, my, true);
        const { x, y, charge, count, fx, fy } = store;
        for (let i = 0; i < count; i++) {
            const q = charge[i];
            if (q === 0) continue;
            fx[i] += q * this._interpolate(x[i], y[i], ex);
            fy[i] += q * this._interpolate(x[i], y[i], ey);
        }
        const p = this.kernel.probe;
        if (p && p.q) {
            p.fx = (p.fx ?? 0) + p.q * this._interpolate(p.x, p.y, ex);
            p.fy = (p.fy ?? 0) + p.q * this._interpolate(p.x, p.y, ey);
        }
    }

    potentialEnergy(store, sim) {
        this.setup(sim, store);
        const Q = this._spread(store), { G, _re: re, _im: im } = this;
        let reciprocal = 0;
        for (let k = 0; k < G.length; k++) reciprocal += G[k] * (re[k] * re[k] + im[k] * im[k]);
        reciprocal *= 0.5;
        const { charge, count } = store;
        let q2 = 0;
        for (let i = 0; i < count; i++) q2 += charge[i] * charge[i];
        const p = this.kernel.probe;
        if (p && p.q) q2 += p.q * p.q;
        const { alpha, C, selfCoefficient } = this.kernel;
        return { reciprocal, self: selfCoefficient * q2, background: backgroundEnergy(Q, alpha, C, this._area) };
    }

    potentialAt(store, sim, sites, out, skip) {
        this.setup(sim, store);
        const Q = this._spread(store, skip), { mx, my, G, _re: re, _im: im } = this, N = mx * my;
        for (let k = 0; k < N; k++) { const g = G[k] * N; re[k] *= g; im[k] *= g; }
        fft2d(re, im, mx, my, true);
        const { alpha, C } = this.kernel, bg = -2 * C * Math.sqrt(Math.PI) * Q / (this._area * alpha);
        const { x, y } = store;
        for (let a = 0; a < sites.length; a++) out[a] = this._interpolate(x[sites[a]], y[sites[a]], re) + bg;
    }

    _pairTable() {
        this._table ??= reciprocalPairTable({ alpha: this.kernel.alpha, width: this._W, height: this._H, coupling: this.kernel.C });
        return this._table;
    }

    // Reciprocal pair potential (exact, from a table); setup(sim) must have run.
    pairPotential(dx, dy) { return this._pairTable().at(dx, dy); }

    get madelung() { return this.pairPotential(0, 0) - 2 * this.kernel.C * this.kernel.alpha / Math.sqrt(Math.PI); }
}
