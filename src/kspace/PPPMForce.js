import { greens, backgroundEnergy, kCutoff, checkPeriodicBox, reciprocalPairTable } from './ewald2d.js';
import { fft2d, realFft2d } from '../utils/fft.js';
import { Force } from '../force/Force.js';

const TWO_PI = 2 * Math.PI;
const ALIASES = 2;
const MIN_MESH = 8;
const MAX_POINTS = 1 << 18;

const sinc = x => (Math.abs(x) < 1e-12 ? 1 : Math.sin(x) / x);
const MESH_STATE = ['_W', '_H', '_area', '_qScale', '_table', '_madelung', 'mx', 'my', 'hx', 'hy', 'G', 'estimatedError', '_re', '_im', '_fr', '_fi'];
const isPow2 = n => Number.isInteger(n) && n > 0 && (n & (n - 1)) === 0;
const signed = (i, n) => (i < n / 2 ? i : i - n);

// Particle-particle particle-mesh for the reciprocal part of the quasi-2D Ewald sum (Hockney and Eastwood):
// B-spline charge assignment of order P, the influence function optimal for ik-differentiation, and the
// same weights to interpolate the mesh field back, so total momentum is conserved. Accuracy is the RMS force
// error relative to the force between two unit charges 1 A apart, as LAMMPS: by default the mesh is the coarsest
// power-of-two mesh, refined along the coarser spacing, whose Hockney-Eastwood error estimate meets it.
export class PPPMForce extends Force {
    constructor({ kernel, accuracy = 1e-5, order = 5, mesh = null }) {
        super();
        if (!Number.isFinite(accuracy) || accuracy <= 0 || accuracy >= 1) throw new RangeError('accuracy must be in (0, 1)');
        if (!Number.isInteger(order) || order < 2 || order > 7) throw new RangeError('order must be an integer from 2 to 7');
        if (mesh !== null && !(Array.isArray(mesh) && mesh.length === 2 && mesh.every(isPow2))) throw new RangeError('mesh must be [mx, my], two powers of two, or null');
        this.kernel = kernel;
        this.accuracy = accuracy;
        this.order = order;
        this.mesh = mesh;
        this._W = NaN;
        this._H = NaN;
        this._table = null;
        this._aside = null;
    }

    // The mesh is chosen for the box and the charges present (as LAMMPS does at init), and again when the charges have
    // grown until its error estimate no longer meets the accuracy; it is never coarsened in between.
    setup(sim, store = null) {
        const sameBox = sim.width === this._W && sim.height === this._H;
        if (sameBox && (this.mesh || !store)) return;
        let q2 = 0, nq = 0;
        if (store) { const { charge, count } = store; for (let i = 0; i < count; i++) { const q = charge[i]; if (q !== 0) { q2 += q * q; nq++; } } }
        const qScale = nq ? q2 / Math.sqrt(nq) : 1;
        if (sameBox && (!nq || this.estimatedError / this._qScale * qScale <= this.accuracy)) return;
        checkPeriodicBox(sim, this.kernel.rc);
        const tx = sim.topology?._tx;
        if (tx && !this._aside) this._aside = { tx: sim.topology._txCount, state: MESH_STATE.map(k => this[k]) };
        try {
            this._choose(sim, qScale);
        } catch (e) {
            this._W = NaN;
            throw e;
        }
    }

    // A mesh chosen inside a transaction goes with its rollback, so the steps after it are as if it had never begun.
    _transactionClosed(id, rolledBack) {
        const a = this._aside;
        if (!a || a.tx !== id) return;
        if (rolledBack) MESH_STATE.forEach((k, n) => { this[k] = a.state[n]; });
        this._aside = null;
    }

    _choose(sim, qScale) {
        this._qScale = qScale;
        const W = sim.width, H = sim.height;
        this._W = W; this._H = H; this._area = W * H;
        this._table = null;
        this._madelung = null;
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
        this._fr = new Float64Array(N); this._fi = new Float64Array(N);
    }

    // Optimal influence function G(k) and the RMS force error estimate: sqrt(Q) per unit charge pair times sum q^2 / sqrt(N).
    _influence(mx, my) {
        const W = this._W, H = this._H, A = this._area, { alpha, C } = this.kernel, P = this.order;
        const hx = W / mx, hy = H / my, G = new Float64Array(mx * my);
        // Squared assignment weights of the aliases, per axis.
        const weights = (n, L, h) => Float64Array.from({ length: n * (2 * ALIASES + 1) }, (_, k) => {
            const i = Math.floor(k / (2 * ALIASES + 1)), a = k % (2 * ALIASES + 1) - ALIASES;
            return sinc((TWO_PI * signed(i, n) / L + TWO_PI * a / h) * h / 2) ** (2 * P);
        });
        const wx = weights(mx, W, hx), wy = weights(my, H, hy);
        let Q = 0;
        for (let i = 0; i < mx; i++) {
            const si = signed(i, mx), kx = TWO_PI * si / W;
            for (let j = 0; j < my; j++) {
                const sj = signed(j, my), ky = TWO_PI * sj / H, k2 = kx * kx + ky * ky;
                if (k2 === 0) continue;
                let sumU2 = 0, num = 0, ref = 0;
                for (let a = -ALIASES; a <= ALIASES; a++) {
                    const kxm = kx + TWO_PI * a / hx, ux2 = wx[(2 * ALIASES + 1) * i + a + ALIASES];
                    for (let b = -ALIASES; b <= ALIASES; b++) {
                        const kym = ky + TWO_PI * b / hy, u2 = ux2 * wy[(2 * ALIASES + 1) * j + b + ALIASES], g = greens(kxm, kym, alpha, C, A);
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

    // Cardinal B-spline weights M_P(f + j), j = 0..P-1, written at w[o..], raised from order 2 by the Cox-de Boor recurrence.
    _weights(f, w, o) {
        const P = this.order;
        w[o] = f; w[o + 1] = 1 - f;
        for (let k = 2; k < P; k++) {
            w[o + k] = 0;
            for (let j = k; j >= 0; j--) w[o + j] = ((f + j) * w[o + j] + (k + 1 - f - j) * (j > 0 ? w[o + j - 1] : 0)) / k;
        }
    }

    // Stencil of charge slot n at (px, py): its P mesh rows (as offsets) and columns and their weights.
    _place(n, px, py) {
        const { mx, my, hx, hy, order: P } = this, o = n * P;
        const u = px / hx, v = py / hy, gu = Math.floor(u), gv = Math.floor(v);
        this._weights(u - gu, this._wx, o);
        this._weights(v - gv, this._wy, o);
        for (let a = 0; a < P; a++) {
            let gx = (gu - a) % mx; if (gx < 0) gx += mx;
            let gy = (gv - a) % my; if (gy < 0) gy += my;
            this._gx[o + a] = gx * my;
            this._gy[o + a] = gy;
        }
    }

    // Stencils of the charged particles not skipped, then the probe (index -1), once per pass; returns their number.
    _prepare(store, skip = null) {
        const { x, y, charge, count } = store, P = this.order, cap = count + 1;
        if (!this._q || this._q.length < cap) {
            this._idx = new Int32Array(cap); this._q = new Float64Array(cap);
            this._gx = new Int32Array(cap * P); this._gy = new Int32Array(cap * P);
            this._wx = new Float64Array(cap * P); this._wy = new Float64Array(cap * P);
        }
        let n = 0;
        for (let i = 0; i < count; i++) {
            if (charge[i] === 0 || (skip && skip[i])) continue;
            this._idx[n] = i; this._q[n] = charge[i]; this._place(n++, x[i], y[i]);
        }
        const p = this.kernel.probe;
        if (p && p.q) { this._idx[n] = -1; this._q[n] = p.q; this._place(n++, p.x, p.y); }
        return n;
    }

    // Mesh charge of the n prepared charges, transformed in place; returns their total charge.
    _spread(n) {
        const re = this._re.fill(0), im = this._im, P = this.order;
        const { _gx: gx, _gy: gy, _wx: wx, _wy: wy, _q: qs } = this;
        let Q = 0;
        for (let c = 0; c < n; c++) {
            const q = qs[c], o = c * P;
            Q += q;
            for (let a = 0; a < P; a++) {
                const row = gx[o + a], qa = q * wx[o + a];
                for (let b = 0; b < P; b++) re[row + gy[o + b]] += qa * wy[o + b];
            }
        }
        realFft2d(re, im, this.mx, this.my);
        return Q;
    }

    apply(store, sim) {
        this.setup(sim, store);
        const n = this._prepare(store);
        this._spread(n);
        const { mx, my, G, _re: re, _im: im, _fr: fr, _fi: fi, _W: W, _H: H } = this, N = mx * my, P = this.order;
        // E(k) = -i k G rho(k); both field components are real, so Ex + i Ey goes through one inverse transform.
        for (let i = 0; i < mx; i++) {
            const kx = TWO_PI * signed(i, mx) / W;
            for (let j = 0; j < my; j++) {
                const k = i * my + j, ky = TWO_PI * signed(j, my) / H, g = G[k] * N;
                fr[k] = g * (kx * im[k] + ky * re[k]);
                fi[k] = g * (ky * im[k] - kx * re[k]);
            }
        }
        fft2d(fr, fi, mx, my, true);
        const { fx, fy } = store, { _gx: gx, _gy: gy, _wx: wx, _wy: wy, _q: qs, _idx: idx } = this, p = this.kernel.probe;
        for (let c = 0; c < n; c++) {
            const o = c * P;
            let ex = 0, ey = 0;
            for (let a = 0; a < P; a++) {
                const row = gx[o + a], wa = wx[o + a];
                for (let b = 0; b < P; b++) {
                    const k = row + gy[o + b], w = wa * wy[o + b];
                    ex += w * fr[k]; ey += w * fi[k];
                }
            }
            const q = qs[c], i = idx[c];
            if (i >= 0) { fx[i] += q * ex; fy[i] += q * ey; }
            else { p.fx = (p.fx ?? 0) + q * ex; p.fy = (p.fy ?? 0) + q * ey; }
        }
    }

    potentialEnergy(store, sim) {
        this.setup(sim, store);
        const Q = this._spread(this._prepare(store)), { G, _re: re, _im: im } = this;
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
        const Q = this._spread(this._prepare(store, skip)), { mx, my, G, _re: re, _im: im } = this, N = mx * my, P = this.order;
        for (let k = 0; k < N; k++) { const g = G[k] * N; re[k] *= g; im[k] *= g; }
        fft2d(re, im, mx, my, true);
        const { alpha, C } = this.kernel, bg = -2 * C * Math.sqrt(Math.PI) * Q / (this._area * alpha);
        const { x, y } = store, { _gx: gx, _gy: gy, _wx: wx, _wy: wy } = this;
        for (let a = 0; a < sites.length; a++) {
            this._place(0, x[sites[a]], y[sites[a]]);
            let v = 0;
            for (let i = 0; i < P; i++) for (let j = 0; j < P; j++) v += wx[i] * wy[j] * re[gx[i] + gy[j]];
            out[a] = v + bg;
        }
    }

    _pairTable() {
        this._table ??= reciprocalPairTable({ alpha: this.kernel.alpha, width: this._W, height: this._H, coupling: this.kernel.C });
        return this._table;
    }

    // Reciprocal pair potential (exact, from a table); setup(sim) must have run.
    pairPotential(dx, dy) { return this._pairTable().at(dx, dy); }

    // Reciprocal pair potential at zero separation, by direct k-sum, less 2 C alpha / sqrt(pi); setup(sim) must have run.
    get madelung() {
        if (this._madelung === null) {
            const { alpha, C } = this.kernel, W = this._W, H = this._H, kmax = kCutoff(alpha, 1e-14);
            const mmax = Math.floor(kmax * W / TWO_PI), nmax = Math.floor(kmax * H / TWO_PI);
            let v = 0;
            for (let m = -mmax; m <= mmax; m++) {
                for (let n = -nmax; n <= nmax; n++) {
                    const kx = TWO_PI * m / W, ky = TWO_PI * n / H;
                    if ((m || n) && kx * kx + ky * ky <= kmax * kmax) v += greens(kx, ky, alpha, C, this._area);
                }
            }
            this._madelung = v - 2 * C * alpha / Math.sqrt(Math.PI);
        }
        return this._madelung;
    }
}
