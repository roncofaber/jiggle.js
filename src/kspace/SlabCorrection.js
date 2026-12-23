import { Force } from '../force/Force.js';

const TOLERANCE = 1e-10, MAX_REACH = 0.45, STEP = 0.025;

// ln(sin(pi d) / (pi d))
const logSinc = d => { const s = Math.PI * d; return Math.abs(s) < 1e-4 ? -s * s / 6 : Math.log(Math.sin(s) / s); };

// Coefficients C_ab of logSinc(r (v - w)) = sum C_ab T_a(v) T_b(w) for v and w in [-1, 1]. The nearest singularity, one box
// away, sets how many Chebyshev polynomials the tolerance takes: about 30 where the charges fill 90% of the box.
function expansion(r) {
    const z = (1 - r) / r, n = Math.ceil(-Math.log(TOLERANCE) / Math.log(z + Math.sqrt(z * z - 1))) + 1;
    const T = (a, k) => Math.cos(Math.PI * a * (k + 0.5) / n), node = Float64Array.from({ length: n }, (_, k) => T(1, k));
    const values = new Float64Array(n * n), half = new Float64Array(n * n), C = new Float64Array(n * n);
    for (let k = 0; k < n; k++) for (let l = 0; l < n; l++) values[k * n + l] = logSinc(r * (node[k] - node[l]));
    for (const [from, to] of [[values, half], [half, C]]) {
        for (let a = 0; a < n; a++) for (let l = 0; l < n; l++) {
            let s = 0;
            for (let k = 0; k < n; k++) s += T(a, k) * from[k * n + l];
            to[l * n + a] = s * (a ? 2 : 1) / n;
        }
    }
    return { n, C };
}

// Takes the periodic images along x off an Ewald or PPPM sum, for a slab with a vacuum gap at the x boundary (the purpose of
// LAMMPS kspace_modify slab, for charges in a plane). Averaged over y, a charge of the lattice has the potential
// -(2 C / H) ln|sin(pi x / W)| and a row of charges along y alone -(2 C / H) ln|x|, so each pair gets the difference
// (2 C / H) ln(sin(pi x / W) / (pi x / W)), summed over all pairs through its Chebyshev expansion. What is left of the
// images varies along y and falls as exp(-2 pi gap / H).
export class SlabCorrection extends Force {
    constructor({ kernel }) {
        super();
        this.kernel = kernel;
        this._reach = 0;
        this._n = 0;
        this._C = null;
        this._sum = null;
        this._value = null;
        this._slope = null;
        this._v = null;
        this._q = null;
        this._f = null;
    }

    // The correction of a pair of unit charges dx apart.
    pair(dx, sim) { return 2 * this.kernel.C / sim.height * logSinc(dx / sim.width); }

    // The potential of the charges not skipped, and its derivative, as Chebyshev series over the part of the box they fill.
    _build(store, sim, skip = null) {
        const { x, charge, count } = store, W = sim.width, p = this.kernel.probe, probed = p && p.q;
        let far = 0;
        for (let i = 0; i < count; i++) {
            if (charge[i] === 0 && !skip?.[i]) continue;
            const u = Math.abs(x[i] / W - Math.floor(x[i] / W) - 0.5);
            if (u > far) far = u;
        }
        if (probed) far = Math.max(far, Math.abs(p.x / W - Math.floor(p.x / W) - 0.5));
        if (far > MAX_REACH) throw new RangeError(`SlabCorrection: the charges span ${(200 * far).toFixed(0)}% of the box width; leave a vacuum gap of at least 10% at the x boundary`);
        const reach = Math.max(STEP, Math.ceil(far / STEP - 1e-9) * STEP);
        if (reach !== this._reach) {
            ({ n: this._n, C: this._C } = expansion(reach));
            this._reach = reach;
            for (const k of ['_sum', '_value', '_slope']) this[k] = new Float64Array(this._n + 2);
        }
        const { _n: n, _C: C, _sum: sum, _value: value, _slope: slope } = this;
        sum.fill(0);
        // Four charges at a time: each recurrence waits on its last step, so four run in about the time of one.
        const v = this._places(count + 4), q = this._q;
        let m = 0;
        for (let i = 0; i < count; i++) if (charge[i] !== 0 && !skip?.[i]) { q[m] = charge[i]; v[m++] = (x[i] / W - Math.floor(x[i] / W) - 0.5) / reach; }
        if (probed) { q[m] = p.q; v[m++] = (p.x / W - Math.floor(p.x / W) - 0.5) / reach; }
        while (m % 4) { q[m] = 0; v[m++] = 0; }
        for (let i = 0; i < m; i += 4) {
            const v0 = 2 * v[i], v1 = 2 * v[i + 1], v2 = 2 * v[i + 2], v3 = 2 * v[i + 3];
            let a0 = q[i], a1 = q[i + 1], a2 = q[i + 2], a3 = q[i + 3], b0 = a0 * v0 / 2, b1 = a1 * v1 / 2, b2 = a2 * v2 / 2, b3 = a3 * v3 / 2;
            for (let k = 0; k < n; k++) {
                sum[k] += a0 + a1 + a2 + a3;
                const c0 = v0 * b0 - a0, c1 = v1 * b1 - a1, c2 = v2 * b2 - a2, c3 = v3 * b3 - a3;
                a0 = b0; b0 = c0; a1 = b1; b1 = c1; a2 = b2; b2 = c2; a3 = b3; b3 = c3;
            }
        }
        const K = 2 * this.kernel.C / sim.height;
        for (let a = 0; a < n; a++) {
            let s = 0;
            for (let b = 0; b < n; b++) s += C[a * n + b] * sum[b];
            value[a] = K * s;
        }
        slope.fill(0);
        for (let a = n - 1; a > 0; a--) slope[a - 1] = slope[a + 1] + 2 * a * value[a];
        slope[0] /= 2;
        for (let a = 0; a < n; a++) slope[a] /= reach * W;
    }

    _places(n) {
        if (!this._v || this._v.length < n) for (const k of ['_v', '_q', '_f']) this[k] = new Float64Array(n + 64);
        return this._v;
    }

    // Clenshaw's sum of a series at x.
    _at(series, x, W) {
        const v = (x / W - Math.floor(x / W) - 0.5) / this._reach, v2 = 2 * v;
        let a = 0, b = 0;
        for (let k = this._n - 1; k > 0; k--) { const c = v2 * a - b + series[k]; b = a; a = c; }
        return v * a - b + series[0];
    }

    apply(store, sim) {
        this._build(store, sim);
        const { fx, charge, count } = store, W = sim.width, p = this.kernel.probe, { _v: v, _f: f, _slope: s, _n: n } = this;
        let m = 0;
        for (let i = 0; i < count; i++) if (charge[i] !== 0) m++;
        // The build left the charges' places in v, in this order.
        for (let i = 0; i < m; i += 4) {
            const v0 = 2 * v[i], v1 = 2 * v[i + 1], v2 = 2 * v[i + 2], v3 = 2 * v[i + 3];
            let a0 = 0, a1 = 0, a2 = 0, a3 = 0, b0 = 0, b1 = 0, b2 = 0, b3 = 0;
            for (let k = n - 1; k > 0; k--) {
                const sk = s[k], c0 = v0 * a0 - b0 + sk, c1 = v1 * a1 - b1 + sk, c2 = v2 * a2 - b2 + sk, c3 = v3 * a3 - b3 + sk;
                b0 = a0; a0 = c0; b1 = a1; a1 = c1; b2 = a2; a2 = c2; b3 = a3; a3 = c3;
            }
            f[i] = v0 * a0 / 2 - b0 + s[0]; f[i + 1] = v1 * a1 / 2 - b1 + s[0]; f[i + 2] = v2 * a2 / 2 - b2 + s[0]; f[i + 3] = v3 * a3 / 2 - b3 + s[0];
        }
        m = 0;
        for (let i = 0; i < count; i++) if (charge[i] !== 0) fx[i] -= charge[i] * f[m++];
        if (p && p.q) p.fx = (p.fx ?? 0) - p.q * this._at(this._slope, p.x, W);
    }

    potentialEnergy(store, sim) {
        this._build(store, sim);
        const { x, charge, count } = store, W = sim.width, p = this.kernel.probe;
        let e = p && p.q ? p.q * this._at(this._value, p.x, W) : 0;
        for (let i = 0; i < count; i++) if (charge[i] !== 0) e += charge[i] * this._at(this._value, x[i], W);
        return 0.5 * e;
    }

    // The potential of the charges not skipped, added to out at the sites.
    addPotentialAt(store, sim, sites, out, skip) {
        this._build(store, sim, skip);
        for (let a = 0; a < sites.length; a++) out[a] += this._at(this._value, store.x[sites[a]], sim.width);
    }
}
