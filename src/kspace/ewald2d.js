// Shared pieces of the quasi-2D Ewald sum: charges in the plane, 3D 1/r interaction, periodic in x and y.
// The 2D Fourier transform of erf(a r)/r is (2 pi/k) erfc(k/2a), so the reciprocal energy is
// (1/2) sum_{k != 0} greens(k) |S(k)|^2 with S(k) = sum_j q_j exp(i k.r_j).
import { erfc } from '../pair/DSFKernel.js';
import { fft2d, nextPow2 } from '../utils/fft.js';

export function greens(kx, ky, alpha, C, area) {
    const k = Math.hypot(kx, ky);
    if (k === 0) return 0;
    return C / area * 2 * Math.PI / k * erfc(k / (2 * alpha));
}

// The k = 0 term regularized for a net charge Q: the limit of (2 pi/k)(erfc(k/2a) - 1) is -2 sqrt(pi)/a.
export function backgroundEnergy(Q, alpha, C, area) {
    return -C * Math.sqrt(Math.PI) * Q * Q / (area * alpha);
}

// Largest |k| kept: greens(k) falls as exp(-(k/2a)^2).
export function kCutoff(alpha, accuracy) {
    return 2 * alpha * Math.sqrt(-Math.log(accuracy));
}

export function checkPeriodicBox(sim, rc) {
    const bc = sim.boundary;
    if (!(bc?.periodicX && bc?.periodicY)) throw new RangeError('long-range Coulomb needs a boundary periodic in x and y');
    if (!(rc < sim.width / 2 && rc < sim.height / 2)) throw new RangeError('the real-space cutoff must be below half the box width and height');
}

const signed = (i, n) => (i < n / 2 ? i : i - n);

// Reciprocal pair potential psi(dx, dy) = sum_{k != 0} greens(k) cos(k.r) on a grid from one inverse FFT per
// derivative, read by bicubic Hermite interpolation with the exact (spectral) derivatives at the nodes.
export function reciprocalPairTable({ alpha, width, height, coupling, spacing = 0.25 }) {
    const nx = nextPow2(Math.ceil(width / spacing)), ny = nextPow2(Math.ceil(height / spacing));
    const area = width * height, N = nx * ny;
    const grids = [];
    for (const deriv of ['f', 'x', 'y', 'xy']) {
        const re = new Float64Array(N), im = new Float64Array(N);
        for (let i = 0; i < nx; i++) {
            const kx = 2 * Math.PI * signed(i, nx) / width;
            for (let j = 0; j < ny; j++) {
                const ky = 2 * Math.PI * signed(j, ny) / height, g = greens(kx, ky, alpha, coupling, area) * N;
                if (deriv === 'f') re[i * ny + j] = g;
                else if (deriv === 'x') im[i * ny + j] = kx * g;
                else if (deriv === 'y') im[i * ny + j] = ky * g;
                else re[i * ny + j] = -kx * ky * g;
            }
        }
        fft2d(re, im, nx, ny, true);
        grids.push(re);
    }
    const [F, Fx, Fy, Fxy] = grids, hx = width / nx, hy = height / ny;
    const h0 = t => (2 * t - 3) * t * t + 1, h1 = t => ((t - 2) * t + 1) * t, h2 = t => (3 - 2 * t) * t * t, h3 = t => (t - 1) * t * t;
    return {
        nx, ny,
        at(dx, dy) {
            let u = dx / hx, v = dy / hy;
            u -= nx * Math.floor(u / nx); v -= ny * Math.floor(v / ny);
            let i0 = Math.floor(u), j0 = Math.floor(v);
            const t = u - i0, s = v - j0;
            if (i0 >= nx) i0 -= nx;
            if (j0 >= ny) j0 -= ny;
            const i1 = i0 + 1 === nx ? 0 : i0 + 1, j1 = j0 + 1 === ny ? 0 : j0 + 1;
            const a = [h0(t), h2(t)], da = [h1(t) * hx, h3(t) * hx], b = [h0(s), h2(s)], db = [h1(s) * hy, h3(s) * hy];
            const I = [i0, i1], J = [j0, j1];
            let sum = 0;
            for (let p = 0; p < 2; p++) for (let q = 0; q < 2; q++) {
                const k = I[p] * ny + J[q];
                sum += a[p] * b[q] * F[k] + da[p] * b[q] * Fx[k] + a[p] * db[q] * Fy[k] + da[p] * db[q] * Fxy[k];
            }
            return sum;
        },
    };
}
