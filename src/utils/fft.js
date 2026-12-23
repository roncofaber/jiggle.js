const isPow2 = n => Number.isInteger(n) && n > 0 && (n & (n - 1)) === 0;

// Bit-reversal pairs to swap and the factors exp(-2 pi i k / n), kept per size.
const plans = new Map();
function planOf(n) {
    let p = plans.get(n);
    if (p) return p;
    const swaps = [], cos = new Float64Array(n), sin = new Float64Array(n);
    for (let i = 1, j = 0; i < n; i++) {
        let bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) swaps.push(i, j);
    }
    for (let k = 0; k < n; k++) { cos[k] = Math.cos(2 * Math.PI * k / n); sin[k] = -Math.sin(2 * Math.PI * k / n); }
    p = { swaps: Int32Array.from(swaps), cos, sin, odd: (31 - Math.clz32(n)) % 2 === 1 };
    plans.set(n, p);
    return p;
}

// Forward transform of n points starting at o: radix-4 stages, after one radix-2 stage when log2 n is odd.
function fftRow(re, im, n, o) {
    const { swaps, cos, sin, odd } = planOf(n);
    for (let s = 0; s < swaps.length; s += 2) {
        const a = o + swaps[s], b = o + swaps[s + 1];
        let t = re[a]; re[a] = re[b]; re[b] = t;
        t = im[a]; im[a] = im[b]; im[b] = t;
    }
    if (odd) {
        for (let a = o; a < o + n; a += 2) {
            const r = re[a + 1], i = im[a + 1];
            re[a + 1] = re[a] - r; im[a + 1] = im[a] - i;
            re[a] += r; im[a] += i;
        }
    }
    for (let q = odd ? 2 : 1; q < n; q *= 4) {
        const step = n / (4 * q);
        for (let k = 0; k < q; k++) {
            const t = k * step, c1 = cos[t], s1 = sin[t], c2 = cos[2 * t], s2 = sin[2 * t], c3 = cos[3 * t], s3 = sin[3 * t];
            for (let a = o + k; a < o + n; a += 4 * q) {
                const b = a + q, c = b + q, d = c + q;
                const br = re[b] * c2 - im[b] * s2, bi = re[b] * s2 + im[b] * c2;
                const cr = re[c] * c1 - im[c] * s1, ci = re[c] * s1 + im[c] * c1;
                const dr = re[d] * c3 - im[d] * s3, di = re[d] * s3 + im[d] * c3;
                const ar = re[a] + br, ai = im[a] + bi, er = re[a] - br, ei = im[a] - bi;
                const gr = cr + dr, gi = ci + di, hr = cr - dr, hi = ci - di;
                re[a] = ar + gr; im[a] = ai + gi; re[c] = ar - gr; im[c] = ai - gi;
                re[b] = er + hi; im[b] = ei - hr; re[d] = er - hi; im[d] = ei + hr;
            }
        }
    }
}

// The same along x for columns 0 to m - 1 of rows of length ny, all columns of a butterfly at a time, so that memory is
// read in order.
function fftColumns(re, im, nx, ny, m) {
    const { swaps, cos, sin, odd } = planOf(nx);
    for (let s = 0; s < swaps.length; s += 2) {
        for (let a = swaps[s] * ny, b = swaps[s + 1] * ny, end = a + m; a < end; a++, b++) {
            let t = re[a]; re[a] = re[b]; re[b] = t;
            t = im[a]; im[a] = im[b]; im[b] = t;
        }
    }
    if (odd) {
        for (let i = 0; i < nx; i += 2) {
            for (let a = i * ny, b = a + ny, end = a + m; a < end; a++, b++) {
                const r = re[b], v = im[b];
                re[b] = re[a] - r; im[b] = im[a] - v;
                re[a] += r; im[a] += v;
            }
        }
    }
    for (let q = odd ? 2 : 1; q < nx; q *= 4) {
        const step = nx / (4 * q), gap = q * ny;
        for (let k = 0; k < q; k++) {
            const t = k * step, c1 = cos[t], s1 = sin[t], c2 = cos[2 * t], s2 = sin[2 * t], c3 = cos[3 * t], s3 = sin[3 * t];
            for (let i = k; i < nx; i += 4 * q) {
                for (let a = i * ny, b = a + gap, c = b + gap, d = c + gap, end = a + m; a < end; a++, b++, c++, d++) {
                    const br = re[b] * c2 - im[b] * s2, bi = re[b] * s2 + im[b] * c2;
                    const cr = re[c] * c1 - im[c] * s1, ci = re[c] * s1 + im[c] * c1;
                    const dr = re[d] * c3 - im[d] * s3, di = re[d] * s3 + im[d] * c3;
                    const ar = re[a] + br, ai = im[a] + bi, er = re[a] - br, ei = im[a] - bi;
                    const gr = cr + dr, gi = ci + di, hr = cr - dr, hi = ci - di;
                    re[a] = ar + gr; im[a] = ai + gi; re[c] = ar - gr; im[c] = ai - gi;
                    re[b] = er + hi; im[b] = ei - hr; re[d] = er - hi; im[d] = ei + hr;
                }
            }
        }
    }
}

// 2D FFT in place on row-major [ix * ny + iy] arrays; forward uses exp(-i k.r), inverse exp(+i k.r) scaled by 1 / (nx ny).
export function fft2d(re, im, nx, ny, inverse = false) {
    if (!isPow2(nx) || !isPow2(ny)) throw new RangeError('FFT sizes must be powers of two');
    // The inverse is the forward transform with the real and imaginary parts swapped.
    if (inverse) { const t = re; re = im; im = t; }
    for (let ix = 0; ix < nx; ix++) fftRow(re, im, ny, ix * ny);
    fftColumns(re, im, nx, ny, ny);
    if (inverse) {
        const s = 1 / (nx * ny);
        for (let k = 0; k < nx * ny; k++) { re[k] *= s; im[k] *= s; }
    }
}

// The forward 2D FFT of real values in re (im is overwritten), in about half the time: two real rows go through one
// transform, and half of the columns follow from the other half.
export function realFft2d(re, im, nx, ny) {
    if (!isPow2(nx) || !isPow2(ny)) throw new RangeError('FFT sizes must be powers of two');
    if (nx < 2) { im.fill(0); fft2d(re, im, nx, ny); return; }
    const half = ny >> 1;
    for (let ix = 0; ix < nx; ix += 2) {
        const o = ix * ny, p = o + ny;
        for (let j = 0; j < ny; j++) im[o + j] = re[p + j];
        fftRow(re, im, ny, o);
        for (let j = 0; j <= half; j++) {
            const a = o + j, b = o + ((ny - j) & (ny - 1)), zr = re[a], zi = im[a], wr = re[b], wi = im[b];
            re[a] = 0.5 * (zr + wr); im[a] = 0.5 * (zi - wi);
            re[p + j] = 0.5 * (zi + wi); im[p + j] = 0.5 * (wr - zr);
        }
    }
    fftColumns(re, im, nx, ny, half + 1);
    for (let ix = 0; ix < nx; ix++) {
        const o = ix * ny, m = ((nx - ix) & (nx - 1)) * ny;
        for (let j = half + 1; j < ny; j++) { re[o + j] = re[m + ny - j]; im[o + j] = -im[m + ny - j]; }
    }
}

export function nextPow2(n) {
    let p = 1;
    while (p < n) p <<= 1;
    return p;
}
