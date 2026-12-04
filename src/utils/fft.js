const isPow2 = n => Number.isInteger(n) && n > 0 && (n & (n - 1)) === 0;

// In-place iterative radix-2 complex FFT over n points spaced by stride, starting at offset.
function fft1d(re, im, n, offset, stride, inverse) {
    for (let i = 1, j = 0; i < n; i++) {
        let bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) {
            const a = offset + i * stride, b = offset + j * stride;
            let t = re[a]; re[a] = re[b]; re[b] = t;
            t = im[a]; im[a] = im[b]; im[b] = t;
        }
    }
    const sign = inverse ? 1 : -1;
    for (let len = 2; len <= n; len <<= 1) {
        const ang = sign * 2 * Math.PI / len, wr = Math.cos(ang), wi = Math.sin(ang), half = len >> 1;
        for (let s = 0; s < n; s += len) {
            let cr = 1, ci = 0;
            for (let k = 0; k < half; k++) {
                const a = offset + (s + k) * stride, b = a + half * stride;
                const xr = re[b] * cr - im[b] * ci, xi = re[b] * ci + im[b] * cr;
                re[b] = re[a] - xr; im[b] = im[a] - xi;
                re[a] += xr; im[a] += xi;
                const t = cr * wr - ci * wi;
                ci = cr * wi + ci * wr;
                cr = t;
            }
        }
    }
}

// 2D FFT in place on row-major [ix * ny + iy] arrays; forward uses exp(-i k.r), inverse exp(+i k.r) scaled by 1 / (nx ny).
export function fft2d(re, im, nx, ny, inverse = false) {
    if (!isPow2(nx) || !isPow2(ny)) throw new RangeError('FFT sizes must be powers of two');
    for (let ix = 0; ix < nx; ix++) fft1d(re, im, ny, ix * ny, 1, inverse);
    for (let iy = 0; iy < ny; iy++) fft1d(re, im, nx, iy, ny, inverse);
    if (inverse) {
        const s = 1 / (nx * ny);
        for (let k = 0; k < nx * ny; k++) { re[k] *= s; im[k] *= s; }
    }
}

export function nextPow2(n) {
    let p = 1;
    while (p < n) p <<= 1;
    return p;
}
