const rotl = (x, k) => (x << k) | (x >>> (32 - k));

// xoshiro128** (Blackman and Vigna), period 2^128 - 1: returns the generator of 32-bit outputs from state a, b, c, d.
export function xoshiro128ss(a, b, c, d) {
    return () => {
        const r = Math.imul(rotl(Math.imul(b, 5), 7), 9) >>> 0, t = b << 9;
        c ^= a; d ^= b; b ^= c; a ^= d; c ^= t; d = rotl(d, 11);
        return r;
    };
}

// Seedable uniform and Gaussian deviates. The 32-bit seed is spread over the 128-bit state by the MurmurHash3
// finalizer of a Weyl sequence; without a seed, it comes from Math.random. Gaussians come in Box-Muller pairs.
export function createRng(seed = Math.floor(Math.random() * 0x100000000)) {
    let w = seed >>> 0;
    const mix = () => {
        w = (w + 0x9E3779B9) >>> 0;
        let z = w;
        z = Math.imul(z ^ (z >>> 16), 0x85EBCA6B);
        z = Math.imul(z ^ (z >>> 13), 0xC2B2AE35);
        return (z ^ (z >>> 16)) >>> 0;
    };
    const next = xoshiro128ss(mix(), mix(), mix(), mix());
    const random = () => next() / 0x100000000;
    let spare = null;
    const gaussian = () => {
        if (spare !== null) { const g = spare; spare = null; return g; }
        let u;
        do { u = random(); } while (u === 0);
        const r = Math.sqrt(-2 * Math.log(u)), phi = 2 * Math.PI * random();
        spare = r * Math.sin(phi);
        return r * Math.cos(phi);
    };
    return { random, gaussian, get seed() { return seed >>> 0; } };
}
