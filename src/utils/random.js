// Seedable uniform and Gaussian deviates (mulberry32). Without a seed, the seed comes from Math.random.
export function createRng(seed = Math.floor(Math.random() * 0x100000000)) {
    let state = seed >>> 0;
    const random = () => {
        state = (state + 0x6D2B79F5) >>> 0;
        let t = state;
        t = Math.imul(t ^ (t >>> 15), t | 1);
        t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
        return ((t ^ (t >>> 14)) >>> 0) / 0x100000000;
    };
    const gaussian = () => {
        let u;
        do { u = random(); } while (u === 0);
        return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * random());
    };
    return { random, gaussian, get seed() { return seed >>> 0; } };
}
