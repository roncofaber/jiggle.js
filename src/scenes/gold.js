import { WATER_SLAB_FF } from '../forcefields.js';
import { positive, nonNegative, positiveInt } from '../utils/validate.js';

const goldCache = new Map();

const goldenMin = (f, lo, hi, tol = 1e-7) => {
    const r = (Math.sqrt(5) - 1) / 2;
    let a = lo, b = hi, c = b - r * (b - a), d = a + r * (b - a), fc = f(c), fd = f(d);
    while (b - a > tol) {
        if (fc < fd) { b = d; d = c; fd = fc; c = b - r * (b - a); fc = f(c); }
        else { a = c; c = d; fc = fd; d = a + r * (b - a); fd = f(d); }
    }
    return (a + b) / 2;
};

// Energy minimum of the bare gold slab with the scene's shifted-force Lennard-Jones: rows periodic
// along y at `spacing` (optimised when null, as a cell relaxation) and layer gaps relaxed in x.
export function relaxGoldSlab({ auLayers = 3, ljCutoff = 6, spacing = null, gold = WATER_SLAB_FF.Au } = {}) {
    positiveInt('auLayers', auLayers);
    positive('ljCutoff', ljCutoff);
    if (spacing !== null) positive('spacing', spacing);
    const { epsilon, sigma } = gold;
    positive('gold.sigma', sigma);
    nonNegative('gold.epsilon', epsilon);
    const key = `${auLayers},${ljCutoff},${spacing},${epsilon},${sigma}`;
    if (goldCache.has(key)) return goldCache.get(key);
    const rc2 = ljCutoff * ljCutoff, s6 = sigma ** 6;
    const u = r2 => { const q = s6 / (r2 * r2 * r2); return 4 * epsilon * q * (q - 1); };
    const fcut = (48 * epsilon * s6 * s6) / rc2 ** 7 - (24 * epsilon * s6) / rc2 ** 4;
    const pair = r2 => (r2 < rc2 ? u(r2) - u(rc2) + fcut * (r2 - rc2) / 2 : 0);
    const energy = (a, gaps) => {
        const xs = [0];
        for (const g of gaps) xs.push(xs[xs.length - 1] + g);
        const kMax = Math.ceil(ljCutoff / a) + 1;
        let e = 0;
        for (let l = 0; l < auLayers; l++) for (let m = 0; m < auLayers; m++) {
            const dx2 = (xs[l] - xs[m]) ** 2;
            if (dx2 >= rc2) continue;
            const shift = 0.5 * ((l % 2) - (m % 2));
            for (let k = -kMax; k <= kMax; k++) {
                if (l === m && k === 0) continue;
                e += 0.5 * pair(dx2 + ((k + shift) * a) ** 2);
            }
        }
        return e / auLayers;
    };
    const relaxGaps = a => {
        const gaps = Array(auLayers - 1).fill(a * Math.sqrt(3) / 2);
        for (let sweep = 0; sweep < 50; sweep++) {
            let moved = 0;
            for (let g = 0; g < gaps.length; g++) {
                const old = gaps[g];
                gaps[g] = goldenMin(v => { gaps[g] = v; return energy(a, gaps); }, 0.5 * sigma, 1.5 * sigma);
                moved = Math.max(moved, Math.abs(gaps[g] - old));
            }
            if (moved < 1e-6) break;
        }
        return gaps;
    };
    const a = spacing ?? goldenMin(v => energy(v, relaxGaps(v)), 0.9 * sigma, 1.4 * sigma, 1e-6);
    const gaps = relaxGaps(a);
    const result = { spacing: a, gaps, energy: energy(a, gaps) };
    goldCache.set(key, result);
    return result;
}
