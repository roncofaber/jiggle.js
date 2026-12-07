// The water slab's statistics, to check a rebuilt scene against the scene it replaces: per thermostat, the per-block
// mean temperatures and relative profiles (coarse-grained to COARSE Å) of BLOCKS blocks after relaxing. Run this
// file to (re)record statistics.json from the current scene.
import { writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { createWaterSlab } from '../../../src/index.js';

export const THERMOSTATS = ['csvr', 'langevin'];
const RELAX = 1500, STEPS = 10000, BLOCKS = 5, COARSE = 2;
const BLOCK = STEPS / BLOCKS;

const coarse = ({ x, value }) => {
    const out = new Map();
    x.forEach((xi, k) => {
        const key = Math.floor(xi / COARSE);
        const cell = out.get(key) ?? { sum: 0, n: 0 };
        cell.sum += value[k]; cell.n++;
        out.set(key, cell);
    });
    return [...out.entries()].sort((a, b) => a[0] - b[0]).map(([, c]) => c.sum / c.n);
};

export function runStatistics(thermostat) {
    const slab = createWaterSlab({ width: 70, height: 34, seed: 11, thermostat, window: BLOCK });
    slab.relax(RELAX);
    const blocks = [];
    for (let b = 0; b < BLOCKS; b++) {
        const T = { waterTrans: 0, waterRot: 0, ions: 0 };
        for (let k = 0; k < BLOCK; k++) {
            slab.step();
            slab.sample();
            const t = slab.temperatures();
            for (const key of Object.keys(T)) T[key] += t[key] / BLOCK;
        }
        const p = slab.relativeProfiles();
        blocks.push({ T, water: coarse(p.water), Na: coarse(p.Na), Cl: coarse(p.Cl) });
    }
    return blocks;
}

// Mean and standard error over blocks of each series: { T: { key: [mean, se] }, water: [[mean, se], ...], ... }
export function summarize(blocks) {
    const ms = values => {
        const n = values.length, mean = values.reduce((a, v) => a + v, 0) / n;
        const variance = values.reduce((a, v) => a + (v - mean) ** 2, 0) / (n - 1);
        return [mean, Math.sqrt(variance / n)];
    };
    const out = { T: {} };
    for (const key of Object.keys(blocks[0].T)) out.T[key] = ms(blocks.map(b => b.T[key]));
    for (const key of ['water', 'Na', 'Cl']) out[key] = blocks[0][key].map((_, k) => ms(blocks.map(b => b[key][k])));
    return out;
}

export const file = fileURLToPath(new URL('./statistics.json', import.meta.url));

if (process.argv[1] === fileURLToPath(import.meta.url)) {
    const record = Object.fromEntries(THERMOSTATS.map(t => [t, runStatistics(t)]));
    writeFileSync(file, JSON.stringify(record));
    for (const t of THERMOSTATS) console.log(t, JSON.stringify(summarize(record[t]).T));
}
