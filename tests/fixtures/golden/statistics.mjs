// The water slab's statistics, to check a rebuilt scene against the scene it replaces: per thermostat and seed, the
// mean temperatures and relative profiles (coarse-grained to COARSE Å) over STEPS steps after relaxing; independent
// seeds, because blocks of one run underestimated the run-to-run spread fivefold. Run this file to (re)record
// statistics.json from the current scene; the stored reference comes from the scene before the modular rebuild
// (src/scenes/waterSlab.js at commit 41d6f8e).
import { writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { createWaterSlab } from '../../../src/index.js';

export const THERMOSTATS = ['csvr', 'langevin'];
const RELAX = 1500, STEPS = 5000, SEEDS = [11, 12, 13, 14], COARSE = 2;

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

export function runStatistics(thermostat, make = createWaterSlab) {
    return SEEDS.map(seed => {
        const slab = make({ width: 70, height: 34, seed, thermostat, window: STEPS });
        slab.relax(RELAX);
        const T = { waterTrans: 0, waterRot: 0, ions: 0 };
        for (let k = 0; k < STEPS; k++) {
            slab.step();
            slab.sample();
            const t = slab.temperatures();
            for (const key of Object.keys(T)) T[key] += t[key] / STEPS;
        }
        const p = slab.relativeProfiles();
        return { T, water: coarse(p.water), Na: coarse(p.Na), Cl: coarse(p.Cl) };
    });
}

// Mean and standard error over seeds of each series: { T: { key: [mean, se] }, water: [[mean, se], ...], ... }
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
    const make = process.argv[2] ? (await import(process.argv[2])).createWaterSlab : createWaterSlab;
    const record = Object.fromEntries(THERMOSTATS.map(t => [t, runStatistics(t, make)]));
    writeFileSync(file, JSON.stringify(record));
    for (const t of THERMOSTATS) console.log(t, JSON.stringify(summarize(record[t]).T));
}
