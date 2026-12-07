// ms per step of the water slab: `node bench/waterSlab.bench.mjs` prints the cases, `--record` stores them as the
// baseline, `--check` exits 1 if any case is more than 10% slower than the baseline. A module path argument times
// that module's createWaterSlab instead, such as an older scene to record the baseline from on the same machine.
import { readFileSync, writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { createWaterSlab as current } from '../src/index.js';
import { layout } from '../src/mount/scenes/waterSlab.js';

const module = process.argv.slice(2).find(a => !a.startsWith('--'));
const createWaterSlab = module ? (await import(module)).createWaterSlab : current;
const BASELINE = fileURLToPath(new URL('./baseline.json', import.meta.url));
const WARMUP = 200, STEPS = 500, RUNS = 3, SLACK = 1.1;

const hero = layout({ cssWidth: 1440 });
const CASES = {
    hero: { width: hero.width, height: hero.height, seed: 1 },
    small: { width: 70, height: 34, seed: 1 },
};

function measure(options) {
    const scene = createWaterSlab(options);
    scene.relax(300);
    for (let k = 0; k < WARMUP; k++) scene.step();
    const times = [];
    for (let r = 0; r < RUNS; r++) {
        const t0 = performance.now();
        for (let k = 0; k < STEPS; k++) scene.step();
        times.push((performance.now() - t0) / STEPS);
    }
    return times.sort((a, b) => a - b)[RUNS >> 1];
}

const results = Object.fromEntries(Object.entries(CASES).map(([name, opts]) => [name, measure(opts)]));
for (const [name, ms] of Object.entries(results)) console.log(`${name}: ${ms.toFixed(3)} ms/step`);
if (process.argv.includes('--record')) writeFileSync(BASELINE, JSON.stringify(results, null, 2) + '\n');
if (process.argv.includes('--check')) {
    const base = JSON.parse(readFileSync(BASELINE, 'utf8'));
    const slow = Object.entries(results).filter(([name, ms]) => ms > base[name] * SLACK);
    for (const [name, ms] of slow) console.log(`${name} slower than baseline: ${ms.toFixed(3)} > ${(base[name] * SLACK).toFixed(3)} ms/step`);
    process.exit(slow.length ? 1 : 0);
}
