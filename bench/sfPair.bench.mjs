// Times the pair force of a hero-size uniform-charge water slab against the same system built by createSystem with
// lj/sf/coul/dsf; --check exits 1 if the input-built force is more than 10% slower.
import { createWaterSlab, createSystem } from '../src/index.js';
import { slabAsInput } from '../tests/fixtures/slabAsInput.mjs';

const CALLS = 2000, ROUNDS = 5;
const scene = createWaterSlab({ width: 205, height: 74, seed: 5, chargeMode: 'uniform' });
const sim = createSystem(slabAsInput(scene).input);
sim.refresh();
const cases = [['scene', scene.sim, scene.pairs], ['input', sim, sim.forces.find(f => f.constructor.name === 'PackedPairForce')]];
const best = { scene: Infinity, input: Infinity };
for (let r = 0; r < ROUNDS; r++) {
    for (const [name, s, f] of cases) {
        const t0 = performance.now();
        for (let k = 0; k < CALLS; k++) { s.store.resetForces(); f.apply(s.store, s); }
        best[name] = Math.min(best[name], (performance.now() - t0) / CALLS);
    }
}
for (const [name, ms] of Object.entries(best)) console.log(`${name}: ${ms.toFixed(4)} ms/call`);
const ratio = best.input / best.scene;
console.log(`input/scene: ${ratio.toFixed(3)}`);
if (process.argv.includes('--check') && ratio > 1.1) { console.error('input-built pair force more than 10% slower'); process.exit(1); }
