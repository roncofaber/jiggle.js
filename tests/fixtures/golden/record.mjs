// Golden trajectories: each case is built, run for STEPS steps and its atoms' positions and velocities compared with
// the stored ones. Run this file to (re)record: `node tests/fixtures/golden/record.mjs [case ...]`.
import { writeFileSync } from 'node:fs';
import { fileURLToPath } from 'node:url';
import { createWaterSlab, createElectrodeSlab, createSystem } from '../../../src/index.js';

export const STEPS = 200;
const BOX = { width: 70, height: 34 };
const NVE = { ...BOX, seed: 7, potential: 9.2, thermostatEvery: 1e9 };

const probeRoute = (scene, k) => {
    if (k === 20) scene.setProbe({ x: 30, y: 17 });
    if (k === 40 || k === 80) scene.setProbe({ x: 40, y: 10 }, 5);
    if (k === 60) scene.setProbe({ x: 30, y: 17 }, 5);
    if (k === 150) scene.setProbe(null);
};

function slabStart() {
    const source = createWaterSlab({ ...NVE, width: 80, seed: 3 });
    for (let k = 0; k < 50; k++) source.step();
    return JSON.parse(JSON.stringify(source.exportState()));
}

const ELECTRODE = { width: 60, height: 30, seed: 7, gamma: 0 };
const ARGON = { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 } };

// name: () => a scene (anything with sim, optionally step), or { scene, before(k) } to act before step k
export const CASES = {
    'slab-nve': () => createWaterSlab(NVE),
    'slab-recenter': () => createWaterSlab({ ...NVE, electrodeMode: 'recenter' }),
    'slab-probe': () => { const s = createWaterSlab(NVE); return { scene: s, before: k => probeRoute(s, k) }; },
    'slab-ewald': () => createWaterSlab({ ...NVE, coulomb: 'ewald' }),
    'slab-start': () => createWaterSlab({ ...NVE, start: slabStart(), healSteps: 0 }),
    'slab-langevin0': () => createWaterSlab({ ...BOX, seed: 7, potential: 9.2, thermostat: 'langevin', gamma: 0, ionGamma: 0 }),
    'electrode-nve': () => createElectrodeSlab(ELECTRODE),
    'electrode-recenter': () => createElectrodeSlab({ ...ELECTRODE, electrodeMode: 'recenter' }),
    'electrode-potential': () => createElectrodeSlab({ ...ELECTRODE, chargeMode: 'potential', potential: 2 }),
    'lj-langevin': () => ({
        sim: createSystem({
            box: { width: 50, height: 50 }, forceField: ARGON, atoms: { Ar: 64 }, pair: { style: 'lj/cut', cutoff: 8.5 },
            velocity: { temperature: 300 }, timestep: 2, seed: 5, fixes: [{ style: 'langevin', temperature: 300, damp: 100 }],
        }),
    }),
};

export function run(name) {
    const built = CASES[name]();
    const scene = built.scene ?? built, before = built.before ?? (() => {});
    const step = scene.step ? () => scene.step() : () => scene.sim.step();
    for (let k = 0; k < STEPS; k++) { before(k); step(); }
    const s = scene.sim.store, n = s.count, pick = a => Array.from(a.subarray(0, n));
    return { x: pick(s.x), y: pick(s.y), vx: pick(s.vx), vy: pick(s.vy) };
}

export const file = name => fileURLToPath(new URL(`./${name}.json`, import.meta.url));

if (process.argv[1] === fileURLToPath(import.meta.url)) {
    const names = process.argv.length > 2 ? process.argv.slice(2) : Object.keys(CASES);
    for (const name of names) {
        writeFileSync(file(name), JSON.stringify(run(name)));
        console.log('recorded', name);
    }
}
