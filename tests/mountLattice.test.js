import test from 'node:test';
import assert from 'node:assert/strict';
import { createScene } from '../src/mount/scenes/lattice.js';

const fakeCtx = () => new Proxy({}, { get: (t, k) => t[k] ?? (() => {}), set: (t, k, v) => { t[k] = v; return true; } });

test('the lattice scene runs one sweep per step, fills the canvas width, and its cursor field orders the sites under it', async () => {
    const scene = await createScene({
        units: 'lj', lattice: { style: 'sq', nx: 32, ny: 32 }, model: { style: 'ising', J: 1 }, temperature: 5, cursor: { field: 4, radius: 3 }, seed: 1,
    }, { cssWidth: 320, cssHeight: 0, dpr: 1 });
    assert.deepEqual([scene.layout.scale, scene.layout.heightPx], [10, 320]);
    const { lattice, state } = scene.mc;
    const mean = near => {
        let s = 0, n = 0;
        for (let i = 0; i < lattice.count; i++) if ((Math.hypot(lattice.x[i] - 16, lattice.y[i] - 16) < 2) === near) { s += state[i]; n++; }
        return s / n;
    };
    scene.setProbe({ x: 16, y: 16 }, 1);
    for (let k = 0; k < 200; k++) { scene.step(); scene.afterStep(); }
    assert.equal(scene.timeFs, 200);
    assert.ok(mean(true) > 0.8, `under the cursor ${mean(true)}`);
    assert.ok(Math.abs(mean(false)) < 0.2, `elsewhere ${mean(false)}`);
    scene.renderer(fakeCtx(), {}, {}).draw({ elapsedMs: 0 });
});

test('stepsPerSweep splits a single-site sweep over steps, and cluster sweeps refuse it', async () => {
    const view = { cssWidth: 100, cssHeight: 0, dpr: 1 };
    const base = { units: 'lj', lattice: { style: 'sq', nx: 10, ny: 10 }, model: { style: 'ising', J: 1 }, temperature: 50, seed: 2 };
    const scene = await createScene({ ...base, stepsPerSweep: 4 }, view);
    const flips = [];
    for (let k = 0; k < 6; k++) {
        const before = scene.mc.state.slice();
        scene.step();
        flips.push(before.reduce((m, v, i) => m + (v !== scene.mc.state[i]), 0));
    }
    assert.deepEqual([scene.dt, scene.timeFs, scene.mc.sweeps], [0.25, 1.5, 1]);
    assert.ok(flips.every(f => f > 0 && f <= 25), `flips per step ${flips}`);
    await assert.rejects(createScene({ ...base, sweep: { style: 'wolff' }, stepsPerSweep: 4 }, view), /cannot be split/);
});

