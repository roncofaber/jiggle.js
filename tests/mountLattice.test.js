import test from 'node:test';
import assert from 'node:assert/strict';
import { createScene } from '../src/mount/scenes/lattice.js';
import { latticeLook, LATTICE_PALETTE } from '../src/lattice/latticeLook.js';
import { makeCanvas, fakeContext } from './helpers/canvas.js';

globalThis.OffscreenCanvas ??= class { constructor(w, h) { return makeCanvas(w, h); } };

function canvas2d() {
    const c = { width: 320, height: 320 };
    const ctx = fakeContext(c);
    c.getContext = type => (type === '2d' ? ctx : null);
    c.ctx = ctx;
    return c;
}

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


test('cursor heat melts the order under it and leaves the rest ordered, and cluster sweeps refuse it', async () => {
    const view = { cssWidth: 320, cssHeight: 0, dpr: 1 };
    const base = { units: 'lj', lattice: { style: 'sq', nx: 32, ny: 32 }, model: { style: 'ising', J: 1 }, temperature: 1, init: { style: 'uniform', value: 1 }, seed: 4 };
    const scene = await createScene({ ...base, cursor: { heat: 9, radius: 3 } }, view);
    const { lattice, state } = scene.mc;
    const mean = near => {
        let s = 0, n = 0;
        for (let i = 0; i < lattice.count; i++) if ((Math.hypot(lattice.x[i] - 16, lattice.y[i] - 16) < 2) === near) { s += state[i]; n++; }
        return s / n;
    };
    scene.setProbe({ x: 16, y: 16 }, 1);
    let under = 0;
    for (let k = 0; k < 200; k++) { scene.step(); if (k >= 100) under += Math.abs(mean(true)) / 100; }
    assert.ok(under < 0.5, `|m| under the cursor ${under}`);
    assert.ok(mean(false) > 0.9, `elsewhere ${mean(false)}`);
    await assert.rejects(createScene({ ...base, sweep: { style: 'wolff' }, cursor: { heat: 1 } }, view), /no local temperature/);
});

test('the lattice draws squares on sq and discs otherwise, coloured by state, every frame', async () => {
    const shapes = async style => {
        const scene = await createScene({ units: 'lj', lattice: { style, nx: 8, ny: 8 }, model: { style: 'ising', J: 1 }, temperature: 2, seed: 1 }, { cssWidth: 320, cssHeight: 0, dpr: 1 });
        const c = canvas2d(), r = scene.renderer(c, {}, {});
        r.draw({ elapsedMs: 0 });
        const drawn = () => c.ctx.calls.filter(k => k.name === 'drawImage').map(k => k.args[0]);
        const sprites = [...new Set(drawn())].map(img => img.contexts[0].calls);
        const fills = new Set(sprites.flatMap(calls => calls.filter(k => k.name === 'fill').map(k => k.fill)));
        const blits = () => drawn().map(img => img.contexts[0].calls.find(k => k.name === 'fill').fill);
        const first = blits();
        scene.mc.state.fill(1);
        c.ctx.calls.length = 0;
        r.draw({ elapsedMs: 0 });
        return { square: sprites.some(calls => calls.some(k => k.name === 'rect')), fills, changed: blits().join() !== first.join() };
    };
    const sq = await shapes('sq'), tri = await shapes('tri');
    assert.deepEqual([sq.square, tri.square], [true, false]);
    assert.deepEqual(sq.fills, new Set(LATTICE_PALETTE.states));
    assert.ok(sq.changed, 'the sprites follow the state');
});

test('extra states get generated hues, and unknown palette keys are refused', () => {
    const lattice = { style: 'sq', spacing: 1 };
    const look = latticeLook({ palette: { states: ['#000'] }, lattice, model: { values: [0, 1, 2] } });
    const { values } = look.marks[0].fill;
    assert.deepEqual(Object.keys(values), ['0', '1', '2']);
    assert.equal(values[0], '#000');
    assert.match(values[2], /^hsl\(240, 65%, 58%\)$/);
    assert.throws(() => latticeLook({ palette: { bg: '#000' }, lattice, model: { values: [0, 1] } }), /unknown option 'bg'/);
});
