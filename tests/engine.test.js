import test from 'node:test';
import assert from 'node:assert/strict';
import { createEngine } from '../src/mount/engine.js';

// A hand-driven clock and frame source, and a scene that only counts time, so the loop is tested on its own.
function harness({ stepMs = 0 } = {}) {
    const h = { t: 0, frame: null, posts: [], calls: [] };
    const scene = {
        dt: 2, timeFs: 0, fresh: false, warning: null,
        layout: { width: 50, height: 30, scale: 4, heightPx: 120 },
        step() { this.timeFs += 2; h.t += stepMs; },
        afterStep() {},
        setProbe() {},
        readout() { return { temperature: 300, timeFs: this.timeFs }; },
        observables() { return { t: this.timeFs }; },
        calls: { setPotential: v => h.calls.push(['setPotential', v]) },
        renderer: () => ({ draw() {}, drawExtras() {} }),
    };
    h.scene = scene;
    h.engine = createEngine({
        canvas: h.canvas = { width: 0, height: 0, getContext: () => { throw new Error('the renderer, not the engine, opens the canvas'); } },
        extras: h.extras = { strip: { width: 0, height: 0, getContext: type => ({ type }) } },
        post: msg => h.posts.push(msg),
        loadScene: async () => ({ createScene: async () => (h.creates = (h.creates ?? 0) + 1, scene) }),
        now: () => h.t,
        requestFrame: cb => { h.frame = cb; return 1; },
        cancelFrame: () => { h.frame = null; },
    });
    h.build = async (extra = {}) => {
        h.engine.handle({ type: 'build', scene: 'fake', options: {}, view: { cssWidth: 200, cssHeight: 0, dpr: 1 }, speed: 600, budgetMs: 20, ...extra });
        for (let k = 0; k < 5; k++) await Promise.resolve();
        await new Promise(r => setTimeout(r));
        h.engine.handle({ type: 'run', active: true });
    };
    h.frames = (n, ms) => { for (let k = 0; k < n; k++) { h.t += ms; const f = h.frame; h.frame = null; f?.(h.t); } };
    return h;
}

test('a second of frames advances the same simulated time at 30, 60 and 144 Hz', async () => {
    for (const hz of [30, 60, 144]) {
        const h = harness();
        await h.build();
        h.frames(1, 0);
        h.frames(hz, 1000 / hz);
        assert.ok(Math.abs(h.scene.timeFs - 600) <= 2, `${hz} Hz: ${h.scene.timeFs} fs`);
    }
});

test('a frame over the compute budget drops the rest of its steps and reports the lower speed', async () => {
    const h = harness({ stepMs: 10 });
    await h.build();
    h.frames(1, 0);
    let before = h.scene.timeFs;
    for (let k = 0; k < 60; k++) {
        h.frames(1, 1000 / 60);
        assert.ok(h.scene.timeFs - before <= 4, `${h.scene.timeFs - before} fs in frame ${k}`);
        before = h.scene.timeFs;
    }
    const stats = h.posts.filter(p => p.type === 'stats' && p.simSpeed !== undefined).at(-1);
    assert.ok(stats && stats.simSpeed < 0.6, `simSpeed ${stats?.simSpeed}`);
});

test('a long stall does not burst: at most 250 ms of steps follow it', async () => {
    const h = harness();
    await h.build();
    h.frames(2, 1000 / 60);
    const before = h.scene.timeFs;
    h.frames(1, 10000);
    assert.ok(h.scene.timeFs - before <= 0.25 * 600 + 2, `${h.scene.timeFs - before} fs after the stall`);
});

test('observed samples land on multiples of the interval at any frame rate', async () => {
    for (const hz of [30, 144]) {
        const h = harness();
        await h.build();
        h.engine.handle({ type: 'observe', everyFs: 100 });
        h.frames(1, 0);
        h.frames(hz, 1000 / hz);
        const times = h.posts.filter(p => p.type === 'samples').flatMap(p => p.list.map(s => s.t));
        assert.ok(times.length >= 5, `${hz} Hz: ${times.length} samples`);
        for (const t of times) assert.equal(t % 100, 0, `${hz} Hz: sample at ${t} fs`);
    }
});

test('a build replays the remembered calls on the new scene', async () => {
    const h = harness();
    await h.build({ replay: { calls: { setPotential: [5] }, set: {} } });
    assert.deepEqual(h.calls, [['setPotential', 5]]);
});

test('calls and speed changes sent while a build is loading reach the new scene', async () => {
    const h = harness();
    h.engine.handle({ type: 'build', scene: 'fake', options: {}, view: { cssWidth: 200, cssHeight: 0, dpr: 1 }, speed: 600, budgetMs: 20 });
    h.engine.handle({ type: 'call', method: 'setPotential', args: [7] });
    h.engine.handle({ type: 'set', key: 'speed', value: 1200 });
    for (let k = 0; k < 5; k++) await Promise.resolve();
    await new Promise(r => setTimeout(r));
    assert.deepEqual(h.calls, [['setPotential', 7]]);
    h.engine.handle({ type: 'run', active: true });
    h.frames(1, 0);
    h.frames(60, 1000 / 60);
    assert.ok(Math.abs(h.scene.timeFs - 1200) <= 2, `${h.scene.timeFs} fs in a second`);
});

test('reduced motion: a call during a rebuild does not cancel it, and a failing step is reported', async () => {
    const h = harness();
    const engine = createEngine({
        canvas: { width: 0, height: 0, getContext: () => ({}) }, reduced: true,
        post: msg => h.posts.push(msg),
        loadScene: async () => ({ createScene: async () => h.scene }),
    });
    const build = () => engine.handle({ type: 'build', scene: 'fake', options: {}, view: { cssWidth: 200, cssHeight: 0, dpr: 1 } });
    build();
    await new Promise(r => setTimeout(r, 50));
    h.posts.length = 0;
    build();
    engine.handle({ type: 'call', method: 'setPotential', args: [3] });
    await new Promise(r => setTimeout(r, 50));
    assert.ok(h.posts.some(p => p.type === 'ready'), 'the build never finished');
    h.scene.step = () => { throw new Error('blew up'); };
    engine.handle({ type: 'call', method: 'setPotential', args: [4] });
    await new Promise(r => setTimeout(r, 50));
    assert.ok(h.posts.some(p => p.type === 'error' && p.message.includes('blew up')), 'no error posted');
});

test('reduced motion runs staticFs of simulated time, as the scene asks, before the single frame', async () => {
    const h = harness();
    h.scene.staticFs = 20;
    const engine = createEngine({
        canvas: { width: 0, height: 0, getContext: () => ({}) }, reduced: true,
        post: msg => h.posts.push(msg),
        loadScene: async () => ({ createScene: async () => h.scene }),
    });
    engine.handle({ type: 'build', scene: 'fake', options: {}, view: { cssWidth: 200, cssHeight: 0, dpr: 1 } });
    await new Promise(r => setTimeout(r, 50));
    assert.equal(h.scene.timeFs, 20);
});

test('the probe keeps its place on the canvas when a rebuild changes the scale', async () => {
    const h = harness();
    const probes = [];
    h.scene.setProbe = p => probes.push(p);
    await h.build();
    h.engine.handle({ type: 'probe', x: 40, y: 20 });
    h.frames(1, 0);
    h.scene.layout = { ...h.scene.layout, scale: 8 };
    await h.build();
    h.frames(1, 0);
    assert.deepEqual(probes.filter(Boolean).map(p => [p.x, p.y]), [[10, 5], [5, 2.5]]);
});

test('each draw gets the real time since the previous draw, also when frames run no steps', async () => {
    const h = harness();
    const elapsed = [];
    h.scene.renderer = () => ({ draw: o => elapsed.push(o.elapsedMs), drawExtras() {} });
    await h.build({ speed: 60 });
    h.frames(1, 0);
    elapsed.length = 0;
    h.frames(60, 1000 / 60);
    assert.ok(elapsed.length >= 25 && elapsed.length <= 35, `${elapsed.length} draws`);
    assert.ok(Math.abs(elapsed.reduce((a, b) => a + b, 0) - 1000) <= 1000 / 30 + 1e-6, `${elapsed.reduce((a, b) => a + b, 0)} ms drawn`);
});

test('a view message resizes the canvases and the renderer without rebuilding the scene', async () => {
    const h = harness();
    const resized = [];
    h.scene.renderer = () => ({ draw() {}, drawExtras() {}, resize: o => resized.push(o.dpr) });
    await h.build();
    h.engine.handle({ type: 'view', view: { cssWidth: 200, cssHeight: 0, dpr: 2 } });
    assert.deepEqual([h.canvas.width, h.canvas.height, resized, h.creates], [400, 240, [2], 1]);
});

test('the probe is off over the side bands and offset into the box between them', async () => {
    const h = harness();
    const probes = [];
    h.scene.setProbe = p => probes.push(p);
    h.scene.layout = { ...h.scene.layout, offsetPx: 20 };
    await h.build();
    for (const x of [10, 60, 260]) { h.engine.handle({ type: 'probe', x, y: 20 }); h.frames(1, 0); }
    assert.deepEqual(probes.map(p => p && [p.x, p.y]), [null, [10, 5], null]);
});


test('the scene renderer gets the main canvas, 2D contexts of the extras and the renderer data; a rebuild destroys it', async () => {
    const h = harness();
    const made = [];
    h.scene.renderer = (canvas, extras, data) => { const r = { canvas, extras, data, destroyed: 0, draw() {}, destroy() { r.destroyed++; } }; made.push(r); return r; };
    await h.build({ renderer: { palette: { background: '#000' } } });
    assert.equal(made[0].canvas, h.canvas);
    assert.deepEqual(made[0].extras, { strip: { type: '2d' } });
    assert.deepEqual(made[0].data, { palette: { background: '#000' } });
    await h.build();
    assert.deepEqual(made.map(r => r.destroyed), [1, 0]);
});

test('a look message restyles the running renderer and redraws', async () => {
    const h = harness();
    const looks = [];
    let draws = 0;
    h.scene.renderer = () => ({ draw() { draws++; }, setLook: d => looks.push(d) });
    await h.build();
    const before = draws;
    h.engine.handle({ type: 'look', data: { palette: { background: '#fff' } } });
    assert.deepEqual(looks, [{ palette: { background: '#fff' } }]);
    assert.equal(draws, before + 1);
});
