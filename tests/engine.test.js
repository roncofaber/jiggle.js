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
        renderer: () => ({ draw() {}, drawProfiles() {} }),
    };
    h.scene = scene;
    h.engine = createEngine({
        canvas: { width: 0, height: 0, getContext: () => ({}) },
        post: msg => h.posts.push(msg),
        loadScene: async () => ({ createScene: async () => scene }),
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
