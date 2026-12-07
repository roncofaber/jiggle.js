import test from 'node:test';
import assert from 'node:assert/strict';
import { mount } from '../src/index.js';
import { isHostScope } from '../src/mount/host.js';

const FIXTURE = new URL('./fixtures/recordingScene.js', import.meta.url).href;

test('the worker host installs only from the copy of jiggle a dedicated worker was started with, marked jiggle-host', () => {
    const worker = { importScripts() {}, postMessage() {}, location: { hash: '#jiggle-host' } };
    const marked = 'https://example.org/jiggle.esm.js#jiggle-host', plain = 'https://example.org/jiggle.esm.js';
    assert.equal(isHostScope(worker, marked), true);
    assert.equal(isHostScope(worker, plain), false, 'a second copy imported by a scene module');
    assert.equal(isHostScope({ ...worker, document: {} }, marked), false);
    assert.equal(isHostScope(globalThis), false);
});

// Just enough of a page for mount on the main thread: observers we can trigger, and a canvas with a size.
function fakePage(width) {
    const page = { resize: null, width };
    const target = () => ({ listeners: {}, addEventListener(t, f) { this.listeners[t] = f; }, removeEventListener(t) { delete this.listeners[t]; } });
    const canvas = Object.assign(target(), {
        style: {}, width: 0, height: 0, clientHeight: 0,
        getContext: () => new Proxy({}, { get: () => () => {} }),
        getBoundingClientRect: () => ({ left: 0, top: 0, width: page.width, height: 120 }),
    });
    Object.defineProperty(canvas, 'clientWidth', { get: () => page.width });
    Object.assign(globalThis, {
        document: Object.assign(target(), { baseURI: 'http://localhost/', hidden: false }),
        window: { matchMedia: () => ({ matches: false }), devicePixelRatio: 1 },
        IntersectionObserver: class { constructor(cb) { this.cb = cb; } observe() { this.cb([{ isIntersecting: true }]); } unobserve() {} disconnect() {} },
        ResizeObserver: class { constructor(cb) { page.resize = cb; } observe() {} unobserve() {} disconnect() {} },
        requestAnimationFrame: () => 1,
        cancelAnimationFrame: () => {},
    });
    return { page, canvas };
}

const once = (sim, event) => new Promise(resolve => { sim.on(event, resolve); });

test('mount runs a scene module on the main thread and a resize keeps the calls made before it', async () => {
    globalThis.__sceneCalls = [];
    const { page, canvas } = fakePage(200);
    const sim = mount(canvas, { scene: FIXTURE, worker: false });
    await once(sim, 'ready');
    sim.call('setPotential', 5);
    assert.deepEqual(globalThis.__sceneCalls, [['build', 200], ['setPotential', 5]]);
    page.width = 300;
    page.resize();
    await once(sim, 'ready');
    assert.deepEqual(globalThis.__sceneCalls.slice(2), [['build', 300], ['setPotential', 5]]);
    sim.destroy();
});

test('after a worker fails before the scene is ready, the main-thread fallback keeps running on the fresh canvas', async () => {
    globalThis.__sceneCalls = [];
    const observers = [];
    let frames = 0;
    const makeCanvas = () => {
        const c = {
            style: {}, width: 0, height: 0, clientWidth: 200, clientHeight: 0, attached: true,
            addEventListener() {}, removeEventListener() {},
            getContext: () => new Proxy({}, { get: () => () => {} }),
            getBoundingClientRect: () => ({ left: 0, top: 0 }),
            transferControlToOffscreen: () => ({}),
            cloneNode: () => makeCanvas(),
            replaceWith() { c.attached = false; for (const o of observers) if (o.targets.includes(c)) o.cb([{ target: c, isIntersecting: false }]); },
        };
        return c;
    };
    Object.assign(globalThis, {
        document: { baseURI: 'http://localhost/', hidden: false, addEventListener() {}, removeEventListener() {} },
        window: { matchMedia: () => ({ matches: false }), devicePixelRatio: 1 },
        IntersectionObserver: class {
            constructor(cb) { this.cb = cb; this.targets = []; observers.push(this); }
            observe(t) { this.targets.push(t); queueMicrotask(() => this.cb([{ target: t, isIntersecting: t.attached }])); }
            unobserve(t) { this.targets = this.targets.filter(x => x !== t); }
            disconnect() {}
        },
        ResizeObserver: class { observe() {} unobserve() {} disconnect() {} },
        Worker: class {
            constructor(url, opts) { void opts.type; if (url === 'http://') throw new TypeError('bad url'); setTimeout(() => { this.onmessage({ data: { type: 'hello' } }); this.onerror({ message: 'boom', preventDefault() {} }); }); }
            postMessage() {}
            terminate() {}
        },
        requestAnimationFrame: () => { frames++; return 1; },
        cancelAnimationFrame: () => {},
    });
    const errors = console.error;
    console.error = () => {};
    try {
        const sim = mount(makeCanvas(), { scene: FIXTURE, workerUrl: 'http://localhost/worker.js' });
        await once(sim, 'ready');
        await new Promise(r => setTimeout(r, 10));
        assert.ok(frames > 0, 'the fallback never requested a frame');
        sim.destroy();
    } finally {
        console.error = errors;
    }
});

// A page whose canvas can be transferred, with a fake module worker driven by the test.
function workerPage({ hello = true, fail = false, transferThrows = false } = {}) {
    const { page, canvas } = fakePage(200);
    canvas.transferControlToOffscreen = () => { if (transferThrows) throw new Error('InvalidStateError'); return {}; };
    canvas.cloneNode = () => { throw new Error('the canvas was replaced'); };
    page.sent = [];
    globalThis.Worker = class {
        constructor(url, opts) {
            void opts?.type;
            if (url === 'http://') throw new TypeError('bad url');
            setTimeout(() => {
                if (hello) this.onmessage({ data: { type: 'hello' } });
                if (fail) this.onerror({ message: 'boom', preventDefault() {} });
            });
        }
        postMessage(msg) { page.sent.push(structuredClone(msg)); }
        terminate() {}
    };
    return { page, canvas };
}

const quietly = async fn => {
    const errors = console.error;
    console.error = () => {};
    try { await fn(); } finally { console.error = errors; }
};

test('a worker that fails before it starts leaves the page its own canvas', () => quietly(async () => {
    globalThis.__sceneCalls = [];
    const { canvas } = workerPage({ hello: false, fail: true });
    const sim = mount(canvas, { scene: FIXTURE, workerUrl: 'http://localhost/worker.js' });
    await once(sim, 'ready');
    assert.equal(sim.canvas, canvas);
    sim.destroy();
}));

test('a canvas that cannot be handed to the worker runs on the main thread', () => quietly(async () => {
    globalThis.__sceneCalls = [];
    const { canvas } = workerPage({ transferThrows: true });
    const sim = mount(canvas, { scene: FIXTURE, workerUrl: 'http://localhost/worker.js' });
    await once(sim, 'ready');
    assert.deepEqual(globalThis.__sceneCalls, [['build', 200]]);
    sim.destroy();
}));

test('options the worker cannot receive raise an error event instead of throwing', async () => {
    const { canvas } = workerPage();
    const sim = mount(canvas, { scene: FIXTURE, options: { onStep: () => {} }, workerUrl: 'http://localhost/worker.js' });
    const message = await once(sim, 'error');
    assert.match(message, /clone/i);
    sim.destroy();
});

test('a worker factory is used to start the worker', async () => {
    const { page, canvas } = workerPage();
    let made = 0;
    const sim = mount(canvas, { scene: FIXTURE, worker: () => (made++, new Worker('http://localhost/bundled.js')) });
    await new Promise(r => setTimeout(r, 10));
    assert.deepEqual([made, page.sent.map(m => m.type).slice(0, 2)], [1, ['init', 'build']]);
    sim.destroy();
});

test('a canvas with no width is built once it gets one, and a destroyed handle does nothing', async () => {
    globalThis.__sceneCalls = [];
    const { page, canvas } = fakePage(0);
    const sim = mount(canvas, { scene: FIXTURE, worker: false });
    const errors = [];
    sim.on('error', e => errors.push(e));
    await new Promise(r => setTimeout(r, 20));
    assert.deepEqual([globalThis.__sceneCalls, errors], [[], []]);
    page.width = 200;
    page.resize();
    await once(sim, 'ready');
    sim.destroy();
    sim.call('setPotential', 1);
    sim.rebuild();
    await new Promise(r => setTimeout(r, 20));
    assert.deepEqual(globalThis.__sceneCalls, [['build', 200]]);
});

test('a change of device pixel ratio resizes the canvas without rebuilding', async () => {
    globalThis.__sceneCalls = [];
    const { canvas } = fakePage(200);
    const queries = [];
    window.matchMedia = q => { const m = { q, matches: false, addEventListener: (t, f) => { m.fire = f; }, removeEventListener() {} }; queries.push(m); return m; };
    const sim = mount(canvas, { scene: FIXTURE, worker: false });
    await once(sim, 'ready');
    assert.equal(canvas.width, 200);
    window.devicePixelRatio = 2;
    queries.find(m => m.q.includes('dppx')).fire();
    assert.deepEqual([canvas.width, globalThis.__sceneCalls], [400, [['build', 200]]]);
    sim.destroy();
});

test('setLook restyles the renderer being built, the running one, and the one after a resize', async () => {
    globalThis.__sceneCalls = [];
    globalThis.__looks = [];
    const { page, canvas } = fakePage(200);
    const sim = mount(canvas, { scene: FIXTURE, worker: false, renderer: { palette: { background: 'a' } } });
    sim.setLook({ palette: { background: 'b' } });
    await once(sim, 'ready');
    sim.setLook({ palette: { background: 'c' }, sizes: { shadow: 2 } });
    page.width = 300;
    page.resize();
    await once(sim, 'ready');
    assert.deepEqual(globalThis.__looks, [['new', 'b'], ['set', 'c'], ['new', 'c']]);
    sim.destroy();
});

test('the canvas CSS height matches its backing height, so the page does not rescale it', async () => {
    globalThis.__sceneCalls = [];
    const { canvas } = fakePage(200);
    window.devicePixelRatio = 1.5;
    const sim = mount(canvas, { scene: FIXTURE, options: { heightPx: 100.3 }, worker: false });
    await once(sim, 'ready');
    assert.equal(parseFloat(canvas.style.height) * 1.5, canvas.height);
    sim.destroy();
});
