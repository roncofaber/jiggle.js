import test from 'node:test';
import assert from 'node:assert/strict';
import { mount } from '../src/index.js';
import { isHostScope } from '../src/mount/host.js';

const FIXTURE = new URL('./fixtures/recordingScene.js', import.meta.url).href;

test('the worker host installs only in a dedicated worker started with the jiggle-host marker', () => {
    const worker = hash => ({ importScripts() {}, postMessage() {}, location: { hash } });
    assert.equal(isHostScope(worker('#jiggle-host')), true);
    assert.equal(isHostScope(worker('')), false);
    assert.equal(isHostScope({ ...worker('#jiggle-host'), document: {} }), false);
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
        IntersectionObserver: class { constructor(cb) { this.cb = cb; } observe() { this.cb([{ isIntersecting: true }]); } disconnect() {} },
        ResizeObserver: class { constructor(cb) { page.resize = cb; } observe() {} disconnect() {} },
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

test('after a worker fails to start, the main-thread fallback keeps running on the fresh canvas', async () => {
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
            constructor(url, opts) { void opts.type; if (url === 'http://') throw new TypeError('bad url'); setTimeout(() => this.onerror({ message: 'boom', preventDefault() {} })); }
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
