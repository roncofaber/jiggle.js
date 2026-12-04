import { createEngine } from './engine.js';
import { loadScene, isBuiltInScene } from './registry.js';
import { HOST_MARK } from './host.js';

const RESIZE_DEBOUNCE_MS = 200;

// A module worker option getter fires only in browsers that know the option; the invalid URL makes the constructor throw
// before any request.
function supportsModuleWorker() {
    if (typeof Worker !== 'function') return false;
    let read = false;
    try { new Worker('http://', { get type() { read = true; return 'module'; } }); } catch { /* invalid URL on purpose */ }
    return read;
}

const canTransfer = c => typeof c.transferControlToOffscreen === 'function';

// The UMD build defines JIGGLE_UMD in its intro; there import.meta.url points at a classic script, so no worker.
const selfUrl = () => (typeof JIGGLE_UMD === 'undefined' ? import.meta.url : null);

export function mount(canvas, {
    scene, options = {}, renderer = {}, speed = 600, budgetMs = 20, worker = 'auto', workerUrl = null,
    reducedMotion = 'auto', maxDpr = 2, pointer = true, canvases = {}, debug = false,
} = {}) {
    const reduced = reducedMotion === 'auto' ? !!globalThis.window?.matchMedia?.('(prefers-reduced-motion: reduce)').matches : !!reducedMotion;
    const listeners = {};
    const emit = (event, value) => { for (const fn of listeners[event] ?? []) fn(value); };
    const lastCalls = {}, lastSet = { speed, budgetMs };
    let extras = { ...canvases };
    let send = () => {}, host = null, ready = false, destroyed = false, paused = false, inView = true;
    let observer = null, lastWidth = -1, resizeTimer = 0, probeFrame = 0, probeNext = null;

    const base = () => globalThis.document?.baseURI;
    const resolve = url => (typeof url === 'string' && base() ? new URL(url, base()).href : url);
    const sceneRef = isBuiltInScene(scene) ? scene : resolve(String(scene));
    let opts = { ...options, ...(typeof options.start === 'string' ? { start: resolve(options.start) } : {}) };
    let rendererData = renderer;

    const view = () => ({
        cssWidth: canvas.clientWidth,
        cssHeight: canvas.clientHeight,
        dpr: Math.min(globalThis.window?.devicePixelRatio || 1, maxDpr),
        extras: Object.fromEntries(Object.entries(extras).map(([k, c]) => [k, { cssWidth: c.clientWidth, cssHeight: c.clientHeight }])),
    });

    function onMessage(msg) {
        switch (msg.type) {
        case 'ready': ready = true; emit('ready'); break;
        case 'layout': canvas.style.height = msg.heightPx + 'px'; emit('layout', msg); break;
        case 'stats': emit('stats', msg); break;
        case 'samples': observer?.(msg); break;
        case 'warning': emit('warning', msg.message); break;
        case 'error': emit('error', msg.message); break;
        }
    }

    function startOnMain() {
        const engine = createEngine({ canvas, extras, post: onMessage, loadScene, reduced, debug });
        send = msg => engine.handle(msg);
    }

    function startWorker(url) {
        const all = { main: canvas, ...extras };
        const offscreen = Object.fromEntries(Object.entries(all).map(([k, c]) => [k, c.transferControlToOffscreen()]));
        const w = new Worker(url, { type: 'module' });
        const failOver = reason => {
            if (ready || host !== w) return;
            console.error('jiggle worker failed to start, running on the main thread:', reason);
            w.terminate();
            host = null;
            const fresh = c => { const n = c.cloneNode(); c.replaceWith(n); return n; };
            io.unobserve(canvas);
            ro.unobserve(canvas);
            canvas = fresh(canvas);
            io.observe(canvas);
            ro.observe(canvas);
            extras = Object.fromEntries(Object.entries(extras).map(([k, c]) => [k, fresh(c)]));
            attachPointer();
            startOnMain();
            if (!destroyed) build();
        };
        w.onmessage = e => (e.data.type === 'error' && !ready ? failOver(e.data.message) : onMessage(e.data));
        w.onerror = e => { e.preventDefault?.(); ready ? emit('error', e.message || String(e)) : failOver(e.message || e); };
        w.onmessageerror = () => (ready ? emit('error', 'unreadable message from the worker') : failOver('unreadable message'));
        host = w;
        const { main, ...rest } = offscreen;
        w.postMessage({ type: 'init', canvas: main, extras: rest, reduced, debug }, Object.values(offscreen));
        send = msg => host?.postMessage(msg);
    }

    function build() {
        lastWidth = canvas.clientWidth;
        send({ type: 'build', scene: sceneRef, options: opts, renderer: rendererData, view: view(), speed, budgetMs, replay: { calls: { ...lastCalls }, set: { ...lastSet } } });
        sendRun();
    }

    const sendRun = () => send({ type: 'run', active: inView && !paused && !globalThis.document?.hidden });

    function queueProbe(next) {
        probeNext = next;
        if (probeFrame) return;
        probeFrame = requestAnimationFrame(() => { probeFrame = 0; send({ type: 'probe', ...probeNext }); });
    }

    const filter = typeof pointer === 'object' && pointer.filter ? pointer.filter : () => true;
    const onMove = e => {
        if (e.pointerType !== 'mouse') return;
        if (!filter(e)) { queueProbe({ x: null }); return; }
        const r = canvas.getBoundingClientRect();
        queueProbe({ x: e.clientX - r.left, y: e.clientY - r.top });
    };
    const onLeave = () => queueProbe({ x: null });
    function attachPointer() {
        if (!pointer) return;
        canvas.addEventListener('pointermove', onMove);
        canvas.addEventListener('pointerleave', onLeave);
    }

    const url = workerUrl ?? (selfUrl() ? Object.assign(new URL(selfUrl()), { hash: HOST_MARK }).href : null);
    const useWorker = worker !== false && url && supportsModuleWorker() && [canvas, ...Object.values(extras)].every(canTransfer);
    if (useWorker) startWorker(url); else startOnMain();
    attachPointer();

    const io = new IntersectionObserver(entries => { inView = entries[entries.length - 1].isIntersecting; sendRun(); });
    const ro = new ResizeObserver(() => {
        if (canvas.clientWidth === lastWidth) return;
        clearTimeout(resizeTimer);
        resizeTimer = setTimeout(build, RESIZE_DEBOUNCE_MS);
    });
    const onVisibility = () => sendRun();
    globalThis.document?.addEventListener('visibilitychange', onVisibility);

    build();
    io.observe(canvas);
    ro.observe(canvas);

    return {
        get canvas() { return canvas; },
        set(key, value) { lastSet[key] = value; send({ type: 'set', key, value }); },
        call(method, ...args) { lastCalls[method] = args; send({ type: 'call', method, args }); },
        observe(everyFs, fn) { observer = fn; send({ type: 'observe', everyFs }); },
        unobserve() { observer = null; send({ type: 'observe', everyFs: 0 }); },
        on(event, fn) { (listeners[event] ??= []).push(fn); return () => { listeners[event] = listeners[event].filter(f => f !== fn); }; },
        probe(x, y) { queueProbe(x == null ? { x: null } : { x, y }); },
        pause() { paused = true; sendRun(); },
        resume() { paused = false; sendRun(); },
        rebuild({ options: o, renderer: r } = {}) {
            if (o) opts = { ...opts, ...o, ...(typeof o.start === 'string' ? { start: resolve(o.start) } : {}) };
            if (r) rendererData = r;
            build();
        },
        destroy() {
            destroyed = true;
            send({ type: 'stop' });
            host?.terminate();
            clearTimeout(resizeTimer);
            if (probeFrame) cancelAnimationFrame(probeFrame);
            io.disconnect();
            ro.disconnect();
            globalThis.document?.removeEventListener('visibilitychange', onVisibility);
            canvas.removeEventListener('pointermove', onMove);
            canvas.removeEventListener('pointerleave', onLeave);
        },
    };
}
