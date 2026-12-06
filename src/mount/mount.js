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

const errorText = err => String(err && err.message || err);

export function mount(canvas, {
    scene, options = {}, renderer = {}, speed = 600, budgetMs = 20, worker = 'auto', workerUrl = null,
    reducedMotion = 'auto', maxDpr = 2, pointer = true, canvases = {}, debug = false,
} = {}) {
    const win = globalThis.window;
    const reduced = reducedMotion === 'auto' ? !!win?.matchMedia?.('(prefers-reduced-motion: reduce)').matches : !!reducedMotion;
    const listeners = {};
    const emit = (event, value) => { for (const fn of listeners[event] ?? []) fn(value); };
    const lastCalls = {}, lastSet = { speed, budgetMs };
    let extras = { ...canvases };
    let send = () => {}, host = null, ready = false, destroyed = false, paused = false, inView = true;
    let observer = null, observeFs = 0, lastWidth = -1, resizeTimer = 0, probeFrame = 0, probeNext = null, dprQuery = null;

    const base = () => globalThis.document?.baseURI;
    const resolve = url => (typeof url === 'string' && base() ? new URL(url, base()).href : url);
    const sceneRef = isBuiltInScene(scene) ? scene : resolve(String(scene));
    let opts = { ...options, ...(typeof options.start === 'string' ? { start: resolve(options.start) } : {}) };
    let rendererData = renderer;

    const view = () => ({
        cssWidth: canvas.clientWidth,
        cssHeight: canvas.clientHeight,
        dpr: Math.min(win?.devicePixelRatio || 1, maxDpr),
        extras: Object.fromEntries(Object.entries(extras).map(([k, c]) => [k, { cssWidth: c.clientWidth, cssHeight: c.clientHeight }])),
    });

    function onMessage(msg) {
        switch (msg.type) {
        case 'ready': ready = true; emit('ready'); break;
        case 'layout': {
            // The engine rounds the backing height to whole device pixels; the CSS height must match it, or the page rescales the canvas
            const { dpr } = view();
            canvas.style.height = Math.round(msg.heightPx * dpr) / dpr + 'px';
            emit('layout', msg);
            break;
        }
        case 'stats': emit('stats', msg); break;
        case 'samples': observer?.(msg); break;
        case 'warning': emit('warning', msg.message); break;
        case 'error': emit('error', msg.message); break;
        }
    }

    function startOnMain(pending = []) {
        const engine = createEngine({ canvas, extras, post: onMessage, loadScene, reduced, debug });
        send = msg => engine.handle(msg);
        for (const msg of pending) send(msg);
    }

    // A canvas handed to a worker can no longer be drawn on here; the fallback draws on a copy in its place.
    const fresh = c => { const n = c.cloneNode(); c.replaceWith(n); return n; };
    function replaceCanvases(names) {
        if (names.includes('main')) {
            detachPointer();
            io.unobserve(canvas);
            ro.unobserve(canvas);
            canvas = fresh(canvas);
            io.observe(canvas);
            ro.observe(canvas);
            attachPointer();
        }
        extras = Object.fromEntries(Object.entries(extras).map(([k, c]) => [k, names.includes(k) ? fresh(c) : c]));
    }

    // The canvases go to the worker only after its hello, so a worker that cannot start leaves the page's canvases as they were.
    function startWorker(w) {
        let queued = [], started = false;
        host = w;
        send = msg => queued.push(msg);
        const post = (msg, transfer) => {
            try { w.postMessage(msg, transfer); } catch (err) { emit('error', errorText(err)); }
        };
        const toMain = (reason, transferred = []) => {
            console.error('jiggle worker failed to start, running on the main thread:', reason);
            w.terminate();
            host = null;
            replaceCanvases(transferred);
            if (!started) { startOnMain(queued); return; }
            startOnMain();
            if (destroyed) return;
            build();
            if (observeFs) send({ type: 'observe', everyFs: observeFs });
        };
        function init() {
            const offscreen = {};
            try {
                for (const [k, c] of Object.entries({ main: canvas, ...extras })) offscreen[k] = c.transferControlToOffscreen();
            } catch (err) {
                toMain(errorText(err), Object.keys(offscreen));
                return;
            }
            started = true;
            const { main, ...rest } = offscreen;
            post({ type: 'init', canvas: main, extras: rest, reduced, debug }, Object.values(offscreen));
            send = post;
            for (const msg of queued) post(msg);
            queued = [];
        }
        const failed = reason => (ready ? emit('error', reason) : toMain(reason, started ? ['main', ...Object.keys(extras)] : []));
        w.onmessage = e => {
            if (host !== w) return;
            if (e.data.type === 'hello') init();
            else if (e.data.type === 'error' && !ready) failed(e.data.message);
            else onMessage(e.data);
        };
        w.onerror = e => { e.preventDefault?.(); if (host === w) failed(e.message || 'the worker script did not load'); };
        w.onmessageerror = () => { if (host === w) failed('unreadable message from the worker'); };
    }

    function build() {
        if (destroyed || !canvas.clientWidth) return;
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
    function detachPointer() {
        canvas.removeEventListener('pointermove', onMove);
        canvas.removeEventListener('pointerleave', onLeave);
    }

    // A resolution query matches only the current ratio, so it fires once when the ratio changes (zoom, another screen).
    function watchDpr() {
        dprQuery?.removeEventListener?.('change', onDpr);
        dprQuery = win?.matchMedia?.(`(resolution: ${win.devicePixelRatio || 1}dppx)`) ?? null;
        dprQuery?.addEventListener?.('change', onDpr);
    }
    function onDpr() {
        watchDpr();
        if (lastWidth > 0) send({ type: 'view', view: view() });
    }

    const io = new IntersectionObserver(entries => { inView = entries[entries.length - 1].isIntersecting; sendRun(); });
    const ro = new ResizeObserver(() => {
        const width = canvas.clientWidth;
        if (!width || width === lastWidth) return;
        clearTimeout(resizeTimer);
        resizeTimer = setTimeout(build, lastWidth < 0 ? 0 : RESIZE_DEBOUNCE_MS);
    });
    const onVisibility = () => sendRun();

    const url = workerUrl ?? (selfUrl() ? Object.assign(new URL(selfUrl()), { hash: HOST_MARK }).href : null);
    let w = null;
    if (worker !== false && [canvas, ...Object.values(extras)].every(canTransfer)) {
        try {
            if (typeof worker === 'function') w = worker();
            else if (url && supportsModuleWorker()) w = new Worker(url, { type: 'module' });
        } catch (err) {
            console.error('jiggle worker failed to start, running on the main thread:', errorText(err));
        }
    }
    if (w) startWorker(w); else startOnMain();
    attachPointer();
    watchDpr();
    globalThis.document?.addEventListener('visibilitychange', onVisibility);

    build();
    io.observe(canvas);
    ro.observe(canvas);

    const live = fn => (...args) => (destroyed ? undefined : fn(...args));
    return {
        get canvas() { return canvas; },
        set: live((key, value) => { lastSet[key] = value; send({ type: 'set', key, value }); }),
        call: live((method, ...args) => { lastCalls[method] = args; send({ type: 'call', method, args }); }),
        observe: live((everyFs, fn) => { observer = fn; observeFs = everyFs; send({ type: 'observe', everyFs }); }),
        unobserve: live(() => { observer = null; observeFs = 0; send({ type: 'observe', everyFs: 0 }); }),
        on(event, fn) { (listeners[event] ??= []).push(fn); return () => { listeners[event] = listeners[event].filter(f => f !== fn); }; },
        probe: live((x, y) => queueProbe(x == null ? { x: null } : { x, y })),
        pause: live(() => { paused = true; sendRun(); }),
        resume: live(() => { paused = false; sendRun(); }),
        setTheme: live(({ theme, sizes } = {}) => {
            rendererData = { ...rendererData, theme, sizes };
            send({ type: 'theme', theme, sizes });
        }),
        rebuild: live(({ options: o, renderer: r } = {}) => {
            if (o) opts = { ...opts, ...o, ...(typeof o.start === 'string' ? { start: resolve(o.start) } : {}) };
            if (r) rendererData = r;
            build();
        }),
        destroy() {
            if (destroyed) return;
            send({ type: 'stop' });
            destroyed = true;
            send = () => {};
            host?.terminate();
            host = null;
            clearTimeout(resizeTimer);
            if (probeFrame) cancelAnimationFrame(probeFrame);
            io.disconnect();
            ro.disconnect();
            dprQuery?.removeEventListener?.('change', onDpr);
            globalThis.document?.removeEventListener('visibilitychange', onVisibility);
            detachPointer();
        },
    };
}
