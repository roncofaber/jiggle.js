import { SimulationClock } from '../core/SimulationClock.js';

const STALL_S = 0.25; // a frame after a longer gap runs at most this much real time of steps
const STATS_MS = 250;
const PROFILES_MS = 100; // extra canvases (profile strips) are redrawn at most this often
const STATIC_FS = 8000; // reduced motion: simulated time run before the single frame, unless the scene sets staticFs
const STATIC_SLICE_MS = 12;
const STATIC_STEPS = 12; // steps between budget checks in a static slice
const RELAX_SLICE = 10;
const RELAX_STEPS = 500;

const defaultFrame = () => (typeof requestAnimationFrame === 'function'
    ? [cb => requestAnimationFrame(cb), id => cancelAnimationFrame(id)]
    : [cb => setTimeout(() => cb(performance.now()), 16), id => clearTimeout(id)]);

// Runs one scene on a canvas: fixed MD steps owed by the wall clock, capped by a compute budget, drawn once per frame.
// The same engine runs in a worker (messages from mount through the host) and on the main thread (direct calls).
export function createEngine({
    canvas, extras = {}, post, loadScene, now = () => performance.now(),
    requestFrame, cancelFrame, reduced = false, debug = false, setTimer = (fn, ms) => setTimeout(fn, ms),
}) {
    if (!requestFrame) [requestFrame, cancelFrame] = defaultFrame();
    const ctx = canvas.getContext('2d', { alpha: false });
    const extraCtx = Object.fromEntries(Object.entries(extras).map(([k, c]) => [k, c.getContext('2d')]));
    const clock = new SimulationClock({ stepsPerSecond: 300, maxFrameSeconds: STALL_S });
    let scene = null, renderer = null, buildId = 0, staticId = 0, loopId = 0, active = true, failed = false;
    // The latest call per method and setting; while a build is pending, calls are only recorded here and the new scene gets them.
    let memory = { calls: {}, set: {} }, pending = false;
    const lateCalls = new Set();
    let speed = 600, budgetMs = 20, probePx = null, dirty = true, profilesReady = true, lateView = null, look = {};
    let everyFs = 0, nextObs = Infinity;
    let lastFrame = 0, lastProfiles = -Infinity, sinceDraw = 0;
    const stats = { t0: 0, frames: 0, fs0: 0, physMs: 0, drawMs: 0 };

    function setSpeed(fsPerS) {
        speed = fsPerS;
        if (!scene) return;
        clock.stepsPerSecond = speed / scene.dt;
        clock.maxStepsPerFrame = Math.ceil(clock.stepsPerSecond * STALL_S) + 1;
    }

    const fail = err => {
        failed = true;
        stop();
        post({ type: 'error', message: String(err && err.stack || err) });
    };

    function observe() {
        if (scene.timeFs < nextObs - 1e-9) return null;
        nextObs += everyFs;
        return scene.observables();
    }

    function stepOnce(samples) {
        scene.step();
        scene.afterStep();
        if (everyFs) { const s = observe(); if (s) samples.push(s); }
    }

    function frame(t) {
        loopId = 0;
        try {
            const elapsedMs = lastFrame ? t - lastFrame : 0;
            lastFrame = t;
            const owed = clock.tick(t);
            const t0 = now(), samples = [];
            const { scale } = scene.layout;
            // Over the bands beside a box narrower than the canvas the cursor is over drawn gold, not the simulation
            const x = probePx && (probePx.x - (scene.layout.offsetPx ?? 0)) / scale;
            if (probePx && x >= 0 && x <= scene.layout.width) scene.setProbe({ x, y: probePx.y / scale }, Math.max(1, owed)); else scene.setProbe(null);
            let ran = 0;
            for (; ran < owed; ran++) {
                if (ran > 0) { const used = now() - t0; if (used + used / ran > budgetMs) break; }
                stepOnce(samples);
            }
            const t1 = now();
            sinceDraw += elapsedMs;
            if (ran || dirty) { renderer.draw({ elapsedMs: sinceDraw }); sinceDraw = 0; dirty = false; }
            if (t - lastProfiles >= PROFILES_MS) { renderer.drawProfiles?.({ ready: true }); lastProfiles = t; }
            const t2 = now();
            if (samples.length) post({ type: 'samples', list: samples });
            stats.frames++;
            stats.physMs += t1 - t0;
            stats.drawMs += t2 - t1;
            if (t - stats.t0 >= STATS_MS) postStats(t);
        } catch (err) {
            fail(err);
            return;
        }
        if (active && !failed) loopId = requestFrame(frame);
    }

    function postStats(t) {
        const span = t - stats.t0, n = Math.max(1, stats.frames);
        post({
            type: 'stats', fps: stats.frames * 1000 / span, physMs: stats.physMs / n, drawMs: stats.drawMs / n,
            simSpeed: (scene.timeFs - stats.fs0) / span, speed: speed / 1000, readout: scene.readout(),
            ...(debug ? { finite: scene.finite?.() } : {}),
        });
        Object.assign(stats, { t0: t, frames: 0, fs0: scene.timeFs, physMs: 0, drawMs: 0 });
    }

    function stop() {
        if (loopId) cancelFrame(loopId);
        loopId = 0;
    }

    function start() {
        if (reduced || failed || loopId || !scene || !active) return;
        clock.reset();
        lastFrame = 0;
        sinceDraw = 0;
        Object.assign(stats, { t0: now(), frames: 0, fs0: scene.timeFs, physMs: 0, drawMs: 0 });
        dirty = true;
        loopId = requestFrame(frame);
    }

    // Long work for reduced motion runs in short slices on timers, so the page stays responsive meanwhile.
    async function slices(alive, work) {
        for (let more = true; more;) {
            await new Promise(r => setTimer(r, 0));
            if (!alive()) return false;
            const t0 = now();
            while (more && now() - t0 < STATIC_SLICE_MS) more = work();
        }
        return true;
    }

    const redrawStatic = () => renderStatic().catch(fail);

    async function renderStatic() {
        const bid = buildId, sid = ++staticId;
        profilesReady = false;
        renderer.drawProfiles?.({ ready: false });
        renderer.draw({ elapsedMs: 0 });
        let left = Math.round((scene.staticFs ?? STATIC_FS) / scene.dt);
        const samples = [];
        const ok = await slices(() => bid === buildId && sid === staticId, () => {
            for (let k = 0; k < STATIC_STEPS && left > 0; k++, left--) stepOnce(samples);
            return left > 0;
        });
        if (!ok) return;
        if (samples.length) post({ type: 'samples', list: samples });
        profilesReady = true;
        renderer.draw({ elapsedMs: 0 });
        renderer.drawProfiles?.({ ready: profilesReady });
        post({ type: 'stats', readout: scene.readout(), speed: 0, simSpeed: 0 });
    }

    function size(view, box) {
        canvas.width = Math.round(view.cssWidth * view.dpr);
        canvas.height = Math.round(box.heightPx * view.dpr);
        for (const [k, c] of Object.entries(extras)) {
            const v = view.extras?.[k] ?? { cssWidth: view.cssWidth, cssHeight: 0 };
            c.width = Math.round(v.cssWidth * view.dpr);
            c.height = Math.round(v.cssHeight * view.dpr);
        }
    }

    async function build(msg) {
        stop();
        const id = ++buildId;
        failed = false;
        pending = true;
        lateCalls.clear();
        lateView = null;
        look = msg.renderer ?? {};
        const given = Object.fromEntries(Object.entries({ speed: msg.speed, budgetMs: msg.budgetMs }).filter(([, v]) => v !== undefined));
        memory = { calls: { ...msg.replay?.calls }, set: { ...given, ...msg.replay?.set } };
        try {
            const module = await loadScene(msg.scene);
            const next = await module.createScene(msg.options ?? {}, msg.view);
            if (id !== buildId) return;
            scene = next;
            if (scene.warning) post({ type: 'warning', message: scene.warning });
            replay(Object.keys(memory.calls));
            lateCalls.clear();
            budgetMs = memory.set.budgetMs ?? budgetMs;
            setSpeed(memory.set.speed ?? speed);
            size(msg.view, scene.layout);
            renderer = scene.renderer(ctx, extraCtx, look);
            post({ type: 'layout', ...scene.layout });
            if (scene.fresh) {
                if (reduced) {
                    let relaxed = 0;
                    if (!await slices(() => id === buildId, () => { scene.relax(RELAX_SLICE); relaxed += RELAX_SLICE; return relaxed < RELAX_STEPS; })) return;
                } else scene.relax(RELAX_STEPS);
            }
            replay([...lateCalls]);
            if (lateView) applyView(lateView);
            pending = false;
            if (everyFs) restartObserve();
            post({ type: 'ready' });
            if (reduced) redrawStatic();
            else { renderer.draw({ elapsedMs: 0 }); renderer.drawProfiles?.({ ready: true }); start(); }
        } catch (err) {
            if (id === buildId) fail(err);
        }
    }

    // A change of device pixel ratio alone keeps the scene: only the backing stores and the sprites change.
    function applyView(view) {
        size(view, scene.layout);
        renderer.resize?.({ dpr: view.dpr });
        renderer.draw({ elapsedMs: 0 });
        renderer.drawProfiles?.({ ready: profilesReady });
    }

    function replay(methods) {
        for (const method of methods) scene.calls[method]?.(...memory.calls[method]);
    }

    function restartObserve() {
        nextObs = everyFs ? (Math.floor(scene.timeFs / everyFs + 1e-9) + 1) * everyFs : Infinity;
        post({ type: 'samples', reset: true, list: [] });
    }

    function handle(msg) {
        switch (msg.type) {
        case 'build':
            build(msg);
            break;
        case 'set':
            memory.set[msg.key] = msg.value;
            if (msg.key === 'speed') setSpeed(msg.value);
            else if (msg.key === 'budgetMs') budgetMs = msg.value;
            break;
        case 'call':
            memory.calls[msg.method] = msg.args ?? [];
            if (pending) { lateCalls.add(msg.method); break; }
            if (!scene) break;
            try { scene.calls[msg.method](...memory.calls[msg.method]); } catch (err) { post({ type: 'error', message: String(err && err.message || err) }); }
            if (reduced) redrawStatic();
            break;
        case 'probe':
            probePx = msg.x == null ? null : { x: msg.x, y: msg.y };
            dirty = true;
            break;
        case 'view':
            if (pending || !scene) lateView = msg.view;
            else applyView(msg.view);
            break;
        case 'theme':
            look = { ...look, theme: msg.theme, sizes: msg.sizes };
            renderer?.setTheme?.(look);
            if (!pending && scene) { renderer.draw({ elapsedMs: 0 }); renderer.drawProfiles?.({ ready: profilesReady }); }
            break;
        case 'observe':
            everyFs = msg.everyFs || 0;
            if (scene) restartObserve();
            break;
        case 'run':
            active = msg.active;
            active ? start() : stop();
            break;
        case 'stop':
            buildId++;
            active = false;
            stop();
            break;
        }
    }

    return { handle };
}
