// Fixed-timestep driver: decouples simulation speed from the display refresh
// rate. Call tick() once per animation frame; it returns how many fixed-dt
// steps to run so the simulation advances stepsPerSecond * dt per real second,
// regardless of whether the display refreshes at 60, 120, or 144 Hz.
class SimulationClock {
    constructor({ stepsPerSecond = 60, maxStepsPerFrame = 5, maxFrameSeconds = 0.25 } = {}) {
        this.stepsPerSecond   = stepsPerSecond;
        this.maxStepsPerFrame = maxStepsPerFrame;
        this.maxFrameSeconds  = maxFrameSeconds;
        this._last = null;
        this._acc  = 0;
    }

    reset() {
        this._last = null;
        this._acc  = 0;
    }

    tick(now) {
        if (typeof now !== 'number') now = performance.now();
        if (this._last === null) { this._last = now; return 0; }
        let elapsed = (now - this._last) / 1000;
        this._last = now;
        // Hidden tab or throttled rAF: drop the backlog instead of banking it,
        // otherwise the accumulator grows while hidden and the simulation
        // bursts to maxStepsPerFrame per frame on return
        if (elapsed > this.maxFrameSeconds) {
            this._acc = 0;
            elapsed = this.maxFrameSeconds;
        }
        this._acc += elapsed * this.stepsPerSecond;
        const steps = Math.min(this.maxStepsPerFrame, Math.floor(this._acc));
        this._acc -= steps;
        // Never bank more than one frame's worth of steps
        this._acc = Math.min(this._acc, this.maxStepsPerFrame);
        return steps;
    }
}

const STALL_S = 0.25; // a frame after a longer gap runs at most this much real time of steps
const STATS_MS = 250;
const PROFILES_MS = 100; // extra canvases (profile strips) are redrawn at most this often
const STATIC_FS = 8000; // reduced motion: simulated time run before the single frame
const STATIC_SLICE_MS = 12;
const STATIC_STEPS = 12; // steps between budget checks in a static slice
const RELAX_SLICE = 10;
const RELAX_STEPS$1 = 500;

const defaultFrame = () => (typeof requestAnimationFrame === 'function'
    ? [cb => requestAnimationFrame(cb), id => cancelAnimationFrame(id)]
    : [cb => setTimeout(() => cb(performance.now()), 16), id => clearTimeout(id)]);

// Runs one scene on a canvas: fixed MD steps owed by the wall clock, capped by a compute budget, drawn once per frame.
// The same engine runs in a worker (messages from mount through the host) and on the main thread (direct calls).
function createEngine({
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
    let speed = 600, budgetMs = 20, probePx = null, dirty = true, profilesReady = true, lateView = null;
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
            if (probePx) scene.setProbe({ x: probePx.x / scale, y: probePx.y / scale }, Math.max(1, owed)); else scene.setProbe(null);
            let ran = 0;
            for (; ran < owed; ran++) {
                if (ran > 0) { const used = now() - t0; if (used + used / ran > budgetMs) break; }
                stepOnce(samples);
            }
            const t1 = now();
            sinceDraw += elapsedMs;
            if (ran || dirty) { renderer.draw({ elapsedMs: sinceDraw }); sinceDraw = 0; dirty = false; }
            if (extraCtx && t - lastProfiles >= PROFILES_MS) { renderer.drawProfiles({ ready: true }); lastProfiles = t; }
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
        renderer.drawProfiles({ ready: false });
        renderer.draw({ elapsedMs: 0 });
        let left = Math.round(STATIC_FS / scene.dt);
        const samples = [];
        const ok = await slices(() => bid === buildId && sid === staticId, () => {
            for (let k = 0; k < STATIC_STEPS && left > 0; k++, left--) stepOnce(samples);
            return left > 0;
        });
        if (!ok) return;
        if (samples.length) post({ type: 'samples', list: samples });
        profilesReady = true;
        renderer.draw({ elapsedMs: 0 });
        renderer.drawProfiles({ ready: profilesReady });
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
            renderer = scene.renderer(ctx, extraCtx, msg.renderer ?? {});
            post({ type: 'layout', ...scene.layout });
            if (scene.fresh) {
                if (reduced) {
                    let relaxed = 0;
                    if (!await slices(() => id === buildId, () => { scene.relax(RELAX_SLICE); relaxed += RELAX_SLICE; return relaxed < RELAX_STEPS$1; })) return;
                } else scene.relax(RELAX_STEPS$1);
            }
            replay([...lateCalls]);
            if (lateView) applyView(lateView);
            pending = false;
            if (everyFs) restartObserve();
            post({ type: 'ready' });
            if (reduced) redrawStatic();
            else { renderer.draw({ elapsedMs: 0 }); renderer.drawProfiles({ ready: true }); start(); }
        } catch (err) {
            if (id === buildId) fail(err);
        }
    }

    // A change of device pixel ratio alone keeps the scene: only the backing stores and the sprites change.
    function applyView(view) {
        size(view, scene.layout);
        renderer.resize?.({ dpr: view.dpr });
        renderer.draw({ elapsedMs: 0 });
        renderer.drawProfiles({ ready: profilesReady });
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

// Structure-of-Arrays particle container.
// Numeric fields are typed arrays; string species is a plain Array.
// Removal is O(1) swap-with-last; addition doubles capacity when full.
class ParticleStore {
    constructor(capacity = 256) {
        this._cap    = capacity;
        this.count   = 0;
        this.x       = new Float32Array(capacity);
        this.y       = new Float32Array(capacity);
        this.vx      = new Float32Array(capacity);
        this.vy      = new Float32Array(capacity);
        this.fx      = new Float32Array(capacity);
        this.fy      = new Float32Array(capacity);
        this.radius  = new Float32Array(capacity);
        this.mass    = new Float32Array(capacity);
        this.charge  = new Float32Array(capacity);
        this.fixed   = new Uint8Array(capacity);
        this.species = new Array(capacity).fill('');
    }

    _grow() {
        const cap2 = this._cap * 2;
        const grow = arr => { const n = new arr.constructor(cap2); n.set(arr); return n; };
        this.x       = grow(this.x);
        this.y       = grow(this.y);
        this.vx      = grow(this.vx);
        this.vy      = grow(this.vy);
        this.fx      = grow(this.fx);
        this.fy      = grow(this.fy);
        this.radius  = grow(this.radius);
        this.mass    = grow(this.mass);
        this.charge  = grow(this.charge);
        this.fixed   = grow(this.fixed);
        this.species.length = cap2;
        this.species.fill('', this._cap);
        this._cap = cap2;
    }

    add({ x, y, vx = 0, vy = 0, radius = 2, mass = 1.0, charge = 0, fixed = false, species = 'default' }) {
        if (this.count >= this._cap) this._grow();
        const i         = this.count++;
        this.x[i]       = x;
        this.y[i]       = y;
        this.vx[i]      = vx;
        this.vy[i]      = vy;
        this.fx[i]      = 0;
        this.fy[i]      = 0;
        this.radius[i]  = radius;
        this.mass[i]    = mass;
        this.charge[i]  = charge;
        this.fixed[i]   = fixed;
        this.species[i] = species;
        return i;
    }

    // O(1) removal: fills slot i with the last particle, then shrinks count.
    remove(i) {
        const last = --this.count;
        if (i === last) return;
        this.x[i]       = this.x[last];
        this.y[i]       = this.y[last];
        this.vx[i]      = this.vx[last];
        this.vy[i]      = this.vy[last];
        this.fx[i]      = this.fx[last];
        this.fy[i]      = this.fy[last];
        this.radius[i]  = this.radius[last];
        this.mass[i]    = this.mass[last];
        this.charge[i]  = this.charge[last];
        this.fixed[i]   = this.fixed[last];
        this.species[i] = this.species[last];
    }

    resetForces() {
        this.fx.fill(0, 0, this.count);
        this.fy.fill(0, 0, this.count);
    }
}

class PeriodicBoundary {
    isPeriodic = true;
    periodicX = true;
    periodicY = true;

    constructor() {
        this._mi = new Float64Array(2);
    }

    applyPosition(store, i, sim) {
        store.x[i] = ((store.x[i] % sim.width)  + sim.width)  % sim.width;
        store.y[i] = ((store.y[i] % sim.height) + sim.height) % sim.height;
    }

    // Returns a reused Float64Array - read immediately, do not store the reference.
    minImage(dx, dy, sim) {
        this._mi[0] = dx - sim.width  * Math.round(dx / sim.width);
        this._mi[1] = dy - sim.height * Math.round(dy / sim.height);
        return this._mi;
    }
}

// Physical constants for LAMMPS "real" unit system.
// Distance: Å  |  Time: fs  |  Energy: kcal/mol  |  Mass: amu  |  Force: kcal/(mol·Å)
const KB         = 0.0019872067; // kcal / (mol·K) - Boltzmann constant, as LAMMPS real units
const FORCE_CONV = 4.184e-4;   // (Å/fs)² per (kcal/mol) per amu  (= 1/mvv2e, LAMMPS real)

// Seedable uniform and Gaussian deviates (mulberry32). Without a seed, the seed comes from Math.random.
function createRng(seed = Math.floor(Math.random() * 0x100000000)) {
    let state = seed >>> 0;
    const random = () => {
        state = (state + 0x6D2B79F5) >>> 0;
        let t = state;
        t = Math.imul(t ^ (t >>> 15), t | 1);
        t ^= t + Math.imul(t ^ (t >>> 7), t | 61);
        return ((t ^ (t >>> 14)) >>> 0) / 0x100000000;
    };
    const gaussian = () => {
        let u;
        do { u = random(); } while (u === 0);
        return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * random());
    };
    return { random, gaussian, get seed() { return seed >>> 0; } };
}

class Simulation {
    constructor({ count = 60, width = 800, height = 600, boundary = new PeriodicBoundary(), maxSpeed = 50, dt = 1, rng = createRng() } = {}) {
        this.rng             = rng;
        this.width           = width;
        this.height          = height;
        this.boundary        = boundary;
        this.maxSpeed        = maxSpeed;
        this.dt              = dt;
        this._fconv          = FORCE_CONV;
        this.forces          = [];
        this.constraints     = [];
        this.zeroCOMVelocity = false; // subtract COM drift every step (only meaningful without periodic boundaries)
        this.store           = new ParticleStore(Math.max(count, 32));
        for (let i = 0; i < count; i++) this.store.add(this._mkDesc());
    }

    _mkDesc(species = 'default') {
        return {
            x:  this.rng.random() * this.width,
            y:  this.rng.random() * this.height,
            vx: 0,
            vy: 0,
            radius: 1.7,
            species,
        };
    }

    // ── Structured initialisers ───────────────────────────────────────

    static fromMixture(groups, { width = 800, height = 600, boundary, dt, maxSpeed, rng } = {}) {
        const sim   = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }), ...(rng && { rng }) });
        const random = sim.rng.random;
        const total = groups.reduce((s, g) => s + g.count, 0);

        // Jittered grid - prevents LJ blowup from overlapping random starts
        const cols  = Math.ceil(Math.sqrt(total * width / height));
        const rows  = Math.ceil(total / cols);
        const cellW = width  / cols;
        const cellH = height / rows;
        const positions = [];
        for (let r = 0; r < rows; r++) {
            for (let c = 0; c < cols; c++) {
                if (positions.length >= total) break;
                positions.push([
                    (c + 0.5 + (random() - 0.5) * 0.6) * cellW,
                    (r + 0.5 + (random() - 0.5) * 0.6) * cellH,
                ]);
            }
        }
        for (let i = positions.length - 1; i > 0; i--) {
            const j = Math.floor(random() * (i + 1));
            [positions[i], positions[j]] = [positions[j], positions[i]];
        }

        let idx = 0;
        for (const { species, count, radius, radiusMin, radiusMax, radiusSampler, mass = 1.0 } of groups) {
            for (let i = 0; i < count; i++) {
                const r = radiusSampler
                    ? radiusSampler()
                    : (radius
                        ?? (radiusMin !== undefined
                            ? radiusMin + random() * ((radiusMax ?? radiusMin) - radiusMin)
                            : 1.7));
                const [x, y] = positions[idx++] ?? [random() * width, random() * height];
                sim.store.add({ x, y, vx: 0, vy: 0, radius: r, mass, species });
            }
        }
        return sim;
    }

    // Particles evenly spaced on a circle.
    static fromRing(count, {
        radius = 200, cx, cy, species = 'default',
        particleRadius = 2, width = 800, height = 600, boundary, dt, maxSpeed,
    } = {}) {
        const sim = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }) });
        const ox  = cx ?? width  / 2;
        const oy  = cy ?? height / 2;
        for (let i = 0; i < count; i++) {
            const angle = (2 * Math.PI * i) / count;
            sim.store.add({
                x: ox + radius * Math.cos(angle),
                y: oy + radius * Math.sin(angle),
                species,
                radius: particleRadius,
            });
        }
        return sim;
    }

    // Particles on a regular lattice.
    static fromGrid(cols, rows, {
        spacing = 30, ox, oy, species = 'default',
        particleRadius = 2, width = 800, height = 600, boundary, dt, maxSpeed,
    } = {}) {
        const sim = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }) });
        const x0  = ox ?? (width  - (cols - 1) * spacing) / 2;
        const y0  = oy ?? (height - (rows - 1) * spacing) / 2;
        for (let r = 0; r < rows; r++) {
            for (let c = 0; c < cols; c++) {
                sim.store.add({
                    x: x0 + c * spacing,
                    y: y0 + r * spacing,
                    species,
                    radius: particleRadius,
                });
            }
        }
        return sim;
    }

    // ── Particle management ───────────────────────────────────────────

    addParticle(descriptor) {
        this.store.add(descriptor);
        return this;
    }

    // Remove by index (O(1) swap-with-last).
    removeParticle(index) {
        const last = this.store.count - 1;
        for (const c of this.constraints) c.onRemove?.(index, last, this.store);
        for (const f of this.forces) f.onRemove?.(index, last, this.store);
        this.store.remove(index);
        return this;
    }

    // ── Force management ──────────────────────────────────────────────

    addForce(force) {
        this.forces.push(force);
        return this;
    }

    removeForce(force) {
        this.forces = this.forces.filter(f => f !== force);
        return this;
    }

    // ── Constraint management ─────────────────────────────────────────

    addConstraint(constraint) {
        this.constraints.push(constraint);
        return this;
    }

    removeConstraint(constraint) {
        this.constraints = this.constraints.filter(c => c !== constraint);
        return this;
    }

    // ── Queries ───────────────────────────────────────────────────────

    get particleCount() { return this.store.count; }

    kineticEnergy() {
        const { vx, vy, mass, fixed, count } = this.store;
        let ke = 0;
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            ke += 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
        }
        return ke;
    }

    // Two per free particle, less the two of the total momentum, which is conserved only in a fully periodic
    // box with nothing pinned (forces that break it, such as a Langevin bath, are not detected).
    degreesOfFreedom() {
        const { fixed, count } = this.store;
        let n = 0;
        for (let i = 0; i < count; i++) if (!fixed[i]) n++;
        const bc = this.boundary, momentum = !!(bc?.periodicX && bc?.periodicY) && n === count && n > 1;
        return 2 * n - (momentum ? 2 : 0);
    }

    // Instantaneous temperature in Kelvin from 2D equipartition, KE = dof kBT / 2.
    // KE is in amu·(Å/fs)²; kB in those units = KB * FORCE_CONV.
    temperature() {
        const dof = this.degreesOfFreedom();
        return dof ? 2 * this.kineticEnergy() / (dof * KB * FORCE_CONV) : 0;
    }

    // Assign velocities from the Maxwell-Boltzmann distribution at `temperature` K.
    // Each component drawn from N(0, √(kBT/m)).  COM velocity is zeroed afterward
    // so the system starts with no bulk drift.
    initVelocities(temperature) {
        const { vx, vy, mass, fixed, count } = this.store;
        const kBT = KB * temperature * FORCE_CONV; // amu·(Å/fs)²
        for (let i = 0; i < count; i++) {
            if (fixed[i]) { vx[i] = 0; vy[i] = 0; continue; }
            const sig = Math.sqrt(kBT / mass[i]);
            vx[i] = sig * this.rng.gaussian();
            vy[i] = sig * this.rng.gaussian();
        }
        // subtract COM velocity
        let px = 0, py = 0, M = 0;
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            px += mass[i] * vx[i]; py += mass[i] * vy[i]; M += mass[i];
        }
        if (M > 0) {
            const vcx = px / M, vcy = py / M;
            for (let i = 0; i < count; i++) {
                if (fixed[i]) continue;
                vx[i] -= vcx; vy[i] -= vcy;
            }
        }
        return this;
    }

    // ── Resize ────────────────────────────────────────────────────────

    resize(width, height) {
        const sx = width  / this.width;
        const sy = height / this.height;
        this.width  = width;
        this.height = height;
        const { x, y, count } = this.store;
        for (let i = 0; i < count; i++) { x[i] *= sx; y[i] *= sy; }
        for (const c of this.constraints) c.onResize?.(sx, sy);
    }

    // ── Step (BAOAB Langevin integrator) ─────────────────────────────
    //
    // B  v += ½ F/m            (half-kick, forces carried from previous step)
    // A  x += ½ v              (half-drift)
    // O  Ornstein-Uhlenbeck    (ThermalForce; isLangevin = true)
    // A  x += ½ v  + boundary  (half-drift)
    // [recompute conservative forces at new positions]
    // B  v += ½ F/m            (half-kick)
    //
    // Forces p.fx/fy are initialised to 0 by ParticleStore and reset before
    // each force evaluation, so the first step correctly uses F=0 for the first B.

    step(context = {}) {
        const store = this.store;
        const { x, y, vx, vy, fx, fy, mass, fixed } = store;
        const n     = store.count;
        const dt    = this.dt;
        const fconv = this._fconv;

        // ── B: first half-kick ───────────────────────────────────────
        for (let i = 0; i < n; i++) {
            if (fixed[i]) { vx[i] = 0; vy[i] = 0; continue; }
            vx[i] += 0.5 * dt * fconv * fx[i] / mass[i];
            vy[i] += 0.5 * dt * fconv * fy[i] / mass[i];
        }

        // ── A: first half-drift ──────────────────────────────────────
        for (let i = 0; i < n; i++) {
            if (fixed[i]) continue;
            x[i] += 0.5 * dt * vx[i];
            y[i] += 0.5 * dt * vy[i];
        }

        // ── O: Langevin thermostat ───────────────────────────────────
        for (const force of this.forces) {
            if (force.enabled === false || !force.isLangevin) continue;
            force.apply(store, this, context);
        }

        // ── A: second half-drift + boundary ──────────────────────────
        for (let i = 0; i < n; i++) {
            if (fixed[i]) continue;
            x[i] += 0.5 * dt * vx[i];
            y[i] += 0.5 * dt * vy[i];
            this.boundary.applyPosition(store, i, this);
        }

        if (this.boundary.filterParticles) {
            this.boundary.filterParticles(store, this);
        }

        // ── Recompute conservative forces at new positions ────────────
        store.resetForces();
        for (const force of this.forces) {
            if (force.enabled === false || force.isLangevin) continue;
            force.apply(store, this, context);
        }

        // ── B: second half-kick + guards ─────────────────────────────
        const maxSpeed2 = this.maxSpeed * this.maxSpeed;
        const n2 = store.count; // may differ after filterParticles
        let nFree = 0;
        for (let i = 0; i < n2; i++) {
            if (fixed[i]) { vx[i] = 0; vy[i] = 0; continue; }
            nFree++;
            vx[i] += 0.5 * dt * fconv * fx[i] / mass[i];
            vy[i] += 0.5 * dt * fconv * fy[i] / mass[i];

            if (!isFinite(vx[i]) || !isFinite(vy[i])) { vx[i] = 0; vy[i] = 0; }

            const s2 = vx[i] * vx[i] + vy[i] * vy[i];
            if (s2 > maxSpeed2) {
                const inv = this.maxSpeed / Math.sqrt(s2);
                vx[i] *= inv; vy[i] *= inv;
            }
        }

        // ── COM velocity + angular momentum removal ───────────────────
        if (this.zeroCOMVelocity && nFree > 0) {
            // 1. Linear momentum: subtract COM velocity
            let px = 0, py = 0, M = 0;
            for (let i = 0; i < n2; i++) {
                if (fixed[i]) continue;
                px += mass[i] * vx[i]; py += mass[i] * vy[i]; M += mass[i];
            }
            const vcx = px / M, vcy = py / M;
            for (let i = 0; i < n2; i++) {
                if (fixed[i]) continue;
                vx[i] -= vcx; vy[i] -= vcy;
            }

            // 2. Angular momentum: subtract rigid-body rotation about COM
            let comX = 0, comY = 0;
            for (let i = 0; i < n2; i++) {
                if (fixed[i]) continue;
                comX += mass[i] * x[i]; comY += mass[i] * y[i];
            }
            comX /= M; comY /= M;
            let L = 0, I = 0;
            for (let i = 0; i < n2; i++) {
                if (fixed[i]) continue;
                const rx = x[i] - comX, ry = y[i] - comY;
                L += mass[i] * (rx * vy[i] - ry * vx[i]);
                I += mass[i] * (rx * rx   + ry * ry);
            }
            if (I > 1e-12) {
                const omega = L / I;
                for (let i = 0; i < n2; i++) {
                    if (fixed[i]) continue;
                    const rx = x[i] - comX, ry = y[i] - comY;
                    vx[i] += omega * ry;
                    vy[i] -= omega * rx;
                }
            }
        }

        for (const c of this.constraints) c.apply(this.store, this);
    }
}

function erfc(x) {
    if (x < 0) return 2 - erfc(-x);
    if (x < 2.5) {
        let term = x, sum = x;
        for (let n = 1; n < 80; n++) {
            term *= -x * x / n;
            const t = term / (2 * n + 1);
            sum += t;
            if (Math.abs(t) < 1e-17 * Math.abs(sum)) break;
        }
        return 1 - 2 / Math.sqrt(Math.PI) * sum;
    }
    let f = 0;
    for (let k = 60; k >= 1; k--) f = k / 2 / (x + f);
    return Math.exp(-x * x) / Math.sqrt(Math.PI) / (x + f);
}

const COULOMB_K = 332.0637;

// Damped shifted force 1/r Coulomb (Fennell and Gezelter, J. Chem. Phys. 124, 234104, 2006):
// U(r) = C [erfc(a r)/r - erfc(a rc)/rc + F(rc) (r - rc)], zero energy and force at rc.
// Energy and force/r are tabulated against r^2 with zeroed tails, so a pair loop needs no sqrt or erfc and no cutoff branch.
class DSFKernel {
    constructor({ cutoff = 6, alpha = 2 / cutoff, coupling = COULOMB_K, tableSize = 16384, rMin = 0.3 } = {}) {
        if (!Number.isFinite(cutoff) || cutoff <= 0) throw new RangeError('cutoff must be finite and positive');
        if (!Number.isFinite(alpha) || alpha < 0) throw new RangeError('alpha must be finite and non-negative');
        if (!Number.isFinite(coupling) || coupling <= 0) throw new RangeError('coupling must be finite and positive');
        if (!Number.isInteger(tableSize) || tableSize < 16) throw new RangeError('tableSize must be an integer of at least 16');
        this.rc = cutoff;
        this.rc2 = cutoff * cutoff;
        this.alpha = alpha;
        this.C = coupling;
        this.n = tableSize;
        this.rMin = rMin;
        const sp = 2 / Math.sqrt(Math.PI);
        const forceAt = r => erfc(alpha * r) / (r * r) + sp * alpha * Math.exp(-alpha * alpha * r * r) / r;
        this.Fc = forceAt(cutoff);
        this.Uc = erfc(alpha * cutoff) / cutoff;
        this.table = new Float64Array(tableSize + 2);
        this.eTable = new Float64Array(tableSize + 2);
        for (let k = 0; k <= tableSize; k++) {
            const r = Math.max(Math.sqrt(k / tableSize * this.rc2), rMin);
            this.table[k] = coupling * (forceAt(r) - this.Fc) / r;
            this.eTable[k] = this.energy(r);
        }
        this.table[tableSize] = 0;
        this.eTable[tableSize] = 0;
        this.probe = null;
    }

    energy(r) {
        if (r >= this.rc) return 0;
        return this.C * (erfc(this.alpha * r) / r - this.Uc + this.Fc * (r - this.rc));
    }

    energyR2(r2) {
        const u = r2 / this.rc2 * this.n, k = u | 0;
        if (k >= this.n) return 0;
        return this.eTable[k] + (this.eTable[k + 1] - this.eTable[k]) * (u - k);
    }

    fOverR(r2) {
        const u = r2 / this.rc2 * this.n, k = u | 0;
        if (k >= this.n) return 0;
        return this.table[k] + (this.table[k + 1] - this.table[k]) * (u - k);
    }
}

// Lorentz-Berthelot: sigma arithmetic, epsilon geometric
function ljMix(pA, pB) {
    return {
        sigma:   (pA.sigma + pB.sigma) / 2,
        epsilon: Math.sqrt(pA.epsilon * pB.epsilon),
    };
}

const CELLS = 2;

// DSF Coulomb and shifted-force Lennard-Jones over cell-sorted, packed copies of the sites.
// Per step the sites are gathered into local arrays in cell order, each site's y is kept unwrapped,
// and every listed pair carries the periodic y shift found at build time, so the pair loops have no
// minimum-image branch. Lists are CSR (i-major) Verlet lists, rebuilt when any site has moved more
// than skin/2. Coulomb pairs inside the cutoff at build are evaluated every step without a distance
// test. The rest, the skin shell, can only enter the cutoff during the list's life; they are evaluated
// every shellEvery-th step as an impulse of shellEvery times their force, which keeps the integrator
// time-reversible (shellEvery = 1 is exact).
// The LJ force is shifted in force/r, so it is the exact derivative of
// U(r) - U(rc) + fc (r^2 - rc^2) / 2 with fc = f(rc) the force/r at the cutoff.
class PackedPairForce {
    constructor({ kernel, ljCutoff, skin = 2.0, shellEvery = 1, ljType, ljTypes, ljPairs = [], molId, alwaysCharged, anchored }) {
        this.k = kernel;
        this.rcC = kernel.rc;
        this.rcL = ljCutoff;
        this.rcL2 = ljCutoff * ljCutoff;
        this.skin = skin;
        this.shellEvery = shellEvery;
        this.ljType = ljType;
        this.molId = molId;
        this.alwaysCharged = alwaysCharged;
        this.anchored = anchored;
        const nt = ljTypes.length;
        this.nt = nt;
        this.a12 = new Float64Array(nt * nt);
        this.a6 = new Float64Array(nt * nt);
        this.fc = new Float64Array(nt * nt);
        const explicit = new Map();
        for (const { types: [a, b], epsilon, sigma } of ljPairs) {
            explicit.set(a * nt + b, { epsilon, sigma });
            explicit.set(b * nt + a, { epsilon, sigma });
        }
        for (let i = 0; i < nt; i++) for (let j = 0; j < nt; j++) {
            const m = explicit.get(i * nt + j) ?? ljMix(ljTypes[i], ljTypes[j]);
            const s6 = m.sigma ** 6;
            const a12 = 48 * m.epsilon * s6 * s6, a6 = 24 * m.epsilon * s6;
            this.a12[i * nt + j] = a12;
            this.a6[i * nt + j] = a6;
            this.fc[i * nt + j] = a12 / this.rcL2 ** 7 - a6 / this.rcL2 ** 4;
        }
        this.stale = true;
        this.phase = 0;
        this.rebuilds = 0;
        this.buildMs = 0;
        this.n = 0;
        this.nNear = 0; this.nFar = 0; this.nLJ = 0;
        const c = 1 << 15;
        this.cj = new Int32Array(c); this.cs = new Float64Array(c);
        this.fj = new Int32Array(c); this.fs = new Float64Array(c);
        this.lj = new Int32Array(c); this.ls = new Float64Array(c);
        this.ltp = new Uint16Array(c);
    }

    invalidate() { this.stale = true; }

    _grow(...names) {
        for (const name of names) {
            const old = this[name], next = new old.constructor(old.length * 2);
            next.set(old);
            this[name] = next;
        }
    }

    _buf(name, Type, length) {
        let b = this[name];
        if (!b || b.length < length) b = this[name] = new Type(Math.max(length, b ? b.length * 2 : 0));
        return b;
    }

    build(store, sim) {
        const t0 = performance.now();
        const { x, y, charge, count } = store;
        const W = sim.width, H = sim.height, hH = 0.5 * H;
        const { ljType, molId, alwaysCharged, anchored, nt } = this;
        const rl = Math.max(this.rcC, this.rcL) + this.skin, rl2 = rl * rl;
        const rC2 = (this.rcC + this.skin) ** 2, rL2 = (this.rcL + this.skin) ** 2;
        const nx = Math.max(1, Math.floor(W / (rl / CELLS))), ny = Math.floor(H / (rl / CELLS));
        if (ny < 2 * CELLS + 1) throw new RangeError('height must be at least 3 times (cutoff + skin)');
        const cw = W / nx, ch = H / ny;
        const nCells = nx * ny;
        const cellOf = this._buf('_cellOf', Int32Array, count).fill(-1, 0, count);
        const cstart = this._buf('_cstart', Int32Array, nCells + 1).fill(0, 0, nCells + 1);
        let n = 0;
        for (let i = 0; i < count; i++) {
            if (ljType[i] < 0 && charge[i] === 0 && !alwaysCharged[i]) continue;
            const c = Math.min(nx - 1, Math.max(0, (x[i] / cw) | 0)) * ny + Math.min(ny - 1, Math.max(0, (y[i] / ch) | 0));
            cellOf[i] = c;
            cstart[c + 1]++;
            n++;
        }
        for (let c = 0; c < nx * ny; c++) cstart[c + 1] += cstart[c];
        const fill = this._buf('_fill', Int32Array, nCells);
        for (let c = 0; c < nCells; c++) fill[c] = cstart[c];
        const map = this._buf('map', Int32Array, n);
        for (let i = 0; i < count; i++) if (cellOf[i] >= 0) map[fill[cellOf[i]]++] = i;
        this.n = n;
        this.map = map;
        for (const name of ['lx', 'ly', 'yp', 'lx0', 'ly0', 'lq', 'lfx', 'lfy']) this._buf(name, Float64Array, n);
        this.lfx.fill(0, 0, n); this.lfy.fill(0, 0, n);
        const lx = this.lx, ly = this.ly;
        const lc = this._buf('_lc', Uint8Array, n), lt = this._buf('_lt', Int32Array, n), lm = this._buf('_lm', Int32Array, n);
        const lfix = this._buf('_lfix', Uint8Array, n), lcell = this._buf('_lcell', Int32Array, n);
        for (let a = 0; a < n; a++) {
            const m = map[a];
            lx[a] = x[m]; ly[a] = y[m]; this.yp[a] = y[m]; this.lx0[a] = x[m]; this.ly0[a] = y[m];
            this.lq[a] = charge[m];
            lc[a] = charge[m] !== 0 || alwaysCharged[m] ? 1 : 0;
            lt[a] = ljType[m]; lm[a] = molId[m]; lfix[a] = anchored[m]; lcell[a] = cellOf[m];
        }
        this._buf('cStart', Int32Array, n + 1); this._buf('fStart', Int32Array, n + 1); this._buf('lStart', Int32Array, n + 1);
        let nC = 0, nF = 0, nL = 0;
        const nearLim = this.rcC * this.rcC;
        for (let a = 0; a < n; a++) {
            const c = lcell[a], ci = (c / ny) | 0, cj = c - ci * ny;
            const xa = lx[a], ya = ly[a], ca = lc[a], ta = lt[a], ma = lm[a], fa = lfix[a];
            const yl = cj - CELLS, yh = cj + CELLS;
            let s1l = yl, s1h = yh, s2l = 0, s2h = -1;
            if (yl < 0) { s1l = 0; s2l = ny + yl; s2h = ny - 1; }
            else if (yh >= ny) { s1h = ny - 1; s2h = yh - ny; }
            for (let ox = 0; ox <= CELLS; ox++) {
                const ax = ci + ox;
                if (ax < 0 || ax >= nx) continue;
                const base = ax * ny;
                for (let span = 0; span < 2; span++) {
                    const lo = span ? s2l : s1l, hi = span ? s2h : s1h;
                    if (hi < lo) continue;
                    const bEnd = cstart[base + hi + 1];
                    for (let b = Math.max(a + 1, cstart[base + lo]); b < bEnd; b++) {
                        const dx = xa - lx[b];
                        if (dx * dx >= rl2) continue;
                        let dy = ya - ly[b], sy = 0;
                        if (dy > hH) sy = -H; else if (dy < -hH) sy = H;
                        dy += sy;
                        const d2 = dx * dx + dy * dy;
                        if (d2 >= rl2) continue;
                        if (d2 < rC2 && ca && lc[b] && !(ma >= 0 && lm[b] === ma)) {
                            if (d2 < nearLim) {
                                if (nC >= this.cj.length) this._grow('cj', 'cs');
                                this.cj[nC] = b; this.cs[nC++] = sy;
                            } else {
                                if (nF >= this.fj.length) this._grow('fj', 'fs');
                                this.fj[nF] = b; this.fs[nF++] = sy;
                            }
                        }
                        const tb = lt[b];
                        if (d2 < rL2 && ta >= 0 && tb >= 0 && !(fa && lfix[b])) {
                            if (nL >= this.lj.length) this._grow('lj', 'ls', 'ltp');
                            this.lj[nL] = b; this.ls[nL] = sy; this.ltp[nL++] = ta * nt + tb;
                        }
                    }
                }
            }
            this.cStart[a + 1] = nC; this.fStart[a + 1] = nF; this.lStart[a + 1] = nL;
        }
        this.nNear = nC; this.nFar = nF; this.nLJ = nL;
        this.stale = false;
        this.rebuilds++;
        this.buildMs += performance.now() - t0;
    }

    _gather(store, sim) {
        const { x, y, charge } = store, { map, lx, ly, yp, lx0, ly0, lq, lfx, lfy, n } = this;
        const H = sim.height, hh = 0.5 * H, lim = 0.25 * this.skin * this.skin;
        let moved = false;
        for (let a = 0; a < n; a++) {
            const m = map[a];
            lx[a] = x[m];
            const yy = y[m];
            let d = yy - yp[a];
            if (d > hh) d -= H; else if (d < -hh) d += H;
            ly[a] += d;
            yp[a] = yy;
            lq[a] = charge[m];
            lfx[a] = 0; lfy[a] = 0;
            const ex = lx[a] - lx0[a], ey = ly[a] - ly0[a];
            if (ex * ex + ey * ey > lim) moved = true;
        }
        return moved;
    }

    _prepare(store, sim) {
        if (this.stale || sim.height !== this._H || sim.width !== this._W) {
            this._H = sim.height;
            this._W = sim.width;
            this.build(store, sim);
        } else if (this._gather(store, sim)) {
            this.build(store, sim);
        }
    }

    // Near pairs are almost all inside the cutoff and the table is zero beyond it, so their loop stays
    // branch-free; most far pairs are still beyond the cutoff, so the far loop skips them.
    _coulomb(start, jj, ss, outX, outY, skipBeyond, weight = 1) {
        const { lx, ly, lq, n } = this;
        const tab = this.k.table, tn = this.k.n, scale = tn / this.k.rc2;
        for (let a = 0; a < n; a++) {
            const qa = weight * lq[a];
            if (qa === 0) continue;
            const xa = lx[a], ya = ly[a];
            let fxa = 0, fya = 0;
            for (let p = start[a], e = start[a + 1]; p < e; p++) {
                const b = jj[p];
                const dx = xa - lx[b], dy = ya - ly[b] + ss[p];
                const u = (dx * dx + dy * dy) * scale;
                if (skipBeyond && u >= tn) continue;
                const t = u < tn ? u | 0 : tn;
                const f = qa * lq[b] * (tab[t] + (tab[t + 1] - tab[t]) * (u - t));
                const gx = f * dx, gy = f * dy;
                fxa += gx; fya += gy; outX[b] -= gx; outY[b] -= gy;
            }
            outX[a] += fxa; outY[a] += fya;
        }
    }

    apply(store, sim) {
        this._prepare(store, sim);
        const { lfx, lfy } = this;
        this._coulomb(this.cStart, this.cj, this.cs, lfx, lfy);
        if (this.phase === 0) this._coulomb(this.fStart, this.fj, this.fs, lfx, lfy, true, this.shellEvery);
        this.phase = (this.phase + 1) % this.shellEvery;
        const { lx, ly, lStart, lj, ltp, a12, a6, fc, ls, rcL2, n } = this;
        for (let a = 0; a < n; a++) {
            const xa = lx[a], ya = ly[a];
            let fxa = 0, fya = 0;
            for (let p = lStart[a], e = lStart[a + 1]; p < e; p++) {
                const b = lj[p], tp = ltp[p];
                const dx = xa - lx[b], dy = ya - ly[b] + ls[p];
                let d2 = dx * dx + dy * dy;
                if (d2 >= rcL2) continue;
                if (d2 < 3) d2 = 3;
                const r2i = 1 / d2, r6i = r2i * r2i * r2i;
                const f = r2i * (a12[tp] * r6i * r6i - a6[tp] * r6i) - fc[tp];
                const gx = f * dx, gy = f * dy;
                fxa += gx; fya += gy; lfx[b] -= gx; lfy[b] -= gy;
            }
            lfx[a] += fxa; lfy[a] += fya;
        }
        const { fx, fy } = store, map = this.map;
        for (let a = 0; a < n; a++) { const m = map[a]; fx[m] += lfx[a]; fy[m] += lfy[a]; }
    }

    potentialEnergy(store, sim) {
        this._prepare(store, sim);
        const { lx, ly, lq, n, k, rcL2 } = this;
        let lj = 0;
        const sum = (start, jj, ss) => {
            let e = 0;
            for (let a = 0; a < n; a++) {
                for (let p = start[a]; p < start[a + 1]; p++) {
                    const b = jj[p], dx = lx[a] - lx[b], dy = ly[a] - ly[b] + ss[p];
                    e += lq[a] * lq[b] * k.energyR2(dx * dx + dy * dy);
                }
            }
            return e;
        };
        const coul = sum(this.cStart, this.cj, this.cs) + sum(this.fStart, this.fj, this.fs);
        const { lStart, lj: lji, ltp, a12, a6, fc, ls } = this;
        const rc4 = rcL2 * rcL2;
        for (let a = 0; a < n; a++) {
            for (let p = lStart[a]; p < lStart[a + 1]; p++) {
                const b = lji[p], tp = ltp[p], dx = lx[a] - lx[b], dy = ly[a] - ly[b] + ls[p];
                let d2 = dx * dx + dy * dy;
                if (d2 >= rcL2) continue;
                if (d2 < 3) d2 = 3;
                const i6 = 1 / (d2 * d2 * d2), c6 = 1 / (rc4 * rcL2);
                const u = a12[tp] / 12 * i6 * i6 - a6[tp] / 6 * i6;
                const uc = a12[tp] / 12 * c6 * c6 - a6[tp] / 6 * c6;
                lj += u - uc + fc[tp] * (d2 - rcL2) / 2;
            }
        }
        return { coulomb: coul, lj };
    }
}

const MODES = ['potential', 'charge', 'thermo'];

// A_ii = e(selfRadius = 1 A) keeps A positive definite (lambda_min 1.1 on the initial lattice) and sets the capacitance.
// Add before the Coulomb force: the charges it solves make that force the exact derivative of E = U_coul - sum q V.
// Each solve finds the charges the electrolyte induces at zero potential (s = -A^-1 phi) and each electrode's response to
// a unit potential (A^-1 1_L, A^-1 1_R); their sums form the 2 x 2 macro capacitance (as LAMMPS fix electrode), from which
// mode 'potential' fixes the potential difference, 'charge' the charge Q on the left electrode (-Q on the right), and
// 'thermo' moves Q as the thermo-potentiostat of Deissenbeck et al. (PRL 126, 136803, 2021), as LAMMPS fix electrode/thermo.
class ConstantPotential {
    constructor({ coulomb, left, right, potential = 0, every = 1, tolerance = 1e-6,
                  maxIterations = 200, selfRadius = 1.0, sites = 'surface', planeLeft, planeRight, invertEvery = 0,
                  mode = 'potential', charge = 0, temperature = 300, thermoTau = 100, rng = createRng() }) {
        if (!MODES.includes(mode)) throw new RangeError(`Unknown constant-potential mode: ${mode}`);
        if (!Number.isFinite(charge)) throw new RangeError('charge must be finite');
        if (!Number.isFinite(thermoTau) || thermoTau <= 0) throw new RangeError('thermoTau must be finite and positive');
        if (!Number.isInteger(every) || every <= 0) throw new RangeError('every must be a positive integer');
        if (!Number.isInteger(invertEvery) || invertEvery < 0) throw new RangeError('invertEvery must be a non-negative integer');
        if (!Number.isFinite(tolerance) || tolerance <= 0) throw new RangeError('tolerance must be finite and positive');
        if (!Number.isInteger(maxIterations) || maxIterations <= 0) throw new RangeError('maxIterations must be a positive integer');
        if (!Number.isFinite(selfRadius) || selfRadius < 0) throw new RangeError('selfRadius must be finite and non-negative');
        if (!['surface', 'all'].includes(sites)) throw new RangeError(`Unknown cpmSites: ${sites}`);
        if (!Number.isFinite(planeLeft) || !Number.isFinite(planeRight)) throw new RangeError('planeLeft and planeRight must be finite');
        this.coulomb       = coulomb;
        this.mode          = mode;
        this.targetCharge  = charge;
        this.temperature   = temperature;
        this.thermoTau     = thermoTau;
        this.rng           = rng;
        this.charge        = 0;
        this.potentialDifference = 0;
        this.vacuumCapacitance   = 0;
        this._steps        = 0;
        this.sites         = sites;
        this.planeLeft     = planeLeft;
        this.planeRight    = planeRight;
        this.every         = every;
        this.invertEvery   = invertEvery;
        this.tolerance     = tolerance;
        this.maxIterations = maxIterations;
        this.diag          = coulomb.energy(selfRadius);
        this.gold          = Int32Array.from([...left, ...right]);
        this.nLeft         = left.length;
        const n = this.gold.length;
        this.n    = n;
        this.volt = new Float64Array(n);
        this.phi  = new Float64Array(n);
        this.x    = new Float64Array(n);
        this.yL   = new Float64Array(n);
        this.yR   = new Float64Array(n);
        this.active  = new Int32Array(n);
        this.nActive = 0;
        this.siteChanges = 0;
        this._actA = new Int32Array(n);
        this._mask = new Uint8Array(n);
        this._cx = new Float64Array(n);
        this._cl = new Float64Array(n);
        this._cr = new Float64Array(n);
        this._onesL = new Float64Array(n);
        this._onesR = new Float64Array(n);
        this._r   = new Float64Array(n);
        this._p   = new Float64Array(n);
        this._Ap  = new Float64Array(n);
        this._b   = new Float64Array(n);
        this._rowStart = new Int32Array(n + 1);
        this._cols = new Int32Array(n * 64);
        this._vals = new Float64Array(n * 64);
        this._since = 0;
        this._stale = true;
        this.solves = 0;
        this.iterations = 0;
        this.failures = 0;
        this._ys = new Int32Array(3);
        this._chol = null;
        this._cholN = 0;
        this._cholL = null;
        this._cholR = null;
        this._factorAge = 0;
        this._needFactor = true;
        this.factorizations = 0;
        this.setPotential(potential);
    }

    setPotential(dV) {
        if (!Number.isFinite(dV)) throw new RangeError('potential must be finite');
        this.potential = dV;
        this.volt.fill(dV / 2, 0, this.nLeft);
        this.volt.fill(-dV / 2, this.nLeft);
        this._stale = true;
    }

    setCharge(Q) {
        if (!Number.isFinite(Q)) throw new RangeError('charge must be finite');
        this.mode = 'charge';
        this.targetCharge = Q;
        this._stale = true;
    }

    // Electrostatic energy of the electrode charges beyond the pair terms: self energy, and the work of the potentiostat
    // (-sum q V) at constant potential. Pair energy plus this is conserved when the charges are solved every step.
    energy(store) {
        const { charge } = store;
        let e = 0;
        for (let a = 0; a < this.n; a++) {
            const q = charge[this.gold[a]];
            e += 0.5 * this.diag * q * q;
            if (this.mode === 'potential') e -= q * this.volt[a];
        }
        return e;
    }

    setSites(mode) {
        if (!['surface', 'all'].includes(mode)) throw new RangeError(`Unknown cpmSites: ${mode}`);
        this.sites = mode;
        this._stale = true;
        this._needFactor = true;
    }

    invalidate() { this._stale = true; }

    apply(store, sim) {
        this._factorAge++;
        this._steps++;
        if (this._stale || ++this._since >= this.every) this.update(store, sim);
    }

    update(store, sim) {
        const bc = sim.boundary;
        if (bc?.periodicX ?? bc?.isPeriodic) {
            throw new Error('ConstantPotential needs a boundary that is not periodic in x');
        }
        const m = this._selectSites(store);
        const { charge } = store;
        for (let a = 0; a < this.n; a++) if (!this._mask[a]) charge[this.gold[a]] = 0;
        if (m === 0) {
            for (let a = 0; a < this.n; a++) charge[this.gold[a]] = 0;
            this._stale = false;
            this._since = 0;
            return;
        }
        const direct = this.invertEvery > 0 && this._refactor(store, sim, m);
        if (!direct) this._assemble(store, sim);
        this._electrolytePotential(store, sim);
        const { nLeft, _cx: cs, _cl: cl, _cr: cr, _b, _onesL, _onesR, phi, volt, _actA: actA } = this;
        let q0 = 0;
        for (let c = 0; c < m; c++) {
            const a = actA[c], left = a < nLeft;
            if (left) q0 += charge[this.gold[a]];
            _b[c] = -phi[c];
            _onesL[c] = left ? 1 : 0;
            _onesR[c] = left ? 0 : 1;
            cs[c] = this.x[a];
            cl[c] = this.yL[a];
            cr[c] = this.yR[a];
        }
        const elapsed = this._steps * sim.dt;
        this._steps = 0;
        this._since = 0;
        if (direct) {
            this._cholSolve(_b, cs);
            cl.set(this._cholL.subarray(0, m));
            cr.set(this._cholR.subarray(0, m));
        } else {
            const is = this._solve(cs, _b), il = this._solve(cl, _onesL), ir = this._solve(cr, _onesR);
            if (is < 0 || il < 0 || ir < 0) {
                this.failures++;
                this.x.fill(0); this.yL.fill(0); this.yR.fill(0);
                return;
            }
            this.iterations += is + il + ir;
        }
        let sL = 0, sR = 0, LL = 0, LR = 0, RL = 0, RR = 0;
        for (let c = 0; c < m; c++) {
            if (actA[c] < nLeft) { sL += cs[c]; LL += cl[c]; LR += cr[c]; } else { sR += cs[c]; RL += cl[c]; RR += cr[c]; }
        }
        if (!Number.isFinite(sL + sR + LL + LR + RL + RR)) { this.failures++; return; }
        const CLR = 0.5 * (LR + RL), det = LL * RR - CLR * CLR;
        this.vacuumCapacitance = det > 0 ? det / (LL + RR + 2 * CLR) : 0;
        let psiL, psiR;
        const atCharge = Q => {
            psiL = ((Q - sL) * RR - CLR * (-Q - sR)) / det;
            psiR = (LL * (-Q - sR) - CLR * (Q - sL)) / det;
        };
        if (this.mode === 'potential' || !(det > 0)) {
            const vL = volt[0], vR = volt[this.n - 1];
            const mu = (sL + sR + vL * (LL + RL) + vR * (LR + RR)) / (LL + LR + RL + RR);
            psiL = vL - mu;
            psiR = vR - mu;
        } else if (this.mode === 'charge') {
            atCharge(this.targetCharge);
        } else {
            atCharge(q0);
            const C0 = this.vacuumCapacitance, c = Math.exp(-elapsed / this.thermoTau);
            const kT = KB * this.temperature;
            const Q = q0 - C0 * (psiL - psiR - this.potential) * (1 - c) + Math.sqrt(Math.max(0, kT * C0 * (1 - c * c))) * this.rng.gaussian();
            atCharge(Q);
        }
        this.solves++;
        let qL = 0;
        for (let a = 0; a < this.n; a++) charge[this.gold[a]] = 0;
        for (let c = 0; c < m; c++) {
            const a = actA[c], q = cs[c] + psiL * cl[c] + psiR * cr[c];
            this.x[a] = cs[c];
            this.yL[a] = cl[c];
            this.yR[a] = cr[c];
            charge[this.active[c]] = q;
            if (a < nLeft) qL += q;
        }
        this.charge = qL;
        this.potentialDifference = psiL - psiR;
        this._stale = false;
    }

    _selectSites(store) {
        const { n, gold, nLeft, _mask: mask, _actA: actA, active } = this;
        const { x } = store;
        let comL = 0, comR = 0;
        if (this.sites === 'surface') {
            for (let a = 0; a < nLeft; a++) comL += x[gold[a]];
            for (let a = nLeft; a < n; a++) comR += x[gold[a]];
            comL = comL / nLeft + this.planeLeft;
            comR = comR / (n - nLeft) + this.planeRight;
        }
        const all = this.sites === 'all';
        let m = 0, changed = false;
        for (let a = 0; a < n; a++) {
            const xi = x[gold[a]];
            const on = (all || (a < nLeft ? xi > comL : xi < comR)) ? 1 : 0;
            if (on !== mask[a]) {
                changed = true;
                mask[a] = on;
                this.x[a] = 0;
                this.yL[a] = 0;
                this.yR[a] = 0;
            }
            if (on) { actA[m] = a; active[m++] = gold[a]; }
        }
        if (changed) this._needFactor = true;
        if (changed && this._selected) this.siteChanges++;
        this._selected = true;
        this.nActive = m;
        return m;
    }

    onResize() { this._stale = true; this._needFactor = true; }

    _solve(q, b) {
        const it = this._cg(q, b);
        if (it >= 0) return it;
        q.fill(0);
        return this._cg(q, b);
    }

    // Between factorizations the inverse is that of the gold positions at the last one, so the charges lag the gold motion slightly.
    _refactor(store, sim, m) {
        if (!this._needFactor && this._factorAge < this.invertEvery && this._cholN === m) return true;
        this._assemble(store, sim);
        if (!this._chol || this._chol.length < m * m) { this._chol = new Float64Array(m * m); this._cholL = new Float64Array(m); this._cholR = new Float64Array(m); }
        const L = this._chol.fill(0, 0, m * m), { diag, _rowStart, _cols, _vals } = this;
        for (let a = 0; a < m; a++) {
            L[a * m + a] = diag;
            for (let k = _rowStart[a], e = _rowStart[a + 1]; k < e; k++) L[_cols[k] * m + a] = _vals[k];
        }
        for (let j = 0; j < m; j++) {
            const rj = j * m;
            let d = L[rj + j];
            for (let k = 0; k < j; k++) d -= L[rj + k] * L[rj + k];
            if (!(d > 0)) { this._cholN = 0; this._needFactor = true; return false; }
            const ljj = Math.sqrt(d);
            L[rj + j] = ljj;
            for (let i = j + 1; i < m; i++) {
                const ri = i * m;
                let v = L[ri + j];
                for (let k = 0; k < j; k++) v -= L[ri + k] * L[rj + k];
                L[ri + j] = v / ljj;
            }
        }
        this._cholN = m;
        this._factorAge = 0;
        this._needFactor = false;
        this.factorizations++;
        const { _onesL, _onesR, _actA, nLeft } = this;
        for (let c = 0; c < m; c++) { _onesL[c] = _actA[c] < nLeft ? 1 : 0; _onesR[c] = 1 - _onesL[c]; }
        this._cholSolve(_onesL, this._cholL);
        this._cholSolve(_onesR, this._cholR);
        return true;
    }

    _cholSolve(b, out) {
        const L = this._chol, m = this._cholN;
        for (let i = 0; i < m; i++) {
            const ri = i * m;
            let v = b[i];
            for (let k = 0; k < i; k++) v -= L[ri + k] * out[k];
            out[i] = v / L[ri + i];
        }
        for (let i = m - 1; i >= 0; i--) {
            let v = out[i];
            for (let k = i + 1; k < m; k++) v -= L[k * m + i] * out[k];
            out[i] = v / L[i * m + i];
        }
    }

    _assemble(store, sim) {
        const { x, y } = store;
        const { nActive: n, active: gold, coulomb, _rowStart } = this;
        const rc2 = coulomb.rc2, H = sim.height;
        const bc = sim.boundary, wrap = bc?.isPeriodic ?? false;
        let cols = this._cols, vals = this._vals, nnz = 0;
        for (let a = 0; a < n; a++) {
            _rowStart[a] = nnz;
            const i = gold[a], xi = x[i], yi = y[i];
            if (nnz + n > cols.length) {
                const grown = new Int32Array(cols.length * 2), grownV = new Float64Array(cols.length * 2);
                grown.set(cols); grownV.set(vals);
                this._cols = cols = grown; this._vals = vals = grownV;
            }
            for (let b = a + 1; b < n; b++) {
                const j = gold[b];
                const dx = xi - x[j];
                if (dx * dx >= rc2) continue;
                let dy = yi - y[j];
                if (wrap) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 < rc2) { cols[nnz] = b; vals[nnz++] = coulomb.energyR2(d2); }
            }
        }
        _rowStart[n] = nnz;
    }

    _electrolytePotential(store, sim) {
        const { x, y, charge, count } = store;
        const { n, gold, active, nActive, coulomb, phi } = this;
        const rc = coulomb.rc, rc2 = coulomb.rc2, H = sim.height;
        const bc = sim.boundary, wrap = bc?.isPeriodic ?? false;

        if (!this._isGold || this._isGold.length < count) this._isGold = new Uint8Array(count);
        const isGold = this._isGold.fill(0);
        for (let a = 0; a < n; a++) isGold[gold[a]] = 1;

        const nx = Math.max(1, Math.floor(sim.width / rc));
        const ny = Math.max(1, Math.floor(sim.height / rc));
        const cellW = sim.width / nx, cellH = sim.height / ny;
        if (!this._head || this._head.length !== nx * ny) this._head = new Int32Array(nx * ny);
        if (!this._next || this._next.length < count) this._next = new Int32Array(count);
        const head = this._head.fill(-1), next = this._next;
        const cx = v => Math.min(nx - 1, Math.max(0, (v / cellW) | 0));
        const cy = v => Math.min(ny - 1, Math.max(0, (v / cellH) | 0));
        // Only sites within rc of an active gold atom contribute: skip the band between the electrodes.
        const mid = 0.5 * sim.width;
        let reachL = -Infinity, reachR = Infinity;
        for (let a = 0; a < nActive; a++) {
            const xa = x[active[a]];
            if (xa < mid) reachL = Math.max(reachL, xa + rc); else reachR = Math.min(reachR, xa - rc);
        }
        for (let j = 0; j < count; j++) {
            if (isGold[j] || charge[j] === 0) continue;
            if (x[j] > reachL && x[j] < reachR) continue;
            const c = cx(x[j]) * ny + cy(y[j]);
            next[j] = head[c];
            head[c] = j;
        }

        const ys = this._ys;
        for (let a = 0; a < nActive; a++) {
            const i = active[a], xi = x[i], yi = y[i];
            const ci = cx(xi), cj = cy(yi);
            let nys = 0;
            if (wrap && ny < 3) for (let k = 0; k < ny; k++) ys[nys++] = k;
            else for (let o = -1; o <= 1; o++) {
                const ay = wrap ? (cj + o + ny) % ny : cj + o;
                if (ay >= 0 && ay < ny) ys[nys++] = ay;
            }
            let v = 0;
            for (let ox = -1; ox <= 1; ox++) {
                const ax = ci + ox;
                if (ax < 0 || ax >= nx) continue;
                for (let m = 0; m < nys; m++) {
                    const ay = ys[m];
                    for (let j = head[ax * ny + ay]; j !== -1; j = next[j]) {
                        const dx = xi - x[j];
                        let dy = yi - y[j];
                        if (wrap) dy -= H * Math.round(dy / H);
                        const d2 = dx * dx + dy * dy;
                        if (d2 < rc2) v += charge[j] * coulomb.energyR2(d2);
                    }
                }
            }
            const p = coulomb.probe;
            if (p) {
                const pk = coulomb.probeKernel ?? coulomb;
                const dx = xi - p.x;
                let dy = yi - p.y;
                if (wrap) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 < pk.rc2) v += p.q * pk.energyR2(d2);
            }
            phi[a] = v;
        }
    }

    _matvec(v, out) {
        const { nActive: n, diag, _rowStart, _cols, _vals } = this;
        for (let a = 0; a < n; a++) out[a] = diag * v[a];
        for (let a = 0; a < n; a++) {
            const va = v[a];
            let s = 0;
            for (let k = _rowStart[a], e = _rowStart[a + 1]; k < e; k++) {
                const b = _cols[k], w = _vals[k];
                s += w * v[b];
                out[b] += w * va;
            }
            out[a] += s;
        }
    }

    _cg(q, b) {
        const { nActive: n, _r: r, _p: p, _Ap: Ap } = this;
        this._matvec(q, Ap);
        let rr = 0, bb = 0;
        for (let a = 0; a < n; a++) {
            r[a] = b[a] - Ap[a];
            p[a] = r[a];
            rr += r[a] * r[a];
            bb += b[a] * b[a];
        }
        if (!Number.isFinite(rr + bb)) return -1;
        const target = this.tolerance * this.tolerance * bb;
        let it = 0;
        while (rr > target && rr > 1e-300 && it < this.maxIterations) {
            this._matvec(p, Ap);
            let pAp = 0;
            for (let a = 0; a < n; a++) pAp += p[a] * Ap[a];
            if (!(pAp > 0) || !Number.isFinite(pAp)) return -1;
            const alpha = rr / pAp;
            let rn = 0;
            for (let a = 0; a < n; a++) {
                q[a] += alpha * p[a];
                r[a] -= alpha * Ap[a];
                rn += r[a] * r[a];
            }
            const beta = rn / rr;
            for (let a = 0; a < n; a++) p[a] = r[a] + beta * p[a];
            if (!Number.isFinite(rn)) return -1;
            rr = rn;
            it++;
        }
        return rr > target && rr > 1e-300 ? -1 : it;
    }
}

// Langevin thermostat - exact Ornstein-Uhlenbeck integrator for the O step of BAOAB.
// Stationary distribution: <v²> = kBT/m per component (equipartition). ✓
// FDT is enforced automatically: c2 is derived from c1 and temperature, not independent.
//
// Parameters:
//   temperature  - target temperature in Kelvin
//   gamma        - friction coefficient in 1/fs; typical range 0.001–0.1


class ThermalForce {
    constructor({ temperature = 300, gamma = 0.01, rng = createRng() } = {}) {
        this.rng         = rng;
        this.temperature = temperature; // K
        this.gamma       = gamma;       // 1/fs
        this.isLangevin  = true;        // signals BAOAB integrator to place this in the O slot
    }

    apply(store, sim) {
        const { vx, vy, mass, fixed, count } = store;
        const kBT  = KB * this.temperature;                        // kcal/mol
        const c1   = Math.exp(-this.gamma * (sim?.dt ?? 1));
        const c2sq = (1 - c1 * c1) * kBT * (sim?._fconv ?? FORCE_CONV); // Å²/fs² (mass-free)
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            const c2 = Math.sqrt(c2sq / mass[i]);
            vx[i] = c1 * vx[i] + c2 * this.rng.gaussian();
            vy[i] = c1 * vy[i] + c2 * this.rng.gaussian();
        }
    }
}

class GroupRecenter {
    constructor({ indices }) {
        this.indices = indices;
        this.x0      = null;
        this.y0      = null;
        this.yu      = null;
        this.M       = 0;
    }

    _init(store) {
        const n = this.indices.length;
        this.x0 = new Float64Array(n);
        this.y0 = new Float64Array(n);
        this.yu = new Float64Array(n);
        this.M  = 0;
        for (let k = 0; k < n; k++) {
            const i = this.indices[k];
            this.x0[k] = store.x[i];
            this.y0[k] = store.y[i];
            this.yu[k] = store.y[i];
            if (!store.fixed[i]) this.M += store.mass[i];
        }
    }

    _measure(store, sim) {
        let dx = 0, dy = 0, px = 0, py = 0;
        this.M = 0;
        for (let k = 0; k < this.indices.length; k++) {
            const i = this.indices[k];
            if (store.fixed[i]) continue;
            const m = store.mass[i];
            let ddy = store.y[i] - this.yu[k];
            if (sim.boundary.isPeriodic) ddy = sim.boundary.minImage(0, ddy, sim)[1];
            this.yu[k] += ddy;
            this.M += m;
            dx += m * (store.x[i] - this.x0[k]);
            dy += m * (this.yu[k] - this.y0[k]);
            px += m * store.vx[i];
            py += m * store.vy[i];
        }
        if (this.M === 0) return [0, 0, 0, 0];
        return [dx / this.M, dy / this.M, px / this.M, py / this.M];
    }

    apply(store, sim) {
        if (!this.x0) this._init(store);
        const [dx, dy, vcx, vcy] = this._measure(store, sim);
        for (let k = 0; k < this.indices.length; k++) {
            const i = this.indices[k];
            if (store.fixed[i]) continue;
            store.x[i] -= dx;
            store.y[i] -= dy;
            if (sim.boundary.isPeriodic) sim.boundary.applyPosition(store, i, sim);
            this.yu[k] -= dy;
            store.vx[i] -= vcx;
            store.vy[i] -= vcy;
        }
    }

    onRemove(i, last, store) {
        const kept = [];
        for (let k = 0; k < this.indices.length; k++) {
            if (this.indices[k] !== i) kept.push(k);
        }
        this.indices = kept.map(k => this.indices[k] === last ? i : this.indices[k]);
        if (this.x0) {
            this.x0 = Float64Array.from(kept, k => this.x0[k]);
            this.y0 = Float64Array.from(kept, k => this.y0[k]);
            this.yu = Float64Array.from(kept, k => this.yu[k]);
        }
    }

    onResize(sx, sy) {
        if (!this.x0) return;
        for (let k = 0; k < this.indices.length; k++) {
            this.x0[k] *= sx;
            this.y0[k] *= sy;
            this.yu[k] *= sy;
        }
    }

    offset(store, sim) {
        if (!this.x0) this._init(store);
        const [dx, dy] = this._measure(store, sim);
        return Math.hypot(dx, dy);
    }
}

class SlabBoundary {
    isPeriodic = true;
    periodicX = false;
    periodicY = true;

    constructor() {
        this._mi = new Float64Array(2);
        this.resets = 0;
    }

    applyPosition(store, i, sim) {
        const x = store.x[i];
        if (Number.isFinite(x)) {
            const period = 2 * sim.width;
            const fold = ((x % period) + period) % period;
            store.x[i] = fold > sim.width ? period - fold : fold;
            if (fold > sim.width) store.vx[i] = -store.vx[i];
        } else {
            this.resets++;
            store.x[i] = sim.width / 2;
            store.vx[i] = 0;
        }
        if (Number.isFinite(store.y[i])) {
            store.y[i] = ((store.y[i] % sim.height) + sim.height) % sim.height;
        } else {
            this.resets++;
            store.y[i] = sim.height / 2;
            store.vy[i] = 0;
        }
    }

    // Returns a reused Float64Array - read immediately, do not store the reference.
    minImage(dx, dy, sim) {
        this._mi[0] = dx;
        this._mi[1] = dy - sim.height * Math.round(dy / sim.height);
        return this._mi;
    }
}

// Windowed histograms with O(bins) updates and exact current-window means. A weight, if given, bins each
// particle with weight(store, i) instead of 1 (a charge profile, say).
class RollingProfile {
    constructor({ width, bin, window, groups, axis = 'x', classify, weight = null }) {
        this.width    = width;
        this.bin      = bin;
        this.groups   = groups;
        this.axis     = axis;
        this.classify = classify;
        this.weight   = weight;
        this.bins     = Math.ceil(width / bin);
        this.setWindow(window);
    }

    setWindow(window) {
        this.window  = window;
        this._cursor = 0;
        this._filled = 0;
        this._buffer = {};
        this._sums   = {};
        for (const group of this.groups) {
            this._buffer[group] = new Float64Array(window * this.bins);
            this._sums[group]   = new Float64Array(this.bins);
        }
    }

    push(hists) {
        const offset = this._cursor * this.bins;
        for (const group of this.groups) {
            const hist   = hists[group];
            const buffer = this._buffer[group];
            const sums   = this._sums[group];
            for (let b = 0; b < this.bins; b++) {
                sums[b] += hist[b] - buffer[offset + b];
                buffer[offset + b] = hist[b];
            }
        }
        this._cursor = (this._cursor + 1) % this.window;
        this._filled = Math.min(this._filled + 1, this.window);
    }

    // indices, if given, limits the scan to those store slots; the histograms are reused between calls.
    sample(store, indices = null) {
        if (!this._hists) {
            this._hists = {};
            for (const group of this.groups) this._hists[group] = new Float64Array(this.bins);
        }
        const hists = this._hists;
        for (const group of this.groups) hists[group].fill(0);
        const positions = store[this.axis];
        const n = indices ? indices.length : store.count;
        for (let k = 0; k < n; k++) {
            const i = indices ? indices[k] : k;
            const group = this.classify(store, i);
            if (group === null) continue;
            const position = positions[i];
            if (!(position >= 0 && position < this.width)) continue;
            hists[group][Math.floor(position / this.bin)] += this.weight ? this.weight(store, i) : 1;
        }
        this.push(hists);
    }

    mean(group) {
        const sums = this._sums[group];
        const out  = new Float64Array(this.bins);
        for (let b = 0; b < this.bins; b++) out[b] = sums[b] / (this._filled || 1);
        return out;
    }

    // The mean per unit area: span is the box length across the binned axis (the height for an x profile).
    density(group, span) {
        const out = this.mean(group), area = this.bin * span;
        for (let b = 0; b < this.bins; b++) out[b] /= area;
        return out;
    }
}

// Force-field parameters shared by the scenes and their renderer: Lennard-Jones epsilon in kcal/mol,
// sigma in Å, masses in amu, charges in e.

const ELECTRODE_FF = {
    Na: { epsilon: 0.08744, sigma: 2.4393, mass: 22.99,  q: 1 },
    Cl: { epsilon: 0.03559, sigma: 4.4777, mass: 35.45,  q: -1 },
    W:  { epsilon: 0.102,   sigma: 3.188,  mass: 18.015, q: 0 },
    Au: { epsilon: 5.29,    sigma: 2.629,  mass: 196.97, q: 0 },
};

const TIP3P = {
    rOH: 0.9572, angle: 104.52 * Math.PI / 180, qO: -0.83, qH: 0.415, mO: 15.9994, mH: 1.008,
    O: { epsilon: 0.102, sigma: 3.188 },
};
// The same terms refitted for the 2D water slab (charge scale 0.6, relaxed 2D slab, no constant potential) so
// that umbrella-sampled ion-gold free energies match the 3D profiles of AU_ION_3D, by the paper's first-order
// Lennard-Jones correction; Na already matches with the 3D terms.
const AU_ION_2D = { Na: { epsilon: 0.010, sigma: 3.735 }, Cl: { epsilon: 5.50, sigma: 2.612 } };

// Electrostatic potential across a slab, averaged over the periodic y, for charges binned along x.
// table[m] is the potential (energy per unit charge, the kernel's units) of a unit charge spread
// uniformly over one bin, averaged over a bin m bins away and over the box height: the y-average of the
// model's own pair energy, so a charge profile convolved with it gives the model's mean potential.
function yAveragedKernel(kernel, { bin, height }) {
    const rc = kernel.rc, M = Math.ceil(rc / bin), table = new Float64Array(M + 1);
    const nt = 1500, nu = 400;
    // g(d): the pair energy integrated over all y offsets at x distance d (Simpson's rule).
    const g = d => {
        const span2 = rc * rc - d * d;
        if (span2 <= 0) return 0;
        const T = Math.sqrt(span2), h = T / nt;
        let sum = kernel.energyR2(d * d) + kernel.energyR2(rc * rc);
        for (let i = 1; i < nt; i++) sum += (i % 2 ? 4 : 2) * kernel.energyR2(d * d + (i * h) ** 2);
        return 2 * sum * h / 3;
    };
    // Two bins uniformly filled are (m + u) bins apart with weight 1 - |u|, u in (-1, 1).
    for (let m = 0; m <= M; m++) {
        let sum = 0;
        for (let k = 0; k < nu; k++) {
            const u = -1 + (k + 0.5) * 2 / nu;
            sum += (1 - Math.abs(u)) * g(Math.abs(m + u) * bin);
        }
        table[m] = sum * 2 / nu / height;
    }
    return table;
}

// charge[j] is the charge in bin j (a mean over samples, say); returns the potential in each bin.
function potentialProfile(charge, table) {
    const n = charge.length, M = table.length - 1, out = new Float64Array(n);
    for (let j = 0; j < n; j++) {
        const q = charge[j];
        if (q === 0) continue;
        for (let i = Math.max(0, j - M), e = Math.min(n - 1, j + M); i <= e; i++) out[i] += q * table[Math.abs(i - j)];
    }
    return out;
}

const FF = { Au: ELECTRODE_FF.Au, Na: ELECTRODE_FF.Na, Cl: ELECTRODE_FF.Cl, O: TIP3P.O };
const LJ_TYPES = [FF.Au, FF.Na, FF.Cl, FF.O];
const LJ_INDEX = { Au: 0, Na: 1, Cl: 2, O: 3 };

// Marsaglia and Tsang (2000), shape a >= 1.
function randGamma(rng, a) {
    const randG = rng.gaussian;
    const d = a - 1 / 3, c = 1 / Math.sqrt(9 * d);
    for (;;) {
        let g, v;
        do { g = randG(); v = 1 + c * g; } while (v <= 0);
        v = v * v * v;
        const u = rng.random();
        if (u < 1 - 0.0331 * g * g * g * g) return d * v;
        if (Math.log(u) < 0.5 * g * g + d * (1 - v + Math.log(v))) return d * v;
    }
}

function sumSquaredGaussians(rng, n) {
    if (n >= 2) return 2 * randGamma(rng, n / 2);
    let sum = 0;
    for (let k = 0; k < n; k++) { const g = rng.gaussian(); sum += g * g; }
    return sum;
}

// Stochastic velocity rescaling (Bussi, Donadio and Parrinello, J. Chem. Phys. 126, 014101, 2007): the factor
// that takes kinetic energy K of nf degrees of freedom one step of length c = exp(-dt / tau) towards kT.
function rescaleFactor(rng, K, nf, kT, c) {
    if (nf <= 0 || !(K > 0)) return 1;
    const Kt = 0.5 * nf * kT, r = rng.gaussian();
    const Knew = K + (1 - c) * (Kt * (sumSquaredGaussians(rng, nf - 1) + r * r) / nf - K) + 2 * r * Math.sqrt(K * Kt / nf * (1 - c) * c);
    return Knew > 0 ? Math.sqrt(Knew / K) : 0;
}

const goldCache = new Map();

const goldenMin = (f, lo, hi, tol = 1e-7) => {
    const r = (Math.sqrt(5) - 1) / 2;
    let a = lo, b = hi, c = b - r * (b - a), d = a + r * (b - a), fc = f(c), fd = f(d);
    while (b - a > tol) {
        if (fc < fd) { b = d; d = c; fd = fc; c = b - r * (b - a); fc = f(c); }
        else { a = c; c = d; fc = fd; d = a + r * (b - a); fd = f(d); }
    }
    return (a + b) / 2;
};

// Energy minimum of the bare gold slab with the scene's shifted-force Lennard-Jones: rows periodic
// along y at `spacing` (optimised when null, as a cell relaxation) and layer gaps relaxed in x.
function relaxGoldSlab({ auLayers = 3, ljCutoff = 6, spacing = null } = {}) {
    positiveInt('auLayers', auLayers);
    positive('ljCutoff', ljCutoff);
    if (spacing !== null) positive('spacing', spacing);
    const key = `${auLayers},${ljCutoff},${spacing}`;
    if (goldCache.has(key)) return goldCache.get(key);
    const { epsilon, sigma } = FF.Au;
    const rc2 = ljCutoff * ljCutoff, s6 = sigma ** 6;
    const u = r2 => { const q = s6 / (r2 * r2 * r2); return 4 * epsilon * q * (q - 1); };
    const fcut = (48 * epsilon * s6 * s6) / rc2 ** 7 - (24 * epsilon * s6) / rc2 ** 4;
    const pair = r2 => (r2 < rc2 ? u(r2) - u(rc2) + fcut * (r2 - rc2) / 2 : 0);
    const energy = (a, gaps) => {
        const xs = [0];
        for (const g of gaps) xs.push(xs[xs.length - 1] + g);
        const kMax = Math.ceil(ljCutoff / a) + 1;
        let e = 0;
        for (let l = 0; l < auLayers; l++) for (let m = 0; m < auLayers; m++) {
            const dx2 = (xs[l] - xs[m]) ** 2;
            if (dx2 >= rc2) continue;
            const shift = 0.5 * ((l % 2) - (m % 2));
            for (let k = -kMax; k <= kMax; k++) {
                if (l === m && k === 0) continue;
                e += 0.5 * pair(dx2 + ((k + shift) * a) ** 2);
            }
        }
        return e / auLayers;
    };
    const relaxGaps = a => {
        const gaps = Array(auLayers - 1).fill(a * Math.sqrt(3) / 2);
        for (let sweep = 0; sweep < 50; sweep++) {
            let moved = 0;
            for (let g = 0; g < gaps.length; g++) {
                const old = gaps[g];
                gaps[g] = goldenMin(v => { gaps[g] = v; return energy(a, gaps); }, 0.5 * sigma, 1.5 * sigma);
                moved = Math.max(moved, Math.abs(gaps[g] - old));
            }
            if (moved < 1e-6) break;
        }
        return gaps;
    };
    const a = spacing ?? goldenMin(v => energy(v, relaxGaps(v)), 0.9 * sigma, 1.4 * sigma, 1e-6);
    const gaps = relaxGaps(a);
    const result = { spacing: a, gaps, energy: energy(a, gaps) };
    goldCache.set(key, result);
    return result;
}

const STATE_VERSION = 1;
const OVERLAP = 0.7;

function validateStart(start, p) {
    if (!start || typeof start !== 'object') throw new TypeError('start must be an object from exportState()');
    if (start.version !== STATE_VERSION) throw new RangeError(`Unsupported start version: ${start.version}`);
    for (const k of ['latticeA', 'auLayers', 'waterScale', 'ionScale']) {
        if (start[k] !== p[k]) throw new RangeError(`start was built with ${k} ${start[k]}, not ${p[k]}`);
    }
    if (!(start.width > 0 && start.height > 0)) throw new RangeError('start has no box');
    if (p.width > start.width || p.height > start.height) {
        throw new RangeError(`Box ${p.width} x ${p.height} is larger than the start ${start.width} x ${start.height}`);
    }
    const { water, ions, ionSpecies } = start;
    if (!Array.isArray(water) || water.length % 3 || !Array.isArray(ions) || !Array.isArray(ionSpecies) || ions.length !== 2 * ionSpecies.length) {
        throw new RangeError('start has malformed water or ion lists');
    }
    if (ionSpecies.some(k => k !== 'Na' && k !== 'Cl')) throw new RangeError('start has an unknown ion species');
    if (![...water, ...ions].every(Number.isFinite)) throw new RangeError('start has non-finite coordinates');
}

function cropStart(start, { width, height, xMin, xMax, gold, pairSigma }) {
    const half = width / 2, shift = width - start.width;
    const mapX = x => x < half ? x : x >= start.width - half ? x + shift : null;
    const items = [];
    for (let m = 0; m < start.water.length; m += 3) {
        const x = mapX(start.water[m]), y = start.water[m + 1];
        if (x !== null && y >= 0 && y < height) items.push({ kind: 'W', x, y, theta: start.water[m + 2] });
    }
    start.ionSpecies.forEach((kind, n) => {
        const x = mapX(start.ions[2 * n]), y = start.ions[2 * n + 1];
        if (x !== null && y >= 0 && y < height) items.push({ kind, x, y });
    });
    const typeOf = it => LJ_INDEX[it.kind === 'W' ? 'O' : it.kind];
    const oCom = 2 * TIP3P.mH * TIP3P.rOH * Math.cos(TIP3P.angle / 2) / (TIP3P.mO + 2 * TIP3P.mH);
    for (const it of items) {
        it.hx = it.kind === 'W' ? it.x - oCom * Math.cos(it.theta) : it.x;
        it.hy = it.kind === 'W' ? it.y - oCom * Math.sin(it.theta) : it.y;
    }
    const alive = new Uint8Array(items.length).fill(1);
    const close = (a, b, dx, dy) => {
        dy -= height * Math.round(dy / height);
        const r = OVERLAP * pairSigma(a, b);
        return dx * dx + dy * dy < r * r;
    };
    items.forEach((it, i) => {
        const t = typeOf(it);
        if (it.x < xMin || it.x > xMax) { alive[i] = 0; return; }
        for (const g of gold) if (close(t, 0, it.hx - g.x, it.hy - g.y)) { alive[i] = 0; break; }
    });
    for (let i = 0; i < items.length; i++) {
        if (!alive[i]) continue;
        for (let j = i + 1; j < items.length; j++) {
            if (!alive[j] || !alive[i]) continue;
            const a = items[i], b = items[j];
            if (!close(typeOf(a), typeOf(b), a.hx - b.hx, a.hy - b.hy)) continue;
            if (a.kind !== 'W' && b.kind === 'W') alive[j] = 0; else alive[i] = 0;
        }
    }
    const waterPos = [], ionList = [];
    items.forEach((it, i) => { if (alive[i]) (it.kind === 'W' ? waterPos : ionList).push(it); });
    const excess = ionList.filter(it => it.kind === 'Na').length - ionList.filter(it => it.kind === 'Cl').length;
    if (excess !== 0) {
        const species = excess > 0 ? 'Na' : 'Cl';
        const drop = new Set(ionList.filter(it => it.kind === species)
            .sort((p, q) => Math.abs(p.x - half) - Math.abs(q.x - half)).slice(0, Math.abs(excess)));
        return { waterPos, ionList: ionList.filter(it => !drop.has(it)) };
    }
    return { waterPos, ionList };
}

const positive = (name, v) => {
    if (!Number.isFinite(v) || v <= 0) throw new RangeError(`${name} must be finite and positive`);
};
const nonNegative = (name, v) => {
    if (!Number.isFinite(v) || v < 0) throw new RangeError(`${name} must be finite and non-negative`);
};
const positiveInt0 = (name, v) => {
    if (!Number.isInteger(v) || v < 0) throw new RangeError(`${name} must be a non-negative integer`);
};
const positiveInt = (name, v) => {
    if (!Number.isInteger(v) || v <= 0) throw new RangeError(`${name} must be a positive integer`);
};

function createWaterSlab({
    width, height,
    dt = 2.0, temperature = 300, thermostat: thermostatKind = 'csvr', tau = 100, gamma = 0.005, ionGamma = 0.01, maxSpeed = 0.05,
    waterDensity = 0.08, pairsPerWater = 1 / 22,
    waterScale = 0.6, ionScale = 0.6, ionMassScale = 1,
    coulombCutoff = 6, coulombAlpha = 0.2, ljCutoff = 6, skin = 2.5, shellEvery = 2, thermostatEvery = 6,
    auLayers = 3, latticeA = null,
    electrodeMode = 'anchored', charge = 0.5,
    chargeMode = 'potential', potential = 0, electrodeCharge = 0, thermoTau = 100, cpmEvery = 1, cpmSites = 'surface', cpmInvertEvery = 0,
    ionBin = 1.0, waterBin = 0.5, window = 900,
    selfRadius = 1.0,
    cursorSigma = 4.0, cursorEpsilon = 3.0, cursorCharge = 1, cursorCutoff = 8, cursorGrowSteps = 40,
    start = null, healSteps = null, auIon = AU_ION_2D, seed,
} = {}) {
    const rng = createRng(seed);
    const randG = rng.gaussian;
    for (const [name, v] of Object.entries({ width, height, dt, coulombCutoff, ljCutoff, maxSpeed, ionMassScale, cursorSigma, cursorCutoff })) positive(name, v);
    positiveInt('auLayers', auLayers);
    if (latticeA === null) latticeA = relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff }).spacing;
    positive('latticeA', latticeA);
    for (const [name, v] of Object.entries({ coulombAlpha, temperature, cursorEpsilon, gamma, ionGamma, waterDensity, pairsPerWater, waterScale, ionScale, skin })) nonNegative(name, v);
    for (const [name, v] of Object.entries({ auLayers, cpmEvery, shellEvery, thermostatEvery })) positiveInt(name, v);
    if (!['csvr', 'langevin'].includes(thermostatKind)) throw new RangeError(`Unknown thermostat: ${thermostatKind}`);
    positive('tau', tau);
    if (!Number.isFinite(charge)) throw new RangeError('charge must be finite');
    if (!Number.isFinite(potential)) throw new RangeError('potential must be finite');
    if (!['uniform', 'potential', 'charge', 'thermo'].includes(chargeMode)) throw new RangeError(`Unknown charge mode: ${chargeMode}`);
    if (!Number.isFinite(electrodeCharge)) throw new RangeError('electrodeCharge must be finite');
    positive('thermoTau', thermoTau);
    if (!['surface', 'all'].includes(cpmSites)) throw new RangeError(`Unknown cpmSites: ${cpmSites}`);
    if (!['anchored', 'frozen', 'recenter'].includes(electrodeMode)) throw new RangeError(`Unknown electrode mode: ${electrodeMode}`);
    if (!Number.isFinite(cursorCharge)) throw new RangeError('cursorCharge must be finite');
    positiveInt0('cursorGrowSteps', cursorGrowSteps);
    if (healSteps !== null) nonNegative('healSteps', healSteps);
    const ljPairs = [];
    if (auIon !== null) {
        for (const ion of ['Na', 'Cl']) {
            const p = auIon[ion];
            if (!p) throw new RangeError(`auIon needs ${ion}`);
            positive(`auIon.${ion}.sigma`, p.sigma);
            nonNegative(`auIon.${ion}.epsilon`, p.epsilon);
            ljPairs.push({ types: [LJ_INDEX.Au, LJ_INDEX[ion]], epsilon: p.epsilon, sigma: p.sigma });
        }
    }
    const pairSigma = (a, b) => ljPairs.find(p => (p.types[0] === a && p.types[1] === b) || (p.types[0] === b && p.types[1] === a))?.sigma
        ?? 0.5 * (LJ_TYPES[a].sigma + LJ_TYPES[b].sigma);
    if (start) validateStart(start, { width, height, latticeA, auLayers, waterScale, ionScale });
    if (height < 3 * (Math.max(coulombCutoff, ljCutoff) + skin)) {
        throw new RangeError('height must be at least 3 times (largest cutoff + skin)');
    }

    const nRows = Math.max(3, Math.round(height / latticeA));
    const ySp = height / nRows;
    // The two electrodes are halves of one slab of 2 * auLayers layers that continues through the
    // x boundary, in ABAB stacking, so the back layers face each other across the relaxed central gap.
    const { gaps } = relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, spacing: ySp });
    const layerX = [gaps[auLayers - 1] / 2];
    for (let k = 0; k < auLayers - 1; k++) layerX.push(layerX[k] + gaps[auLayers + k]);
    const surfGap = gaps[2 * auLayers - 2];
    const surfXL = layerX[auLayers - 1], surfXR = width - surfXL;
    if (surfXR - surfXL - 5.2 <= 0) throw new RangeError('Electrode geometry leaves no positive fluid extent');

    const sim = new Simulation({ count: 0, width, height, boundary: new SlabBoundary(), dt, maxSpeed });
    const store = sim.store;
    const electrodes = { left: [], right: [] };
    const surfL = [], surfR = [], backL = [], backR = [];
    const addAu = (xpos, layer, side) => {
        const shift = (layer + (side === 'right' ? 1 : 0)) % 2 ? 0.5 : 0;
        for (let row = 0; row < nRows; row++) {
            const i = store.add({
                x: xpos, y: (row + shift) * ySp,
                mass: FF.Au.mass, species: 'Au', radius: FF.Au.sigma / 2, charge: 0, fixed: false,
            });
            electrodes[side].push(i);
            if (layer === 0) (side === 'left' ? backL : backR).push(i);
            if (layer === auLayers - 1) (side === 'left' ? surfL : surfR).push(i);
        }
    };
    for (let layer = 0; layer < auLayers; layer++) addAu(layerX[layer], layer, 'left');
    for (let layer = 0; layer < auLayers; layer++) addAu(width - layerX[layer], layer, 'right');
    const nAu = store.count;

    let waterPos, ionList;
    if (start) {
        const gold = [];
        for (let i = 0; i < nAu; i++) gold.push({ x: store.x[i], y: store.y[i] });
        ({ waterPos, ionList } = cropStart(start, { width, height, xMin: surfXL, xMax: surfXR, gold, pairSigma }));
    } else {
        const fx0 = surfXL + 2.6, fx1 = surfXR - 2.6;
        const nW0 = Math.round((fx1 - fx0) * height * waterDensity), nPair = Math.round(nW0 * pairsPerWater);
        const kinds = [];
        for (let i = 0; i < nPair; i++) kinds.push('Na', 'Cl');
        for (let i = 0; i < nW0; i++) kinds.push('W');
        for (let i = kinds.length - 1; i > 0; i--) {
            const j = (rng.random() * (i + 1)) | 0;
            [kinds[i], kinds[j]] = [kinds[j], kinds[i]];
        }
        const cols = Math.ceil(Math.sqrt(kinds.length * (fx1 - fx0) / height));
        const rows = Math.ceil(kinds.length / cols);
        const slot = n => ({
            x: fx0 + ((n % cols) + 0.5 + (rng.random() - 0.5) * 0.3) * (fx1 - fx0) / cols,
            y: (((n / cols) | 0) + 0.5 + (rng.random() - 0.5) * 0.3) * height / rows,
        });
        waterPos = [];
        ionList = [];
        kinds.forEach((kind, n) => {
            const p = slot(n);
            if (kind === 'W') waterPos.push(p); else ionList.push({ kind, ...p });
        });
    }
    const nW = waterPos.length;
    for (const { kind, x: ix, y: iy } of ionList) {
        store.add({
            x: ix, y: iy, mass: FF[kind].mass * ionMassScale, species: kind, radius: FF[kind].sigma / 2,
            charge: FF[kind].q * ionScale, fixed: false,
        });
    }
    const nIon = store.count - nAu;
    const cur = store.add({
        x: 0, y: 0, mass: 1, species: 'P', radius: cursorSigma / 2,
        charge: 0, fixed: true,
    });
    const nPoint = store.count;

    const { rOH, angle, mO, mH } = TIP3P;
    const qO = TIP3P.qO * waterScale, qH = TIP3P.qH * waterScale;
    const M = mO + 2 * mH;
    const hx = rOH * Math.cos(angle / 2), hy = rOH * Math.sin(angle / 2);
    const com = 2 * mH * hx / M;
    const offX = Float64Array.of(-com, hx - com, hx - com), offY = Float64Array.of(0, hy, -hy);
    const Iz = mO * com * com + 2 * mH * ((hx - com) ** 2 + hy * hy);

    const oIndex = new Int32Array(nW), hIndex = new Int32Array(2 * nW);
    for (let b = 0; b < nW; b++) {
        oIndex[b] = store.add({ x: 0, y: 0, mass: mO, species: 'O', radius: FF.O.sigma / 2, charge: qO, fixed: true });
    }
    for (let b = 0; b < nW; b++) {
        for (let k = 0; k < 2; k++) {
            hIndex[2 * b + k] = store.add({ x: 0, y: 0, mass: mH, species: 'H', radius: 0.5, charge: qH, fixed: true });
        }
    }
    const total = store.count;
    for (const k of ['x', 'y', 'vx', 'vy', 'fx', 'fy', 'mass', 'charge', 'radius']) {
        const wide = new Float64Array(store._cap);
        wide.set(store[k]);
        store[k] = wide;
    }

    const molId = new Int32Array(total).fill(-1);
    for (let b = 0; b < nW; b++) molId[oIndex[b]] = molId[hIndex[2 * b]] = molId[hIndex[2 * b + 1]] = b;
    const ljType = new Int32Array(total).fill(-1);
    for (let i = 0; i < total; i++) ljType[i] = LJ_INDEX[store.species[i]] ?? -1;
    const alwaysCharged = new Uint8Array(total);
    for (let i = 0; i < nAu; i++) alwaysCharged[i] = 1;
    const anchored = new Uint8Array(total);

    const body = {
        count: nW, mass: M, inertia: Iz, o: oIndex, h: hIndex,
        x: new Float64Array(nW), y: new Float64Array(nW), theta: new Float64Array(nW),
        vx: new Float64Array(nW), vy: new Float64Array(nW), omega: new Float64Array(nW),
    };
    const { x: bx, y: by, theta: th, vx: bvx, vy: bvy, omega: om } = body;
    const cb = new Float64Array(nW), sb = new Float64Array(nW);
    const bfx = new Float64Array(nW), bfy = new Float64Array(nW), btau = new Float64Array(nW);
    waterPos.forEach((p, b) => { bx[b] = p.x; by[b] = p.y; th[b] = p.theta ?? rng.random() * 2 * Math.PI; });

    if (cursorCutoff > height / 2) throw new RangeError('cursorCutoff must not exceed height / 2');
    for (const t of LJ_TYPES) {
        if (0.5 * (t.sigma + cursorSigma) * 2 ** (1 / 6) >= cursorCutoff) throw new RangeError('cursorSigma puts the repulsive core beyond cursorCutoff');
    }
    const coulomb = new DSFKernel({ cutoff: coulombCutoff, alpha: coulombAlpha });
    const cursorKernel = new DSFKernel({ cutoff: cursorCutoff });
    coulomb.probeKernel = cursorKernel;
    const pairs = new PackedPairForce({
        kernel: coulomb, ljCutoff, skin, shellEvery, ljType, ljTypes: LJ_TYPES, ljPairs, molId, alwaysCharged, anchored,
    });
    const thermostat = new ThermalForce({ temperature, gamma: ionGamma, rng });
    const meanX = list => list.reduce((t, i) => t + store.x[i], 0) / list.length;
    const cpm = chargeMode !== 'uniform'
        ? new ConstantPotential({
            coulomb, left: electrodes.left, right: electrodes.right, potential, every: cpmEvery, sites: cpmSites, selfRadius, invertEvery: cpmInvertEvery,
            mode: chargeMode, charge: electrodeCharge, temperature, thermoTau, rng,
            planeLeft: surfXL - surfGap / 2 - meanX(electrodes.left),
            planeRight: surfXR + surfGap / 2 - meanX(electrodes.right),
        })
        : null;

    const profiles = {
        ions: new RollingProfile({
            width, bin: ionBin, window, groups: ['Na', 'Cl'],
            classify: (s, i) => s.species[i] === 'Na' || s.species[i] === 'Cl' ? s.species[i] : null,
        }),
        water: new RollingProfile({
            width, bin: waterBin, window, groups: ['W'],
            classify: (s, i) => s.species[i] === 'O' ? 'W' : null,
        }),
        charge: new RollingProfile({
            width, bin: waterBin, window, groups: ['q'],
            classify: (s, i) => (i === cur ? null : 'q'), weight: (s, i) => s.charge[i],
        }),
    };
    const chargeSamples = new Float64Array(window);
    let chargeSampled = 0, potentialTable = null;

    const ionSlots = Int32Array.from({ length: nIon }, (_, k) => nAu + k);
    const stats = { bodyResets: 0, speedCaps: 0, omegaCaps: 0 };
    // heat: energy the thermostats put in; work: energy the moving cursor put in; epoch: counts discrete external changes
    // (settings, cursor on, off or growing, relax), across which the conserved energy jumps.
    const account = { heat: 0, work: 0, epoch: 0 };
    const bump = () => { account.epoch++; };
    const state = { gamma, maxOmega: 0.3, thermostat: thermostatKind };
    let thermoCount = 0, timeFs = 0;
    const { x, y, vx, vy, fx, fy, mass, fixed } = store;

    let recenterConstraints = [];
    const setElectrodeMode = mode => {
        bump();
        if (!['anchored', 'frozen', 'recenter'].includes(mode)) throw new RangeError(`Unknown electrode mode: ${mode}`);
        for (const constraint of recenterConstraints) sim.removeConstraint(constraint);
        recenterConstraints = [];
        const gold = [...electrodes.left, ...electrodes.right];
        for (const i of gold) { fixed[i] = 0; anchored[i] = 0; }
        if (mode === 'recenter') {
            for (const indices of [electrodes.left, electrodes.right]) {
                const constraint = new GroupRecenter({ indices });
                recenterConstraints.push(constraint);
                sim.addConstraint(constraint);
            }
        } else {
            for (const i of mode === 'frozen' ? gold : [...backL, ...backR]) {
                fixed[i] = 1; anchored[i] = 1; vx[i] = 0; vy[i] = 0;
            }
        }
        pairs.invalidate();
    };

    // The water geometry is symmetric: offY[0] = 0, offX[2] = offX[1], offY[2] = -offY[1].
    const oOff = offX[0], hOffX = offX[1], hOffY = offY[1];
    const wrapY = v => {
        if (v >= 0 && v < height) return v;
        const r = v % height + (v < 0 ? height : 0);
        return r < height || r !== r ? r : 0;
    };

    const syncSites = () => {
        for (let b = 0; b < nW; b++) {
            const c = Math.cos(th[b]), s = Math.sin(th[b]);
            cb[b] = c; sb[b] = s;
            const X = bx[b], Y = by[b], ax = c * hOffX, ay = s * hOffX, ex = s * hOffY, ey = c * hOffY;
            let i = oIndex[b];
            x[i] = X + c * oOff; y[i] = wrapY(Y + s * oOff);
            i = hIndex[2 * b];
            x[i] = X + ax - ex; y[i] = wrapY(Y + ay + ey);
            i = hIndex[2 * b + 1];
            x[i] = X + ax + ex; y[i] = wrapY(Y + ay - ey);
        }
    };

    const gatherForces = () => {
        for (let b = 0; b < nW; b++) {
            const c = cb[b], s = sb[b];
            const o = oIndex[b], h1 = hIndex[2 * b], h2 = hIndex[2 * b + 1];
            const ax = c * hOffX, ay = s * hOffX, ex = s * hOffY, ey = c * hOffY;
            bfx[b] = fx[o] + fx[h1] + fx[h2];
            bfy[b] = fy[o] + fy[h1] + fy[h2];
            btau[b] = c * oOff * fy[o] - s * oOff * fx[o]
                + (ax - ex) * fy[h1] - (ay + ey) * fx[h1]
                + (ax + ex) * fy[h2] - (ay - ey) * fx[h2];
        }
    };

    let bias = null;
    const computeForces = () => {
        store.resetForces();
        if (cpm) cpm.apply(store, sim);
        pairs.apply(store, sim);
        if (cursorState.on) cursorForces();
        if (bias) bias(store, sim);
        gatherForces();
    };

    const kick = h => {
        const k = h * FORCE_CONV;
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            vx[i] += k * fx[i] / mass[i];
            vy[i] += k * fy[i] / mass[i];
        }
        for (let b = 0; b < nW; b++) {
            bvx[b] += k * bfx[b] / M; bvy[b] += k * bfy[b] / M; om[b] += k * btau[b] / Iz;
        }
    };

    const drift = h => {
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            x[i] += h * vx[i]; y[i] += h * vy[i];
        }
        for (let b = 0; b < nW; b++) { bx[b] += h * bvx[b]; by[b] += h * bvy[b]; th[b] += h * om[b]; }
    };

    const guards = () => {
        const mv2 = sim.maxSpeed * sim.maxSpeed;
        for (let b = 0; b < nW; b++) {
            if (!Number.isFinite(bvx[b] + bvy[b] + om[b] + bx[b] + by[b] + th[b])) {
                stats.bodyResets++;
                bvx[b] = bvy[b] = om[b] = 0;
                bfx[b] = bfy[b] = btau[b] = 0;
                if (!Number.isFinite(bx[b] + by[b] + th[b])) { bx[b] = width / 2; by[b] = height / 2; th[b] = 0; }
            }
            const s2 = bvx[b] * bvx[b] + bvy[b] * bvy[b];
            if (s2 > mv2) { const f = sim.maxSpeed / Math.sqrt(s2); bvx[b] *= f; bvy[b] *= f; stats.speedCaps++; }
            if (Math.abs(om[b]) > state.maxOmega) { om[b] = Math.sign(om[b]) * state.maxOmega; stats.omegaCaps++; }
        }
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            if (!Number.isFinite(vx[i] + vy[i])) { vx[i] = vy[i] = fx[i] = fy[i] = 0; stats.speedCaps++; continue; }
            const s2 = vx[i] * vx[i] + vy[i] * vy[i];
            if (s2 > mv2) { const f = sim.maxSpeed / Math.sqrt(s2); vx[i] *= f; vy[i] *= f; stats.speedCaps++; }
        }
    };

    const thermalizeVelocities = () => {
        const dtT = sim.dt * thermostatEvery, kBT = KB * thermostat.temperature * FORCE_CONV;
        if (state.thermostat === 'langevin') {
            thermostat.apply(store, { dt: dtT, _fconv: FORCE_CONV });
            const c1 = Math.exp(-state.gamma * dtT), g = 1 - c1 * c1;
            const sv = Math.sqrt(g * kBT / M), sw = Math.sqrt(g * kBT / Iz);
            for (let b = 0; b < nW; b++) {
                bvx[b] = c1 * bvx[b] + sv * randG();
                bvy[b] = c1 * bvy[b] + sv * randG();
                om[b] = c1 * om[b] + sw * randG();
            }
            return;
        }
        const c = Math.exp(-dtT / tau);
        let kt = 0, kr = 0;
        for (let b = 0; b < nW; b++) { kt += bvx[b] * bvx[b] + bvy[b] * bvy[b]; kr += om[b] * om[b]; }
        const at = rescaleFactor(rng, 0.5 * M * kt, 2 * nW, kBT, c), ar = rescaleFactor(rng, 0.5 * Iz * kr, nW, kBT, c);
        for (let b = 0; b < nW; b++) { bvx[b] *= at; bvy[b] *= at; om[b] *= ar; }
        for (const [lo, hi] of [[0, nAu], [nAu, nPoint]]) {
            let k = 0, n = 0;
            for (let i = lo; i < hi; i++) {
                if (fixed[i]) continue;
                k += mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
                n++;
            }
            const a = rescaleFactor(rng, 0.5 * k, 2 * n, kBT, c);
            for (let i = lo; i < hi; i++) if (!fixed[i]) { vx[i] *= a; vy[i] *= a; }
        }
    };

    const wrap = () => {
        const W = width, H = height, period = 2 * W;
        for (let b = 0; b < nW; b++) {
            const X = bx[b], Y = by[b];
            if (X >= 0 && X <= W && Y >= 0 && Y < H) continue;
            const fold = ((X % period) + period) % period;
            if (Number.isFinite(fold)) {
                if (fold > W) { bx[b] = period - fold; bvx[b] = -bvx[b]; } else bx[b] = fold;
                by[b] = ((Y % H) + H) % H;
            }
        }
        for (let i = 0; i < nPoint; i++) {
            const xx = x[i], yy = y[i];
            if (!(xx >= 0 && xx <= W && yy >= 0 && yy < H)) sim.boundary.applyPosition(store, i, sim);
        }
    };

    const siteVelocities = () => {
        for (let b = 0; b < nW; b++) {
            const c = cb[b], s = sb[b], w = om[b], vX = bvx[b], vY = bvy[b];
            const ax = c * hOffX, ay = s * hOffX, ex = s * hOffY, ey = c * hOffY;
            let i = oIndex[b];
            vx[i] = vX - w * s * oOff; vy[i] = vY + w * c * oOff;
            i = hIndex[2 * b];
            vx[i] = vX - w * (ay + ey); vy[i] = vY + w * (ax - ex);
            i = hIndex[2 * b + 1];
            vx[i] = vX - w * (ay - ey); vy[i] = vY + w * (ax + ex);
        }
    };

    const thermalize = () => {
        const k0 = kinetic().total;
        thermalizeVelocities();
        account.heat += kinetic().total - k0;
    };

    const advance = () => {
        const h = 0.5 * sim.dt;
        kick(h);
        drift(h);
        if (++thermoCount % thermostatEvery === 0) thermalize();
        drift(h);
        wrap();
        for (const c of recenterConstraints) c.apply(store, sim);
        syncSites();
        const fpx = cursorState.fx, fpy = cursorState.fy, moved = moveCursor();
        computeForces();
        if (moved) account.work += 0.5 * ((fpx + cursorState.fx) * moved.dx + (fpy + cursorState.fy) * moved.dy);
        kick(h);
        guards();
        siteVelocities();
    };

    const setCharge = q => {
        bump();
        if (cpm) throw new Error("setCharge needs chargeMode 'uniform'; use setPotential or setElectrodeCharge");
        if (!Number.isFinite(q)) throw new RangeError('charge must be finite');
        for (const i of surfL) store.charge[i] = q;
        for (const i of surfR) store.charge[i] = -q;
    };
    const setPotential = dV => {
        bump();
        if (!cpm || cpm.mode === 'charge') throw new Error("setPotential needs chargeMode 'potential' or 'thermo'");
        cpm.setPotential(dV);
        cpm.update(store, sim);
    };
    const setElectrodeCharge = Q => {
        bump();
        if (!cpm || cpm.mode !== 'charge') throw new Error("setElectrodeCharge needs chargeMode 'charge'");
        cpm.setCharge(Q);
        cpm.update(store, sim);
    };
    const setTemperature = T => {
        if (!Number.isFinite(T) || T < 0) throw new RangeError('temperature must be finite and non-negative');
        thermostat.temperature = T;
        if (cpm) cpm.temperature = T;
    };

    const setCpmSites = mode => {
        bump();
        if (!cpm) throw new Error("setCpmSites needs a constant-potential charge mode");
        cpm.setSites(mode);
        cpm.update(store, sim);
    };
    const cursorRc2 = cursorCutoff * cursorCutoff;
    const cA12 = new Float64Array(4), cA6 = new Float64Array(4), cFc = new Float64Array(4);
    const cursorState = { on: false, grow: 1, scale: 1, q: cursorCharge, tx: 0, ty: 0, left: 0, dx: 0, dy: 0, fx: 0, fy: 0 };
    const probe = { x: 0, y: 0, q: 0 };

    const setCursorScale = s => {
        cursorState.scale = s;
        const sig = cursorSigma * s;
        for (let t = 0; t < 4; t++) {
            const m = ljMix(LJ_TYPES[t], { sigma: sig, epsilon: cursorEpsilon });
            const s6 = m.sigma ** 6;
            cA12[t] = 48 * m.epsilon * s6 * s6;
            cA6[t] = 24 * m.epsilon * s6;
            cFc[t] = cA12[t] / cursorRc2 ** 7 - cA6[t] / cursorRc2 ** 4;
        }
        probe.q = cursorState.q * s;
    };
    const setCursorCharge = q => {
        bump();
        if (!Number.isFinite(q)) throw new RangeError('cursor charge must be finite');
        cursorState.q = q;
        probe.q = q * cursorState.scale;
        if (cpm) cpm.invalidate();
    };

    const cursorForces = () => {
        const px = x[cur], py = y[cur], q = probe.q;
        let sx = 0, sy = 0;
        const tab = cursorKernel.table, tn = cursorKernel.n, scale = tn / cursorRc2;
        for (let i = 0; i < total; i++) {
            if (i === cur) continue;
            const dx = x[i] - px;
            if (dx * dx >= cursorRc2) continue;
            let dy = y[i] - py;
            dy -= height * Math.round(dy / height);
            const d2 = dx * dx + dy * dy;
            if (d2 >= cursorRc2) continue;
            let f = 0;
            const t = ljType[i];
            if (t >= 0) {
                const r2 = d2 < 3 ? 3 : d2, r2i = 1 / r2, r6i = r2i * r2i * r2i;
                f += r2i * (cA12[t] * r6i * r6i - cA6[t] * r6i) - cFc[t];
            }
            if (store.charge[i] !== 0) {
                const u = d2 * scale, k = u | 0;
                f += q * store.charge[i] * (tab[k] + (tab[k + 1] - tab[k]) * (u - k));
            }
            fx[i] += f * dx; fy[i] += f * dy;
            sx += f * dx; sy += f * dy;
        }
        cursorState.fx = sx; cursorState.fy = sy;
    };

    const moveCursor = () => {
        const c = cursorState;
        if (!c.on) return null;
        let moved = null;
        if (c.left > 0) {
            c.left--;
            const x0 = x[cur], y0 = y[cur];
            x[cur] = c.left === 0 ? c.tx : x[cur] + c.dx;
            y[cur] = c.left === 0 ? c.ty : wrapY(y[cur] + c.dy);
            let dy = y[cur] - y0;
            dy -= height * Math.round(dy / height);
            moved = { dx: x[cur] - x0, dy };
        }
        if (c.grow < cursorGrowSteps) { setCursorScale(++c.grow / cursorGrowSteps); bump(); }
        probe.x = x[cur]; probe.y = y[cur];
        return moved;
    };

    const setProbe = (p, steps = 1) => {
        const c = cursorState;
        if (p === null || p === undefined) {
            if (!c.on) return;
            c.on = false;
            coulomb.probe = null;
            c.fx = c.fy = 0;
            bump();
        } else {
            for (const k of ['x', 'y']) if (!Number.isFinite(p[k])) throw new RangeError(`probe ${k} must be finite`);
            positiveInt('steps', steps);
            c.tx = Math.min(width, Math.max(0, p.x));
            c.ty = ((p.y % height) + height) % height;
            if (c.on) {
                let dy = c.ty - y[cur];
                dy -= height * Math.round(dy / height);
                c.left = steps; c.dx = (c.tx - x[cur]) / steps; c.dy = dy / steps;
                return;
            }
            c.on = true;
            c.left = 0;
            x[cur] = c.tx; y[cur] = c.ty;
            c.grow = 0;
            setCursorScale(cursorGrowSteps > 0 ? 0 : 1);
            if (cursorGrowSteps === 0) c.grow = 1;
            probe.x = c.tx; probe.y = c.ty;
            coulomb.probe = probe;
            c.fx = c.fy = 0;
            bump();
        }
        if (cpm) cpm.invalidate();
    };

    const probeEnergy = () => {
        if (!cursorState.on) return 0;
        const px = x[cur], py = y[cur], q = probe.q, rc6 = cursorRc2 ** 3;
        let e = 0;
        for (let i = 0; i < total; i++) {
            if (i === cur) continue;
            const dx = x[i] - px;
            if (dx * dx >= cursorRc2) continue;
            let dy = y[i] - py;
            dy -= height * Math.round(dy / height);
            const d2 = dx * dx + dy * dy;
            if (d2 >= cursorRc2) continue;
            const t = ljType[i];
            if (t >= 0) {
                const r2 = d2 < 3 ? 3 : d2, i6 = 1 / (r2 * r2 * r2);
                e += cA12[t] / 12 * (i6 * i6 - 1 / (rc6 * rc6)) - cA6[t] / 6 * (i6 - 1 / rc6) + cFc[t] * (r2 - cursorRc2) / 2;
            }
            if (store.charge[i] !== 0) e += q * store.charge[i] * cursorKernel.energyR2(d2);
        }
        return e;
    };

    // Pair energy, the electrode self and potentiostat terms, and the cursor's interaction with every site.
    const potentialEnergy = () => {
        const e = pairs.potentialEnergy(store, sim);
        return e.coulomb + e.lj + (cpm ? cpm.energy(store) : 0) + probeEnergy();
    };

    const initVelocities = () => {
        const kBT = KB * temperature * FORCE_CONV;
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            const s = Math.sqrt(kBT / mass[i]);
            vx[i] = s * randG(); vy[i] = s * randG();
        }
        for (let b = 0; b < nW; b++) {
            bvx[b] = Math.sqrt(kBT / M) * randG();
            bvy[b] = Math.sqrt(kBT / M) * randG();
            om[b] = Math.sqrt(kBT / Iz) * randG();
        }
    };

    setElectrodeMode(electrodeMode);
    if (!cpm) setCharge(charge);
    initVelocities();
    syncSites();
    if (cpm) cpm.update(store, sim);
    computeForces();
    siteVelocities();

    const relax = (steps = 3000) => {
        bump();
        const dt0 = sim.dt, g0 = state.gamma, gi0 = thermostat.gamma, mv0 = sim.maxSpeed, mo0 = state.maxOmega, kind0 = state.thermostat;
        sim.dt = 0.5;
        state.thermostat = 'langevin';
        state.gamma = 0.1;
        thermostat.gamma = 0.1;
        sim.maxSpeed = 0.02;
        state.maxOmega = 0.1;
        try {
            for (let k = 0; k < steps; k++) advance();
        } finally {
            sim.dt = dt0;
            state.gamma = g0;
            thermostat.gamma = gi0;
            sim.maxSpeed = mv0;
            state.maxOmega = mo0;
            state.thermostat = kind0;
        }
        stats.speedCaps = stats.omegaCaps = stats.bodyResets = 0;
    };

    const step = () => {
        advance();
        timeFs += sim.dt;
    };
    sim.step = step;

    if (start) {
        const cropped = width < start.width || height < start.height;
        const steps = healSteps ?? (cropped ? 500 : 0);
        if (steps > 0) {
            relax(steps);
            initVelocities();
            siteVelocities();
        }
    }

    function kinetic() {
        let gold = 0, ions = 0, trans = 0, rot = 0, nGold = 0;
        for (let i = 0; i < nPoint; i++) {
            if (fixed[i]) continue;
            const e = 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
            if (i < nAu) { gold += e; nGold++; } else ions += e;
        }
        for (let b = 0; b < nW; b++) {
            trans += 0.5 * M * (bvx[b] * bvx[b] + bvy[b] * bvy[b]);
            rot += 0.5 * Iz * om[b] * om[b];
        }
        const c = 1 / FORCE_CONV;
        return { gold: gold * c, ions: ions * c, trans: trans * c, rot: rot * c, nGold, total: (gold + ions + trans + rot) * c };
    }

    const round = v => Math.round(v * 1000) / 1000;
    const exportState = () => {
        const water = [], ions = [], ionSpecies = [];
        const roundY = v => { const r = round(v); return r < height ? r : r - height; };
        for (let b = 0; b < nW; b++) {
            water.push(round(bx[b]), roundY(by[b]), round(((th[b] % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI)));
        }
        for (let i = nAu; i < nAu + nIon; i++) { ionSpecies.push(store.species[i]); ions.push(round(x[i]), roundY(y[i])); }
        return { version: STATE_VERSION, width, height, latticeA, auLayers, waterScale, ionScale, electrodeMode, water, ions, ionSpecies };
    };

    return {
        sim, store, coulomb, pairs, cpm, thermostat, profiles, stats, state,
        water: body, electrodes, cursor: {
            index: cur, sigma: cursorSigma,
            get active() { return cursorState.on; },
            get charge() { return cursorState.q; },
            get x() { return x[cur]; },
            get y() { return y[cur]; },
        }, surfXL, surfXR, nAu, nIon, nWater: nW,
        step, exportState, setCharge, setPotential, setElectrodeCharge, setCpmSites, setElectrodeMode, setProbe, setCursorCharge, setTemperature,
        relax,
        setBias(fn) {
            if (fn !== null && typeof fn !== 'function') throw new TypeError('setBias takes a function or null');
            bias = fn;
            bump();
        },
        sample() {
            profiles.ions.sample(store, ionSlots);
            profiles.water.sample(store, oIndex);
            profiles.charge.sample(store);
            if (cpm) chargeSamples[chargeSampled++ % window] = cpm.charge;
        },
        // Mean electrostatic potential across x over the sampling window, averaged over y, in kcal/(mol e) per
        // charge-profile bin; it is the model's own DSF potential, so it is exact up to the binning.
        potentialProfile() {
            potentialTable ??= yAveragedKernel(coulomb, { bin: waterBin, height });
            return potentialProfile(profiles.charge.mean('q'), potentialTable);
        },
        // Differential capacitance var(Q)/kT of the left electrode over the sampling window, in e^2/(kcal/mol),
        // the units of cpm.vacuumCapacitance; null where the charge does not fluctuate at fixed potential.
        capacitance() {
            if (!cpm || !['potential', 'thermo'].includes(cpm.mode) || chargeSampled < 2) return null;
            const n = Math.min(chargeSampled, window);
            let mean = 0, sq = 0;
            for (let k = 0; k < n; k++) mean += chargeSamples[k];
            mean /= n;
            for (let k = 0; k < n; k++) sq += (chargeSamples[k] - mean) ** 2;
            return sq / n / (KB * thermostat.temperature);
        },
        kinetic,
        temperatures() {
            const k = kinetic();
            return {
                waterTrans: k.trans / (nW * KB), waterRot: k.rot / (0.5 * nW * KB),
                ions: k.ions / (nIon * KB), gold: k.nGold ? k.gold / (k.nGold * KB) : 0,
            };
        },
        potentialEnergy,
        // The conserved energy is kinetic + potential - heat - work; it is defined for the 'uniform', 'potential' and
        // 'charge' modes with charges solved every step, and excludes setBias forces.
        energy() {
            const k = kinetic().total, u = potentialEnergy();
            return { kinetic: k, potential: u, heat: account.heat, work: account.work, conserved: k + u - account.heat - account.work, epoch: account.epoch };
        },
        get timeFs() { return timeFs; },
    };
}

const WATER_SLAB_THEME = {
    bg: '#1E2A44', line: '#111111', water: '#EE5D50', h: '#FFFFFF', Na: '#9B5DE0', Cl: '#3DBE5A', Au: '#F2C230',
    probe: '#FF7A45', chargePos: '#E5303C', chargeNeg: '#2F80ED', guide: '#7A808E', waterLine: '#D9483D',
};

const WATER_SLAB_SIZES = {
    line: 1.5, lineGlyph: 2, oScale: 0.6, clScale: 0.8, hRadius: 0.5, waterAlpha: 0.6, cursorScale: 0.6, haloScale: 2.8,
    profileAlpha: 0.3, pad: 8, dash: 4, guideLine: 1, profWater: 1.5, profIon: 2.5,
};

const HALO_FRACTION = 0.35;
const HALO_TAU_MS = 325; // smoothing of the largest |q|: 5% per frame at 60 Hz
const HALO_MIN_Q = 0.005; // e, keeps noise near 0 V from saturating
const HALO_MIN_ALPHA = 0.02;
const HALO_RES = 0.5; // halo sprites are rasterized at this fraction of the canvas resolution: a radial fade loses nothing
const PROFILE_YMAX = 4; // relative to the bulk
const PROFILE_INSET = 1.5; // Å from each electrode surface

const defaultMakeCanvas = size => {
    if (typeof OffscreenCanvas === 'function') return new OffscreenCanvas(size, size);
    const c = document.createElement('canvas');
    c.width = c.height = size;
    return c;
};

// Draws a createWaterSlab scene: sprites per species, gold charge halos, periodic copies across y, the cursor probe,
// and, on an optional second context, the concentration profiles relative to the middle of the cell.
function createWaterSlabRenderer(ctx, scene, { theme = {}, sizes = {}, dpr = 1, scale, profiles = null, makeCanvas = defaultMakeCanvas } = {}) {
    const COL = { ...WATER_SLAB_THEME, ...theme };
    const N = { ...WATER_SLAB_SIZES, ...sizes };
    const H = scene.sim.height, W = scene.sim.width;
    let sprites = null, haloMax = 0;

    const ions = sp => Int32Array.from({ length: scene.nIon }, (_, k) => scene.nAu + k).filter(i => scene.store.species[i] === sp);
    const slots = { Au: Int32Array.from({ length: scene.nAu }, (_, k) => k), Na: ions('Na'), Cl: ions('Cl'), O: scene.water.o, H: scene.water.h };

    function makeSprite(fill, rPx, { glyph = null, alpha = 1 } = {}) {
        const size = Math.ceil((2 * rPx + 4) * dpr);
        const c = makeCanvas(size);
        const g = c.getContext('2d');
        g.scale(dpr, dpr);
        const mid = size / dpr / 2;
        g.beginPath(); g.arc(mid, mid, rPx, 0, Math.PI * 2);
        g.globalAlpha = alpha; g.fillStyle = fill; g.fill();
        g.globalAlpha = 1;
        g.lineWidth = N.line; g.strokeStyle = COL.line; g.stroke();
        if (glyph) {
            const a = rPx * 0.45;
            g.lineWidth = N.lineGlyph; g.lineCap = 'round';
            g.beginPath(); g.moveTo(mid - a, mid); g.lineTo(mid + a, mid);
            if (glyph === '+') { g.moveTo(mid, mid - a); g.lineTo(mid, mid + a); }
            g.stroke();
        }
        return { c, half: size / dpr / 2 };
    }

    function makeHalo(fill, rPx) {
        const size = Math.max(1, Math.ceil(2 * rPx * dpr * HALO_RES));
        const c = makeCanvas(size);
        const g = c.getContext('2d');
        const mid = size / 2;
        g.fillStyle = fill;
        g.fillRect(0, 0, size, size);
        const fade = g.createRadialGradient(mid, mid, 0, mid, mid, mid);
        fade.addColorStop(0, 'black');
        fade.addColorStop(1, 'transparent');
        g.globalCompositeOperation = 'destination-in';
        g.fillStyle = fade;
        g.fillRect(0, 0, size, size);
        return { c, half: rPx, px: 2 * rPx * dpr };
    }

    function makeSprites() {
        const r = sp => ELECTRODE_FF[sp].sigma / 2 * scale;
        const probeR = scene.cursor.sigma / 2 * scale * N.cursorScale;
        sprites = {
            Na: makeSprite(COL.Na, r('Na'), { glyph: '+' }),
            Cl: makeSprite(COL.Cl, r('Cl') * N.clScale, { glyph: '-' }),
            O: makeSprite(COL.water, TIP3P.O.sigma / 2 * scale * N.oScale, { alpha: N.waterAlpha }),
            H: makeSprite(COL.h, N.hRadius * scale),
            Au: makeSprite(COL.Au, r('Au') - 0.5),
            probe: { '+': makeSprite(COL.probe, probeR, { glyph: '+' }), '-': makeSprite(COL.probe, probeR, { glyph: '-' }), 0: makeSprite(COL.probe, probeR) },
            haloP: makeHalo(COL.chargePos, r('Au') * N.haloScale),
            haloM: makeHalo(COL.chargeNeg, r('Au') * N.haloScale),
        };
    }

    const blit = (s, xA, yA) => ctx.drawImage(s.c, (xA * scale - s.half) * dpr, (yA * scale - s.half) * dpr);
    const blitHalo = (s, xA, yA) => ctx.drawImage(s.c, (xA * scale - s.half) * dpr, (yA * scale - s.half) * dpr, s.px, s.px);

    function drawSpecies(sp) {
        const s = scene.store, spr = sprites[sp], idx = slots[sp], rr = spr.half / scale;
        for (let k = 0; k < idx.length; k++) {
            const i = idx[k];
            blit(spr, s.x[i], s.y[i]);
            if (s.y[i] < rr) blit(spr, s.x[i], s.y[i] + H);
            if (s.y[i] > H - rr) blit(spr, s.x[i], s.y[i] - H);
        }
    }

    function drawHalos(elapsedMs) {
        const s = scene.store, q = s.charge;
        let frameMax = 0;
        for (let i = 0; i < scene.nAu; i++) frameMax = Math.max(frameMax, Math.abs(q[i]));
        haloMax = haloMax ? haloMax + (1 - Math.exp(-elapsedMs / HALO_TAU_MS)) * (frameMax - haloMax) : frameMax;
        const full = Math.max(HALO_MIN_Q, HALO_FRACTION * haloMax);
        for (let i = 0; i < scene.nAu; i++) {
            const alpha = Math.min(1, Math.abs(q[i]) / full);
            if (alpha < HALO_MIN_ALPHA) continue;
            const spr = q[i] > 0 ? sprites.haloP : sprites.haloM, rr = spr.half / scale;
            ctx.globalAlpha = alpha;
            blitHalo(spr, s.x[i], s.y[i]);
            if (s.y[i] < rr) blitHalo(spr, s.x[i], s.y[i] + H);
            if (s.y[i] > H - rr) blitHalo(spr, s.x[i], s.y[i] - H);
        }
        ctx.globalAlpha = 1;
    }

    function draw({ elapsedMs = 1000 / 60 } = {}) {
        ctx.setTransform(1, 0, 0, 1, 0, 0);
        ctx.fillStyle = COL.bg;
        ctx.fillRect(0, 0, ctx.canvas.width, ctx.canvas.height);
        drawSpecies('O'); drawSpecies('H'); drawSpecies('Na'); drawSpecies('Cl');
        drawHalos(elapsedMs);
        drawSpecies('Au');
        if (scene.cursor.active) {
            const q = scene.cursor.charge;
            blit(sprites.probe[q > 0 ? '+' : q < 0 ? '-' : 0], scene.cursor.x, scene.cursor.y);
        }
    }

    function bulkMean(arr, bin) {
        const lo = Math.floor(W * 0.35 / bin), hi = Math.floor(W * 0.65 / bin);
        let a = 0;
        for (let b = lo; b < hi; b++) a += arr[b];
        return a / (hi - lo) || 1;
    }

    function drawProfiles({ ready = true } = {}) {
        if (!profiles) return;
        const h = profiles.canvas.height, xPx = xA => xA * scale * dpr;
        profiles.setTransform(1, 0, 0, 1, 0, 0);
        profiles.clearRect(0, 0, profiles.canvas.width, h);
        if (!ready) return;
        profiles.globalAlpha = N.profileAlpha;
        const pad = N.pad * dpr, base = h - pad, span = h - 2 * pad;
        const yOf = v => base - Math.min(v, PROFILE_YMAX) / PROFILE_YMAX * span;
        const xl = scene.surfXL + PROFILE_INSET, xr = scene.surfXR - PROFILE_INSET;
        profiles.setLineDash([N.dash * dpr, N.dash * dpr]); profiles.strokeStyle = COL.guide; profiles.lineWidth = N.guideLine * dpr;
        profiles.beginPath(); profiles.moveTo(xPx(xl), yOf(1)); profiles.lineTo(xPx(xr), yOf(1)); profiles.stroke();
        profiles.setLineDash([]);
        const series = [
            [scene.profiles.water, 'W', COL.waterLine, N.profWater],
            [scene.profiles.ions, 'Na', COL.Na, N.profIon],
            [scene.profiles.ions, 'Cl', COL.Cl, N.profIon],
        ];
        for (const [prof, group, col, lw] of series) {
            const raw = prof.mean(group), bin = prof.bin, bulk = bulkMean(raw, bin);
            const lo = Math.ceil(xl / bin), hi = Math.floor(xr / bin) - 1;
            profiles.strokeStyle = col; profiles.lineWidth = lw * dpr; profiles.lineJoin = 'round';
            profiles.beginPath();
            for (let b = lo; b <= hi; b++) {
                const px = xPx((b + 0.5) * bin), py = yOf(raw[b] / bulk);
                b === lo ? profiles.moveTo(px, py) : profiles.lineTo(px, py);
            }
            profiles.stroke();
        }
        profiles.globalAlpha = 1;
    }

    makeSprites();

    return {
        draw,
        drawProfiles,
        resize(next) {
            ({ dpr = dpr, scale = scale } = next);
            makeSprites();
        },
    };
}

const LAYOUT = { boxWidth: 205, boxHeight: 74, minScale: 4, minHeightPx: 440, maxHeightPx: 640 };
const RELAX_STEPS = 500;

const rowCache = new Map();
function goldRow(auLayers, ljCutoff) {
    const key = `${auLayers}/${ljCutoff}`;
    if (!rowCache.has(key)) rowCache.set(key, relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff }).spacing);
    return rowCache.get(key);
}

// The box is at most boxWidth wide and drawn at no less than minScale px/Å; its height is a whole number of relaxed
// gold rows, so the gold starts unstrained. Width and height are computed in Å directly: cssWidth / (cssWidth / boxWidth)
// can round to just above boxWidth, larger than a stored start.
function layout({ cssWidth }, limits = {}, { auLayers = 3, ljCutoff = 6 } = {}) {
    const { boxWidth, boxHeight, minScale, minHeightPx, maxHeightPx } = { ...LAYOUT, ...limits };
    const scale = Math.max(minScale, cssWidth / boxWidth);
    const width = cssWidth >= boxWidth * minScale ? boxWidth : cssWidth / minScale;
    const target = Math.min(maxHeightPx, Math.max(minHeightPx, boxHeight * scale));
    const row = goldRow(auLayers, ljCutoff);
    const height = Math.round(target / scale / row) * row;
    return { width, height, scale, heightPx: height * scale };
}

async function loadStart(start) {
    if (typeof start !== 'string') return start;
    try {
        const r = await fetch(start);
        return r.ok ? await r.json() : null;
    } catch {
        return null;
    }
}

async function createScene(options = {}, view) {
    const { start, layout: limits, sampleEveryFs = 10, profileWindowFs = 10000, rampKPerPs = 50, ...slabOptions } = options;
    const box = layout(view, limits, slabOptions);
    const opts = { ...slabOptions, width: box.width, height: box.height, window: Math.round(profileWindowFs / sampleEveryFs) };
    const state = await loadStart(start ?? null);
    let slab = null, warning = null;
    if (state) {
        try { slab = createWaterSlab({ ...opts, start: state }); } catch (err) { warning = 'Stored start unusable: ' + err.message; }
    }
    const fresh = !slab;
    if (!slab) slab = createWaterSlab(opts);

    const dt = slab.sim.dt;
    let goal = slabOptions.temperature ?? 300, target = goal, nextSample = slab.timeFs + sampleEveryFs;
    const rampPerStep = rampKPerPs * dt / 1000;
    const temperature = () => slab.temperatures().waterTrans;

    return {
        slab, dt, layout: box, fresh, warning,
        get timeFs() { return slab.timeFs; },
        step() { slab.step(); },
        afterStep() {
            if (slab.timeFs >= nextSample - 1e-9) {
                slab.sample();
                nextSample += sampleEveryFs;
            }
            if (target !== goal) {
                target = Math.abs(goal - target) <= rampPerStep ? goal : target + Math.sign(goal - target) * rampPerStep;
                slab.setTemperature(target);
            }
        },
        setProbe(point, steps) {
            if (point) slab.setProbe(point, steps);
            else if (slab.cursor.active) slab.setProbe(null);
        },
        relax(steps = RELAX_STEPS) { slab.relax(steps); },
        finite() {
            const s = slab.store;
            for (let i = 0; i < s.count; i++) {
                if (!Number.isFinite(s.x[i]) || !Number.isFinite(s.y[i]) || !Number.isFinite(s.vx[i]) || !Number.isFinite(s.vy[i])) return false;
            }
            return true;
        },
        readout: () => ({ temperature: temperature(), timeFs: slab.timeFs }),
        observables() {
            const n = slab.nAu + slab.nWater + slab.nIon;
            const e = slab.energy(), ke = e.kinetic / n, pe = e.potential / n;
            return { t: slab.timeFs, T: temperature(), target, ke, pe, total: ke + pe, conserved: e.conserved / n, epoch: e.epoch };
        },
        calls: {
            setPotential: v => slab.setPotential(v),
            setTemperature: T => { goal = T; },
            setCursorCharge: q => slab.setCursorCharge(q),
        },
        renderer: (ctx, extras = {}, data = {}) => createWaterSlabRenderer(ctx, slab, { ...data, dpr: view.dpr, scale: box.scale, profiles: extras.profiles ?? null }),
    };
}

var waterSlab = /*#__PURE__*/Object.freeze({
    __proto__: null,
    LAYOUT: LAYOUT,
    createScene: createScene,
    layout: layout
});

const BUILT_IN = { waterSlab };

// A built-in scene by name, or a scene module loaded from a URL.
const loadScene = async scene => BUILT_IN[scene] ?? import(/* @vite-ignore */ /* webpackIgnore: true */ scene);

const HOST_MARK = 'jiggle-host';

// True only in a dedicated worker that mount started with the marker in its URL, so importing jiggle anywhere else,
// including a user's own worker, installs nothing.
function isHostScope(scope) {
    return !!scope && typeof scope.importScripts === 'function' && typeof scope.postMessage === 'function'
        && !('document' in scope) && scope.location?.hash === '#' + HOST_MARK;
}

function installHost(scope) {
    let engine = null, queue = Promise.resolve();
    const post = msg => scope.postMessage(msg);
    scope.onmessage = e => {
        const msg = e.data;
        queue = queue.then(() => {
            try {
                if (msg.type === 'init') engine = createEngine({ canvas: msg.canvas, extras: msg.extras, post, loadScene, reduced: msg.reduced, debug: msg.debug });
                else engine?.handle(msg);
            } catch (err) {
                post({ type: 'error', message: String(err && err.stack || err) });
            }
        });
    };
    scope.onunhandledrejection = e => post({ type: 'error', message: String(e.reason && e.reason.stack || e.reason) });
    post({ type: 'hello' });
}

if (isHostScope(globalThis)) installHost(globalThis);

// Worker entry for bundled apps: a bundler that inlines jiggle into an app chunk cannot start the worker from jiggle's own
// file, so the app starts this one, e.g. mount(canvas, { worker: () => new Worker(new URL('jiggle.js/worker', import.meta.url), { type: 'module' }) }).

installHost(globalThis);
