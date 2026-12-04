# Mount helper and water-slab renderer Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Give jiggle a `mount(canvas, options)` helper and a water-slab renderer with frame-rate-independent simulated time, then rebuild the roncofaber-web hero on them.

**Architecture:** A DOM-free engine (`src/mount/engine.js`) owns the frame loop, the existing `SimulationClock` and a per-frame compute budget; it runs a scene module (built-in water slab or a module URL) and its renderer, inside a worker started from jiggle's own file or on the main thread. `mount` (`src/mount/mount.js`) is the page side: worker start and fallback, observers, pointer, and the handle. The site keeps only configuration and its panels.

**Tech Stack:** plain ES modules, `node --test`, rollup (ESM and UMD), headless Chrome through the site's `.superpowers/cdp-*.mjs` scripts.

**Spec:** `docs/superpowers/specs/2026-12-04-mount-and-water-renderer-design.md` (approved by Fabrice on 2026-12-04).

## Global Constraints

- `dist/jiggle.esm.js` stays the only file a site copies; no new runtime dependency.
- Nothing in `src/core`, `src/forces`, `src/boundaries`, `src/scenes` touches DOM; `createWaterSlab`, `Simulation`, `CanvasRenderer` and `SimulationClock`'s existing behaviour stay as they are (existing tests pass unchanged).
- Everything posted to the worker is structured-cloneable data.
- Speed is in fs of simulated time per real second; the hero's default is 600 fs/s; the site slider is "Speed (ps/s)", 0.12 to 1.44, step 0.12, default 0.6.
- Default compute budget 20 ms of stepping per frame; stall clamp 250 ms; resize debounce 200 ms; `maxDpr` 2; reduced motion runs 8 ps then draws once.
- Today's look at the default speed: profile window equivalent to 1000 samples at 10 fs; log samples every 100 fs; temperature ramp 50 K/ps.
- No em dashes, no emojis; code comments only for a non-obvious why; commit subjects imperative, sentence case, no prefix, no trailing period, no AI trailers.
- jiggle: push to main after `npm test` passes and the demo pages run. Site: no commit until Fabrice has reviewed on http://127.0.0.1:8123 and approved.
- Ruling: the spec names a new `FixedStepClock`, but `src/core/Clock.js` already exports `SimulationClock`, which does the catch-up and stall clamp. The engine uses it, with `stepsPerSecond = speed / dt` and `maxStepsPerFrame` high enough that the time budget, not the step count, limits a frame. Cost if wrong: a small clock class later.
- Ruling: serving `demo/` needs a second local HTTP server, which auto mode refused earlier this session. The demo page is written and checked in Node where possible, and Fabrice opens it with `npm run demo`; the browser check of `mount` runs through the site, which is served already. Cost if wrong: a demo bug found by Fabrice instead of by the check.

## Review Focus

- Hidden tab or hero scrolled away for minutes, then back: no burst of catch-up steps, the simulated clock carries on from where it stopped.
- Resize after changing potential, temperature, cursor charge and speed: the rebuilt scene keeps all four.
- No worker available (UMD build, no `transferControlToOffscreen`, worker fails before ready): the same picture on the main thread.
- A device too slow for the speed (CPU throttled 6x in Chrome): frames keep coming, the simulation slows, stats report the achieved ps/s below the setting.
- Reduced motion: one static frame, no loop; changing the potential redraws a new static frame.

---

### Task 1: Water-slab renderer

**Files:**
- Create: `src/renderers/WaterSlabRenderer.js`
- Modify: `src/index.js` (export)
- Test: `tests/waterSlabRenderer.test.js`

**Interfaces:**
- Produces: `createWaterSlabRenderer(ctx, scene, { theme = {}, sizes = {}, dpr = 1, scale, profiles = null, makeCanvas }) -> { draw({ probeSign }), drawProfiles(), resize({ dpr, scale }) }`. `scene` is a `createWaterSlab` result. `profiles` is an optional second 2D context. `makeCanvas(size)` defaults to OffscreenCanvas or `document.createElement('canvas')`, injectable for tests. Exports `WATER_SLAB_THEME` and `WATER_SLAB_SIZES` defaults (keys as the site's `TOKENS`/`NUM_TOKENS` in `hero.js` today: bg, line, water, h, Na, Cl, Au, probe, chargePos, chargeNeg, guide, waterLine; line, lineGlyph, oScale, clScale, hRadius, waterAlpha, cursorScale, haloScale, profileAlpha, pad, dash, guideLine, profWater, profIon).

- [ ] **Step 1: Write the failing tests** with a recording fake context (counts `drawImage`, records `globalAlpha` per call) and a fake `makeCanvas`:
  - `draws one sprite per site and a wrapped copy for sites within a radius of the y edges`: on a 70 x 34 Å slab, `drawImage` calls for species sprites equal `count + wrapped`, computed from the store.
  - `skips halos fainter than the minimum alpha`: set all gold charges to 0 except one; exactly one halo blit.
  - `works with no theme`: `createWaterSlabRenderer(ctx, scene, { scale: 4, makeCanvas })` draws without throwing and fills the background with `WATER_SLAB_THEME.bg`.
- [ ] **Step 2: Run** `node --test tests/waterSlabRenderer.test.js`; expect FAIL (module not found).
- [ ] **Step 3: Implement** by moving the drawing half of the site's `hero-engine.js` (`makeSprite`, `makeHalo`, `makeSprites`, per-species index lists, `drawSpecies`, `drawHalos`, `drawStrip`, `draw`, opaque context left to the caller). Halo brightness smoothing becomes wall-time: `draw` takes the frame's elapsed ms and uses `1 - exp(-dt / tau)` with tau giving today's 0.05-per-frame at 60 Hz.
- [ ] **Step 4: Run** the new tests and `npm test`; expect PASS.
- [ ] **Step 5: Commit** `Add a water-slab renderer with themable sprites, charge halos and profiles`.

### Task 2: Water-slab scene module

**Files:**
- Create: `src/mount/scenes/waterSlab.js`
- Test: `tests/waterSlabScene.test.js`

**Interfaces:**
- Consumes: `createWaterSlab`, `relaxGoldSlab`, `createWaterSlabRenderer` (Task 1).
- Produces: `layout(view, limits) -> { width, height, scale, heightPx }` (the site's `computeLayout` rule: box width up to `boxWidth` Å, at least `minScale` px/Å, height a whole number of relaxed gold rows within `minHeightPx..maxHeightPx`; defaults 205, 4, 440, 640, target height 74 Å). `async createScene(options, view) -> scene` where `options` are `createWaterSlab` options plus `start` (URL string or object, fetched if a string), `layout` (limits), `sampleEveryFs` (default 10), `profileWindowFs` (default 10000), `rampKPerPs` (default 50); `view` is `{ cssWidth, cssHeight, dpr }`. The returned scene has `dt`, `timeFs`, `layout`, `step()`, `setProbe(point | null, steps)`, `afterStep()` (samples profiles on `sampleEveryFs` boundaries and advances the temperature ramp), `readout() -> { temperature, timeFs }`, `observables() -> { t, T, target, ke, pe, total }` (energies per particle in kcal/mol), `calls: { setPotential, setTemperature, setCursorCharge }`, `relax(steps)`, `renderer(ctx, extras, rendererData) -> renderer`.

- [ ] **Step 1: Write the failing tests:**
  - `layout matches the hero's rule`: for widths 375, 820 and 1440 px the result equals the site's `computeLayout` values (copy the expected numbers from running today's `computeLayout`).
  - `profile samples land on simulated-time boundaries`: two scenes from the same seed, one stepped 1 step per "frame" and one 7 steps per "frame" with `afterStep()` after every step, give identical `profiles.water.mean('W')` after 400 steps.
  - `setTemperature ramps at rampKPerPs`: after 1 ps the target has moved 50 K.
  - `start given as an object crops and heals`: `createScene({ start: exportState() of a larger slab, ... })` resolves with the requested box.
- [ ] **Step 2: Run** `node --test tests/waterSlabScene.test.js`; expect FAIL.
- [ ] **Step 3: Implement**, `createWaterSlab` unchanged; `window` passed as `profileWindowFs / sampleEveryFs`.
- [ ] **Step 4: Run** the tests and `npm test`; expect PASS.
- [ ] **Step 5: Commit** `Add a water-slab scene module with simulated-time sampling and layout`.

### Task 3: Engine and frame loop

**Files:**
- Create: `src/mount/engine.js`
- Test: `tests/engine.test.js`

**Interfaces:**
- Consumes: `SimulationClock`, a scene module (`createScene`, optional `layout`).
- Produces: `createEngine({ canvas, extras, post, loadScene, now, requestFrame, cancelFrame, reduced, debug }) -> { handle(msg) }`. `loadScene(nameOrUrl)` resolves to a scene module; `now`, `requestFrame`, `cancelFrame` default to `performance.now` and `requestAnimationFrame` (or a 16 ms `setTimeout`) and are injectable for tests. Messages in: `build { scene, options, renderer, view, speed, budgetMs, replay }`, `set { key, value }`, `call { method, args }`, `probe { x, y }` (CSS px or null), `observe { everyFs }` (0 stops), `run { active }`, `stop`. Messages out: `ready`, `layout { heightPx, width, height, scale }`, `stats { fps, physMs, drawMs, simSpeed, readout }` every 250 ms of wall time, `samples { list }`, `error { message }`.
- Loop per frame: steps owed from `SimulationClock.tick(now)` (stepsPerSecond = speed / dt); run them while the elapsed stepping time stays under `budgetMs`, dropping the rest; after each step call `scene.afterStep()` and take an observed sample if a multiple of `everyFs` was crossed; apply the probe once per frame with the number of steps run; draw once; redraw extra canvases such as the profile strip every 100 ms of wall time; skip the draw when no step ran and nothing visible changed. `run { active: true }` calls `clock.reset()`.
- Reduced: no loop; after build, `relax` only when there was no start, then run 8 ps in 12 ms slices on `setTimeout`, then draw once; `call` rebuilds the static frame.

- [ ] **Step 1: Write the failing tests** against a fake scene module (step counter, `dt` 2) and a fake frame driver:
  - `same simulated time at 30, 60 and 144 Hz`: 1 s of frames at speed 600 gives 600 fs (within one step) at each rate.
  - `budget turns an over-budget frame into slow motion`: a scene whose `step` advances the injected clock by 10 ms, budget 20 ms: at most 2 steps per frame and `stats.simSpeed` below 0.6 ps/s.
  - `a stall does not burst`: a 10 s gap between frames runs no more than 250 ms worth of steps.
  - `observed samples land on 100 fs boundaries`: sample times are exact multiples of 100 fs at 30 and 144 Hz.
  - `call and set replay on rebuild`: after `call setPotential 5`, a new `build` with `replay` applies it to the new scene.
- [ ] **Step 2: Run** `node --test tests/engine.test.js`; expect FAIL.
- [ ] **Step 3: Implement.**
- [ ] **Step 4: Run** the tests and `npm test`; expect PASS.
- [ ] **Step 5: Commit** `Add a frame loop engine with fixed-step catch-up and a compute budget`.

### Task 4: `mount` and the worker host

**Files:**
- Create: `src/mount/mount.js`, `src/mount/host.js`
- Modify: `src/index.js` (export `mount`, `createWaterSlabRenderer`, `WATER_SLAB_THEME`, `WATER_SLAB_SIZES`; import `host.js` for its guarded install)
- Create: `demo/mount.html` (the water slab mounted with no theme, three lines of setup)
- Test: `tests/mount.test.js`

**Interfaces:**
- Consumes: `createEngine` (Task 3), the built-in scene registry `{ waterSlab }`.
- Produces: `mount(canvas, { scene, options, renderer, speed = 600, budgetMs = 20, worker = 'auto', workerUrl, reducedMotion = 'auto', maxDpr = 2, pointer = true, canvases = {} }) -> handle` with `set(key, value)`, `call(method, ...args)`, `observe(everyFs, fn)`, `unobserve()`, `on(event, fn)` for `ready`, `layout`, `stats`, `error`, `probe(x, y)`, `pause()`, `resume()`, `rebuild({ options, renderer } = {})`, `destroy()`. `pointer` may be `{ filter(event) }`.
- Host: installs `onmessage` only when `globalThis` is a `DedicatedWorkerGlobalScope` whose `location.hash` is `#jiggle-host`; never reads `document` or `window`. Worker URL: `workerUrl` or `new URL(import.meta.url)` with that hash; in the UMD build (`import.meta` unavailable) `mount` uses the main thread.
- Page side as the site does today: module-worker detection, canvas and extra canvases transferred, failover to fresh canvases on the main thread before `ready`, IntersectionObserver and `visibilitychange` to `run`, ResizeObserver with 200 ms debounce to `build`, pointer moves (mouse only) mapped to CSS px and sent at most once per animation frame, `layout` event setting `canvas.style.height`, the last `call` per method and `set` per key kept for `replay`.

- [ ] **Step 1: Write the failing tests** for the parts that run in Node:
  - `importing jiggle installs no worker host outside a marked worker`: importing `src/index.js` leaves `globalThis.onmessage` untouched.
  - `mount runs on the main thread when workers are off`: with a fake canvas (2D context from Task 1's fake), `worker: false`, injected observers and frame driver, `ready` fires and `call('setPotential', 5)` reaches the scene.
- [ ] **Step 2: Run** `node --test tests/mount.test.js`; expect FAIL.
- [ ] **Step 3: Implement** `mount.js`, `host.js`, the exports and `demo/mount.html`.
- [ ] **Step 4: Run** `npm test` and `npm run build`; check `dist/jiggle.umd.js` loads in Node (`require`) and `dist/jiggle.esm.js` imports without installing the host.
- [ ] **Step 5: Commit** `Add mount to run a scene on a canvas in a worker or on the main thread`.

### Task 5: Types, docs and release

**Files:**
- Modify: `dist/jiggle.d.ts`, `README.md`, `CHANGELOG.md`, `package.json` (0.7.0), `dist/*` (rebuilt)

- [ ] **Step 1:** Types for `mount`, the handle, scene module interface and renderer; README section "Mount a scene" with the three-line example, scene modules, the worker and `workerUrl`, and the speed and budget options; CHANGELOG `[0.7.0]` Added and Changed lines.
- [ ] **Step 2: Run** `npm run ci`; expect all tests PASS and the build to succeed.
- [ ] **Step 3: Commit** `Release 0.7.0 with mount and the water-slab renderer`, then push to main (after Task 6 Step 3 has run the site against this build).

### Task 6: Site hero on `mount`

**Files (roncofaber-web):**
- Modify: `public/js/jiggle.esm.js` (copy of the new `dist/jiggle.esm.js`), `public/js/hero-engine.js` (configuration only: theme and sizes from tokens, scene options with the Cl override, start URL, potential in kcal/mol from volts, layout limits), `public/js/hero.js` (panels, settings, log plot, corner rule and readout on the handle; `pointer.filter` for the corner and the cursor checkbox; `canvases.profiles` for the navbar strip; log through `observe(100, ...)`; readout smoothing in wall time on the page), `public/index.html` (speed slider), `CHANGELOG.md` (Unreleased line)
- Delete: `public/js/hero-worker.js`

- [ ] **Step 1:** Rewrite the files above; the speed slider sends `set('speed', ps * 1000)`.
- [ ] **Step 2: Run** `npm run lint` in the site; expect no errors.
- [ ] **Step 3: Run** the headless checks on http://127.0.0.1:8123/: `cdp-perf.mjs` (frames advance, physics and draw ms per frame no worse than about 2.6 and 2.1 ms); a screenshot compared by eye with the current hero; simulated ps per real second at normal CPU and with `Emulation.setCPUThrottlingRate` 6 (same speed until the budget applies, then lower with `simSpeed` reporting it); worker failover forced by passing a bad `workerUrl` in a test page or by eval; reduced motion via `Emulation.setEmulatedMedia`.
- [ ] **Step 4:** Report to Fabrice with the numbers and screenshots and ask him to review on the dev server; commit (`Run the hero through jiggle's mount with frame-rate-independent speed`) and push only after his approval.
