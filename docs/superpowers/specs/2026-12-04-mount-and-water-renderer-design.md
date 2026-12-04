# Mount helper, water-slab renderer and frame-rate-independent time

## Intent

Make jiggle something any website can drop in: one file, a few lines, a live simulation on a canvas. Today the pieces that make the roncofaber-web hero work (a worker, frame pacing, pausing, resizing, pointer input, the water-slab sprites) live in that site's `hero.js`, `hero-engine.js` and `hero-worker.js`, about 600 of its 760 lines, so every other site would have to rebuild them. This work moves them into jiggle as two pieces, a `mount` helper and a water-slab renderer, and makes simulated time independent of the display's frame rate. The site's hero then becomes configuration plus its own panels and styling.

## Goals, non-goals, anti-goals

- Goals:
  - `mount(canvas, options)` runs a scene on a canvas: in a worker where the browser allows it, on the main thread otherwise, with the same behaviour in both.
  - Simulated time follows the wall clock: the same simulated ps per real second at 30, 60, 120 or 144 Hz, slowing down gracefully only on a device that cannot keep up.
  - A water-slab renderer with today's look (molecule and ion sprites, gold charge halos, periodic wrap, cursor probe, concentration-profile strip), themable through options and usable with no theme at all.
  - The roncofaber-web hero rebuilt on top of both, looking and behaving as it does now apart from the speed setting.
- Non-goals: panels, settings UI, the energy log plot or the legend (they stay in the site, canvas only was decided); a WASM kernel; blending between steps; multithreaded physics; scene renderers for scenes other than the water slab (the generic `CanvasRenderer` stays as is).
- Anti-goals:
  - The hero looks different, runs slower or loses a feature it has today (reduced-motion frame, pausing, main-thread fallback, resize, cursor probe, energy log, navbar profiles).
  - Deploying jiggle takes more than copying `dist/jiggle.esm.js`.
  - jiggle touches page DOM beyond the canvases it is given and the observers it attaches to them.
  - Existing jiggle APIs (`Simulation`, scenes, `CanvasRenderer`) change behaviour.

## Constraints

- jiggle ships as one ES module file (`dist/jiggle.esm.js`) plus a UMD build. A worker needs a script URL, so `mount` starts its worker from the module's own URL (`new Worker(import.meta.url + '#jiggle-host', { type: 'module' })` or equivalent), and the module installs the worker host when it finds itself in a dedicated worker with that marker. A `workerUrl` option overrides the URL, for bundlers that rewrite `import.meta.url`. The UMD build has no `import.meta`, so there `mount` runs on the main thread. The worker host installs itself only when the module finds itself in a `DedicatedWorkerGlobalScope` whose URL carries the marker; it touches no `document` or `window`, so importing jiggle on a page or in a user's own worker has no side effect. A worker that cannot start (cross-origin URL, blocked by policy) falls back to the main thread as below.
- Everything that crosses to the worker is structured-cloneable data. Scene-specific code (building the scene, sizing the box, observables) therefore lives in a scene module that runs where the simulation runs: the built-in water slab, or a module URL for a custom scene.
- The core (`core/`, `forces/`, `boundaries/`, `scenes/`) stays free of DOM; `mount` and the renderer are the only DOM-aware code, and the renderer only needs a 2D context (canvas or OffscreenCanvas).
- Worker mode needs `transferControlToOffscreen` and module workers, detected as the site does today (`supportsModuleWorker`); otherwise main thread.
- Pacing uses `requestAnimationFrame` in the worker (Chrome, Firefox, Safari 16.4+) with a `setTimeout` fallback.
- jiggle pushes go to main after the tests pass and the live demo pages run; site commits need Fabrice's approval after his review on the local dev server.

## Approaches

Picked: one loop with fixed-step catch-up. Each display frame adds the real time since the last frame to a debt, runs whole MD steps while the debt covers one, keeps the remainder, then draws once. Steps per frame are capped by a compute budget, so a slow device runs in slow motion instead of falling ever further behind. This is the standard game-loop pattern (Fiedler's Fix Your Timestep, Game Programming Patterns, Godot, Unity, Bevy) and what matter.js 0.20 made its only mode. Fabrice asked for simulated time independent of the device frame rate and picked this after the research.

Considered:

- Two loops in the same worker, physics on a timer and drawing on `requestAnimationFrame`: no throughput gain on one thread, timers jitter and are throttled when hidden, more machinery for the same result.
- Physics and drawing on separate threads with shared memory: real parallelism, but `SharedArrayBuffer` needs COOP/COEP headers on the host, which breaks plug and play.
- Blending the last two states when drawing (Fiedler, Godot's interpolation): not needed here, since one 2 fs step moves even a fast hydrogen about 0.06 Å, a quarter of a pixel at the hero's 4 px/Å, inside thermal noise.

## Design

### Time

- Speed is simulated time per real second, `speed` in fs/s. The hero's default is 600 fs/s (today's 10 fs per frame at 60 frames/s). The site's slider becomes speed in ps/s over the same range as today (0.12 to 1.44 ps/s, step 0.12, default 0.6).
- The MD step is fixed (the scene's `dt`, 2 fs for the water slab). A pure `FixedStepClock` (no DOM, unit-testable in Node) turns frame times into a number of steps.
- Debt is clamped to a maximum (about 250 ms of real time), so a frame after a stall, a hidden tab or a breakpoint does not try to catch up the backlog.
- A per-frame compute budget (default 20 ms of stepping, an option) caps the steps actually run; debt left over when the budget runs out is dropped, so the simulation slows instead of the frame rate collapsing. With today's cost (about 0.5 ms per step on a desktop, 5 steps per 60 Hz frame) the budget never applies on a desktop.
- Drawing happens once per display frame at any refresh rate. A 144 Hz display gets smoother motion, not a faster simulation. Frames with no step owed still draw only when something visible changed (cursor, theme, size); otherwise they skip drawing.
- Everything counted per frame today moves to simulated or wall time:
  - simulation observables in simulated time: concentration profiles are sampled every fixed number of steps and averaged over a fixed simulated window (today's equivalent at the default speed is one sample per 10 fs over 10 ps); the temperature target ramp is per simulated ps, as today; log samples every 100 fs of simulated time, as today;
  - presentation in wall time: the temperature readout and halo-brightness smoothing use a time constant (`1 - exp(-dt / tau)`), the navbar strip redraws on a wall-clock interval (about 100 ms), stats are posted on a wall-clock interval.
- Cadences already counted in MD steps (`thermostatEvery`, `cpmEvery`, `cpmInvertEvery`) stay in steps: the step is fixed, so they are already independent of the frame rate.
- Sampling inside a frame: after every step the loop checks whether a sampling boundary in simulated time was crossed (profiles, observed samples), so samples land on the same simulated times however steps are grouped into frames.
- The cursor probe target is updated at most once per frame from the latest pointer position, and the scene spreads the move over the steps run in that frame (`setProbe(point, steps)` with `steps` the number run this frame, as today); the probe acts only through the scene's force field.
- Pausing: `mount` pauses when the canvas is off screen (IntersectionObserver) or the page is hidden (`visibilitychange`), and on resume the debt starts from zero.
- Stats report the achieved simulated speed (ps/s) next to physics and draw ms per frame, so slow motion is visible.

### `mount`

```js
import { mount } from './jiggle.esm.js';
const sim = mount(canvas, { scene: 'waterSlab', options: { potential: 9.2 }, speed: 600 });
```

- `scene`: a built-in scene name (`'waterSlab'`) or a module URL exporting the scene interface below.
- `options`: data passed to the scene factory (for the water slab: its existing `createWaterSlab` options plus a `start` URL or object, fetched inside the worker).
- `renderer`: data for the scene's renderer (theme colours and sizes); omitted, the renderer's defaults apply.
- `speed` (fs/s), `budgetMs`, `worker` (`'auto'` or `false`), `workerUrl`, `reducedMotion` (`'auto'` reads `prefers-reduced-motion`, or a boolean), `maxDpr` (default 2).
- `pointer`: `true` maps mouse pointer moves over the canvas to the scene's probe; an optional page-side `filter(event)` returning false turns the probe off for that event (the hero uses it for its control corner and its cursor checkbox); `false` disables it, and `sim.probe(x, y)` / `sim.probe(null)` in CSS px drives it by hand.
- `canvases`: extra canvases a renderer can draw into, by name (the hero passes its navbar strip as `profiles`). They are transferred to the worker with the main canvas.
- Returned handle: `set(key, value)` for loop settings (`speed`, `budgetMs`); `call(method, ...args)` forwards a named method call to the scene (`setPotential`, `setTemperature`, `setCursorCharge`); `observe(everyFs, fn)` / `unobserve()` for samples of the scene's observables in simulated time (the hero's energy log); `on('stats' | 'error' | 'ready', fn)`; `pause()`, `resume()`, `rebuild()`, `destroy()`.
- Rebuilding keeps the user's changes: `mount` remembers the last arguments of each `call` method and of `set`, and replays them on the new scene after a resize or `rebuild()`. `rebuild({ options, renderer })` also takes new scene options or renderer data (the site re-reads its tokens there). Settings are not persisted between visits, today or after this change.
- Resize: a ResizeObserver on the canvas's CSS box rebuilds the scene from its start, debounced (200 ms, as today), when the width changes; the canvas backing store follows CSS size times device pixel ratio.
- Reduced motion: no loop; the scene runs a fixed amount of simulated time (today 8 ps) in short slices off the frame path, then one frame is drawn.
- Failure: a worker that fails before reporting ready is replaced by the main-thread engine with fresh canvases, as the site does today; errors after that are reported through `on('error')` and stop the loop.

### Scene interface

A scene module exports `createScene(options, view)`, which may be async (the water slab fetches its start state), returning the simulation plus what the loop and renderer need, and optionally `layout(view)` choosing the box size and scale from the canvas size. `view` is `{ cssWidth, cssHeight, dpr }`. The scene object provides `dt`, `step()`, `setProbe(point | null, steps)`, `timeFs`, `observables()` (for the water slab: temperature, target, kinetic, potential and total energy per particle in kcal/mol; the site converts to meV), and a `renderer` factory. The built-in water slab wraps `createWaterSlab`, which already crops a stored start to the box and heals it (`start`, `healSteps`), so only the fetch is new; it and carries the hero's sizing rule (box width up to 205 Å, at least 4 px/Å, height a whole number of relaxed gold rows between given pixel limits) as options with today's values as defaults.

### Water-slab renderer

- `createWaterSlabRenderer(ctx, scene, { theme, sizes, dpr, scale })`, usable on its own without `mount` (for example in a demo page on the main thread).
- Draws what the hero draws today, from per-species index lists built once per scene: O and H sprites, Na and Cl sprites with + and - glyphs, gold atoms with charge halos (half-resolution halo sprites, faint ones skipped, brightness normalised by a smoothed maximum), periodic wrap in y, the cursor probe with a glyph for its sign, on an opaque canvas.
- Optional profile strip on a second canvas: water, Na and Cl concentration profiles relative to the bulk middle of the cell, with the dashed bulk guide.
- Theme: named colours (background, outline, water, hydrogen, Na, Cl, gold, probe, positive and negative charge, guide, water line) and sizes (outline widths, sprite scales, halo scale, profile line widths, alpha values), each with a default, so the renderer works with no theme. The site passes its CSS tokens as today.

### Site

- `hero-engine.js` shrinks to the hero's configuration: theme from tokens, scene options (Cl override, start file, potential, temperature, cursor charge), layout limits.
- `hero-worker.js` is deleted.
- `hero.js` keeps the panels, the settings, the log plot, the corner rule and the readout, and talks to the handle from `mount`.
- The "Simulated time per frame (fs)" slider becomes "Speed (ps/s)".
- jiggle's copy in `public/js/jiggle.esm.js` is updated from the new release, as DEPLOY.md describes.

## Testing

- jiggle, Node: `FixedStepClock` gives the same simulated time after one second of frames at 30, 60 and 144 Hz; the budget turns an over-budget frame into slow motion and the debt clamp drops a long stall; the water slab's profile average and observables no longer depend on how steps are grouped into frames.
- jiggle, browser: a demo page that mounts the water slab with no theme, run in headless Chrome.
- Site, headless Chrome (the `.superpowers/cdp-*.mjs` scripts): the hero renders as before; simulated ps per real second is the same at normal speed and under CPU throttling until the budget applies; physics and draw ms do not regress from today (about 2.6 and 2.1 ms per frame); worker failure still falls back to the main thread.

## Calls made while writing (Claude's, for Fabrice to check)

- Rebuilds replay the last `call` per method and `set` per key; nothing is persisted between visits.
- The probe target updates once per frame and is spread over that frame's steps.
- Step-counted cadences stay in steps; samples are taken on simulated-time boundaries checked after every step.
- `createScene` may be async; the existing crop and heal in `createWaterSlab` are reused.
- The worker host has no side effect outside a marked worker; failure to start a worker falls back to the main thread.

## Left to the builder

- Module and function names beyond `mount`, `FixedStepClock` and `createWaterSlabRenderer`, and how the worker host and the main-thread engine share code.
- The exact debt clamp, the profile sampling interval and window in simulated time, and the smoothing time constants, keeping today's look at the default speed.
- The renderer's default theme, as long as it is legible on its own.
- How the d.ts, README and CHANGELOG describe the new API, and the version bump.
