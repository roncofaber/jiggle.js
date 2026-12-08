# Scenes

[README](../README.md) · [Installation](install.md) · Scenes · [Building a system](building-a-system.md) · [Reactions](reactions.md) · [Lattice Monte Carlo](lattice.md) · [Reference](reference.md) · [Units](units.md)

A scene is a ready-made simulation with its own renderer and controls. `mount` runs one on a canvas; the scenes can also be built and stepped without it.

- [Mount a scene](#mount-a-scene): options, time and speed, the worker, sizing, the handle, events and observing
- [The water slab](#the-water-slab): water and NaCl between gold electrodes
- [The electrode slab](#the-electrode-slab): its simpler single-site sibling
- [The lattice scene](#the-lattice-scene): lattice Monte Carlo on a canvas

## Mount a scene

`mount` runs a scene on a canvas, with the frame loop, pausing, resizing and the mouse handled for you, and returns a handle:

```js
import { mount } from 'jiggle.js';
const handle = mount(document.querySelector('canvas'), { scene: 'waterSlab', options: { potential: 9.2 } });
handle.on('stats', s => console.log(s.simSpeed, 'ps/s'));
```

### Mount options

| Option | Default | Description |
|--------|---------|-------------|
| `scene` | required | `'waterSlab'`, `'lattice'`, or the URL of a module exporting `createScene(options, view)` (see [Custom scenes](#custom-scenes)) |
| `options` | `{}` | The scene's options: [water slab](#mounting-the-water-slab), [lattice](#the-lattice-scene) |
| `renderer` | `{}` | The look: `{ palette, sizes }` (water slab), `{ palette }` (lattice) or a whole `{ look }`; `backend` forces `'webgl2'` or `'canvas2d'` |
| `speed` | `600` | Simulated time per real second, in the scene's time unit (see [Time and speed](#time-and-speed)) |
| `budgetMs` | `20` | Most ms of stepping per frame |
| `worker` | `'auto'` | `'auto'`, `false` (main thread), or a function returning a `Worker` (see [Worker](#worker)) |
| `workerUrl` | `null` | URL of a copy of `dist/jiggle.worker.js` |
| `reducedMotion` | `'auto'` | `'auto'` follows `prefers-reduced-motion`; `true` or `false` forces it |
| `maxDpr` | `2` | Cap on the device pixel ratio |
| `pointer` | `true` | Mouse over the canvas moves the scene's cursor; `false` turns that off; `{ filter }` turns it off where `filter(event)` returns false |
| `canvases` | `{}` | Extra canvases by name, handed to the scene's `drawExtras` as 2D contexts, such as `{ profiles }` for a concentration strip |
| `debug` | `false` | Adds `finite` to the `stats` event |

### Time and speed

Each display frame runs the fixed steps owed for the real time that passed, so a scene advances at the same pace at 30, 60 or 144 Hz. `speed` is in the scene's time unit per real second:

| Scene | Time unit | `speed` default 600 means | `stats.simSpeed` | observe `t` |
|-------|-----------|---------------------------|------------------|-------------|
| `waterSlab` | fs | 0.6 ps of simulated time per second | fs per ms (= ps/s) | fs |
| `lattice` | sweeps | 600 sweeps per second | sweeps per ms | sweeps |

Stepping is capped at `budgetMs` per frame: a device that cannot keep up runs in slow motion, and `stats.simSpeed` reports what it achieved. After a stall or a hidden tab it carries on without catching up. A scene pauses while the canvas is off screen or the tab is hidden, and with `handle.pause()`.

Under reduced motion the scene runs a fixed span before drawing a single frame (8000 fs for the water slab, `staticSweeps` for the lattice), and runs it again after each `call`.

### Worker

Where the browser allows it (module workers and `transferControlToOffscreen`), the scene runs in a worker started from jiggle's own file, so a site still copies only `jiggle.esm.js`.

- A bundler that inlines jiggle into an app chunk breaks that. There, start the worker entry yourself with `worker: () => new Worker(new URL('jiggle.js/worker', import.meta.url), { type: 'module' })`, a form Vite and webpack both bundle, or point `workerUrl` at a copy of `dist/jiggle.worker.js`.
- A worker that fails to start, a canvas that already has a 2D context, and the UMD build run on the main thread instead.
- A worker that fails after taking the canvases leaves copies in their place (same attributes, new elements): read `handle.canvas` rather than keeping the old one.
- In the worker, the scene uses the worker's own style registries, so a style registered on the page is unknown there; see [The lattice scene](#the-lattice-scene).

### Sizing

The scene fills the canvas's CSS width, and the scene sets its height: `mount` sets `canvas.style.height` to the `layout` event's `heightPx`. A canvas with no width (hidden) is built once it gets one; width changes rebuild the scene (debounced by 200 ms), and device pixel ratio changes (zoom, another screen) only resize it.

### Handle

| Member | Description |
|--------|-------------|
| `call(method, ...args)` | Calls one of the scene's controls (water slab: `setPotential`, `setTemperature`, `setCursorCharge`, `setThermostat`, `setChargeMode`, `setChargeScale`; lattice: `setTemperature`). The latest call per method is replayed after a rebuild |
| `set(key, value)` | `'speed'` or `'budgetMs'`, kept across rebuilds |
| `observe(everyFs, fn)` / `unobserve()` | Samples every `everyFs` of simulated time (the scene's time unit); see [Observing](#observing) |
| `on(event, fn)` | Subscribes to an event; returns a function that unsubscribes |
| `probe(x, y)` / `probe(null)` | Moves the scene's cursor to CSS px relative to the canvas, or removes it: for a canvas under other elements, use `pointer: false` and call `probe` from their pointer events |
| `pause()` / `resume()` | Stop and restart stepping |
| `setLook(data)` | Replaces the `renderer` data and restyles while running |
| `rebuild({ options, renderer })` | Rebuilds the scene, with `options` merged over the current ones and `renderer` replacing the current one |
| `destroy()` | Stops the scene and the worker and removes the listeners |
| `canvas` | The canvas in use (a copy if a failed worker took the original) |

### Events

| Event | Payload |
|-------|---------|
| `ready` | none; the scene is built (and relaxed, if it started fresh) |
| `layout` | `{ width, height, scale, heightPx, offsetPx }`: the box in Å, px per Å, the canvas height in CSS px, and (water slab) the width in CSS px of each side band of drawn gold |
| `stats` | Every 250 ms: `{ fps, physMs, drawMs, simSpeed, speed, readout }`; `physMs` and `drawMs` are the mean ms per frame spent stepping and drawing, `simSpeed` the achieved and `speed` the requested simulated time per ms, `readout` `{ temperature, timeFs }`, and with `debug` `finite` (every position and velocity finite; undefined for a scene without `finite()`, such as the lattice). Under reduced motion only `{ readout, speed: 0, simSpeed: 0 }` after the frame |
| `warning` | A message string, such as `'Stored start unusable: ...'` when a fetched `start` does not match the scene and it starts fresh (a `start` URL that cannot be fetched starts fresh without one) |
| `error` | A message string |

In `readout`, `temperature` is the water's translational temperature in K for the water slab and the lattice temperature in its units style for the lattice; `timeFs` is the scene's time (sweeps for the lattice).

### Observing

`observe(everyFs, fn)` calls `fn` with `{ list }`, the samples taken since the last call: one at the first step at or past each multiple of `everyFs` of simulated time, and at most one per step. When observing starts and after each rebuild, `fn` first gets `{ reset: true, list: [] }`, so a plot can clear itself.

| Scene | Sample fields |
|-------|---------------|
| `waterSlab` | `t` (fs), `T` (water translational temperature, K), `target` (the thermostat target, K, which moves toward a new `setTemperature` at `rampKPerPs`), and `ke`, `pe`, `total`, `conserved` (kcal/mol per particle: gold atoms, water molecules and ions), `epoch` |
| `lattice` | `t` (sweeps), `T`, `energy` (per site) and `order`, in the units style |

To convert the water slab's energies to meV, multiply by `1000 / KCAL_PER_VOLT`.

### Custom scenes

Any other value of `scene` is the URL of a module exporting `createScene(options, view)`, which returns a `MountScene` (see `dist/jiggle.d.ts`): `dt`, `timeFs`, `layout`, `fresh` (true to have the engine call `relax(steps)` before `ready`, which it must then provide), `warning` (a string or `null`), `step()`, `afterStep()`, `setProbe(point, steps)`, `readout()`, `observables()`, `calls` and `renderer(canvas, extras, data)` (given the main canvas, to open with `CanvasRenderer`, the extra canvases' 2D contexts and mount's `renderer` option; it returns `{ draw({ elapsedMs }), drawExtras?({ ready }), resize({ dpr }), setLook(data), destroy?() }`, `drawExtras` called at most every 100 ms), and optionally `staticFs`, the simulated time run before the single frame under reduced motion (default 8000), and `finite()`, which `debug` reports. It runs where the engine runs, usually the worker; a module that registers styles must import the same `jiggle.esm.js` the page uses.

## The water slab

`createWaterSlab` is jiggle's research scene: explicit rigid two-dimensional water and NaCl between two gold electrodes, with the potential difference (or the charge) as the control variable. Use it through `mount`, or build the scene yourself:

```js
import { createWaterSlab } from 'jiggle.js';

const scene = createWaterSlab({ width: 205, height: 86, potential: 9.2 });   // potential in kcal/(mol e)
scene.relax();
scene.step();
scene.sample();
scene.setProbe({ x: 100, y: 40 }, 5);
```

The scene is an ordinary `createSystem` input plus a runtime layer, and `waterSlabInput(options)` returns that input, so it doubles as the worked example of a full system: gold electrodes with relaxed layer gaps, rigid waters, ions, groups, thermostat fixes, `freeze` or `recenter`, an `lj/sf/coul/dsf` (or `lj/sf/coul/long` with `kspace` and `efield`) pair style and an `electrode/conp` fix:

```js
import { waterSlabInput, createSystem } from 'jiggle.js';

const { input, layout } = waterSlabInput({ width: 205, height: 86, potential: 9.2 });
console.log(input.fixes.map(f => f.style));   // ['freeze', 'temp/csvr', 'temp/csvr', 'electrode/conp']
const sim = createSystem(input);               // the scene's physics, without its cursor, profiles and setters
```

`input` takes the scene's options (validated as `createWaterSlab` does; custom `Thermostat` instances are left out) and lists the atoms as gold (left electrode then right, back layer first), ions, the cursor (species `P`), then each water's O, H, H; `layout` carries the electrode index lists, `surfXL`, `surfXR`, `layerX`, `nAu`, `nIon`, `nWater`, the cursor index and the resolved options. `createWaterSlab` builds the input with `createSystem` and adds the cursor, profiles, setters and diagnostics.

### Mounting the water slab

As `scene: 'waterSlab'`, `options` are the [water slab options](#water-slab-options) below (except `width` and `height`, which the layout sets, and `window`, which `profileWindowFs` sets) plus:

| Option | Default | Description |
|--------|---------|-------------|
| `start` | `null` | A URL or an `exportState()` object (see [Stored states](#stored-states)). A start that does not match the scene sends a `warning` event saying why; a URL that cannot be fetched sends none. Either way the scene starts fresh, relaxed for 500 steps before `ready` |
| `layout` | see below | Limits of the box and its drawing scale |
| `sampleEveryFs` | `10` | Simulated fs between concentration-profile samples |
| `profileWindowFs` | `10000` | Simulated fs the profiles average over |
| `rampKPerPs` | `50` | K per ps at which the thermostat target follows `call('setTemperature', T)` |

The `layout` limits and their defaults are `{ boxWidth: 205, boxHeight: 74, minScale: 4, maxScale: Infinity, minHeightPx: 440, maxHeightPx: 640 }` (Å and px). The drawing scale is `cssWidth / boxWidth` clamped to `[minScale, maxScale]`; the box is `boxWidth` wide, or narrower on a canvas below `boxWidth * minScale` px; its height is the whole number of relaxed gold rows nearest to `boxHeight * scale` clamped to `[minHeightPx, maxHeightPx]`. Past `maxScale` the box stops growing and sits in the middle of the canvas, leaving side bands `offsetPx` wide, which a wrapper (below) can fill. `waterSlabLayout({ cssWidth }, limits, options)` returns the same `{ width, height, scale, heightPx, offsetPx }` as the `layout` event, for a page that has to size its stage before the scene is built; pass the same `limits` as `options.layout`, and the slab options that change the gold rows (`auLayers`, `ljCutoff`, `latticeA`, `forceField`).

The scene is drawn by `CanvasRenderer` with `waterSlabLook({ palette, sizes, forceField, cursorSigma })`, themed with `renderer: { palette, sizes }` over `WATER_SLAB_PALETTE` (`background, line, water, h, Na, Cl, Au, probe, chargePos, chargeNeg`) and `WATER_SLAB_SIZES` (`line` and `lineGlyph`, the outline and glyph strokes in px; `oScale`, `clScale`, the O and Cl radii over sigma / 2; `hRadius` in Å; `waterAlpha`; `cursorScale`; `haloScale`, the gold glow's radius over the gold's; `shadow`, `wobble`, `hatch`; `referenceScale`), and restyled while running with `handle.setLook({ palette, sizes })`. The sizes `shadow` (hard offset shadow), `wobble` (hand-drawn outlines, four variants per species) and `hatch` (hatched gold) are off by default; with `referenceScale` (px/Å) the stroke sizes hold at that zoom and follow the drawing scale, never thinner than a 1 px line or a 2 px hatch spacing. The cursor is the look's mark with id `'cursor'`, which the scene shows with the sign of its charge.

A page extends the scene from its own module, which `mount` loads by URL (in the worker, so it imports the same `jiggle.esm.js` the page uses). `createWaterSlabScene(options, view, { extendLook, drawExtras })` takes `extendLook(look, slab, layout)`, which returns the look to draw and is called again on every `setLook`, and `drawExtras(extras, slab, layout, { ready, dpr })`, which draws on the extra canvases (`ready` is false while a reduced-motion frame is being computed; `dpr` is the current device pixel ratio). Gold drawn in the side bands, and a concentration-profile strip:

```js
// hero-scene.js
import { createWaterSlabScene } from 'jiggle.js';

function extendLook(look, slab, layout) {
    if (!layout.offsetPx) return look;
    const s = slab.store, points = [];
    for (const side of [-1, 1]) {
        // This electrode's layers, outermost first
        const atoms = slab.indices.Au.filter(i => (s.x[i] < layout.width / 2) === (side < 0)).sort((a, b) => side * (s.x[b] - s.x[a]));
        const layers = [];
        for (const i of atoms) {
            const last = layers.at(-1);
            if (last && Math.abs(s.x[i] - last.x) < 1) last.ys.push(s.y[i]); else layers.push({ x: s.x[i], ys: [s.y[i]] });
        }
        // The two outer layers repeat outward at their spacing, alternating as the lattice does, past the canvas edge
        const step = Math.abs(layers[0].x - layers[1].x), count = Math.ceil(layout.offsetPx / (step * layout.scale)) + 1;
        for (let k = 1; k <= count; k++) for (const y of layers[k % 2].ys) points.push([layers[0].x + side * k * step, y]);
    }
    const { select, ...gold } = look.marks.find(m => m.mark === 'disc' && m.select?.species === 'Au');
    return { ...look, marks: [...look.marks, { ...gold, points }] };
}

function drawExtras({ profiles: g }, slab, layout, { ready, dpr }) {
    if (!g) return;
    g.clearRect(0, 0, g.canvas.width, g.canvas.height);
    if (!ready) return;
    const rel = slab.relativeProfiles();                 // { from, to, water, Na, Cl }, each { x, value }
    // ... draw rel.water, rel.Na and rel.Cl across (x * layout.scale + layout.offsetPx) * dpr device px
}

export const createScene = (options, view) => createWaterSlabScene(options, view, { extendLook, drawExtras });
```

```js
mount(canvas, { scene: new URL('./hero-scene.js', import.meta.url).href, canvases: { profiles: strip } });
```

### Model

Rigid two-dimensional water (TIP3P geometry, O-H 0.9572 Å and H-O-H 104.52°, charges and O Lennard-Jones from TIP3P-Ewald, Price and Brooks 2004, Lennard-Jones on O only) and NaCl (Joung-Cheatham) between two gold electrodes. The water O charge is -0.498 (0.6 of TIP3P, which keeps two-dimensional water mobile and uniform at `waterDensity = 0.08` Å^-2; H carries -qO / 2) and the ions are at ±0.48, 0.8 of the water's scale as scaled-charge ion models are in 3D. At that ratio the 2.5 mol/kg salt has 0.4-0.5 Na-Cl contacts per ion and few clusters; with ions at the water's own scale it has 1.1-1.2 and about 40% of the ions in clusters of four or more (hero box, 300 K, 150 ps). Waters are rigid bodies (centre of mass and one angle) with Langevin translation and rotation; after every step the O and H sites in `store` are current (H positions are wrapped in y like every site, so take H minus O with the minimum image).

Coulomb is the damped shifted force of Fennell and Gezelter (`DSFKernel`, `coulombAlpha = 0.2` Å^-1 at the 6 Å cutoff, 332.0637 kcal Å/(mol e²), intramolecular pairs excluded); the damping keeps the force error per ion near 10% against an undamped sum, against 21-25% at `2 / coulombCutoff`. Lennard-Jones is shifted in force/r so it is the exact derivative of its energy. `PackedPairForce` evaluates both from cell-sorted Verlet lists (skin 2.5 Å, rebuilt when a site has moved half the skin); the thermostat acts every `thermostatEvery`-th step. The Coulomb pairs inside the cutoff when the list is built are evaluated every step; the rest, the skin shell, can only enter the cutoff during the list's life, and are evaluated every `shellEvery`-th step as an impulse of `shellEvery` times their force, which keeps the integrator time-reversible. `shellEvery: 2` (the default) saves about 5-10% per step; without a thermostat the energy then wanders by 0.1-0.3% of the kinetic energy over 3 ps, against 0.015% with `shellEvery: 1`. The scene needs `height >= 3 * (max(coulombCutoff, ljCutoff) + skin)`.

Constant potential uses `ConstantPotential` with the DSF kernel: the matrix is `A_ij = DSFKernel.energy(r_ij)` over the charged gold sites, including gold-gold pairs, and the right-hand side includes every charged non-electrode site (water O and H, ions) and the probe, so the forces at the solved charges are exact derivatives of the constant-potential energy. The diagonal is the kernel at `selfRadius = 1` Å (about 234 kcal/(mol e²) at the default damping); it is a capacitance parameter, not the DSF self energy, which is negative and would make `A` indefinite. Charges are re-solved every `cpmEvery` steps (default 1). Each solve gives the charges the electrolyte induces at zero potential and each electrode's response to a unit potential; their sums form a 2 x 2 capacitance matrix, as in LAMMPS `fix electrode`, from which `chargeMode: 'potential'` fixes the potential difference, `'charge'` fixes the left electrode's charge `electrodeCharge` (the right one has the opposite), and `'thermo'` moves the charge as the thermo-potentiostat of Deissenbeck et al. (PRL 2021, LAMMPS `fix electrode/thermo`), which samples the constant-potential ensemble at `temperature` with time constant `thermoTau`. `cpm.charge`, `cpm.potentialDifference` and `cpm.vacuumCapacitance` report the left charge in e, the potential difference in kcal/(mol e) and the empty cell's capacitance in e²/(kcal/mol). With `'dsf'` the plates do not interact once the gap exceeds the DSF cutoff, so `vacuumCapacitance` and `capacitance()` are each plate's self-capacitance rather than the cell's, and do not fall with the gap; use `'ewald'` or `'pppm'` for capacitance numbers.

### Water slab options

| Option | Default | Description |
|--------|---------|-------------|
| `width`, `height` | required | Box size in Å |
| `dt` | `2` | Timestep in fs (12 fs is six steps; equipartition holds, 4 fs heats the gold) |
| `temperature` | `300` | Thermostat temperature in K (`setTemperature(T)` changes it) |
| `thermostat`, `tau` | `'csvr'`, `100` | `'csvr'`: stochastic velocity rescaling (Bussi, Donadio and Parrinello 2007) with time constant `tau` in fs, one `CSVRThermostat` on the mobile gold and one on the fluid, each rescaling water translation, water rotation and ions separately; it samples the canonical ensemble while barely perturbing the dynamics. `'langevin'`: per-particle friction and noise (`gamma`, `ionGamma`). `'csvr/regional'`: CSVR per slab of `region` Å along x (default 20). `'nose-hoover'`: a Nosé-Hoover chain with `tau`. Any `Thermostat` instance, or an array of them, is used as given. `relax` always uses Langevin |
| `gamma` | `0.005` | Langevin friction of the water (translation and rotation) in fs^-1, with `thermostat: 'langevin'` |
| `ionGamma` | `0.01` | Langevin friction of ions and mobile gold in fs^-1 |
| `maxSpeed` | `0.05` | Speed cap in Å/fs (a safeguard; `stats.speedCaps` counts hits) |
| `waterDensity` | `0.08` | Water molecules per Å^2 of fluid |
| `pairsPerWater` | `1 / 22` | NaCl ion pairs per water |
| `forceField` | `WATER_SLAB_FF` | Charges, masses and Lennard-Jones terms per species, and explicit cross terms (see above); a stored start must have been made with the same force field (version 3) or charges (version 2) |
| `coulombCutoff`, `ljCutoff` | `6` | Cutoffs in Å |
| `coulombAlpha` | `0.2` | DSF damping in Å^-1 |
| `coulomb` | `'dsf'` | `'dsf'`, `'ewald'` or `'pppm'` (see [Long-range electrostatics](#long-range-electrostatics)) |
| `accuracy`, `pppmOrder`, `pppmMesh` | `1e-5`, `5`, `null` | Relative force accuracy of `'ewald'` and `'pppm'`; PPPM assignment order and mesh `[mx, my]` (`null`: the coarsest that meets `accuracy`) |
| `skin`, `shellEvery`, `thermostatEvery` | `2.5`, `2`, `6` | List skin in Å, steps between skin-shell Coulomb evaluations (`1` is exact), steps between thermostat applications |
| `auLayers`, `electrodeMode`, `charge` | as `createElectrodeSlab` | Gold layers per electrode, anchoring (`'anchored'`, `'frozen'`, `'recenter'`) and uniform surface charge |
| `latticeA` | relaxed | Gold row spacing in Å; defaults to `relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, gold: forceField.Au }).spacing` (2.9403 Å for 3 layers and a 6 Å cutoff) |
| `chargeMode` | `'potential'` | `'uniform'`, `'potential'`, `'charge'` or `'thermo'` (see above) |
| `potential`, `cpmEvery`, `cpmSites` | `0`, `1`, `'surface'` | As `createElectrodeSlab` |
| `electrodeCharge`, `thermoTau` | `0`, `100` | Left electrode charge in e for `'charge'`; thermo-potentiostat time constant in fs |
| `cpmInvertEvery` | `0` | Steps between Cholesky factorizations of the constant-potential matrix, which every charge update in between reuses (refactored at once when the charged sites change); the charges then lag the gold motion slightly, so the gold forces are no longer exact derivatives. `0` solves iteratively at every update |
| `selfRadius` | `1.0` | Å; the constant-potential diagonal is the Coulomb kernel at this distance: with `'dsf'` the DSF kernel (about 234 kcal/(mol e²) at 1 Å with the default damping), with `'ewald'` or `'pppm'` the real-space kernel plus the reciprocal self-image term (roughly `COULOMB_K / selfRadius`, larger in wider boxes), so switching solver changes the capacitance at the same radius. It sets the capacitance: a larger radius lowers the diagonal and raises the charge per volt, a smaller one the reverse |
| `cursorSigma`, `cursorEpsilon` | `4.0`, `3.0` | Lennard-Jones size in Å and well depth in kcal/mol of the cursor, mixed with every species by Lorentz-Berthelot (gold included); `cursorSigma` also sets how big the cursor is drawn. The repulsive core `sigma_ij 2^(1/6)` must stay inside `cursorCutoff`, which must not exceed `height / 2` |
| `cursorCharge`, `cursorCutoff` | `1`, `8` | Cursor charge in e, and the cutoff in Å of all its Coulomb (damped shifted force, `alpha = 2 / cursorCutoff`) and Lennard-Jones (shifted force) pairs; the same for every species |
| `cursorGrowSteps` | `40` | Steps over which the cursor's sigma and charge grow from zero after `setProbe` activates it (epsilon stays full, so with Lorentz mixing each pair starts at half its partner's sigma), so that it does not blast the molecules it appears on; `0` switches it on at full size |
| `ionBin`, `waterBin`, `window` | `1.0`, `0.5`, `900` | Profile bins and window |
| `start`, `healSteps` | `null`, `500` if cropped, else `0` | A stored state from `exportState()` and the length of the soft heal (steps of 0.5 fs) |
| `seed` | random | Seed of all the scene's randomness |

### Force field

The model is the `forceField` option, an object of explicit values like a LAMMPS data file. `WATER_SLAB_FF` holds the defaults (kcal/mol, Å, amu, e):

| Species | `epsilon` | `sigma` | `mass` | `q` |
|---------|-----------|---------|--------|-----|
| `Au` | `5.29` | `2.629` | `196.97` | |
| `Na` | `0.08744` | `2.4393` | `22.99` | `+0.48` |
| `Cl` | `0.03559` | `4.4777` | `35.45` | `-0.48` |
| `water` | `0.102` | `3.188` | TIP3P | `qO = -0.498` |

| Pair | `epsilon` | `sigma` |
|------|-----------|---------|
| `Au-Na` | `0.010` | `3.735` |
| `Au-Cl` | `5.50` | `2.612` |

- Entries replace the default entry whole: `Au: { epsilon, sigma, mass }`, `Na` and `Cl`: `{ epsilon, sigma, mass, q }` (`Cl.q` must be `-Na.q`, since the liquid is kept neutral by ion counts), `water: { qO, epsilon, sigma }` (TIP3P geometry and masses).
- `pairs` merge key by key with the default pairs: explicit Lennard-Jones cross terms keyed by two of the sites `Au`, `Na`, `Cl`, `O` in either order, so `{ 'Na-Au': { epsilon, sigma } }` replaces the default `Au-Na` and keeps `Au-Cl`. The string `'mix'` removes a default pair so it mixes by Lorentz-Berthelot, as every pair not listed does. A pair given in both key orders throws.
- `scene.forceField` is the resolved model.

```js
// Au-Cl mixes again; the ions are at +-0.6 e.
createWaterSlab({ width: 205, height: 86, forceField: {
    Na: { ...WATER_SLAB_FF.Na, q: 0.6 }, Cl: { ...WATER_SLAB_FF.Cl, q: -0.6 },
    pairs: { 'Au-Cl': 'mix' },
} });
```

Gold-ion Lennard-Jones terms are explicit, not mixed: Lorentz-Berthelot mixing gets ion adsorption on gold wrong (Roncoroni et al., J. Chem. Phys. 2026). `AU_ION_3D` holds that paper's terms for Joung-Cheatham ions, fitted in 3D to MLIP adsorption free energies (Au-Na epsilon 0.010 kcal/mol, sigma 3.735 Å; Au-Cl 3.152, 2.750). `AU_ION_2D`, the default `pairs` of `WATER_SLAB_FF`, refits them for this 2D scene: with water and ion charges both scaled by 0.6 and a 2D gold slab, Au-Cl binds about half as strongly as in 3D. The fit samples the free energy of one ion against its x distance from the surface layer by umbrella sampling (frozen, uncharged gold, 298 K, 0.25 Å windows, WHAM) and applies the paper's first-order correction (the change of the laterally Boltzmann-averaged ion-slab Lennard-Jones energy) to match the 3D profiles of `AU_ION_3D`. Na keeps its 3D terms (free energy within 0.8 kcal/mol rms of the 3D profile, no contact adsorption); Au-Cl becomes epsilon 5.50 kcal/mol, sigma 2.612 Å (contact minimum -8.0 kcal/mol at 2.58 Å against -8.4 at 2.64 Å in 3D). The fit used the earlier DSF damping `alpha = 1/3` Å^-1 and ions at ±0.6, and was not redone for the default 0.2 and ±0.48. `scene.setBias(fn)` adds external forces after the pair forces, as the umbrella restraint does.

The two electrodes are the halves of one gold slab of `2 * auLayers` layers that continues through the x boundary: the layers alternate by half a row (ABAB stacking) across the whole slab, the back layers of the two electrodes included, and they sit at the layer gaps of the relaxed slab. `relaxGoldSlab({ auLayers, ljCutoff, spacing })` gives that geometry: the minimum of the bare slab's energy with the scene's shifted-force Lennard-Jones, rows periodic along y, as `{ spacing, gaps, energy }` (Å, Å between consecutive layers, kcal/mol per atom). With `spacing` null the row spacing is optimised too (a cell relaxation along the surface); otherwise only the layer gaps relax.

### Stored states

A scene starts from a stored, pre-equilibrated state when `start` is given, which skips the hundreds of picoseconds an electric double layer needs to form. `scene.exportState()` returns a JSON-serialisable object (format version 3, box, `latticeA`, `auLayers`, `charges` of Na, Cl and water O, the resolved `forceField`, `electrodeMode`, each water as centre of mass x, y and angle, each ion as species, x, y; rounded to 0.001 Å and 0.001 rad; no gold and no velocities). `createWaterSlab({ width, height, start })` accepts any `width <= start.width` and `height <= start.height` and throws a `RangeError` for a larger box or a start made with a different `latticeA`, `auLayers`, `forceField` (version 3; the error names the first differing path, such as `forceField.Na.mass`) or format version. Version 2 starts, which carry no force field, are still accepted and checked on charges only. A start therefore fails loudly, never silently: it has to be regenerated only when the force field, `latticeA`, `auLayers` or the charges change, or when a jiggle release bumps the format version (3 now). The left half of the new box keeps `[0, width / 2)` of the start and the right half takes `[start.width - width / 2, start.width)`, so each electrode keeps its own interface and double layer and the seam falls in the liquid; in y the window `[0, height)` is taken. Molecules are kept by centre of mass; gold is regenerated for the new height; a water or ion is removed when it is closer than 0.7 of the Lorentz-mixed Lennard-Jones sigma to gold or to a heavier site of another molecule (O for water), taking the minimum image in y, removing waters before ions. Ions of the surplus species nearest the middle of the box are then removed until the liquid is neutral, a soft `relax(healSteps)` smooths the seams, and velocities are drawn at `temperature`. A start used at its own size is not healed. The gold row count is `round(height / latticeA)`, so the gold is unstrained only when `height` is a whole number of `latticeA` (25 rows are 73.508 Å); for other heights the rows are stretched or squeezed to fit, and a cropped start's interface registry with the gold shifts along y, which the heal absorbs.

### Stepping and control

The scene is built on the engine through its `createSystem` input: the waters are a `RigidBodySet`, the ions and mobile gold the default `AtomSet`, the cursor a `KinematicSite`, the thermostats `Thermostat` components on named groups (`gold`, `fluid`, `waters`, `ionsAndGold`), and `scene.step()` is `scene.sim.step()`. `scene.sim.energy()` leaves out the scene's own potential terms, so use `scene.energy()`. To add forces use `scene.setBias(fn)`, called after the pair forces of every force evaluation as `fn(store, sim)` (a `postForce` hook), as the umbrella restraint does (`harmonicRestraint` makes one).

The scene exposes `sim`, `store`, `coulomb` (the `DSFKernel`, or the `EwaldKernel` with `'ewald'` and `'pppm'`; its `probe` and `probeKernel` carry the cursor into the constant-potential solve), `pairs`, `cpm`, `thermostat` (the first of `sim.thermostats`, or `null` with `'langevin'` at `gamma` and `ionGamma` 0, which add no thermostat), `profiles` (`water` counts O in group `'W'`, `ions` has `'Na'` and `'Cl'`), `water` (`o`, `h` with `h[2m]` and `h[2m + 1]` the H of molecule `m`, and the centre of mass, angle and velocities of each body), `stats`, `electrodes`, `surfXL`, `surfXR` and `timeFs`. Water sites have `fixed = 1` in `store` because they are integrated as bodies. `step()` advances one `dt` (also available as `sim.step()`); `setProbe({ x, y }, steps = 1)` activates the cursor and pins it to the point (at once when it is first activated, afterwards moving linearly there over `steps` steps, so a frame of n steps passes `n`), or removes it with `null`. The cursor is an extra site (`scene.cursor`: `index`, `sigma`, `active`, `x`, `y`; species `'P'`) that exerts and feels nothing when inactive; when active it acts on every site through the same Lennard-Jones and Coulomb as the rest of the system with its own `cursorCutoff`, but its position is kinematic: forces on it are discarded and it is not thermostatted or counted in any temperature, profile or `exportState`. Its charge is part of the constant-potential right-hand side, so the electrodes respond to it, and the solve happens at the next force pass, not in `setProbe`. A cursor driven faster than `maxSpeed` outruns the molecules it pushes and trips the speed cap, so raise `maxSpeed` (0.2 Å/fs) for fast mouse sweeps; `setCursorCharge(q)` changes the cursor charge in e (it also scales with the growth after activation); `setTemperature(T)` sets the target of every thermostat in K; `setThermostat(kind, { tau, gamma, ionGamma } = {})` replaces the thermostats with another built-in kind (`'csvr'`, `'langevin'`, `'csvr/regional'`, `'nose-hoover'`) at the current target, keeping positions and velocities; the time constants given replace the scene's and are kept for later kinds (`tau` for the CSVR kinds and Nosé-Hoover, `gamma` and `ionGamma` for Langevin), and with the default `thermostatEvery` 6 at `dt` 2 fs every kind holds the fluid at its target for `tau` from 12 to 1000 fs and `gamma` from 0.001 to 0.3 fs^-1, while a Nosé-Hoover `tau` under about 25 fs spends extra chain sub-steps and its single chain heats the gold only through the liquid, so the gold runs up to about 15% cool for tens of ps after a switch; `setChargeMode('uniform')` stops the constant-potential solve and sets every gold charge to 0 (`setPotential` then only stores the value), and the scene's own constant-potential mode solves again at the next force pass (a scene built with `'uniform'` has no solver to resume); `setChargeScale(k, { ions = false })` sets the water charges, and with `ions` the ion charges, to `k` times their values at build: water mobility hardly changes from 0.5 to 1.3, falls to about 0.4 times at 1.5 as the planar hydrogen-bond network stiffens (it stays stable up to 2 at `dt` 2 fs), and with `ions` contact ion pairing rises with `k` (about 10% of Na at 0.5, 25% at 1, 30% at 1.3). All three start a new energy epoch, and `state.thermostat`, `state.tau`, `state.gamma`, `state.ionGamma`, `state.chargeMode`, `state.chargeScale` and `state.ionChargeScale` report them; `setCharge`, `setPotential`, `setCpmSites`, `setElectrodeMode` and `relax(steps = 3000)` behave as in `createElectrodeSlab`, and `setElectrodeCharge(Q)` sets the left charge in `'charge'` mode; `exportState()` returns the stored state described above; `kinetic()`, `temperatures()` and `potentialEnergy()` (pairs, constant-potential energy, cursor and, with `'ewald'` or `'pppm'`, the reciprocal, self, background and field terms, kcal/mol) report diagnostics. `energy()` returns `{ kinetic, potential, heat, work, conserved, epoch }`: `heat` is the energy the thermostats added, `work` the energy the moving cursor added, and `conserved = kinetic + potential - heat - work` (plus a Nosé-Hoover chain's own energy) stays constant up to integration error while `epoch`, which counts discrete changes (settings, the cursor appearing, growing or leaving, `relax`), stays the same; it leaves out `setBias` forces and holds for charges solved every step. `sample()` adds a sample to `profiles.ions`, `profiles.water` and `profiles.charge` (the charge of every site but the cursor, per `waterBin`) and records the left electrode charge; `potentialProfile()` returns the mean potential across x over the window in kcal/(mol e), the model's own DSF potential averaged over y, so exact up to the binning (with `'dsf'` it shows no macroscopic potential drop, since the DSF interaction ends at the cutoff; a Poisson potential does not exist for 1/r pairs in a 2D slice; with `'ewald'` or `'pppm'` it is the full periodic potential, field included, with the two gold halves at `+potential / 2` and `-potential / 2`, so it shows the drop); `capacitance()` returns `var(Q) / kT` of the left electrode over the window in e²/(kcal/mol) in `'potential'` and `'thermo'` modes, else `null`. `ConstantPotential` accepts any kernel with `rc`, `rc2`, `probe`, `energy(r)` and `energyR2(r2)`.

### Units

The scene works in real units (Å, fs, amu, kcal/mol, e); electrode potentials are in kcal/(mol e), so multiply volts by `KCAL_PER_VOLT`. See [Units in the scenes](units.md#units-in-the-scenes).

### Long-range electrostatics

As LAMMPS's `kspace_style`, the water slab offers three Coulomb solvers, chosen per run with `coulomb`:

- `'dsf'` (default): the damped shifted force in the walled slab. Short-ranged and cheapest; no macroscopic field, so the potential drop between the electrodes is not resolved. Use it for speed and qualitative structure.
- `'ewald'`: the Ewald sum over the box periodic in x and y, by direct summation over k-vectors. The reference: exact to `accuracy`, but its cost grows with the number of k-vectors times the charges, so it suits small boxes and checks.
- `'pppm'`: the same sum with the reciprocal part on a mesh (Hockney and Eastwood; B-spline assignment of order `pppmOrder`, optimal influence function, ik-differentiation, so total momentum is conserved). The production long-range solver.

Charges sit in the plane and interact as 1/r, periodic in x and y (a quasi-2D Ewald sum, no dipole correction). `accuracy` is the RMS force error relative to two unit charges 1 Å apart, as in LAMMPS: it sets the splitting `alpha` from `coulombCutoff` (`erfc(alpha rc) = accuracy`), the k-vectors for Ewald, and for PPPM the coarsest power-of-two mesh whose Hockney-Eastwood error estimate meets it (`cpm.kspace.estimatedError`, `mx`, `my`); if none up to 2^18 points does, it throws a `RangeError`. Pairs within a water molecule get the Ewald exclusion correction. The building blocks are exported: `EwaldKernel` (real space), `EwaldForce`, `PPPMForce`, `CoulombPairForce` (real-space pairs for any `Simulation`) and `FiniteFieldForce`.

With a long-range solver the box is periodic in x as well, and the two electrodes are one gold slab that straddles the x boundary, so the cell holds one metal and one liquid. The potential difference is applied by the finite-field method (Dufils, Jeanmairet, Rotenberg, Sprik and Salanne, PRL 2019; LAMMPS `fix electrode` with `ffield`): a uniform field `E` along x (`cpm.field.field`, kcal/(mol Å e)) acts on every charge, so the drop across the cell is `E width`, and the gold charges solve the constant-potential condition with that field. The constant-potential matrix becomes the full periodic pair potential (real space plus a tabulated reciprocal part), solved densely; set `cpmInvertEvery` to reuse its factorization. `chargeMode: 'potential'` fixes `E = potential / width`; `'thermo'` runs the thermo-potentiostat on the electrode charge as with DSF. `electrodeMode: 'recenter'` throws, since the halves are one slab. `'charge'` and `'uniform'` throw: with the field as the control variable, fixing the charge makes the dynamics non-Hamiltonian in this geometry (the cell dipole is not the electrode charge times the width), so the energy is not conserved.

Cost in the hero box (205 x 73.5 Å, 3410 charges, `cpmInvertEvery: 48`, `chargeMode: 'potential'`, Node 24, one core):

| Solver | `coulombCutoff` | `accuracy` | k-vectors or mesh | ms/step |
|--------|-----------------|------------|-------------------|---------|
| `'dsf'` | 6 | | | 0.55 |
| `'dsf'` | 10 | | | 0.92 |
| `'ewald'` | 6 | 1e-5 | 7490 | 257 |
| `'ewald'` | 12 | 1e-4 | 1165 | 39 |
| `'pppm'` | 6 | 1e-5 | 256 x 128 | 9.1 |
| `'pppm'` | 6 | 1e-4 | 256 x 64 | 4.9 |
| `'pppm'` | 10 | 1e-5 | 128 x 64 | 4.1 |
| `'pppm'` | 10 | 1e-4 | 128 x 32 | 3.5 |

As in LAMMPS, a longer real-space cutoff moves work off the mesh: for PPPM a cutoff near 10 Å is the better trade here, and direct Ewald needs one even longer.

### Constant-potential electrodes (DSF and screened Coulomb)

`ConstantPotential` gives its charged sites a variable charge (by default the atoms beyond a plane halfway between the outermost gold layer and the next, measured from each electrode's centre of mass and recomputed at every update, so adatoms in the liquid count; all other gold has charge exactly 0; `sites: 'all'` charges every gold atom) so that each electrode is an equipotential at `+dV/2` (left) or `-dV/2` (right) with the electrodes neutral overall. Every `every` steps it rebuilds the matrix over those atoms `A_ij = coulomb.energy(r_ij)` (diagonal: the kernel at `selfRadius`, default 1 Å), adds the electrolyte and probe potential from a cell list, and solves by warm-started conjugate gradients, so the Coulomb forces are exact derivatives of the constant-potential energy. The constructor takes `coulomb`, `left` and `right` (all gold indices of each electrode), `potential`, `every`, `tolerance`, `maxIterations`, `selfRadius`, `sites` (`'surface'` or `'all'`) and, for `'surface'`, `planeLeft` and `planeRight`: the plane offsets from each electrode's mean x (left: halfway between the outer two layers, minus mean x; right: the mirror image). `createElectrodeSlab({ chargeMode: 'potential', potential })` adds it before the Coulomb force. A solve that fails to converge is retried from zero, and if it fails again the previous charges are kept and `failures` is incremented. The scene's gold atoms must not be removed: the force and the probe-repulsion skip cache their indices.

## The electrode slab

`createElectrodeSlab` is the simpler, faster sibling of the water slab: two gold electrodes with a water and NaCl electrolyte of single-site particles, using `SlabBoundary`, Lennard-Jones and screened Coulomb forces, and a Langevin thermostat. The defaults are `dt = 0.75` fs, `gamma = 0.01` fs^-1, opposite charges of `0.5` e per surface atom, and `electrodeMode = 'anchored'`, which fixes the outer gold layers.

It shares its electrode control with the water slab: the same `electrodeMode`, `charge`, `chargeMode` (`'uniform'` and `'potential'` here), `potential`, `cpmEvery` and `cpmSites` options, setters and `ConstantPotential` solve, the same `forceField` shape and the same units (`potential` in kcal/(mol e), `KCAL_PER_VOLT` per volt).

```js
const electrode = createElectrodeSlab({ width: 160, height: 100 });
electrode.relax();
electrode.setCharge(0.5);
electrode.sim.step();
electrode.sample();
```

| Option | Default | Description |
|--------|---------|-------------|
| `width`, `height` | required | Box size in Å; `height` at least twice the Coulomb cutoff, `8 * lambda` (48 Å at the default) |
| `dt` | `0.75` | Timestep in fs |
| `temperature` | `300` | Thermostat temperature in K |
| `gamma` | `0.01` | Langevin friction in fs^-1 |
| `waterDensity` | `0.060` | Water number density in Å^-2 |
| `pairsPerWater` | `1 / 22` | NaCl ion pairs per water particle |
| `coupling` | `2.0` | Coulomb coupling in kcal/mol |
| `lambda` | `6.0` | Screening length in Å |
| `ljCutoff` | `10` | Lennard-Jones cutoff in Å |
| `ljSkin` | `1.5` | Lennard-Jones Verlet list skin in Å (`0` disables the list) |
| `auLayers` | `3` | Gold layers per electrode |
| `forceField` | `ELECTRODE_FF` | Masses, charges and Lennard-Jones terms per species, and cross terms (see below) |
| `latticeA` | `2.94` | Gold lattice spacing in Å |
| `electrodeMode` | `'anchored'` | `'anchored'`, `'frozen'`, or `'recenter'` |
| `charge` | `0.5` | Positive left and negative right surface charge per atom in e |
| `chargeMode` | `'uniform'` | `'uniform'` fixes the surface charge; `'potential'` solves the charges of the charged gold sites at a set electrode potential |
| `potential` | `0` | Left minus right electrode potential in kcal/(mol e) when `chargeMode` is `'potential'` (1 V = `KCAL_PER_VOLT` = 23.0605) |
| `cpmEvery` | `1` | Steps between constant-potential charge updates; charges held between updates make the forces impulses and the energy drift |
| `cpmSites` | `'surface'` | `'surface'` charges the gold atoms in the liquid-facing layer (recomputed at each update); `'all'` charges every gold atom |
| `ionBin` | `1.0` | Ion profile bin width in Å |
| `waterBin` | `0.5` | Water profile bin width in Å |
| `window` | `900` | Profile window length in samples |
| `seed` | random | Seed of all the scene's randomness |

The scene exposes `sim`, `store`, `forceField`, `coulomb`, `cpm` (the `ConstantPotential` force in potential mode, else `null`), `thermostat`, `profiles`, `electrodes`, `surfXL`, `surfXR` and `timeFs`; it is stepped with `sim.step()`. `setProbe(p)` sets the `coulomb` probe, `setCharge(q)` updates both electrode surfaces (uniform mode only), `setPotential(dV)` sets the potential difference and re-solves the charges (potential mode only), `setCpmSites(mode)` switches `cpmSites` and re-solves (potential mode only), `setElectrodeMode(mode)` switches anchoring, `relax(steps = 500)` equilibrates with stronger damping, and `sample()` updates the ion and water profiles.

`ELECTRODE_FF` supplies the scene's Lennard-Jones, mass, and charge parameters; the `forceField` option takes the same shape (entries replace whole, `pairs` merge key by key over `ELECTRODE_FF.pairs`, which is empty, and `'mix'` removes a pair), and `scene.forceField` is the resolved model:

| Species | `epsilon` (kcal/mol) | `sigma` (Å) | `mass` (amu) | `q` (e) |
|---------|----------------------|-------------|--------------|---------|
| `Na` | `0.08744` | `2.4393` | `22.99` | `+1` |
| `Cl` | `0.03559` | `4.4777` | `35.45` | `-1` |
| `W` | `0.102` | `3.188` | `18.015` | `0` |
| `Au` | `5.29` | `2.629` | `196.97` | `0` |

## The lattice scene

As `scene: 'lattice'`, `options` are a [`createLattice` input](lattice.md) (`sweep` defaults to `metropolis`) plus:

| Option | Default | Description |
|--------|---------|-------------|
| `cursor.field` | `1`, or `0` with `heat` | Height of the Gaussian local field the mouse adds to the Hamiltonian, in energy units of the units style; it lines the sites up |
| `cursor.heat` | `0` | Hot spot: the temperature under the cursor rises to `(1 + heat)` times the lattice's, which melts the order there; single-site sweeps only |
| `cursor.radius` | three lattice spacings | Width of the field and the hot spot, in length units of the units style |
| `staticSweeps` | `100` | Sweeps run before the single frame under reduced motion |
| `stepsPerSweep` | `1` | Engine steps per sweep; above 1 a single-site sweep is spread over frames, so a slow lattice changes a little every frame instead of all at once (`mc.runMoves(moves)` does the same by hand); the cluster sweeps (`wolff`, `swendsen-wang`) throw for values above 1 |

The engine counts sweeps: `speed` is sweeps per second, `stats.simSpeed` sweeps per ms and `observe(everySweeps, fn)` samples every so many sweeps. The lattice is `nx` by `ny` sites whatever the canvas size and is drawn across the canvas width, so a wider canvas draws bigger sites; to keep the site size, `rebuild` with new `nx` and `ny`. `call('setTemperature', T)` sets the temperature, in the units style. `CanvasRenderer` draws it with `latticeLook({ palette, lattice, model })` (square cells on `sq`, discs otherwise), themed with `renderer: { palette: { background, states } }` over `LATTICE_PALETTE`, one colour per model value in the order of `model.values`, extended with generated hues for more states.

In the default worker the scene uses the worker's own registries, so a style registered on the page is unknown there: mount with `worker: false`, or give `scene` the URL of a module that imports the same `jiggle.esm.js`, registers the style and has `export const createScene = createLatticeScene;`.
