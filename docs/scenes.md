# Scenes

[README](../README.md) · [Installation](install.md) · Scenes · [Building a system](building-a-system.md) · [Reactions](reactions.md) · [Lattice Monte Carlo](lattice.md) · [Reference](reference.md) · [Units](units.md)

A scene is a ready-made simulation with its own renderer and controls. `mount` runs one on a canvas. The scenes can also be built and stepped without it.

- [Mount a scene](#mount-a-scene): options, time and speed, the worker, sizing, the handle, events and observing
- [The water slab](#the-water-slab): water and NaCl between gold electrodes
- [The electrode slab](#the-electrode-slab): a simpler version with single-site particles
- [The lattice scene](#the-lattice-scene): lattice Monte Carlo on a canvas

## Mount a scene

`mount` runs a scene on a canvas and returns a handle. It handles the frame loop, pausing, resizing and the mouse.

```js
import { mount } from 'jiggle.js';
const handle = mount(document.querySelector('canvas'), { scene: 'waterSlab', options: { potential: 9.2 } });
handle.on('stats', s => console.log(s.simSpeed, 'ps/s'));
```

### Mount options

| Option | Default | Description |
|--------|---------|-------------|
| `scene` | required | `'waterSlab'`, `'lattice'`, or the URL of a [custom scene](#custom-scenes) module |
| `options` | `{}` | The scene's options: [water slab](#mounting-the-water-slab), [lattice](#the-lattice-scene) |
| `renderer` | `{}` | The look: `{ palette, sizes }` (water slab), `{ palette }` (lattice) or a whole `{ look }`; `backend` forces `'webgl2'` or `'canvas2d'` |
| `speed` | `600` | Simulated time per real second, in the scene's time unit (see [Time and speed](#time-and-speed)) |
| `budgetMs` | `20` | Most ms of stepping per frame |
| `worker` | `'auto'` | `'auto'`, `false` (main thread), or a function returning a `Worker` (see [Worker](#worker)) |
| `workerUrl` | `null` | URL of a copy of `dist/jiggle.worker.js` |
| `reducedMotion` | `'auto'` | `'auto'` follows `prefers-reduced-motion`; `true` or `false` forces it |
| `maxDpr` | `2` | Cap on the device pixel ratio |
| `pointer` | `true` | Whether the mouse moves the scene's cursor; `{ filter }` turns it off for events where `filter(event)` returns false |
| `canvases` | `{}` | Extra canvases by name, passed to the scene's `drawExtras` as 2D contexts, such as `{ profiles }` for a concentration strip |
| `debug` | `false` | Adds `finite` to the `stats` event |

### Time and speed

Each display frame runs the fixed steps owed for the real time that passed, so a scene advances at the same pace at 30, 60 or 144 Hz. `speed` is in the scene's time unit per real second:

| Scene | Time unit | `speed` 600 means | `stats.simSpeed` | observe `t` |
|-------|-----------|-------------------|------------------|-------------|
| `waterSlab` | fs | 0.6 ps per second | fs per ms (= ps/s) | fs |
| `lattice` | sweeps | 600 sweeps per second | sweeps per ms | sweeps |

- Stepping is capped at `budgetMs` per frame. A device that cannot keep up runs in slow motion, and `stats.simSpeed` reports the pace it reached.
- After a stall or a hidden tab the scene carries on without catching up.
- A scene pauses while the canvas is off screen, while the tab is hidden, and after `handle.pause()`.
- Under reduced motion the scene runs a fixed span, then draws a single frame: 8000 fs for the water slab, `staticSweeps` for the lattice. It runs the span again after each `call`.

### Worker

Where the browser supports module workers and `transferControlToOffscreen`, the scene runs in a worker started from jiggle's own file. A site still copies only `jiggle.esm.js`.

- A bundler that inlines jiggle into an app chunk breaks this. Start the worker entry yourself with `worker: () => new Worker(new URL('jiggle.js/worker', import.meta.url), { type: 'module' })`, which Vite and webpack both bundle, or point `workerUrl` at a copy of `dist/jiggle.worker.js`.
- The scene runs on the main thread when the worker fails to start, when the canvas already has a 2D context, and in the UMD build.
- A worker that fails after taking the canvases leaves copies in their place, with the same attributes but new elements. Read `handle.canvas` instead of keeping the old element.
- The worker has its own style registries, so a style registered on the page is unknown there (see [The lattice scene](#the-lattice-scene)).

### Sizing

The scene fills the canvas's CSS width and sets its height: `mount` sets `canvas.style.height` to the `layout` event's `heightPx`.

- A canvas with no width, such as a hidden one, is built once it gets one.
- A width change rebuilds the scene, debounced by 200 ms.
- A device pixel ratio change, from zoom or another screen, only resizes it.

### Handle

| Member | Description |
|--------|-------------|
| `call(method, ...args)` | Calls one of the scene's controls (water slab: `setPotential`, `setTemperature`, `setCursorCharge`, `setThermostat`, `setChargeMode`, `setChargeScale`; lattice: `setTemperature`). The latest call per method is replayed after a rebuild |
| `set(key, value)` | Sets `'speed'` or `'budgetMs'`, kept across rebuilds |
| `observe(everyFs, fn)` / `unobserve()` | Samples every `everyFs` of simulated time, in the scene's time unit (see [Observing](#observing)) |
| `on(event, fn)` | Subscribes to an event and returns a function that unsubscribes |
| `probe(x, y)` / `probe(null)` | Moves the scene's cursor to CSS px relative to the canvas, or removes it. For a canvas under other elements, mount with `pointer: false` and call `probe` from their pointer events |
| `pause()` / `resume()` | Stops and restarts stepping |
| `setLook(data)` | Replaces the `renderer` data and restyles while running |
| `rebuild({ options, renderer })` | Rebuilds the scene; `options` merge over the current ones and `renderer` replaces the current one |
| `destroy()` | Stops the scene and the worker and removes the listeners |
| `canvas` | The canvas in use, a copy if a failed worker took the original |

### Events

| Event | Payload |
|-------|---------|
| `ready` | None. The scene is built, and relaxed if it started fresh |
| `layout` | `{ width, height, scale, heightPx, offsetPx }` |
| `stats` | `{ fps, physMs, drawMs, simSpeed, speed, readout }`, every 250 ms |
| `warning` | A message string, such as `'Stored start unusable: ...'` |
| `error` | A message string |

- `layout`: the box in Å, px per Å, the canvas height in CSS px and, for the water slab, the width in CSS px of each side band of drawn gold.
- `stats`: `physMs` and `drawMs` are the mean ms per frame spent stepping and drawing; `simSpeed` is the simulated time per ms reached and `speed` the one requested. With `debug`, `finite` says whether every position and velocity is finite; it is undefined for a scene without `finite()`, such as the lattice. Under reduced motion the event carries only `{ readout, speed: 0, simSpeed: 0 }`, after the frame.
- `readout`: `{ temperature, timeFs }`. `temperature` is the water's translational temperature in K for the water slab, and the lattice temperature in its units style for the lattice. `timeFs` is the scene's time, in sweeps for the lattice.
- `warning`: sent when a fetched `start` does not match the scene, or cannot be loaded; the scene then starts fresh.

### Observing

`observe(everyFs, fn)` calls `fn` with `{ list }`, the samples taken since the last call. A sample is taken at the first step at or past each multiple of `everyFs`, and at most one per step. When observing starts and after each rebuild, `fn` first gets `{ reset: true, list: [] }`, so a plot can clear itself.

| Scene | Sample fields |
|-------|---------------|
| `waterSlab` | `t` (fs), `T` (water translational temperature, K), `target` (thermostat target, K), `ke`, `pe`, `total`, `conserved` (kcal/mol per particle), `epoch` |
| `lattice` | `t` (sweeps), `T`, `energy` (per site) and `order`, in the units style |

For the water slab, `target` moves toward a new `setTemperature` at `rampKPerPs`, and the energies are per particle counting gold atoms, water molecules and ions. To convert them to meV, multiply by `1000 / KCAL_PER_VOLT`.

### Custom scenes

Any other value of `scene` is the URL of a module exporting `createScene(options, view)`, which returns a `MountScene` (typed in `dist/jiggle.d.ts`):

| Member | Description |
|--------|-------------|
| `dt`, `timeFs`, `layout` | Timestep, current time and `{ width, height, scale, heightPx }` |
| `fresh` | `true` to have the engine call `relax(steps)` before `ready`; the scene must then provide `relax` |
| `warning` | A string or `null` |
| `step()`, `afterStep()` | Advance one step, and run after each step |
| `setProbe(point, steps)` | Moves the cursor to a point in Å, or removes it with `null` |
| `readout()`, `observables()` | The `stats` readout and an observed sample |
| `calls` | The controls `handle.call` reaches, by name |
| `renderer(canvas, extras, data)` | Returns `{ draw({ elapsedMs }), drawExtras?({ ready }), resize({ dpr }), setLook(data), destroy?() }` |
| `staticFs` | Optional: the simulated time run before the single frame under reduced motion (default 8000) |
| `finite()` | Optional: what `debug` reports |

`renderer` gets the main canvas to open with `CanvasRenderer`, the extra canvases' 2D contexts and mount's `renderer` option. `drawExtras` is called at most every 100 ms. The module runs where the engine runs, usually the worker, so a module that registers styles must import the same `jiggle.esm.js` as the page.

## The water slab

`createWaterSlab` is jiggle's research scene: explicit rigid two-dimensional water and NaCl between two gold electrodes, controlled by the potential difference or the charge. Use it through `mount`, or build it yourself:

```js
import { createWaterSlab } from 'jiggle.js';

const scene = createWaterSlab({ width: 205, height: 86, potential: 9.2 });   // potential in kcal/(mol e)
scene.relax();
scene.step();
scene.sample();
scene.setProbe({ x: 100, y: 40 }, 5);
```

The scene is an ordinary `createSystem` input plus a runtime layer. `waterSlabInput(options)` returns that input, which makes it a worked example of a full system: gold electrodes with relaxed layer gaps, rigid waters, ions, groups, thermostat fixes, `freeze` or `recenter`, an `lj/sf/coul/dsf` pair style (or `lj/sf/coul/long` with `kspace` and `efield`) and an `electrode/conp` fix.

```js
import { waterSlabInput, createSystem } from 'jiggle.js';

const { input, layout } = waterSlabInput({ width: 205, height: 86, potential: 9.2 });
console.log(input.fixes.map(f => f.style));   // ['freeze', 'temp/csvr', 'temp/csvr', 'electrode/conp']
const sim = createSystem(input);               // the scene's physics, without its cursor, profiles and setters
```

- `input` takes the scene's options, validated as `createWaterSlab` validates them. Custom `Thermostat` instances are left out.
- The atoms are listed as gold (left electrode then right, back layer first), ions, the cursor (species `P`), then each water's O, H, H.
- `layout` carries the electrode index lists, `surfXL`, `surfXR`, `layerX`, `nAu`, `nIon`, `nWater`, the cursor index and the resolved options.
- `createWaterSlab` builds the input with `createSystem` and adds the cursor, profiles, setters and diagnostics.

### Mounting the water slab

With `scene: 'waterSlab'`, `options` are the [water slab options](#water-slab-options) except `width` and `height`, which the layout sets, and `window`, which `profileWindowFs` sets. It adds:

| Option | Default | Description |
|--------|---------|-------------|
| `start` | `null` | A URL or an `exportState()` object (see [Stored states](#stored-states)) |
| `layout` | see below | Limits of the box and its drawing scale |
| `sampleEveryFs` | `10` | Simulated fs between concentration-profile samples |
| `profileWindowFs` | `10000` | Simulated fs the profiles average over |
| `rampKPerPs` | `50` | Rate in K per ps at which the thermostat target follows `call('setTemperature', T)` |

A `start` that does not match the scene or cannot be loaded sends a `warning` event saying why. The scene then starts fresh and relaxes for 500 steps before `ready`.

The `layout` limits default to `{ boxWidth: 205, boxHeight: 74, minScale: 4, maxScale: Infinity, minHeightPx: 440, maxHeightPx: 640 }` (Å and px):

- The drawing scale is `cssWidth / boxWidth`, clamped to `[minScale, maxScale]`.
- The box is `boxWidth` wide, or narrower on a canvas below `boxWidth * minScale` px.
- Its height is the whole number of relaxed gold rows nearest to `boxHeight * scale`, clamped to `[minHeightPx, maxHeightPx]`.
- Past `maxScale` the box stops growing and sits in the middle of the canvas, leaving side bands `offsetPx` wide that a wrapper can fill (see below).

`waterSlabLayout({ cssWidth }, limits, options)` returns the same `{ width, height, scale, heightPx, offsetPx }` as the `layout` event, for a page that sizes its stage before the scene is built. Pass the same `limits` as `options.layout`, and the slab options that change the gold rows: `auLayers`, `ljCutoff`, `latticeA`, `forceField`.

The scene is drawn by `CanvasRenderer` with `waterSlabLook({ palette, sizes, forceField, cursorSigma })`. Theme it with `renderer: { palette, sizes }` over `WATER_SLAB_PALETTE` and `WATER_SLAB_SIZES`, and restyle it while running with `handle.setLook({ palette, sizes })`.

- `WATER_SLAB_PALETTE`: `background`, `line`, `water`, `h`, `Na`, `Cl`, `Au`, `probe`, `chargePos`, `chargeNeg`.
- `WATER_SLAB_SIZES`:

| Size | Description |
|------|-------------|
| `line`, `lineGlyph` | Outline and glyph strokes in px |
| `oScale`, `clScale` | O and Cl radii over sigma / 2 |
| `hRadius` | H radius in Å |
| `waterAlpha` | Water opacity |
| `cursorScale` | Cursor size |
| `haloScale` | Radius of the gold glow over the gold's |
| `shadow`, `wobble`, `hatch` | Hard offset shadow, hand-drawn outlines (four variants per species) and hatched gold; off by default |
| `referenceScale` | px/Å at which the stroke sizes hold; strokes then follow the drawing scale, never thinner than a 1 px line or a 2 px hatch spacing |

The cursor is the look's mark with id `'cursor'`, which the scene shows with the sign of its charge.

A page extends the scene from its own module, which `mount` loads by URL in the worker, so the module imports the same `jiggle.esm.js` as the page. `createWaterSlabScene(options, view, { extendLook, drawExtras })` takes two hooks:

- `extendLook(look, slab, layout)` returns the look to draw. It is called again on every `setLook`.
- `drawExtras(extras, slab, layout, { ready, dpr })` draws on the extra canvases. `ready` is false while a reduced-motion frame is being computed, and `dpr` is the current device pixel ratio.

This module draws gold in the side bands and a concentration-profile strip:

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

Rigid two-dimensional water and NaCl (Joung-Cheatham) between two gold electrodes.

- Water has the TIP3P geometry (O-H 0.9572 Å, H-O-H 104.52°), with charges and O Lennard-Jones from TIP3P-Ewald (Price and Brooks 2004) and Lennard-Jones on O only.
- The water O charge is -0.498, 0.6 of TIP3P, which keeps two-dimensional water mobile and uniform at `waterDensity = 0.08` Å^-2. Each H carries -qO / 2.
- The ions are at ±0.48, 0.8 of the water's scale, as scaled-charge ion models are in 3D.
- Waters are rigid bodies (centre of mass and one angle) with Langevin translation and rotation. After every step the O and H sites in `store` are current. H positions wrap in y like every site, so take H minus O with the minimum image.

Coulomb is the damped shifted force of Fennell and Gezelter: `DSFKernel` with `coulombAlpha = 0.2` Å^-1 at the 6 Å cutoff and 332.0637 kcal Å/(mol e²), with intramolecular pairs excluded. Lennard-Jones is shifted in force/r, so its force is the exact derivative of its energy. `PackedPairForce` evaluates both from cell-sorted Verlet lists with a 2.5 Å skin, rebuilt when a site has moved half the skin. The thermostat acts every `thermostatEvery`-th step.

The Coulomb pairs inside the cutoff when the list is built are evaluated every step. The others, in the skin shell, can only enter the cutoff during the list's life. They are evaluated every `shellEvery`-th step as an impulse of `shellEvery` times their force, which keeps the integrator time-reversible.

The scene needs `height >= 3 * (max(coulombCutoff, ljCutoff) + skin)`.

#### Constant potential

Constant potential uses `ConstantPotential` with the DSF kernel.

- The matrix is `A_ij = DSFKernel.energy(r_ij)` over the charged gold sites, gold-gold pairs included.
- The right-hand side includes every charged non-electrode site (water O and H, ions) and the probe, so the forces at the solved charges are exact derivatives of the constant-potential energy.
- The diagonal is the kernel at `selfRadius = 1` Å, about 234 kcal/(mol e²) at the default damping. It is a capacitance parameter, not the DSF self energy, which is negative and would make `A` indefinite.
- Charges are solved again every `cpmEvery` steps (default 1).

Each solve gives the charges the electrolyte induces at zero potential and each electrode's response to a unit potential. Their sums form a 2 x 2 capacitance matrix, as in LAMMPS `fix electrode`. From it:

- `chargeMode: 'potential'` fixes the potential difference.
- `'charge'` fixes the left electrode's charge `electrodeCharge`; the right one has the opposite charge.
- `'thermo'` moves the charge with the thermo-potentiostat of Deissenbeck et al. (PRL 2021, LAMMPS `fix electrode/thermo`), which samples the constant-potential ensemble at `temperature` with time constant `thermoTau`.

`cpm.charge`, `cpm.potentialDifference` and `cpm.vacuumCapacitance` report the left charge in e, the potential difference in kcal/(mol e) and the empty cell's capacitance in e²/(kcal/mol). With `'dsf'` the plates stop interacting once the gap exceeds the DSF cutoff, so `vacuumCapacitance` and `capacitance()` give each plate's self-capacitance, not the cell's, and do not fall with the gap. Use `'ewald'` or `'pppm'` for capacitances.

#### Model notes

Measured in the hero box at 300 K unless stated:

- Ion charges: at ±0.48 the 2.5 mol/kg salt has 0.4-0.5 Na-Cl contacts per ion and few clusters. With the ions at the water's own scale it has 1.1-1.2, and about 40% of the ions are in clusters of four or more (150 ps).
- DSF damping: `coulombAlpha = 0.2` keeps the force error per ion near 10% of an undamped sum, against 21-25% at `2 / coulombCutoff`.
- `shellEvery: 2`, the default, saves about 5-10% per step. Without a thermostat the energy then wanders by 0.1-0.3% of the kinetic energy over 3 ps, against 0.015% with `shellEvery: 1`.
- `dt`: 12 fs is six steps at the default 2 fs, and equipartition holds. 4 fs heats the gold.
- Thermostats: with the default `thermostatEvery` 6 at `dt` 2 fs, every kind holds the fluid at its target for `tau` from 12 to 1000 fs and `gamma` from 0.001 to 0.3 fs^-1. A Nosé-Hoover `tau` under about 25 fs spends extra chain sub-steps. Its single chain heats the gold only through the liquid, so the gold runs up to about 15% cool for tens of ps after a switch.
- `setChargeScale`: water mobility hardly changes for `k` from 0.5 to 1.3 and falls to about 0.4 times at 1.5, as the planar hydrogen-bond network stiffens. The water stays stable up to 2 at `dt` 2 fs. With `ions`, contact ion pairing rises with `k`: about 10% of Na at 0.5, 25% at 1 and 30% at 1.3.

### Water slab options

| Option | Default | Description |
|--------|---------|-------------|
| `width`, `height` | required | Box size in Å |
| `dt` | `2` | Timestep in fs |
| `temperature` | `300` | Thermostat temperature in K (`setTemperature(T)` changes it) |
| `thermostat`, `tau` | `'csvr'`, `100` | Thermostat kind (see below) and its time constant in fs |
| `gamma` | `0.005` | Langevin friction of the water (translation and rotation) in fs^-1, with `thermostat: 'langevin'` |
| `ionGamma` | `0.01` | Langevin friction of ions and mobile gold in fs^-1 |
| `maxSpeed` | `0.05` | Speed cap in Å/fs, a safeguard; `stats.speedCaps` counts hits |
| `waterDensity` | `0.08` | Water molecules per Å^2 of fluid |
| `pairsPerWater` | `1 / 22` | NaCl ion pairs per water |
| `forceField` | `WATER_SLAB_FF` | Charges, masses and Lennard-Jones terms per species, and explicit cross terms (see [Force field](#force-field)) |
| `coulombCutoff`, `ljCutoff` | `6` | Cutoffs in Å |
| `coulombAlpha` | `0.2` | DSF damping in Å^-1 |
| `coulomb` | `'dsf'` | `'dsf'`, `'ewald'` or `'pppm'` (see [Long-range electrostatics](#long-range-electrostatics)) |
| `accuracy` | `1e-5` | Relative force accuracy of `'ewald'` and `'pppm'` |
| `pppmOrder`, `pppmMesh` | `5`, `null` | PPPM assignment order and mesh `[mx, my]`; `null` takes the coarsest mesh that meets `accuracy` |
| `skin` | `2.5` | List skin in Å |
| `shellEvery` | `2` | Steps between skin-shell Coulomb evaluations; `1` is exact |
| `thermostatEvery` | `6` | Steps between thermostat applications |
| `auLayers`, `electrodeMode`, `charge` | as `createElectrodeSlab` | Gold layers per electrode, anchoring (`'anchored'`, `'frozen'`, `'recenter'`) and uniform surface charge |
| `latticeA` | relaxed | Gold row spacing in Å (see below) |
| `chargeMode` | `'potential'` | `'uniform'`, `'potential'`, `'charge'` or `'thermo'` (see [Constant potential](#constant-potential)) |
| `potential`, `cpmEvery`, `cpmSites` | `0`, `1`, `'surface'` | As `createElectrodeSlab` |
| `electrodeCharge` | `0` | Left electrode charge in e, for `'charge'` |
| `thermoTau` | `100` | Thermo-potentiostat time constant in fs |
| `cpmInvertEvery` | `0` | Steps between Cholesky factorizations of the constant-potential matrix (see below); `0` solves iteratively at every update |
| `selfRadius` | `1.0` | Distance in Å at which the Coulomb kernel gives the constant-potential diagonal (see below) |
| `eta` | `null` | Inverse width in Å^-1 of Gaussian electrode charges, as LAMMPS `fix electrode`, in place of `selfRadius` |
| `vacuum` | `0` | Å of `width` left empty behind the electrodes, with `'ewald'` or `'pppm'` (see [Vacuum and constant charge](#vacuum-and-constant-charge)) |
| `cursorSigma`, `cursorEpsilon` | `4.0`, `3.0` | Lennard-Jones size in Å and well depth in kcal/mol of the cursor |
| `cursorCharge` | `1` | Cursor charge in e |
| `cursorCutoff` | `8` | Cutoff in Å of all the cursor's pairs; at most `height / 2` |
| `cursorGrowSteps` | `40` | Steps over which the cursor's sigma and charge grow from zero after `setProbe` activates it; `0` switches it on at full size |
| `ionBin`, `waterBin` | `1.0`, `0.5` | Profile bin widths in Å |
| `window` | `900` | Profile window in samples |
| `start` | `null` | A stored state from `exportState()` (see [Stored states](#stored-states)) |
| `healSteps` | `500` if cropped, else `0` | Steps of 0.5 fs in the soft heal of a cropped start |
| `seed` | random | Seed of all the scene's randomness |

Thermostat kinds:

- `'csvr'`: stochastic velocity rescaling (Bussi, Donadio and Parrinello 2007) with time constant `tau`. One `CSVRThermostat` acts on the mobile gold and one on the fluid, each rescaling water translation, water rotation and ions separately. It samples the canonical ensemble while barely perturbing the dynamics.
- `'langevin'`: per-particle friction and noise, with `gamma` and `ionGamma`.
- `'csvr/regional'`: CSVR per slab of `region` Å along x (default 20).
- `'nose-hoover'`: a Nosé-Hoover chain with `tau`.
- A `Thermostat` instance, or an array of them, is used as given.
- `relax` always uses Langevin.

Notes on the other options:

- `latticeA` defaults to `relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, gold: forceField.Au }).spacing`, which is 2.9403 Å for 3 layers and a 6 Å cutoff.
- A stored start must have been made with the same `forceField` (version 3) or the same charges (version 2).
- `cpmInvertEvery`: every charge update between factorizations reuses the last one, and the matrix is factorized again at once when the charged sites change. The charges then lag the gold motion slightly, so the gold forces are no longer exact derivatives.
- `selfRadius` sets the capacitance: a larger radius lowers the diagonal and raises the charge per volt. With `'dsf'` the diagonal is the DSF kernel, about 234 kcal/(mol e²) at 1 Å with the default damping. With `'ewald'` or `'pppm'` it is the real-space kernel plus the reciprocal self-image term, roughly `COULOMB_K / selfRadius` and larger in wider boxes, so switching solver changes the capacitance at the same radius.
- `eta` (at least about `4.42 / coulombCutoff`) gives the electrode charges the density `(eta²/π)^(3/2) exp(-eta² r²)`. Their self energy is `sqrt(2/π) eta` times the Coulomb constant, so with `'ewald'` or `'pppm'` `selfRadius = sqrt(π/2) / eta` gives nearly the same charges where the Gaussians are narrow: 0.633 Å for the common `eta` of 1.979 Å^-1. The cursor sees the electrode charges as points.
- The cursor mixes with every species, gold included, by Lorentz-Berthelot. `cursorSigma` also sets how big the cursor is drawn. The repulsive core `sigma_ij 2^(1/6)` must stay inside `cursorCutoff`.
- The cursor's Coulomb is the damped shifted force with `alpha = 2 / cursorCutoff`, and its Lennard-Jones is shifted in force. Both use the same cutoff for every species.
- While the cursor grows, epsilon stays full, so with Lorentz mixing each pair starts at half its partner's sigma. The growth keeps the cursor from blasting the molecules it appears on.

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

- An entry replaces the default entry whole: `Au: { epsilon, sigma, mass }`, `Na` and `Cl`: `{ epsilon, sigma, mass, q }`, `water: { qO, epsilon, sigma }` (TIP3P geometry and masses).
- `Cl.q` must be `-Na.q`, since ion counts keep the liquid neutral.
- `pairs` merge key by key over the default pairs. They are explicit Lennard-Jones cross terms keyed by two of the sites `Au`, `Na`, `Cl`, `O` in either order, so `{ 'Na-Au': { epsilon, sigma } }` replaces the default `Au-Na` and keeps `Au-Cl`.
- The string `'mix'` removes a default pair, which then mixes by Lorentz-Berthelot like every pair not listed. A pair given in both key orders throws.
- `scene.forceField` is the resolved model.

```js
// Au-Cl mixes again; the ions are at +-0.6 e.
createWaterSlab({ width: 205, height: 86, forceField: {
    Na: { ...WATER_SLAB_FF.Na, q: 0.6 }, Cl: { ...WATER_SLAB_FF.Cl, q: -0.6 },
    pairs: { 'Au-Cl': 'mix' },
} });
```

Gold-ion Lennard-Jones terms are explicit because Lorentz-Berthelot mixing gets ion adsorption on gold wrong (Roncoroni et al., J. Chem. Phys. 2026).

- `AU_ION_3D` holds that paper's terms for Joung-Cheatham ions, fitted in 3D to MLIP adsorption free energies: Au-Na epsilon 0.010 kcal/mol and sigma 3.735 Å, Au-Cl 3.152 and 2.750.
- `AU_ION_2D`, the default `pairs` of `WATER_SLAB_FF`, refits them for this 2D scene. With water and ion charges both scaled by 0.6 and a 2D gold slab, Au-Cl binds about half as strongly as in 3D.
- The fit samples the free energy of one ion against its x distance from the surface layer by umbrella sampling (frozen, uncharged gold, 298 K, 0.25 Å windows, WHAM). It applies the paper's first-order correction, the change of the laterally Boltzmann-averaged ion-slab Lennard-Jones energy, to match the 3D profiles of `AU_ION_3D`.
- Na keeps its 3D terms: its free energy is within 0.8 kcal/mol rms of the 3D profile, with no contact adsorption.
- Au-Cl becomes epsilon 5.50 kcal/mol and sigma 2.612 Å, with a contact minimum of -8.0 kcal/mol at 2.58 Å against -8.4 at 2.64 Å in 3D.
- The fit used the earlier DSF damping `alpha = 1/3` Å^-1 and ions at ±0.6. It was not redone for the default 0.2 and ±0.48.

The two electrodes are the halves of one gold slab of `2 * auLayers` layers that continues through the x boundary. The layers alternate by half a row (ABAB stacking) across the whole slab, the back layers of the two electrodes included, and sit at the layer gaps of the relaxed slab.

`relaxGoldSlab({ auLayers, ljCutoff, spacing })` gives that geometry: the minimum of the bare slab's energy with the scene's shifted-force Lennard-Jones, rows periodic along y. It returns `{ spacing, gaps, energy }`: Å, Å between consecutive layers, and kcal/mol per atom. With `spacing` null it also optimises the row spacing, a cell relaxation along the surface; otherwise only the layer gaps relax.

### Stored states

A scene given `start` begins from a stored, pre-equilibrated state, which skips the hundreds of picoseconds an electric double layer needs to form.

`scene.exportState()` returns a JSON-serialisable object with:

- the format version (3), the box, `latticeA`, `auLayers` and `electrodeMode`;
- the `charges` of Na, Cl and water O, and the resolved `forceField`;
- each water as centre of mass x, y and angle, and each ion as species, x, y, rounded to 0.001 Å and 0.001 rad.

It holds no gold and no velocities.

A start fails loudly, never silently. `createWaterSlab({ width, height, start })` accepts any `width <= start.width` and `height <= start.height`, and throws a `RangeError` for:

- a larger box;
- a different `latticeA` or `auLayers`;
- a different `forceField` (version 3), naming the first differing path, such as `forceField.Na.mass`;
- a different format version.

Version 2 starts carry no force field; they are still accepted and checked on charges only. A start has to be made again only when the force field, `latticeA`, `auLayers` or the charges change, or when a release bumps the format version.

A start cropped to a smaller box:

- The left half of the new box keeps `[0, width / 2)` of the start and the right half takes `[start.width - width / 2, start.width)`. Each electrode keeps its own interface and double layer, and the seam falls in the liquid. In y the window `[0, height)` is taken.
- Molecules are kept by centre of mass, and gold is generated again for the new height.
- A water or ion is removed when it is closer than 0.7 of the Lorentz-mixed Lennard-Jones sigma to gold or to a heavier site of another molecule (O for water), with the minimum image in y. Waters are removed before ions.
- Ions of the surplus species nearest the middle of the box are then removed until the liquid is neutral.
- A soft `relax(healSteps)` smooths the seams, and velocities are drawn at `temperature`.
- A start used at its own size is not healed.

The gold row count is `round(height / latticeA)`, so the gold is unstrained only when `height` is a whole number of `latticeA` (25 rows are 73.508 Å). Other heights stretch or squeeze the rows to fit, and shift a cropped start's interface along y relative to the gold, which the heal absorbs.

### Stepping and control

The scene is built on the engine through its `createSystem` input. The waters are a `RigidBodySet`, the ions and mobile gold the default `AtomSet`, the cursor a `KinematicSite`, and the thermostats `Thermostat` components on named groups (`gold`, `fluid`, `waters`, `ionsAndGold`).

Properties:

| Property | Description |
|----------|-------------|
| `sim`, `store` | The `Simulation` and its `ParticleStore`. Water sites have `fixed = 1` in `store` because they are integrated as bodies |
| `coulomb` | The `DSFKernel`, or the `EwaldKernel` with `'ewald'` and `'pppm'`; its `probe` and `probeKernel` carry the cursor into the constant-potential solve |
| `pairs`, `cpm` | The `PackedPairForce`, and the `ConstantPotential` (`null` without one) |
| `thermostat` | The first of `sim.thermostats`, or `null` with `'langevin'` at `gamma` and `ionGamma` 0, which add no thermostat |
| `profiles` | `water` counts O in group `'W'`; `ions` has `'Na'` and `'Cl'` |
| `water` | `o`, `h` (`h[2m]` and `h[2m + 1]` are the H of molecule `m`), and the centre of mass, angle and velocities of each body |
| `cursor` | `index`, `sigma`, `active`, `x`, `y`; species `'P'` |
| `state` | `thermostat`, `tau`, `gamma`, `ionGamma`, `chargeMode`, `chargeScale`, `ionChargeScale` |
| `stats`, `electrodes`, `surfXL`, `surfXR`, `timeFs` | Counters, electrode index lists, surface positions and time |

Methods:

| Method | Description |
|--------|-------------|
| `step()` | Advances one `dt`; the same as `sim.step()` |
| `setProbe({ x, y }, steps = 1)` / `setProbe(null)` | Activates the cursor and pins it to the point, or removes it |
| `setCursorCharge(q)` | Sets the cursor charge in e |
| `setTemperature(T)` | Sets the target of every thermostat in K |
| `setThermostat(kind, { tau, gamma, ionGamma } = {})` | Replaces the thermostats with another built-in kind (`'csvr'`, `'langevin'`, `'csvr/regional'`, `'nose-hoover'`) at the current target, keeping positions and velocities |
| `setChargeMode(mode)` | Switches between `'uniform'` and the scene's constant-potential mode |
| `setChargeScale(k, { ions = false })` | Sets the water charges, and with `ions` the ion charges, to `k` times their values at build |
| `setCharge`, `setPotential`, `setCpmSites`, `setElectrodeMode` | As in [`createElectrodeSlab`](#the-electrode-slab) |
| `setElectrodeCharge(Q)` | Sets the left charge in `'charge'` mode |
| `relax(steps = 3000)` | As in `createElectrodeSlab` |
| `setBias(fn)` | Adds external forces: `fn(store, sim)` runs after the pair forces of every force evaluation (a `postForce` hook); `harmonicRestraint` makes an umbrella restraint |
| `exportState()` | Returns the [stored state](#stored-states) |
| `sample()` | Adds a sample to `profiles.ions`, `profiles.water` and `profiles.charge`, and records the left electrode charge |
| `potentialProfile()` | The mean potential across x over the window, in kcal/(mol e) |
| `capacitance()` | `var(Q) / kT` of the left electrode over the window, in e²/(kcal/mol), in `'potential'` and `'thermo'` modes; otherwise `null` |
| `energy()` | `{ kinetic, potential, heat, work, conserved, epoch }` |
| `kinetic()`, `temperatures()`, `potentialEnergy()` | Diagnostics |

The cursor:

- It is an extra site that exerts and feels nothing while inactive.
- While active it acts on every site through the same Lennard-Jones and Coulomb as the rest of the system, with its own `cursorCutoff`. Its position is kinematic: forces on it are discarded, and it is not thermostatted or counted in any temperature, profile or `exportState`.
- `setProbe` moves it to the point at once when it is first activated, and afterwards linearly over `steps` steps, so a frame of n steps passes `n`.
- Its charge is part of the constant-potential right-hand side, so the electrodes respond to it. The solve happens at the next force pass, not in `setProbe`.
- Its charge also grows from zero after activation, over `cursorGrowSteps`.
- A cursor driven faster than `maxSpeed` outruns the molecules it pushes and trips the speed cap. Raise `maxSpeed` (0.2 Å/fs) for fast mouse sweeps.

Thermostats and charges:

- `setThermostat` time constants replace the scene's and are kept for later kinds: `tau` for the CSVR kinds and Nosé-Hoover, `gamma` and `ionGamma` for Langevin.
- `setChargeMode('uniform')` stops the constant-potential solve and sets every gold charge to 0; `setPotential` then only stores the value. Switching back solves again at the next force pass. A scene built with `'uniform'` has no solver to resume.
- `setThermostat`, `setChargeMode` and `setChargeScale` each start a new energy epoch, and `state` reports their settings.

Energy and profiles:

- `scene.sim.energy()` leaves out the scene's own potential terms, so use `scene.energy()`.
- In `energy()`, `heat` is the energy the thermostats added and `work` the energy the moving cursor added. `conserved = kinetic + potential - heat - work`, plus a Nosé-Hoover chain's own energy, stays constant up to integration error while `epoch` stays the same. `epoch` counts discrete changes: settings, the cursor appearing, growing or leaving, and `relax`. The balance leaves out `setBias` forces and holds for charges solved every step.
- `potentialEnergy()` sums the pairs, the constant-potential energy, the cursor and, with `'ewald'` or `'pppm'`, the reciprocal, self, background and field terms, in kcal/mol.
- `profiles.charge` holds the charge of every site but the cursor, per `waterBin`.
- `potentialProfile()` is the model's own potential averaged over y, exact up to the binning. With `'dsf'` it shows no macroscopic potential drop, since the DSF interaction ends at the cutoff; a Poisson potential does not exist for 1/r pairs in a 2D slice. With `'ewald'` or `'pppm'` it is the full periodic potential, field included, with the two gold halves at `+potential / 2` and `-potential / 2`, so it shows the drop.

### Units

The scene works in real units (Å, fs, amu, kcal/mol, e). Electrode potentials are in kcal/(mol e): multiply volts by `KCAL_PER_VOLT`. See [Units in the scenes](units.md#units-in-the-scenes).

### Long-range electrostatics

The water slab has three Coulomb solvers, chosen per run with `coulomb` (LAMMPS `kspace_style`):

- `'dsf'` (default): the damped shifted force in the walled slab. It is short-ranged and the cheapest. It has no macroscopic field, so it does not resolve the potential drop between the electrodes. Use it for speed and qualitative structure.
- `'ewald'`: the Ewald sum over the box periodic in x and y, summed directly over k-vectors. It is the reference, exact to `accuracy`, but its cost grows with the number of k-vectors times the charges, so it suits small boxes and checks.
- `'pppm'`: the same sum with the reciprocal part on a mesh (Hockney and Eastwood), with B-spline assignment of order `pppmOrder`, the optimal influence function and ik-differentiation, which conserves total momentum. It is the production long-range solver.

Charges sit in the plane and interact as 1/r, periodic in x and y: a quasi-2D Ewald sum, with the images along x removed when there is `vacuum`.

- `accuracy` is the RMS force error relative to two unit charges 1 Å apart, as in LAMMPS. It sets the splitting `alpha` from `coulombCutoff` (`erfc(alpha rc) = accuracy`), the k-vectors for Ewald, and for PPPM the coarsest power-of-two mesh whose Hockney-Eastwood error estimate meets it (`cpm.kspace.estimatedError`, `mx`, `my`). If no mesh up to 2^18 points does, it throws a `RangeError`.
- Pairs within a water molecule get the Ewald exclusion correction.
- The building blocks are exported: `EwaldKernel` (real space), `EwaldForce`, `PPPMForce`, `CoulombPairForce` (real-space pairs for any `Simulation`) and `FiniteFieldForce`.

With a long-range solver the box is periodic in x as well. Without `vacuum` the two electrodes are one gold slab that straddles the x boundary, so the cell holds one metal and one liquid.

- The potential difference is applied by the finite-field method (Dufils, Jeanmairet, Rotenberg, Sprik and Salanne, PRL 2019; LAMMPS `fix electrode` with `ffield`). A uniform field `E` along x (`cpm.field.field`, kcal/(mol Å e)) acts on every charge, so the drop across the cell is `E width`, and the gold charges solve the constant-potential condition with that field.
- The constant-potential matrix becomes the full periodic pair potential, real space plus a tabulated reciprocal part, solved densely. Set `cpmInvertEvery` to reuse its factorization.
- `chargeMode: 'potential'` fixes `E = potential / width`. `'thermo'` runs the thermo-potentiostat on the electrode charge, as with DSF.
- `electrodeMode: 'recenter'` throws, since the halves are one slab.
- `'charge'` needs `vacuum`, and `'uniform'` throws. With the field as the control variable, fixing the charge makes the dynamics non-Hamiltonian in this geometry (the cell dipole is not the electrode charge times the width), so the energy is not conserved.

#### Vacuum and constant charge

`vacuum` leaves a gap of that many Å, at least `coulombCutoff` and included in `width`, between the backs of the two electrodes across the x boundary. They are then two separate conductors and there is no finite field.

```js
const slab = createWaterSlab({
    width: 60, height: 30, vacuum: 20, coulomb: 'pppm', eta: 1.979,
    chargeMode: 'charge', electrodeCharge: 0.4,
});
slab.step();
slab.cpm.potentialDifference; // kcal/(mol e)
```

- `chargeMode: 'charge'` holds `electrodeCharge` on the left electrode and its opposite on the right. The solve minimises the energy under those two constraints, so the energy is conserved and `cpm.potentialDifference` is an output.
- `'potential'` and `'thermo'` hold or steer the potential difference between the two conductors, as with DSF.
- `SlabCorrection` takes the periodic images along x off the sum (the purpose of LAMMPS `kspace_modify slab`). Without it the voltage at fixed charge would still change with the gap at 100 Å, as `1 / width²`. What is left falls as `exp(-2π gap / height)`.
- The charges may fill at most 90% of `width`.
- A stored start must have been made with the same `vacuum`.
- In the hero box with a 20 Å gap and a 10 Å cutoff, a step takes about 20% longer than under the finite field.

Cost in the hero box (205 x 73.5 Å, 3410 charges, `cpmInvertEvery: 48`, `chargeMode: 'potential'`, Node 24, one core):

| Solver | `coulombCutoff` | `accuracy` | k-vectors or mesh | ms/step |
|--------|-----------------|------------|-------------------|---------|
| `'dsf'` | 6 | | | 0.55 |
| `'dsf'` | 10 | | | 0.92 |
| `'ewald'` | 6 | 1e-5 | 7490 | 257 |
| `'ewald'` | 12 | 1e-4 | 1165 | 39 |
| `'pppm'` | 6 | 1e-5 | 256 x 128 | 2.6 |
| `'pppm'` | 6 | 1e-4 | 256 x 64 | 1.9 |
| `'pppm'` | 10 | 1e-5 | 128 x 64 | 2.1 |
| `'pppm'` | 10 | 1e-4 | 128 x 32 | 2.0 |

As in LAMMPS, a longer real-space cutoff moves work off the mesh. For PPPM a cutoff near 10 Å is the better trade at an accuracy of 1e-5 here; direct Ewald needs an even longer one.

### Constant-potential electrodes (DSF and screened Coulomb)

`ConstantPotential` gives its charged sites a variable charge so that each electrode is an equipotential at `+dV/2` (left) or `-dV/2` (right), with the electrodes neutral overall.

- By default the charged sites are the atoms beyond a plane halfway between the outermost gold layer and the next, measured from each electrode's centre of mass and recomputed at every update, so adatoms in the liquid count. All other gold has charge exactly 0. `sites: 'all'` charges every gold atom.
- Every `every` steps it rebuilds the matrix `A_ij = coulomb.energy(r_ij)` over those atoms, with the kernel at `selfRadius` (default 1 Å) on the diagonal. It adds the electrolyte and probe potential from a cell list and solves by warm-started conjugate gradients, so the Coulomb forces are exact derivatives of the constant-potential energy.
- A solve that fails to converge is retried from zero. If it fails again, the previous charges are kept and `failures` is incremented.
- The scene's gold atoms must not be removed: the force and the probe-repulsion skip cache their indices.
- `createElectrodeSlab({ chargeMode: 'potential', potential })` adds it before the Coulomb force.

Its constructor takes:

| Option | Description |
|--------|-------------|
| `coulomb` | The Coulomb kernel; any kernel with `rc`, `rc2`, `probe`, `energy(r)` and `energyR2(r2)` |
| `left`, `right` | All gold indices of each electrode |
| `potential`, `every` | Potential difference and steps between updates |
| `tolerance`, `maxIterations` | Conjugate-gradient stopping |
| `selfRadius` | Distance for the diagonal, default 1 Å |
| `eta` | Inverse width of Gaussian electrode charges, in place of `selfRadius`; needs a `DSFKernel` or `EwaldKernel` |
| `kspace`, `slab`, `field` | The long-range solver, and with it a `SlabCorrection` (two conductors) or a `FiniteFieldForce` (one conductor) |
| `sites` | `'surface'` or `'all'` |
| `planeLeft`, `planeRight` | For `'surface'`: the plane offsets from each electrode's mean x. Left: halfway between the outer two layers, minus mean x; right: the mirror image |

## The electrode slab

`createElectrodeSlab` is a simpler, faster version of the water slab: two gold electrodes with a water and NaCl electrolyte of single-site particles, using `SlabBoundary`, Lennard-Jones and screened Coulomb forces, and a Langevin thermostat. By default `dt` is 0.75 fs, `gamma` 0.01 fs^-1, the surface atoms carry opposite charges of 0.5 e, and `electrodeMode` is `'anchored'`, which fixes the outer gold layers.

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
| `ljSkin` | `1.5` | Lennard-Jones Verlet list skin in Å; `0` disables the list |
| `auLayers` | `3` | Gold layers per electrode |
| `forceField` | `ELECTRODE_FF` | Masses, charges and Lennard-Jones terms per species, and cross terms (see below) |
| `latticeA` | `2.94` | Gold lattice spacing in Å |
| `electrodeMode` | `'anchored'` | `'anchored'`, `'frozen'` or `'recenter'` |
| `charge` | `0.5` | Positive left and negative right surface charge per atom in e |
| `chargeMode` | `'uniform'` | `'uniform'` fixes the surface charge; `'potential'` solves the charges of the charged gold sites at a set electrode potential |
| `potential` | `0` | Left minus right electrode potential in kcal/(mol e), with `chargeMode: 'potential'` (1 V = `KCAL_PER_VOLT` = 23.0605) |
| `cpmEvery` | `1` | Steps between constant-potential charge updates; charges held between updates make the forces impulses and the energy drift |
| `cpmSites` | `'surface'` | `'surface'` charges the gold atoms in the liquid-facing layer, recomputed at each update; `'all'` charges every gold atom |
| `ionBin` | `1.0` | Ion profile bin width in Å |
| `waterBin` | `0.5` | Water profile bin width in Å |
| `window` | `900` | Profile window length in samples |
| `seed` | random | Seed of all the scene's randomness |

The scene exposes `sim`, `store`, `forceField`, `coulomb`, `cpm` (the `ConstantPotential` force in potential mode, else `null`), `thermostat`, `profiles`, `electrodes`, `surfXL`, `surfXR` and `timeFs`. Step it with `sim.step()`.

| Method | Description |
|--------|-------------|
| `setProbe(p)` | Sets the `coulomb` probe |
| `setCharge(q)` | Updates both electrode surfaces; uniform mode only |
| `setPotential(dV)` | Sets the potential difference and solves the charges again; potential mode only |
| `setCpmSites(mode)` | Switches `cpmSites` and solves again; potential mode only |
| `setElectrodeMode(mode)` | Switches anchoring |
| `relax(steps = 500)` | Equilibrates with stronger damping |
| `sample()` | Updates the ion and water profiles |

`ELECTRODE_FF` holds the scene's Lennard-Jones, mass and charge parameters. The `forceField` option takes the same shape as the water slab's: entries replace whole, `pairs` merge key by key over `ELECTRODE_FF.pairs`, which is empty, and `'mix'` removes a pair. `scene.forceField` is the resolved model.

| Species | `epsilon` (kcal/mol) | `sigma` (Å) | `mass` (amu) | `q` (e) |
|---------|----------------------|-------------|--------------|---------|
| `Na` | `0.08744` | `2.4393` | `22.99` | `+1` |
| `Cl` | `0.03559` | `4.4777` | `35.45` | `-1` |
| `W` | `0.102` | `3.188` | `18.015` | `0` |
| `Au` | `5.29` | `2.629` | `196.97` | `0` |

## The lattice scene

With `scene: 'lattice'`, `options` are a [`createLattice` input](lattice.md), with `sweep` defaulting to `metropolis`, plus:

| Option | Default | Description |
|--------|---------|-------------|
| `cursor.field` | `1`, or `0` with `heat` | Height of the Gaussian local field the mouse adds to the Hamiltonian, in energy units of the units style; it lines the sites up |
| `cursor.heat` | `0` | Hot spot: the temperature under the cursor rises to `(1 + heat)` times the lattice's, which melts the order there; single-site sweeps only |
| `cursor.radius` | three lattice spacings | Width of the field and the hot spot, in length units of the units style |
| `staticSweeps` | `100` | Sweeps run before the single frame under reduced motion |
| `stepsPerSweep` | `1` | Engine steps per sweep (see below); the cluster sweeps (`wolff`, `swendsen-wang`) throw above 1 |

- Above 1, `stepsPerSweep` spreads a single-site sweep over frames, so a slow lattice changes a little every frame instead of all at once. `mc.runMoves(moves)` does the same by hand.
- The engine counts sweeps: `speed` is sweeps per second, `stats.simSpeed` sweeps per ms, and `observe(everySweeps, fn)` samples every so many sweeps.
- The lattice is `nx` by `ny` sites whatever the canvas size, drawn across the canvas width, so a wider canvas draws bigger sites. To keep the site size, `rebuild` with new `nx` and `ny`.
- `call('setTemperature', T)` sets the temperature, in the units style.
- `CanvasRenderer` draws it with `latticeLook({ palette, lattice, model })`: square cells on `sq`, discs otherwise. Theme it with `renderer: { palette: { background, states } }` over `LATTICE_PALETTE`, one colour per model value in the order of `model.values`, extended with generated hues for more states.

The default worker has its own registries, so a style registered on the page is unknown there. Mount with `worker: false`, or give `scene` the URL of a module that imports the same `jiggle.esm.js`, registers the style and has `export const createScene = createLatticeScene;`.
