# jiggle.js

Composable 2D particle physics for the browser, in LAMMPS "real" units (distance Å, time fs, energy kcal/mol, mass amu, charge e). A BAOAB Langevin integrator, cell-list neighbour search, pluggable forces and boundaries, ready-made scenes (water between gold electrodes, with constant-potential control and long-range electrostatics) and canvas renderers, and lattice Monte Carlo (Ising, Potts, lattice gas) beside the MD engine. Inputs read like a LAMMPS data file: one explicit model per species, and unknown options throw.

## Install

Copy `dist/jiggle.esm.js` into your site and import it. That one ES module is the whole library and also starts its own worker, so nothing else is needed:

```js
import { mount } from './jiggle.esm.js';
mount(document.querySelector('canvas'), { scene: 'waterSlab', options: { potential: 9.2 } });
```

- npm: `npm install jiggle.js`, then `import { createSystem } from 'jiggle.js'`. The package is ESM only (there is no `require` entry).
- Bundlers (Vite, webpack): a bundler that inlines jiggle into an app chunk cannot start the worker from jiggle's own file; see [Worker](#mount-a-scene) for the `jiggle.js/worker` entry.
- Script tag: `dist/jiggle.umd.js` defines a global `Jiggle`; it runs scenes on the main thread.

## Contents

- [Mount a scene](#mount-a-scene)
- [The water slab](#the-water-slab)
- [The electrode slab](#the-electrode-slab)
- [Building a system](#building-a-system)
  - [Adding styles](#adding-styles)
- [Lattice Monte Carlo](#lattice-monte-carlo)
  - [Adding lattice styles](#adding-lattice-styles)
- [Reference](#reference)
  - [Simulation and ParticleStore](#simulation-and-particlestore)
  - [Forces by LAMMPS category](#forces-by-lammps-category)
  - [Renderers](#renderers)
  - [Analysis](#analysis)
  - [Units and constants](#units-and-constants)
- [Development](#development)

## Mount a scene

`mount` runs a scene on a canvas, with the frame loop, pausing, resizing and the mouse handled for you, and returns a handle:

```js
import { mount } from './jiggle.esm.js';
const handle = mount(document.querySelector('canvas'), { scene: 'waterSlab', options: { potential: 9.2 } });
```

- Time: `speed` is simulated fs per real second (default 600). Each display frame runs the fixed steps owed for the real time that passed, so the simulation advances at the same pace at 30, 60 or 144 Hz. Stepping is capped at `budgetMs` per frame (default 20): a device that cannot keep up runs in slow motion, and the `stats` event reports the achieved `simSpeed` in ps/s. After a stall or a hidden tab it carries on without catching up.
- Worker: where the browser allows it (module workers and `transferControlToOffscreen`), the scene runs in a worker started from jiggle's own file, so a site still copies only `jiggle.esm.js`. A bundler that inlines jiggle into an app chunk breaks that: there, start the worker entry yourself with `worker: () => new Worker(new URL('jiggle.js/worker', import.meta.url), { type: 'module' })`, a form Vite and webpack both bundle, or point `workerUrl` at a copy of `dist/jiggle.worker.js`. A worker that fails to start, a canvas that already has a 2D context, and the UMD build run on the main thread instead. A worker that fails after taking the canvases leaves copies in their place (same attributes, new elements): read `handle.canvas` rather than keeping the old one.
- Sizing: a canvas with no width (hidden) is built once it gets one; width changes rebuild the scene, device pixel ratio changes (zoom, another screen) only resize it.
- Scenes: `'waterSlab'` is built in; `options` are [`createWaterSlab` options](#options) plus `start` (a URL or an `exportState()` object), `layout` limits (`maxScale` caps the zoom: a wider canvas keeps the box in the middle and fills the sides with drawn gold), `sampleEveryFs` and `profileWindowFs` (concentration profiles in simulated time) and `rampKPerPs` (temperature ramp). `'lattice'` is built in too: `options` are [`createLattice` input](#lattice-monte-carlo) plus `cursor: { field, heat, radius }`, see there. Any other value of `scene` is the URL of a module exporting `createScene(options, view)`; see `MountScene` in the type declarations.
- Renderer: the water slab is drawn by `createWaterSlabRenderer` (also usable on its own), themed with `renderer: { theme, sizes }` over `WATER_SLAB_THEME` and `WATER_SLAB_SIZES`, and restyled while running with `handle.setTheme({ theme, sizes })`; the sizes `shadow` (hard offset shadow), `wobble` (hand-drawn outlines, four variants per species) and `hatch` (hatched gold) are off by default; with `referenceScale` (px/Å) the stroke sizes hold at that zoom and follow the drawing scale, never thinner than a 1 px line or a 2 px hatch spacing; `canvases: { profiles }` adds a concentration-profile strip.
- Handle: `call('setPotential', v)`, `call('setTemperature', T)` and `call('setCursorCharge', q)` reach the scene and are replayed after a rebuild; `set('speed', fsPerS)`; `observe(everyFs, fn)` for samples of temperature and energies; `on('ready' | 'layout' | 'stats' | 'warning' | 'error', fn)`; `probe(x, y)`, `pause()`, `resume()`, `setTheme({ theme, sizes })`, `rebuild()`, `destroy()`. `pointer: { filter }` turns the mouse probe off where the filter returns false; `prefers-reduced-motion` draws one frame after 8 ps (or the scene's `staticFs`) instead of animating.

## The water slab

`createWaterSlab` is the research scene behind the site's hero: explicit rigid two-dimensional water and NaCl between two gold electrodes, with the potential difference (or the charge) as the control variable. Use it through `mount`, or build the scene yourself:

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

### Model

Rigid two-dimensional water (TIP3P geometry, O-H 0.9572 Å and H-O-H 104.52°, charges and O Lennard-Jones from TIP3P-Ewald, Price and Brooks 2004, Lennard-Jones on O only) and NaCl (Joung-Cheatham) between two gold electrodes. The water O charge is -0.498 (0.6 of TIP3P, which keeps two-dimensional water mobile and uniform at `waterDensity = 0.08` Å^-2; H carries -qO / 2) and the ions are at ±0.48, 0.8 of the water's scale as scaled-charge ion models are in 3D. At that ratio the 2.5 mol/kg salt has 0.4-0.5 Na-Cl contacts per ion and few clusters; with ions at the water's own scale it has 1.1-1.2 and about 40% of the ions in clusters of four or more (hero box, 300 K, 150 ps). Waters are rigid bodies (centre of mass and one angle) with Langevin translation and rotation; after every step the O and H sites in `store` are current (H positions are wrapped in y like every site, so take H minus O with the minimum image).

Coulomb is the damped shifted force of Fennell and Gezelter (`DSFKernel`, `coulombAlpha = 0.2` Å^-1 at the 6 Å cutoff, 332.0637 kcal Å/(mol e²), intramolecular pairs excluded); the damping keeps the force error per ion near 10% against an undamped sum, against 21-25% at `2 / coulombCutoff`. Lennard-Jones is shifted in force/r so it is the exact derivative of its energy. `PackedPairForce` evaluates both from cell-sorted Verlet lists (skin 2.5 Å, rebuilt when a site has moved half the skin); the thermostat acts every `thermostatEvery`-th step. The Coulomb pairs inside the cutoff when the list is built are evaluated every step; the rest, the skin shell, can only enter the cutoff during the list's life, and are evaluated every `shellEvery`-th step as an impulse of `shellEvery` times their force, which keeps the integrator time-reversible. `shellEvery: 2` (the default) saves about 5-10% per step; without a thermostat the energy then wanders by 0.1-0.3% of the kinetic energy over 3 ps, against 0.015% with `shellEvery: 1`. The scene needs `height >= 3 * (max(coulombCutoff, ljCutoff) + skin)`.

Constant potential uses `ConstantPotential` with the DSF kernel: the matrix is `A_ij = DSFKernel.energy(r_ij)` over the charged gold sites, including gold-gold pairs, and the right-hand side includes every charged non-electrode site (water O and H, ions) and the probe, so the forces at the solved charges are exact derivatives of the constant-potential energy. The diagonal is the kernel at `selfRadius = 1` Å (about 234 kcal/(mol e²) at the default damping); it is a capacitance parameter, not the DSF self energy, which is negative and would make `A` indefinite. Charges are re-solved every `cpmEvery` steps (default 1). Each solve gives the charges the electrolyte induces at zero potential and each electrode's response to a unit potential; their sums form a 2 x 2 capacitance matrix, as in LAMMPS `fix electrode`, from which `chargeMode: 'potential'` fixes the potential difference, `'charge'` fixes the left electrode's charge `electrodeCharge` (the right one has the opposite), and `'thermo'` moves the charge as the thermo-potentiostat of Deissenbeck et al. (PRL 2021, LAMMPS `fix electrode/thermo`), which samples the constant-potential ensemble at `temperature` with time constant `thermoTau`. `cpm.charge`, `cpm.potentialDifference` and `cpm.vacuumCapacitance` report the left charge in e, the potential difference in kcal/(mol e) and the empty cell's capacitance in e²/(kcal/mol).

### Options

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
| `selfRadius` | `1.0` | Å; the constant-potential diagonal is the DSF kernel at this distance (about 234 kcal/(mol e²) at 1 Å with the default DSF damping). It sets the capacitance: a larger radius lowers the diagonal and raises the charge per volt, a smaller one the reverse |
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

A scene starts from a stored, pre-equilibrated state when `start` is given, which skips the hundreds of picoseconds an electric double layer needs to form. `scene.exportState()` returns a JSON-serialisable object (format version 3, box, `latticeA`, `auLayers`, `charges` of Na, Cl and water O, the resolved `forceField`, `electrodeMode`, each water as centre of mass x, y and angle, each ion as species, x, y; rounded to 0.001 Å and 0.001 rad; no gold and no velocities). `createWaterSlab({ width, height, start })` accepts any `width <= start.width` and `height <= start.height` and throws a `RangeError` for a larger box or a start made with a different `latticeA`, `auLayers`, `forceField` (version 3; the error names the first differing path, such as `forceField.Na.mass`) or format version. Version 2 starts, which carry no force field, are still accepted and checked on charges only. The left half of the new box keeps `[0, width / 2)` of the start and the right half takes `[start.width - width / 2, start.width)`, so each electrode keeps its own interface and double layer and the seam falls in the liquid; in y the window `[0, height)` is taken. Molecules are kept by centre of mass; gold is regenerated for the new height; a water or ion is removed when it is closer than 0.7 of the Lorentz-mixed Lennard-Jones sigma to gold or to a heavier site of another molecule (O for water), taking the minimum image in y, removing waters before ions. Ions of the surplus species nearest the middle of the box are then removed until the liquid is neutral, a soft `relax(healSteps)` smooths the seams, and velocities are drawn at `temperature`. A start used at its own size is not healed. The gold row count is `round(height / latticeA)`, so the gold is unstrained only when `height` is a whole number of `latticeA` (25 rows are 73.508 Å); for other heights the rows are stretched or squeezed to fit, and a cropped start's interface registry with the gold shifts along y, which the heal absorbs.

### Stepping and control

The scene is built on the engine through its `createSystem` input: the waters are a `RigidBodySet`, the ions and mobile gold the default `AtomSet`, the cursor a `KinematicSite`, the thermostats `Thermostat` components on named groups (`gold`, `fluid`, `waters`, `ionsAndGold`), and `scene.step()` is `scene.sim.step()`. `scene.sim.energy()` leaves out the scene's own potential terms, so use `scene.energy()`. To add forces use `scene.setBias(fn)`, called after the pair forces of every force evaluation as `fn(store, sim)` (a `postForce` hook), as the umbrella restraint does (`harmonicRestraint` makes one).

The scene exposes `sim`, `store`, `coulomb` (the `DSFKernel`, or the `EwaldKernel` with `'ewald'` and `'pppm'`; its `probe` and `probeKernel` carry the cursor into the constant-potential solve), `pairs`, `cpm`, `thermostat` (the first of `sim.thermostats`, or `null` with `'langevin'` at `gamma` and `ionGamma` 0, which add no thermostat), `profiles` (`water` counts O in group `'W'`, `ions` has `'Na'` and `'Cl'`), `water` (`o`, `h` with `h[2m]` and `h[2m + 1]` the H of molecule `m`, and the centre of mass, angle and velocities of each body), `stats`, `electrodes`, `surfXL`, `surfXR` and `timeFs`. Water sites have `fixed = 1` in `store` because they are integrated as bodies. `step()` advances one `dt` (also available as `sim.step()`); `setProbe({ x, y }, steps = 1)` activates the cursor and pins it to the point (at once when it is first activated, afterwards moving linearly there over `steps` steps, so a frame of n steps passes `n`), or removes it with `null`. The cursor is an extra site (`scene.cursor`: `index`, `sigma`, `active`, `x`, `y`; species `'P'`) that exerts and feels nothing when inactive; when active it acts on every site through the same Lennard-Jones and Coulomb as the rest of the system with its own `cursorCutoff`, but its position is kinematic: forces on it are discarded and it is not thermostatted or counted in any temperature, profile or `exportState`. Its charge is part of the constant-potential right-hand side, so the electrodes respond to it, and the solve happens at the next force pass, not in `setProbe`. A cursor driven faster than `maxSpeed` outruns the molecules it pushes and trips the speed cap, so raise `maxSpeed` (0.2 Å/fs) for fast mouse sweeps; `setCursorCharge(q)` changes the cursor charge in e (it also scales with the growth after activation); `setTemperature(T)` sets the target of every thermostat in K; `setCharge`, `setPotential`, `setCpmSites`, `setElectrodeMode` and `relax(steps = 3000)` behave as in `createElectrodeSlab`, and `setElectrodeCharge(Q)` sets the left charge in `'charge'` mode; `exportState()` returns the stored state described above; `kinetic()`, `temperatures()` and `potentialEnergy()` (pairs, constant-potential energy, cursor and, with `'ewald'` or `'pppm'`, the reciprocal, self, background and field terms, kcal/mol) report diagnostics. `energy()` returns `{ kinetic, potential, heat, work, conserved, epoch }`: `heat` is the energy the thermostats added, `work` the energy the moving cursor added, and `conserved = kinetic + potential - heat - work` (plus a Nosé-Hoover chain's own energy) stays constant up to integration error while `epoch`, which counts discrete changes (settings, the cursor appearing, growing or leaving, `relax`), stays the same; it leaves out `setBias` forces and holds for charges solved every step. `sample()` adds a sample to `profiles.ions`, `profiles.water` and `profiles.charge` (the charge of every site but the cursor, per `waterBin`) and records the left electrode charge; `potentialProfile()` returns the mean potential across x over the window in kcal/(mol e), the model's own DSF potential averaged over y, so exact up to the binning (with `'dsf'` it shows no macroscopic potential drop, since the DSF interaction ends at the cutoff; a Poisson potential does not exist for 1/r pairs in a 2D slice; with `'ewald'` or `'pppm'` it is the full periodic potential, field included, with the two gold halves at `+potential / 2` and `-potential / 2`, so it shows the drop); `capacitance()` returns `var(Q) / kT` of the left electrode over the window in e²/(kcal/mol) in `'potential'` and `'thermo'` modes, else `null`. `ConstantPotential` accepts any kernel with `rc`, `rc2`, `probe`, `energy(r)` and `energyR2(r2)`.

### Units

Everything is in the units of LAMMPS "real": Å, fs, amu, kcal/mol, e. The electrode `potential` is in kcal/(mol e); multiply volts by `KCAL_PER_VOLT` (23.0605), so a 0.4 V difference is `potential: 0.4 * KCAL_PER_VOLT`. `electrodeCharge` and `charge` are in e (the latter per surface atom). Concentration: molality = 55.51 x `pairsPerWater`, so the default `1 / 22` is 2.5 mol/kg. `scene.timeFs` is simulated time in fs.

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
| `width`, `height` | required | Box size in Å |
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

## Building a system

`createSystem` reads like a LAMMPS input and returns a `Simulation`. Unknown keys throw and name the accepted ones. `units` sets the style of every dimensioned value: `real` (default), `metal` or `lj` (see [Units and constants](#units-and-constants)); the comments below are for `real`.

```js
import { createSystem } from 'jiggle.js';

const sim = createSystem({
    units: 'real',
    box: { width: 60, height: 60 },
    boundary: 'p p',                       // x then y: 'p p', 'f p' or 'f f'; non-periodic sides reflect
    timestep: 2,                           // fs
    forceField: { Ar: { mass: 39.95, q: 0, epsilon: 0.238, sigma: 3.4 } },
    atoms: { Ar: 100 },                    // counts on a jittered grid; or [{ species, x, y, vx?, vy?, q?, ix?, iy? }]
    pair: { style: 'lj/cut', cutoff: 8.5 },
    neighbor: { skin: 1 },
    velocity: { temperature: 120, seed: 1 },
    fixes: [{ style: 'langevin', temperature: 120, damp: 100 }],   // damp in fs; omit for NVE
    seed: 1,
});
for (let i = 0; i < 1000; i++) sim.step();
const { kinetic, potential, total } = sim.energy();   // kcal/mol
```

A binary mixture with an explicit Ar-Kr cross term in place of Lorentz-Berthelot, run with the Nose-Hoover chain:

```js
const mix = createSystem({
    box: { width: 80, height: 80 },
    timestep: 2,
    forceField: {
        Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.40 },
        Kr: { mass: 83.80, epsilon: 0.325, sigma: 3.65 },
        pairs: { 'Ar-Kr': { epsilon: 0.28, sigma: 3.5 } },
    },
    atoms: { Ar: 120, Kr: 120 },
    pair: { style: 'lj/cut', cutoff: 10 },
    velocity: { temperature: 100, seed: 2 },
    fixes: [{ style: 'nvt', temperature: 100, damp: 200 }],
});
```

The same Lennard-Jones fluid in reduced units, with `sim.energy()` in ε and `sim.temperature()` in T*:

```js
const lj = createSystem({
    units: 'lj',
    box: { width: 20, height: 20 },
    timestep: 0.005,                       // τ
    forceField: { A: { mass: 1, epsilon: 1, sigma: 1 } },
    atoms: { A: 100 },
    pair: { style: 'lj/cut', cutoff: 2.5 },
    velocity: { temperature: 1, seed: 1 },
});
```

- `pair` (`null` for none):

  | Style | Keys | Coefficients | Energy, shifted to 0 at the cutoff | Mixing |
  |-------|------|--------------|------------------------------------|--------|
  | `lj/cut` | `cutoff` | `epsilon`, `sigma` | `4 epsilon [(sigma/r)^12 - (sigma/r)^6]` | Lorentz-Berthelot |
  | `lj/cut/coul/dsf` | `cutoff`, `coulCutoff`, `alpha` | `epsilon`, `sigma` | as `lj/cut`, plus damped shifted force Coulomb | Lorentz-Berthelot |
  | `lj/sf/coul/dsf` | `cutoff`, `coulCutoff`, `alpha`, `shellEvery`, `clamp` | `epsilon`, `sigma` (a species with neither has no LJ site) | LJ shifted in force (zero force and energy at the cutoff, as LAMMPS `lj/smooth/linear`), plus damped shifted force Coulomb, on one `PackedPairForce` (the water slab's); needs a boundary periodic in y and no bonded special weights; pairs within a rigid molecule are left out, pairs between two frozen atoms skipped; below `clamp` (default half the smallest sigma) the LJ force is held; atoms cannot be added or removed after the build | Lorentz-Berthelot |
  | `lj/sf/coul/long` | `cutoff`, `coulCutoff`, `shellEvery`, `clamp` | `epsilon`, `sigma` | as `lj/sf/coul/dsf` with the real-space part of an Ewald sum (`EwaldKernel`); needs `kspace` | Lorentz-Berthelot |
  | `buck` | `cutoff` | `A`, `rho`, `C` | `A exp(-r/rho) - C/r^6` | none: give every unlike pair in `pairs` |
  | `yukawa` | `kappa`, `cutoff` | `A` (energy x length) | `A exp(-kappa r)/r` | geometric |
  | `soft` | `cutoff` | `A` | `A [1 + cos(pi r/rc)]` (already 0 at rc) | geometric |
  | `wca` | none | `epsilon`, `sigma` | `lj/cut` cut at `2^(1/6) sigma`: purely repulsive | Lorentz-Berthelot |
  | `morse` | `cutoff` | `D0`, `alpha`, `r0` | `D0 [exp(-2 alpha (r - r0)) - 2 exp(-alpha (r - r0))]` | geometric `D0`, `alpha`; arithmetic `r0` |

- `fixes`: `langevin` (`temperature`, `damp`), `nvt` (Nose-Hoover chain, `damp` is tau), `temp/berendsen`, `temp/csvr`, `temp/csvr/regional` (also `region` in Å), `andersen` (`temperature`, `nu` in 1/fs; not a LAMMPS fix style). Every one also takes `group` (a name from `groups`) and `every`. `freeze` (`group`) fixes the group's atoms (zero velocity, not integrated), as LAMMPS `fix setforce 0 0 0`; it refuses rigid-body members. `electrode/conp` (`left`, `right` group names, `planeLeft`, `planeRight`, and `potential = 0`, `mode = 'potential'`, `charge = 0`, `sites = 'surface'`, `every = 1`, `selfRadius = 1`, `invertEvery = 0`, `temperature = 300`, `thermoTau = 100`, as `ConstantPotential`) makes the two groups constant-potential electrodes, as LAMMPS `fix electrode/conp`: it solves with the pair style's Coulomb kernel (a pair style with Coulomb is required) and, when present, the `kspace` solver and the `efield` fix, runs before every other force, and its groups count as charged for the pair force's lists even when neutral at build. `efield` (`field`, energy per length and charge: kcal/(mol Å e) in real) applies a uniform field along +x to every charge, as LAMMPS `fix efield`; with a box periodic in x it holds a potential drop `field * width` across the cell, and `sim.energy()` takes each charge's x unwrapped by its image flags.
- `integrator`: `'baoab'` (default) or `'verlet'` (NVE, no thermostat slot).
- `groups`: `{ name: [atom indices] }`, for thermostats' `group`.
- `constraints`: `[{ style: 'shake', bonds: [type, ...], tolerance?, maxIter? }]`; the bonds of those types are held at `r0` (SHAKE and RATTLE) and their bond force is dropped. `[{ style: 'recenter', group }]` holds the group's centre of mass where it is after the first drift and removes its mean velocity (`GroupRecenter`).
- Explicit atoms may set `q` (overrides the species `q` for that atom, as a LAMMPS data file sets charge per atom) and integer image flags `ix`, `iy` (`store.imageX`, `store.imageY`).
- `rigid`: `{ templates: { name: [{ species, dx, dy }] }, molecules: [{ template, x, y, theta }] }`; each molecule is a rigid body, appended after the atoms, with offsets taken about the template's centre of mass and its intramolecular pairs excluded.
- `kspace`: `{ style: 'ewald' | 'pppm', accuracy = 1e-5, order?, mesh? }`, as LAMMPS `kspace_style`: the reciprocal part of the Coulomb sum (`EwaldForce` or `PPPMForce`) for a `coul/long` pair style, which it requires, in a `'p p'` box.
- `limit`: `{ speed, omega }`, safety caps on every atom's and body's speed (`sim.maxSpeed`) and every rigid body's angular speed (`maxOmega`, rad per time unit); a capped step counts in `sim.stats`. Both default to no cap.
- Differences from LAMMPS: every pair style is shifted so the energy is zero at the cutoff (LAMMPS `pair_modify shift yes`), so `energy().potential` differs from an unshifted LAMMPS `pe` by a constant; `morse` mixes (LAMMPS gives no rule); `wca` is jiggle's name for `lj/cut` at `2^(1/6) sigma`; a non-periodic side (`f`) reflects atoms, like `fix wall/reflect`, instead of losing them; a pair cutoff plus the neighbor skin must stay under half of every periodic box length.
- `properties`: per-atom values, as LAMMPS `fix property/atom`: `{ spin: { type: 'int', value: 1 } }` makes `sim.store.properties.spin` (`type` `'float'` or `'int'`, default `'float'`; `value` default 0, unitless), and explicit atoms may set it (`{ species: 'A', x, y, spin: -1 }`). See [Per-atom properties](#per-atom-properties).
- `velocity` draws Maxwell-Boltzmann velocities, zeroes the total momentum and rescales so `sim.temperature()` equals the target.
- `sim.energy()` returns `{ kinetic, potential, total, heat, work, conserved, epoch }` in kcal/mol, the potential summed over the enabled forces that have one; `sim.kineticEnergy()` stays in the internal amu Å²/fs².
- A species takes `mass`, `q` and the per-species coefficients of the pair style; `forceField.pairs` entries take the same coefficients. With `pair: null` only `mass` and `q`.

### Bonds and angles

Bonded terms follow a LAMMPS data file: a style per kind, coefficients per type in `forceField.bonds` and `forceField.angles`, and lists of `[type, atoms...]` with indices into an explicit `atoms` array. Pairs one, two and three bonds apart (1-2, 1-3, 1-4) are weighted by `special: { lj, coul }`, as `special_bonds`; the default `[0, 0, 0]` leaves them out of the pair forces. As in LAMMPS, the Lennard-Jones-like terms are multiplied by their weight, while a Coulomb weight `w` gives the damped term less `(1 - w)` times the bare Coulomb `qq/r`, and a pair is left out entirely only when both of its weights are 0. Bonded forces use the minimum image, and removing a particle from such a simulation throws, since the terms refer to atoms by index.

| Kind | Style | Coefficients | Energy |
|------|-------|--------------|--------|
| `bond` | `harmonic` | `K` (energy/length²), `r0` | `K (r - r0)^2` (LAMMPS's, without 1/2) |
| `bond` | `fene` | `K`, `R0`, `epsilon`, `sigma` | `-K R0^2/2 ln(1 - (r/R0)^2)` plus WCA below `2^(1/6) sigma` |
| `angle` | `harmonic` | `K` (energy), `theta0` (degrees) | `K (theta - theta0)^2`, the vertex the middle atom |

Kremer-Grest bead-spring chains in reduced units; `fene` already holds the bonded pair's WCA repulsion, so the 1-2 pairs are left out of `wca`:

```js
import { createSystem } from 'jiggle.js';

// Kremer-Grest bead-spring chains in reduced units: WCA beads, FENE bonds, a weak bending stiffness.
const chains = 8, beads = 20, atoms = [], bonds = [], angles = [];
for (let c = 0; c < chains; c++) for (let b = 0; b < beads; b++) {
    const n = atoms.length;
    atoms.push({ species: 'M', x: 2 + 0.97 * b, y: 2 + 3 * c });
    if (b > 0) bonds.push(['backbone', n - 1, n]);
    if (b > 1) angles.push(['bend', n - 2, n - 1, n]);
}
const sim = createSystem({
    units: 'lj',
    box: { width: 30, height: 30 },
    timestep: 0.005,
    forceField: { M: { mass: 1, epsilon: 1, sigma: 1 }, bonds: { backbone: { K: 30, R0: 1.5, epsilon: 1, sigma: 1 } }, angles: { bend: { K: 1, theta0: 180 } } },
    atoms, pair: { style: 'wca' },
    bond: { style: 'fene' }, bonds, angle: { style: 'harmonic' }, angles,
    special: { lj: [0, 1, 1] },          // fene holds the 1-2 repulsion, as special_bonds fene
    velocity: { temperature: 1, seed: 1 },
});
```

### Adding styles

Pair, fix, bond and angle styles are looked up by name in registries, and the built-ins are registered the same way, so a style of your own is used exactly like them. `registerPairStyle(name, { keys, species, coulomb, longRange, make })` declares the pair command's keys and the per-species coefficients with their dimensions (`'length'`, `'energy'`, ... as in `createUnits`, or `null`), and whether the style handles charges (`coulomb`) or is the real-space part of a `kspace` sum (`longRange`). `createSystem` rejects keys and coefficients the style does not declare, converts them from the input's units style, and calls `make(params, { sim, species, pairs, neighbor, checkCutoff, frozen, charged, molecules, weights, bonded })` with everything in internal real units (`params` is the pair input without `style`, `pairs` the cross terms keyed `'A-B'`, `checkCutoff(name, rc)` throws when `rc` plus the skin reaches half a periodic length). `make` validates the values and returns a force or an array of forces. `registerFixStyle(name, { keys, topology, make })` works the same way, with `make(params, { sim, rng, style, frozen })` returning a force, a thermostat, or `null` when the fix only changes the system; `topology: true` applies it before the pair style (as `freeze`), and `frozen` marks the atoms `freeze` fixed. `registerBondStyle(name, { keys, coeffs, make })` and `registerAngleStyle` declare the per-type coefficients and get `make(params, { sim, types, bonds })` (or `angles`), each entry `{ type, i, j[, k], ...coefficients }`. Dimensions may be expressions such as `'energy/length^2'`. Registering a name twice throws unless the third argument is `{ replace: true }`. A pair force that should honour `special` defines `setSpecial(special, { lj, coul })`; `createSystem` throws if bonds make it needed and the force lacks it.

A force is any object with `apply(store, sim)`, which adds forces in kcal/(mol Å) to `store.fx` and `store.fy`, and optionally `potentialEnergy(store, sim)` in kcal/mol for `sim.energy()`. A species pair style is easiest as a `PairForce`, which brings mixing, explicit pairs, the cell and Verlet lists and special weights; the style supplies its per-pair entry, `force(entry, r2)` (the force over r) and `energy(entry, r2)`. The LAMMPS `gauss` pair style:

```js
import { createSystem, registerPairStyle, PairForce } from 'jiggle.js';

// LAMMPS pair_style gauss: E = -A exp(-B r^2), shifted to zero at the cutoff
class GaussForce extends PairForce {
    constructor({ species, overrides, cutoff }) {
        super({
            species, overrides,
            mix: (a, b) => ({ A: Math.sqrt(a.A * b.A), B: (a.B + b.B) / 2 }),
            cutoff: () => cutoff,
            entry: (p, rc) => ({ A: p.A, B: p.B, shift: -p.A * Math.exp(-p.B * rc * rc) }),
        });
    }
    force(p, r2) { return -2 * p.A * p.B * Math.exp(-p.B * r2); }   // force over r
    energy(p, r2) { return -p.A * Math.exp(-p.B * r2) - p.shift; }
}

registerPairStyle('gauss', {
    keys: { cutoff: 'length' },
    species: { A: 'energy', B: 'length^-2' },
    make({ cutoff }, { species, pairs, checkCutoff }) {
        checkCutoff('pair cutoff', cutoff);
        return new GaussForce({ species, overrides: pairs, cutoff });
    },
});

const sim = createSystem({
    units: 'metal',
    box: { width: 40, height: 40 },
    timestep: 0.002,
    forceField: { A: { mass: 40, A: 0.02, B: 0.3 }, B: { mass: 80, A: 0.04, B: 0.2 }, pairs: { 'A-B': { A: 0.01, B: 0.25 } } },
    atoms: { A: 60, B: 60 },
    pair: { style: 'gauss', cutoff: 8 },
    velocity: { temperature: 300, seed: 1 },
});
```

### Per-atom properties

A per-atom value that the interaction reads, such as a spin or a fluctuating charge, is a property: `createSystem({ properties })` or `store.addProperty(name, { type, value })` makes a typed array at `store.properties[name]` that grows with the store, follows swap-remove, and is set from the descriptor of each added atom. A `PairForce` built with `indexed: true` gets the atom indices as `force(entry, r2, i, j)` and `energy(entry, r2, i, j)`, so it can read them; fetch the array in `apply` and `potentialEnergy` before calling `super`, because growing the store replaces it. A fix placed before the pair force (forces run in the order they were added) can update the values from each atom's surroundings every step. Neither costs anything when unused: indices are only passed to an `indexed` style. A spin-coupled soft pair, `E = -A s_i s_j [1 + cos(pi r/rc)]`:

```js
class SpinSoftForce extends PairForce {
    constructor({ species, overrides, cutoff, skin }) {
        super({
            species, overrides, skin, indexed: true,
            mix: (a, b) => ({ A: Math.sqrt(a.A * b.A) }),
            cutoff: () => cutoff,
            entry: p => ({ A: p.A, k: Math.PI / cutoff }),
        });
    }
    apply(store, sim) { this.s = store.properties.spin; super.apply(store, sim); }
    potentialEnergy(store, sim) { this.s = store.properties.spin; return super.potentialEnergy(store, sim); }
    energy(p, r2, i, j) { return -p.A * this.s[i] * this.s[j] * (1 + Math.cos(p.k * Math.sqrt(r2))); }
    force(p, r2, i, j) { const r = Math.sqrt(r2); return -p.A * this.s[i] * this.s[j] * p.k * Math.sin(p.k * r) / r; }
}

registerPairStyle('spin/soft', {
    keys: { cutoff: 'length' }, species: { A: 'energy' },
    make: ({ cutoff }, { species, pairs, neighbor }) => new SpinSoftForce({ species, overrides: pairs, cutoff, skin: neighbor.skin ?? 0 }),
});

const sim = createSystem({
    units: 'lj', box: { width: 30, height: 30 }, timestep: 0.002,
    properties: { spin: { type: 'int', value: 1 } },
    forceField: { A: { mass: 1, A: 1 } },
    atoms: { A: 200 },
    pair: { style: 'spin/soft', cutoff: 2 },
    velocity: { temperature: 1, seed: 1 },
});
```

Forces stay central. If a value is a plain function of the surroundings (not a dynamical variable and not one that minimises the energy), the forces also need the chain-rule term `dE/dvalue * dvalue/dr`, or the energy is not conserved; a style can accumulate `dE/dvalue` per atom from `i` and `j`.

## Lattice Monte Carlo

`createLattice` builds a lattice Monte Carlo simulation the way SPPARKS composes one: a lattice, a model (the Hamiltonian) and a sweep (the moves), each a style looked up by name, in any units style:

```js
import { createLattice } from 'jiggle.js';

const mc = createLattice({
    units: 'lj',                                     // J, h, epsilon, mu are energies; temperature a temperature
    lattice: { style: 'sq', nx: 64, ny: 64 },        // 'sq' (4 neighbours), 'tri' (6), 'hex' (honeycomb, 3); periodic
    model: { style: 'ising', J: 1, h: 0 },
    sweep: { style: 'wolff' },
    temperature: 2.0,
    init: { style: 'uniform', value: 1 },            // or { style: 'random' } (the default: values equally likely; fraction for two-state models)
    seed: 1,
});
mc.run(200);                                         // sweeps
for (let k = 0; k < 2000; k++) { mc.run(1); mc.sample(); }
mc.averages();   // { energy, order: <|m|>, susceptibility, heatCapacity (in kB), binder, samples }
```

| Model | Coefficients | Hamiltonian | Order |
|-------|--------------|-------------|-------|
| `ising` | `J`, `h` | -J sum s_i s_j - sum (h + b_i) s_i, s = +-1 | magnetisation per site |
| `potts` | `q`, `J`, `h` | -J sum delta(s_i, s_j) - sum (h + b_i) delta(s_i, 0), s = 0 .. q-1 | (q max_k N_k / N - 1)/(q - 1) |
| `latticegas` | `epsilon`, `mu` | -epsilon sum n_i n_j - sum (mu + b_i) n_i, n = 0, 1 | coverage |

The sums run over nearest-neighbour bonds and sites; b_i is a per-site field set with `mc.setBias(array | i => value | null)` in energy units. `mc.setHeat(array | i => factor | null)` sets a per-site temperature factor for the single-site sweeps (`metropolis`, `glauber`, `kawasaki`, which uses the mean of its two sites): a move at site i is accepted at that factor times the temperature, so a factor above 1 makes a hot spot. It leaves the energy alone, and `averages()` still divide by the uniform temperature; the cluster sweeps throw.

| Sweep | Moves |
|-------|-------|
| `metropolis` | N single-site moves (a flip, or another Potts state), Metropolis acceptance |
| `glauber` | the same with acceptance 1/(1 + exp(dE/kT)) (heat bath for two-state models; for Potts with q > 2, Barker acceptance of a random other state) |
| `wolff` | `clusters` Wolff cluster flips per sweep (default 1), for models whose bond energy depends only on whether the two states match (`ising`, `potts`) with J >= 0; fields and the bias enter through a Metropolis acceptance of each cluster flip |
| `swendsen-wang` | every bond between matching neighbours kept with p = 1 - exp(-dE_bond/kT), then every cluster resampled from its site energies: all N sites per sweep at any temperature; same models as `wolff` |
| `kawasaki` | N exchanges of a random site with a random neighbour, which keeps the number of sites in each state fixed |

A Wolff sweep is a fixed number of clusters rather than "clusters until N sites flipped", because stopping on a count that depends on the cluster sizes samples biased states; above the critical temperature clusters are small and a Wolff sweep changes almost nothing, so raise `clusters` there or use `swendsen-wang`. `averages()` divides by the current kT: call `mc.resetAverages()` after changing the temperature. The Binder cumulant is the usual one for the Ising magnetisation; for coverage and the Potts order it is only the same formula. `mc.temperature` can be changed between sweeps; `mc.energy()` and `mc.order()` give the current values; `mc.sweeps` counts sweeps. The pieces are exported too (`squareLattice`, `IsingModel`, `wolff`, `LatticeSimulation`, ...) for use without `createLattice`.

Mounted as `scene: 'lattice'`, one engine step is one sweep (or 1/`stepsPerSweep` of a single-site sweep, so a slow lattice changes a little every frame instead of all at once; `mc.runMoves(moves)` does the same by hand), so every time the engine reports counts sweeps (`speed` is sweeps per second, `stats.simSpeed` sweeps per ms, `observe(everyFs)` every so many sweeps); under reduced motion it runs `staticSweeps` (default 100) before its single frame; the lattice fills the canvas width, and the mouse adds a Gaussian local field of height `cursor.field` and width `cursor.radius` (defaults 1 and three spacings) to the Hamiltonian, which lines the sites up, and with `cursor.heat` a Gaussian hot spot of the same width that raises the temperature under it to `1 + heat` times the lattice's, which melts the order there (`field` then defaults to 0; single-site sweeps only); `createLatticeRenderer` draws it (square cells on `sq`, discs otherwise), themed with `renderer: { theme: { bg, states } }` over `LATTICE_THEME`, one colour per model value. `call('setTemperature', T)` reaches the scene. In the default worker the scene uses the worker's own registries, so a style registered on the page is unknown there: mount with `worker: false`, or give `scene` the URL of a module that imports the same `jiggle.esm.js`, registers the style and has `export const createScene = createLatticeScene;`.

### Adding lattice styles

`registerLatticeStyle`, `registerModelStyle` and `registerSweepStyle` take `{ keys, make }` like the MD registries, with the parameters converted to internal real units: `make(params)` returns a `Lattice`, `make(params, { lattice })` a model, `make(params, { model })` a sweep function. A model extends `LatticeModel` with its states (integers from -128 to 127), a bond energy `pair(a, b)`, a site energy `site(i, v, bias)` (bias in kcal/mol) and `order(state)`; energy changes, totals and every sweep follow from those. A model that overrides `propose(state, i, random)` must keep the proposal symmetric. The Blume-Capel model:

```js
import { createLattice, registerModelStyle, LatticeModel } from 'jiggle.js';

// Blume-Capel: spins -1, 0, +1 with a crystal field D
class BlumeCapelModel extends LatticeModel {
    constructor({ lattice, J, D }) {
        super(lattice);
        Object.assign(this, { J, D, values: [-1, 0, 1] });
    }
    pair(a, b) { return -this.J * a * b; }
    site(i, v, bias) { return this.D * v * v - bias[i] * v; }
    order(state) { return state.reduce((m, s) => m + s, 0) / state.length; }
}

registerModelStyle('blume-capel', {
    keys: { J: 'energy', D: 'energy' },
    make: (params, { lattice }) => new BlumeCapelModel({ lattice, ...params }),
});

const mc = createLattice({
    units: 'lj', lattice: { style: 'sq', nx: 32, ny: 32 },
    model: { style: 'blume-capel', J: 1, D: 0.5 }, sweep: { style: 'metropolis' },
    temperature: 1.2, init: { style: 'uniform', value: 1 }, seed: 1,
});
```

A sweep is `sim => { ... }` that changes `sim.state` and adds the energy change of what it accepted to `sim.rawEnergy`; `sim.model.delta(state, i, v, sim.bias)` gives the change for one site, `sim.kT` and `sim.random` the rest.

## Reference

### Simulation and ParticleStore

```js
const sim  = new Simulation({ count: 75, width: 800, height: 600 }); // count defaults to 0
const mix  = Simulation.fromMixture([{ species: 'A', count: 40, radiusMin: 1, radiusMax: 4 }], { width: 800, height: 600, dt: 1 });
const ring = Simulation.fromRing(24, { radius: 200, particleRadius: 2 });
const grid = Simulation.fromGrid(6, 4, { spacing: 30, particleRadius: 2 });
```

Unknown options throw a `RangeError` naming the accepted ones, in the constructor, `fromMixture` (options and groups), `LJForce` and `MorseForce`.

| Option | Default | Description |
|--------|---------|-------------|
| `count` | `0` | Particles placed at random |
| `width`, `height` | `800`, `600` | Box size in Å |
| `boundary` | `PeriodicBoundary` | See [Boundaries](#boundary-srcboundary) |
| `dt` | `1` | Timestep in fs |
| `maxSpeed` | `50` | Per-step speed guard in Å/fs |
| `rng` | `createRng()` | Random source; pass `createRng(seed)` for a reproducible run |
| `integrator` | `BAOABIntegrator` | The step scheme; see [Integrators](#integrators) |

A `fromMixture` group takes `species`, `count`, `radius` (or `radiusMin` and `radiusMax`, or `radiusSampler`) and `mass`.

| Member | Description |
|--------|-------------|
| `sim.step()` | Advance one fixed-`dt` tick through `sim.integrator`; see [Dynamics](#dynamics-srcintegrate-srcthermostat-srcconstrain) |
| `sim.relax({ steps = 500, temperature, gamma = 0.1, every = 1, dt = 0.5, maxSpeed = 0.02, maxOmega = 0.1 })` | Damped steps that remove overlaps: a strong Langevin thermostat under BAOAB replaces the thermostats and integrator, with a shorter step and tighter speed and spin caps, all restored afterwards (also when a step throws) with the clock unchanged; starts a new energy epoch. `temperature` defaults to the first enabled thermostat's |
| `sim.resize(width, height)` | Rescale the box and particle positions |
| `sim.addForce(force)` / `removeForce(force)` | Chainable |
| `sim.addConstraint(constraint)` / `sim.removeConstraint(constraint)` | Chainable; a `Constraint` instance, applied inside the step |
| `sim.addThermostat(t)` / `sim.removeThermostat(t)` | Chainable; removing one keeps the heat it exchanged in the ledger |
| `sim.addGroup(name, indices)` | Chainable; a named `Group` that thermostats select with `group` |
| `sim.addRigidBodies(set)` / `sim.addSet(set)` / `sim.removeSet(set)` | Chainable; integrable sets besides the default `AtomSet` |
| `sim.setFixed(indices, on = true)` | Fix or free atoms; the default atom set is rebuilt |
| `sim.hooks` | `{ postForce: [], endOfStep: [] }`, functions called with `sim` |
| `sim.addParticle(desc)` / `removeParticle(index)` | O(1) removal |
| `sim.temperature()` | Instantaneous temperature, `2 KE / (dof kB)`, in the units style (K for real) |
| `sim.degreesOfFreedom(group?)` | Two per free atom and three per planar rigid body, less those the constraints remove, less two when the box is periodic in x and y, nothing is fixed and every thermostat conserves momentum |
| `sim.initVelocities(temperature)` | Chainable Maxwell-Boltzmann velocity initialization in K |
| `sim.kineticEnergy()` | Total kinetic energy in amu Å²/fs², the integrator's internal units |
| `sim.energy()` | `{ kinetic, potential, total, heat, work, conserved, epoch }` in the units style (kcal/mol for real): the potential sums `potentialEnergy(store, sim)` of every enabled force that has one; see [the ledger](#energy-ledger) |
| `sim.timeFs` | Simulated time in fs, advanced by every step |
| `sim.particleCount` | Live particle count |
| `sim.store` | Structure-of-arrays backing store; `store.addProperty(name, { type, value })` adds a per-atom array at `store.properties[name]` |
| `sim.zeroCOMVelocity` | Subtract COM drift each step (off by default; meaningless with periodic boundaries) |
| `sim.dt`, `sim.maxSpeed`, `sim.width`, `sim.height`, `sim.boundary` | The constructor options, as properties |
| `sim.units` | The units style's converter (`style`, `toInternal(dim, v)`, `toUser(dim, v)`, `label(dim)`); the store and `dt` stay in real units |
| `sim.rng` | Random source of `initVelocities` and the `from*` initialisers |

`createRng(seed)` returns a seeded generator (mulberry32) with `random()` in [0, 1) and `gaussian()`; `Simulation`, the thermostats and the scenes take one as `rng` (scenes: `seed`), so a run that is given a seed never calls `Math.random`.

#### Charge and fixed particles

Particle descriptors and the `ParticleStore.add` method accept `charge` in elementary charge units (e, default `0`) and `fixed` (boolean, default `false`). Fixed particles do not move and are excluded from temperature and kinetic energy. Charges and fixed flags can be changed directly in the store and take effect on the next step.

```js
const i = sim.store.add({ x: 20, y: 30, charge: -1, fixed: true });
sim.store.fixed[i] = 0;
```

#### Particle store fields

`sim.store` exposes typed arrays plus `count`. Positions are in Å, velocities in Å/fs.

| Field | Description |
|-------|-------------|
| `x`, `y` | Position (Å) |
| `vx`, `vy` | Velocity (Å/fs) |
| `fx`, `fy` | Accumulated force (zeroed each step) |
| `radius` | Radius in Å |
| `mass` | Mass in amu |
| `charge` | Charge in e |
| `fixed` | `1` for a fixed particle, otherwise `0` |
| `species` | String label (default `'default'`) |

#### SimulationClock

Decouples simulation speed from the display refresh rate: the simulation advances `stepsPerSecond × dt` per real second on a 60, 120, or 144 Hz screen.

```js
const clock = new SimulationClock({ stepsPerSecond: 60, maxStepsPerFrame: 5 });

function loop(now) {
    const steps = clock.tick(now);       // call once per animation frame
    for (let i = 0; i < steps; i++) sim.step();
    requestAnimationFrame(loop);
}
```

| Option | Default | Description |
|--------|---------|-------------|
| `stepsPerSecond` | `60` | Simulation steps per real second |
| `maxStepsPerFrame` | `5` | Catch-up cap after a stall or hidden tab |
| `maxFrameSeconds` | `0.25` | Clamp for a single frame's elapsed time |

### Forces by LAMMPS category

The sources follow LAMMPS's categories: `src/pair`, `src/bond`, `src/angle`, `src/kspace`, `src/fix`, `src/compute` and `src/boundary`, with the non-physical demo forces in `src/effects`. Everything is exported from the package root; the folders matter only for deep imports (see [Source layout](#source-layout)).

#### pair (`src/pair`)

Pair interactions, with the kernels `DSFKernel` and `EwaldKernel`, the real-space parts of the Coulomb solvers (see [Long-range electrostatics](#long-range-electrostatics)).

##### LJForce

Lennard-Jones 12-6 with shifted potential (V → 0 at cutoff). Multiple species with Lorentz-Berthelot mixing; cell-list neighbour search.

```js
new LJForce({
    species: {
        A: { epsilon: 0.15, sigma: 12 },
        B: { epsilon: 0.10, sigma:  8 },
    },
    cutoffMult: 2.5,
    overrides: { 'A-B': { epsilon: 0.05, sigma: 10 } },
})
```

| Option | Default | Description |
|--------|---------|-------------|
| `species` | `{}` | Per-species `{ epsilon, sigma }` with `epsilon >= 0` and `sigma > 0` |
| `cutoffMult` | `2.5` | Cutoff as a multiple of σ |
| `cutoff` | `null` | One cutoff in Å for every pair; overrides `cutoffMult` |
| `minDistMult` | `0.5` | Closest distance, as a multiple of σ, the force is clamped at |
| `overrides` | `{}` | Manual cross-pair params, keyed `'A-B'` in either order; a key naming an unknown species, or a pair given twice, throws |
| `skin` | `0` | Verlet list skin in Å; `0` rebuilds the cell list every step, `> 0` reuses a pair list until a particle moves more than `skin / 2` |

Mixing: `σ_AB = (σ_A + σ_B) / 2`, `ε_AB = √(ε_A × ε_B)`.

##### ScreenedCoulomb2DForce

Two-dimensional screened Coulomb interactions between particles with nonzero `charge`: `U = coupling * qi * qj * K0(r / lambda)`. Charges are in e, energies in kcal/mol, and distances in Å. The force uses a shifted-force cutoff at `rcMult * lambda`, where both force and energy go smoothly to zero. Runtime charge changes are used on the next `apply()`.

```js
const coulomb = new ScreenedCoulomb2DForce({ coupling: 2.0, lambda: 6.0 });
sim.addForce(coulomb);
```

| Option | Default | Description |
|--------|---------|-------------|
| `coupling` | required | Coulomb coupling in kcal/mol |
| `lambda` | required | Screening length in Å |
| `rcMult` | `4` | Shifted-force cutoff at `rcMult * lambda` |
| `rMin` | `1.5` | Minimum distance used by the force table (Å) |
| `tableSize` | `4096` | Number of intervals in the force table |

##### MorseForce

Morse pair potential, same species/mixing API: `{ De, re, a }` per species, `overrides` for cross terms, `cutoffMult` (default `4`, as a multiple of `re`) or `cutoff` (Å), `minDistMult` (default `0.3`, of `re`) and `skin`.

##### PairForce and the other species pair styles

`LJForce` and `MorseForce` are built on `PairForce`, which holds the per-pair table (species coefficients, a mixing rule, `overrides`), the cell list or Verlet list (`skin`) and the special-pair weights (`setSpecial(special, { lj })`); every one of them shifts its energy to zero at the cutoff. The same base carries `BuckinghamForce({ species: { X: { A, rho, C } }, cutoff, overrides })` (no mixing rule: unlike pairs go in `overrides`), `YukawaForce({ species: { X: { A } }, kappa, cutoff })` and `SoftForce({ species: { X: { A } }, cutoff })`, the forces of the `buck`, `yukawa` and `soft` styles; `wca` is an `LJForce` with `cutoffMult: 2 ** (1 / 6)`.

##### Others

`CoulombPairForce({ kernel })` (real-space Coulomb pairs for any `Simulation`, with a `DSFKernel` or `EwaldKernel`), `PackedPairForce` (the water slab's cell-sorted Verlet-list Coulomb and shifted-force Lennard-Jones evaluation, behind the `lj/sf/coul/dsf` style; `clamp` sets the distance below which the LJ force is held, default r² = 3 Å²).

#### bond and angle (`src/bond`, `src/angle`)

`HarmonicBondForce({ bonds: [{ i, j, K, r0 }] })`, `FENEBondForce({ bonds: [{ i, j, K, R0, epsilon, sigma }] })` and `HarmonicAngleForce({ angles: [{ i, j, k, K, theta0 }] })` (theta0 in radians here, j the vertex), the forces of the built-in bond and angle styles; `SpecialPairs(count, bonds)` (in `src/core`) lists the 1-2, 1-3 and 1-4 pairs of a bond graph for `setSpecial`.

#### kspace (`src/kspace`)

`EwaldForce` and `PPPMForce`, the reciprocal-space solvers of the water slab's `'ewald'` and `'pppm'` modes; see [Long-range electrostatics](#long-range-electrostatics).

#### fix (`src/fix`)

Fixes act on the particles every step: external and cursor forces, the kinematic site and the constant-potential solve. Thermostats and constraints are under [Dynamics](#dynamics-srcintegrate-srcthermostat-srcconstrain).

##### MouseForce / MouseLJForce

Cursor interaction; both support periodic minimum-image distances. MouseForce repels particles from the cursor and can additionally **stir** them: an optional drag relaxes nearby particle velocities toward the cursor's velocity (exact exponential relaxation, stable at any strength - a stationary cursor damps local motion the way a finger in water does).

```js
const mouse = new MouseForce({ dist: 27, strength: 3.0, drag: 2, dragMax: 1 });
canvas.addEventListener('mousemove', e => mouse.setPosition(px, py));   // sim units
```

| Option | Default | Description |
|--------|---------|-------------|
| `dist` | `120` | Interaction radius (Å) |
| `strength` | `0.06` | Repulsion strength at the cursor |
| `drag` | `0` | Stirring relaxation rate (1/fs); `0` disables it |
| `dragMax` | `0.1` | Cap on the cursor speed used for the drag (Å/fs) |
| `dragThreshold` | `0.05` | The drag acts only above this cursor speed (Å/fs) |

`MouseLJForce({ epsilon, sigma, cutoffMult })` gives the cursor a Lennard-Jones core instead.

##### Others

`GravityForce({ gx, gy })`, `FiniteFieldForce` (a uniform field along x, as LAMMPS `fix efield`, which the long-range water slab uses for the potential difference; it takes each charge's x unwrapped through the image flags, `x + imageX * width`), and `ConstantPotential` and `KinematicSite`, described below. Each defines `potentialEnergy`, so `sim.energy()` includes it.

##### ConstantPotential

`ConstantPotential` is the constant-potential electrode solve; see [Constant-potential electrodes](#constant-potential-electrodes-dsf-and-screened-coulomb).

##### KinematicSite

An atom moved along a prescribed path, as LAMMPS `fix move`: it is not integrated or thermostatted, it interacts with every other atom through shifted-force Lennard-Jones (`sigma`, `epsilon`, mixed with `types[ljType[j]]` by `mix`) and, with `kernel` and `charge`, Coulomb, and the work its motion does on the system goes into `sim.ledger.work`. `setTarget({ x, y }, steps = 1)` activates it at the point and afterwards moves it there linearly over `steps` steps; `setTarget(null)` removes it. Its charge grows over `growSteps` steps after activation. `extraForce` (such as a k-space solver's push on it, `{ fx, fy }`) is taken off the force it reports and cleared at each evaluation.

```js
const site = new KinematicSite({ index: i, cutoff: 8, sigma: 3, epsilon: 0.2, types, ljType, kernel, charge: 1, growSteps: 20 });
sim.addForce(site);
site.setTarget({ x: 10, y: 5 }, 4);
```

#### compute (`src/compute`)

Measurements: `RollingProfile`, `RadialDistribution`, `MeanSquaredDisplacement`, `wham`, `harmonicRestraint` and the potential helpers `yAveragedKernel` and `potentialProfile`; see [Analysis](#analysis).

#### effects (`src/effects`)

Demo forces with no physical model behind them, for playful scenes: `RepulsionForce({ dist, strength, minDistFrac })`, `SpringForce({ bonds: [[i, j, restLength?]], stiffness, damping })` (damped springs; a missing rest length is taken from the current positions by `calibrate(store)`), `AttractorForce`, `VortexForce`, `BoundaryForce` and `FlockForce`.

#### boundary (`src/boundary`)

Pass a boundary to the constructor or the `from*` initialisers. Default is `PeriodicBoundary`.

| Class | Behavior |
|-------|----------|
| `PeriodicBoundary` | Wrap-around with minimum image convention in forces |
| `ReflectiveBoundary` | Elastic bounce off walls |
| `AbsorbingBoundary` | Particles that leave the box are removed |

Each boundary declares `periodicX` and `periodicY`; forces and `degreesOfFreedom()` read those rather than the class.

##### SlabBoundary

`SlabBoundary` reflects particles at the x walls and wraps them periodically in y. Pair interactions use the minimum-image convention only along y. Its public `resets` counter records each recovery of a non-finite x or y coordinate.

```js
const sim = new Simulation({ width: 160, height: 100, boundary: new SlabBoundary() });
```

### Dynamics (`src/integrate`, `src/thermostat`, `src/constrain`)

A step is a composition, in the way of GROMACS and OpenMM: an `Integrator` that fixes the scheme, the `IntegrableSet`s it moves, the thermostats in its velocity slot, the constraints, and the forces. Each is a class with one job, so a thermostat works on atoms and rigid bodies alike, and constraints work under any thermostat.

```js
const sim = new Simulation({ width: 60, height: 60, rng: createRng(1) });
sim.addGroup('solvent', solventIndices)
   .addThermostat(new CSVRThermostat({ temperature: 300, tau: 100, group: 'solvent' }))
   .addConstraint(new RattleConstraint({ pairs: [[0, 1, 1.0]] }));
```

#### Integrators

`BAOABIntegrator` (the default) is Leimkuhler and Matthews' scheme with their constrained variant: half kick, half drift, thermostats, half drift, forces, half kick. Holonomic constraints project positions after each drift and velocities after each kick and thermostat (SHAKE and RATTLE). After the drifts the sets wrap through the boundary (image flags count the box lengths crossed, as in LAMMPS), non-holonomic constraints act, rigid sets place their members and kinematic sites move; then the forces, in the order added, the `postForce` hooks, and the sets gathering forces onto their bodies. `VelocityVerletIntegrator` is the same without the thermostat slot (NVE). `new Simulation({ integrator })` or `createSystem({ integrator: 'baoab' | 'verlet' })` chooses one.

#### Integrable sets

| Class | Moves | Channels |
|-------|-------|----------|
| `AtomSet` | Every atom that is not fixed, kinematic or owned by another set; built and rebuilt by `sim` | `atoms` |
| `RigidBodySet({ template, mass?, inertia?, maxOmega? })` | Planar rigid bodies of central-particle form (as HOOMD): each body is a centre of mass, an angle and their velocities, its members stored as fixed atoms placed every step; `template` lists `{ species, mass, charge, radius, dx, dy }` with offsets about the centre of mass | `translation`, `rotation` |

`set.add(store, { x, y, theta }, members?)` adds a body, creating its member atoms or adopting `members`. A thermostat acts on channels, so it sees the translation and rotation of bodies and the velocities of atoms as separate degrees of freedom; CSVR rescales each channel separately by default (`partition: 'all'` rescales them together).

#### Thermostats

Every thermostat takes `temperature` (K), `group` (a name given to `sim.addGroup`; default every atom), `every` (act every n-th step, with the time step scaled to match) and `rng`, and tallies the energy it exchanged as heat.

| Class | Method | Own options |
|-------|--------|-------------|
| `LangevinThermostat` | Exact Ornstein-Uhlenbeck per degree of freedom | `gamma` (1/fs) |
| `CSVRThermostat` | Stochastic velocity rescaling (Bussi, Donadio and Parrinello 2007) | `tau` (fs), `partition` |
| `RegionalCSVRThermostat` | CSVR per slab along an axis, slabs with fewer than `minDof` degrees of freedom merged with a neighbour | `tau`, `region` (Å), `axis`, `minDof` |
| `NoseHooverChainThermostat` | Nosé-Hoover chain (Martyna, Tuckerman and Klein 1996), Suzuki-Yoshida sub-steps; its energy is `reservoir()` | `tau`, `chain`, `nRespa` |
| `BerendsenThermostat` | Weak coupling (no canonical ensemble) | `tau` |
| `AndersenThermostat` | Maxwell-Boltzmann redraws at a collision rate | `nu` (1/fs) |

A subclass of `Thermostat` implements `apply(channels, dt, sim)`.

#### Constraints

`RattleConstraint({ pairs: [[i, j, d], ...], tolerance = 1e-10, maxIter = 500 })` holds fixed distances (SHAKE on positions, RATTLE on velocities) and removes one degree of freedom per pair. `GroupRecenter({ indices })` is non-holonomic: after the drifts it moves a group back so its mass-weighted centre stays where it was at its first step, and removes the group's centre-of-mass velocity (two degrees of freedom); `offset(store, sim)` returns the current displacement in Å. A subclass of `Constraint` sets `holonomic` and implements `positions(sim, reference, h)` and `velocities(sim)`, or `adjust(sim)`, and `dof(group)`.

#### Energy ledger

`sim.ledger` keeps what makes `conserved = kinetic + potential - heat - work + reservoir` constant up to integration error: `heat` from the thermostats (`heat(sim.thermostats)`, including removed ones), `work` from kinematic sites, `reservoir(sim.thermostats)` (a Nosé-Hoover chain's energy) and `epoch`, which `bump()` advances at discrete external changes across which `conserved` jumps.

### Renderers

#### CanvasRenderer

```js
const renderer = new CanvasRenderer(canvas, options);
renderer.render(sim.store, mousePixels, sim);   // mousePixels: { x, y } in canvas pixels
```

| Option | Default | Description |
|--------|---------|-------------|
| `dotColor` | `'rgba(0,180,150,'` | Default particle fill (rgba prefix) |
| `lineColor` | `'rgba(0,160,140,'` | Inter-particle link color |
| `mouseColor` | `'rgba(168,96,14,'` | Mouse node and link color |
| `linkDist` | `10` | Max distance for particle links (Å) |
| `mouseLinkDist` | `15` | Max distance for mouse links (Å) |
| `scale` | `1` | Canvas pixels per Å |
| `dpr` | `1` | Device pixel ratio: set `canvas.width = cssWidth × dpr` for sharp HiDPI rendering |
| `colorMap` | `{}` | Per-species color: `{ A: 'rgba(0,212,176,' }` |
| `boxColor` | `null` | Simulation box outline stroke |
| `viewX`, `viewY` | `0` | Viewport offset in Å (pan) |
| `linksEnabled`, `mouseLinksEnabled` | `true` | Toggle link drawing |
| `drawParticle` | `null` | `(ctx, p) => void` |
| `drawLink` | `null` | `(ctx, pi, pj, alpha) => void` - PBC-aware stubs |
| `drawMouseLink` / `drawMouseNode` | `null` | Custom cursor drawing |

`alpha` is normalized `[0, 1]` (1 at contact, 0 at cutoff). With `dpr > 1`, set the canvas backing store to `cssWidth × dpr` - the renderer applies the transform internally, so all callbacks keep working in CSS pixels.

`createWaterSlabRenderer(ctx, scene, { scale, dpr, theme, sizes, profiles })` draws a water slab scene; the scene supplies `scene.indices` (store indices per species) and `scene.relativeProfiles()` (bulk-normalised profiles), and the renderer otherwise reads only `scene.store`, `scene.forceField` (sprite radii), `scene.cursor` and `scene.sim.height`. See [Mount a scene](#mount-a-scene) for the themes.

### Analysis

#### RollingProfile

`RollingProfile` accumulates per-group position histograms and returns exact means over the most recent samples. `sample(store, indices)` bins the current particles (only the given store slots, if `indices` is passed), `push(hists)` adds precomputed histograms, `mean(group)` returns a `Float64Array` of counts (or summed weights) per bin and sample, and `density(group, span)` divides it by the bin area `bin * span`, with `span` the box length across the binned axis. `setWindow(window)` changes the window length and resets the buffer.

```js
const ions = new RollingProfile({
    width: sim.width, bin: 1, window: 900,
    groups: ['Na', 'Cl'], axis: 'x',
    classify: (s, i) => s.species[i] === 'Na' || s.species[i] === 'Cl' ? s.species[i] : null,
});
ions.sample(sim.store);
const sodium = ions.mean('Na');
```

| Option | Default | Description |
|--------|---------|-------------|
| `width` | required | Profile domain length in Å |
| `bin` | required | Bin width in Å |
| `window` | required | Number of samples in the rolling window |
| `groups` | required | Group names to accumulate |
| `axis` | `'x'` | Position coordinate, `'x'` or `'y'` |
| `classify` | required | `(store, i) => group`, or `null` to skip a particle |
| `weight` | `null` | `(store, i) => value` to bin instead of 1, such as the charge |

#### Other analysis

| Export | Description |
|--------|-------------|
| `new RadialDistribution({ rMax, bin, height, region: [x0, x1] })` | g(r) in a slab: x bounded, y periodic. `sample(store, a, b, exclude?)` counts partners of the index list `b` around origins in `a` that lie at least `rMax` inside the region, normalised per frame by the density of `b` in the region; `exclude(i, j)` skips pairs (the same molecule, say). `r` and `g` are the bin centres and values |
| `new MeanSquaredDisplacement({ maxLag, width?, height? })` | `sample(store, indices)` unwraps positions against the given periods (omit a bounded axis) and uses every sample as an origin; `msd[lag]` in Å² per lag in samples. Sample before any particle has moved half a period |
| `wham(windows, { min, max, bin, kT })` | Weighted histogram analysis of umbrella windows `{ samples, center, k }` with biases `0.5 k (x - center)^2`; returns `{ x, F, f, iterations }`, F the free energy per bin (minimum 0, `NaN` where unsampled) and f the window offsets, in the units of `kT` |
| `harmonicRestraint({ index, center, k, axis = 'x' })` | A `setBias` function for one particle's coordinate; `center` and `k` can change between steps (to steer it) and `energy(store)` returns the spring energy |
| `yAveragedKernel(kernel, { bin, height })`, `potentialProfile(charge, table)` | The y-averaged potential of a charge profile, in the kernel's units: `table[m]` is the potential of a unit charge spread over one bin, averaged over y and over a bin `m` bins away |

### Units and constants

The engine works in LAMMPS "real" units only: distance Å, time fs, energy kcal/mol, mass amu, charge e, force kcal/(mol·Å), temperature K. Other styles are translated at the edges: `createSystem({ units })` converts its input once, and `sim.energy()` and `sim.temperature()` report in that style, while `sim.store`, `sim.dt` and every force, fix and scene stay in real units (`sim.units.toUser(dim, v)` converts what you read from them). `sim.kineticEnergy()` is in the internal amu Å²/fs².

| Style | Length | Time | Mass | Energy | Charge | Temperature |
|-------|--------|------|------|--------|--------|-------------|
| `real` | Å | fs | amu | kcal/mol | e | K |
| `metal` | Å | ps | amu | eV (`KCAL_PER_VOLT` kcal/mol) | e | K |
| `lj` | σ | τ | m | ε | q* | T* |

`lj` takes σ = 1 Å, ε = 1 kcal/mol and m = 1 amu, so τ = 1/√`FORCE_CONV` ≈ 48.89 fs, T* = kB T/ε and q* = q √`COULOMB_K`. `createUnits(style)` returns the converter for dimensions `length`, `time`, `mass`, `energy`, `charge`, `temperature`, `velocity`, `force`, `inverseLength` and `frequency`; `UNIT_STYLES` holds the factors.

| Constant | Value | Description |
|----------|-------|-------------|
| `KB` | `0.0019872067` | Boltzmann constant, kcal/(mol·K), as LAMMPS |
| `FORCE_CONV` | `4.184e-4` | (Å/fs)² per (kcal/mol)/amu |
| `KCAL_PER_VOLT` | `23.0605` | kcal/(mol e) per volt, the unit of `potential` in the constant-potential scenes, and kcal/mol per eV |
| `COULOMB_K` | `332.0637` | Coulomb constant, kcal Å/(mol e²) |

## Development

```bash
npm install
npm test          # node:test: physics invariants (cell list, energy drift, thermostats, units)
npm run build     # rollup -> dist/
npm run dev       # watch mode
npm run demo      # serve the demos on :3000
```

### Source layout

| Folder | Holds |
|--------|-------|
| `src/core` | `Simulation`, `ParticleStore`, `SimulationClock`, `SpecialPairs`, `Group`, `EnergyLedger` |
| `src/integrate` | `Integrator` and its schemes, `IntegrableSet` and its kinds (`AtomSet`, `RigidBodySet`), `Channel` |
| `src/thermostat` | `Thermostat` and its kinds |
| `src/constrain` | `Constraint` and its kinds (`RattleConstraint`, `GroupRecenter`) |
| `src/force` | `Force`, the base of every force, and `BondedForce` |
| `src/input` | `createSystem`, `createLattice`, the style registries and the built-in styles |
| `src/pair`, `src/kspace`, `src/bond`, `src/angle`, `src/fix`, `src/compute`, `src/boundary` | The building blocks, by LAMMPS category |
| `src/lattice` | Lattice Monte Carlo: lattices, models, sweeps and `LatticeSimulation` |
| `src/scenes` | Ready-made scenes (water slab, electrode slab) and their force fields |
| `src/effects` | Non-physical demo forces |
| `src/renderers`, `src/mount` | Drawing, and running a scene on a canvas with its worker |
| `src/utils` | Units, random numbers, cell list, mixing rules, FFT and other helpers |

A file holding a class is named after it in PascalCase (`LJForce.js`); a module of functions is named in camelCase after its main function or topic (`createSystem.js`, `wham.js`, `units.js`).

The build writes three files to `dist/`: `jiggle.esm.js` (the whole library; also starts its own worker), `jiggle.umd.js` (script tag, main thread only) and `jiggle.worker.js` (the `jiggle.js/worker` entry for bundlers). `dist/jiggle.d.ts` is written by hand. CI (GitHub Actions) runs the test suite and the build on every push and PR and fails if `dist/` is not the fresh build, so run `npm run build` and commit `dist/` with any source change.

Open `demo/index.html` (served) for the binary mixture, crystal, flocking, and ideal gas demos, plus the full playground with live energy graphs, force and thermostat sliders, and the Electrode preset (surface charge, screening length, coupling and electrode-mode controls).

