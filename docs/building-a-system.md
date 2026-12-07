# Building a system

[README](../README.md) · [Scenes](scenes.md) · Building a system · [Lattice Monte Carlo](lattice.md) · [Reference](reference.md) · [Units](units.md)

`createSystem` reads like a LAMMPS input and returns a `Simulation`. Unknown keys throw and name the accepted ones. `units` sets the style of every dimensioned value: `real` (default), `metal` or `lj` (see [Units and constants](units.md)); the comments below are for `real`.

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

## Drawing a system

A system from `createSystem` is an ordinary `Simulation`, so it can be drawn with `CanvasRenderer`, which takes a look (which atoms to draw, and how; see [Renderers](reference.md#renderers)), and paced with `SimulationClock`, which runs the same simulated time per real second at any refresh rate as long as `maxStepsPerFrame` covers a frame's worth of steps (its default, 5, is enough only for 300 steps per second at 60 Hz):

```js
import { createSystem, CanvasRenderer, SimulationClock } from './jiggle.esm.js';

const canvas = document.querySelector('canvas');
canvas.width = canvas.height = 600;                            // square, like the box
const sim = createSystem({
    box: { width: 60, height: 60 }, timestep: 2,
    forceField: { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 } },
    atoms: { Ar: 100 }, pair: { style: 'lj/cut', cutoff: 8.5 },
    velocity: { temperature: 120, seed: 1 },
    fixes: [{ style: 'langevin', temperature: 120, damp: 100 }],
});
const renderer = new CanvasRenderer(canvas, {
    scale: canvas.width / sim.width,
    look: {
        background: '#141a26',
        marks: [
            { mark: 'links', within: 4.5, color: '#78b4a5', opacity: 0.5 },
            { mark: 'disc', select: { species: 'Ar' }, fill: '#dc783c', radius: 1.7, stroke: '#111', strokeWidth: 1 },
        ],
    },
});
// 300 steps of 2 fs: 0.6 ps per second; the cap lets a slow frame catch up to a quarter second
const clock = new SimulationClock({ stepsPerSecond: 300, maxStepsPerFrame: 76 });

requestAnimationFrame(function frame(now) {
    for (let k = clock.tick(now); k > 0; k--) sim.step();
    renderer.render(sim);
    requestAnimationFrame(frame);
});
```

`mount` does this for the built-in scenes, in a worker, with resizing and the mouse handled; see [Scenes](scenes.md).

## Input keys

| Key | What it sets |
|-----|--------------|
| `units` | `real` (default), `metal` or `lj`, for every dimensioned value in the input |
| `box` | required: `{ width, height }` |
| `boundary` | `'p p'` (default), `'f p'` or `'f f'`, x then y; non-periodic sides reflect |
| `timestep` | the step in time units; default 1 fs (in `lj`, about 0.02 τ, so give one) |
| `forceField` | required: species, cross terms (`pairs`) and bonded types (`bonds`, `angles`) |
| `atoms` | required: counts per species on a jittered grid, or an explicit array (`[]` when `rigid` gives every molecule) |
| `pair` | required: the pair style, or `null` for none |
| `neighbor` | `{ skin }` |
| `velocity` | `{ temperature, seed }`: initial velocities |
| `fixes` | thermostats, freezing, fields and electrodes |
| `integrator` | `'baoab'` (default) or `'verlet'` |
| `groups` | named atom index lists |
| `constraints` | SHAKE bonds and recentred groups |
| `rigid` | rigid molecules |
| `kspace` | the reciprocal part of a long-range Coulomb sum |
| `dielectric` | relative permittivity dividing every Coulomb interaction |
| `limit` | speed and spin caps |
| `properties` | per-atom values |
| `bond`, `angle`, `bonds`, `angles`, `special` | bonded terms, see [Bonds and angles](#bonds-and-angles) |
| `seed` | the seed of every random number the build draws |

### Species and atoms

- A species takes `mass`, `q` and the per-species coefficients of the pair style; `forceField.pairs` entries take the same coefficients. With `pair: null` only `mass` and `q`.
- Explicit atoms may set `q` (overrides the species `q` for that atom, as a LAMMPS data file sets charge per atom) and integer image flags `ix`, `iy` (`store.imageX`, `store.imageY`).

### Pair styles

| Style | Keys | Coefficients | Energy, shifted to 0 at the cutoff | Mixing |
|-------|------|--------------|------------------------------------|--------|
| `lj/cut` | `cutoff` | `epsilon`, `sigma` | `4 epsilon [(sigma/r)^12 - (sigma/r)^6]` | Lorentz-Berthelot |
| `lj/cut/coul/dsf` | `cutoff`, `coulCutoff`, `alpha` | `epsilon`, `sigma` | as `lj/cut`, plus damped shifted force Coulomb | Lorentz-Berthelot |
| `lj/sf/coul/dsf` | `cutoff`, `coulCutoff`, `alpha`, `shellEvery`, `clamp` | `epsilon`, `sigma` (a species with neither has no LJ site) | LJ with its force over r shifted to zero at the cutoff, so force and energy vanish there (not LAMMPS `lj/smooth/linear`, which shifts the force itself: energies differ by a few percent inside the cutoff), plus damped shifted force Coulomb, on one `PackedPairForce` (the water slab's); needs a boundary periodic in y and no bonded special weights; pairs within a rigid molecule are left out, pairs between two frozen atoms skipped; below `clamp` (default half the smallest sigma) the LJ force is held; atoms cannot be added or removed after the build | Lorentz-Berthelot |
| `lj/sf/coul/long` | `cutoff`, `coulCutoff`, `shellEvery`, `clamp` | `epsilon`, `sigma` | as `lj/sf/coul/dsf` with the real-space part of an Ewald sum (`EwaldKernel`); needs `kspace` | Lorentz-Berthelot |
| `buck` | `cutoff` | `A`, `rho`, `C` | `A exp(-r/rho) - C/r^6` | none: give every unlike pair in `pairs` |
| `yukawa` | `kappa`, `cutoff` | `A` (energy x length) | `A exp(-kappa r)/r` | geometric |
| `soft` | `cutoff` | `A` | `A [1 + cos(pi r/rc)]` (already 0 at rc) | geometric |
| `wca` | none | `epsilon`, `sigma` | `lj/cut` cut at `2^(1/6) sigma`: purely repulsive | Lorentz-Berthelot |
| `morse` | `cutoff` | `D0`, `alpha`, `r0` | `D0 [exp(-2 alpha (r - r0)) - 2 exp(-alpha (r - r0))]` | geometric `D0`, `alpha`; arithmetic `r0` |

### Fixes

Thermostats (each also takes `group`, a name from `groups`, and `every`, to act every n-th step):

| Style | Keys | Thermostat |
|-------|------|------------|
| `langevin` | `temperature`, `damp` (1/gamma) | `LangevinThermostat` |
| `nvt` | `temperature`, `damp` (tau) | `NoseHooverChainThermostat` |
| `temp/berendsen` | `temperature`, `damp` | `BerendsenThermostat` |
| `temp/csvr` | `temperature`, `damp` | `CSVRThermostat` |
| `temp/csvr/regional` | `temperature`, `damp`, `region` (length) | `RegionalCSVRThermostat` |
| `andersen` | `temperature`, `nu` (1/time; not a LAMMPS fix style) | `AndersenThermostat` |

Other fixes:

- `freeze` (`group`) fixes the group's atoms (zero velocity, not integrated), as LAMMPS `fix setforce 0 0 0`; it refuses rigid-body members.
- `electrode/conp` (`left`, `right` group names, `planeLeft`, `planeRight`, and `potential = 0`, `mode = 'potential'`, `charge = 0`, `sites = 'surface'`, `every = 1`, `selfRadius = 1`, `invertEvery = 0`, `temperature = 300`, `thermoTau = 100`, as `ConstantPotential`) makes the two groups constant-potential electrodes, as LAMMPS `fix electrode/conp`: it solves with the pair style's Coulomb kernel (a pair style with Coulomb is required) and, when present, the `kspace` solver and the `efield` fix (with `kspace` the `efield` fix is required, since it sets the drop across the periodic x boundary), runs before every other force, and its groups count as charged for the pair force's lists even when neutral at build.
- `efield` (`field`, energy per length and charge: kcal/(mol Å e) in real) applies a uniform field along +x to every charge, as LAMMPS `fix efield`; with a box periodic in x it holds a potential drop `field * width` across the cell, and `sim.energy()` takes each charge's x unwrapped by its image flags.

### Integrator, groups and constraints

- `integrator`: `'baoab'` (default) or `'verlet'` (NVE, no thermostat slot).
- `groups`: `{ name: [atom indices] }`, for thermostats' `group`.
- `constraints`: `[{ style: 'shake', bonds: [type, ...], tolerance?, maxIter? }]`; the bonds of those types are held at `r0` (SHAKE and RATTLE) and their bond force is dropped. `[{ style: 'recenter', group }]` holds the group's centre of mass where it is after the first drift and removes its mean velocity (`GroupRecenter`).
- `rigid`: `{ templates: { name: [{ species, dx, dy }] }, molecules: [{ template, x, y, theta }] }`; each molecule is a rigid body, appended after the atoms, with offsets taken about the template's centre of mass and its intramolecular pairs excluded.

### Long-range Coulomb and limits

- `kspace`: `{ style: 'ewald' | 'pppm', accuracy = 1e-5, order?, mesh? }`, as LAMMPS `kspace_style`: the reciprocal part of the Coulomb sum (`EwaldForce` or `PPPMForce`) for a `coul/long` pair style, which it requires, in a `'p p'` box.
- `dielectric`: the relative permittivity, default 1, as LAMMPS `dielectric`: every Coulomb interaction (the pair style's kernel, so also `kspace` and `electrode/conp`) is divided by it; `efield` is not. It stands in for a solvent left out of the model, such as water (about 78) around bare ions; with explicit water keep it at 1, since the water already screens.
- `limit`: `{ speed, omega }`, safety caps on every atom's and body's speed (`sim.maxSpeed`) and every rigid body's angular speed (`maxOmega`, rad per time unit); a capped step counts in `sim.stats`. Both default to no cap.

### Velocities, properties and energy

- `velocity` draws Maxwell-Boltzmann velocities, zeroes the total momentum and rescales so `sim.temperature()` equals the target.
- `properties`: per-atom values, as LAMMPS `fix property/atom`: `{ spin: { type: 'int', value: 1 } }` makes `sim.store.properties.spin` (`type` `'float'` or `'int'`, default `'float'`; `value` default 0, unitless), and explicit atoms may set it (`{ species: 'A', x, y, spin: -1 }`). See [Per-atom properties](#per-atom-properties).
- `sim.energy()` returns `{ kinetic, potential, total, heat, work, conserved, epoch }` in kcal/mol, the potential summed over the enabled forces that have one; `sim.kineticEnergy()` stays in the internal amu Å²/fs².

### Differences from LAMMPS

Every pair style is shifted so the energy is zero at the cutoff (LAMMPS `pair_modify shift yes`), so `energy().potential` differs from an unshifted LAMMPS `pe` by a constant; `morse` mixes (LAMMPS gives no rule); `wca` is jiggle's name for `lj/cut` at `2^(1/6) sigma`; a non-periodic side (`f`) reflects atoms, like `fix wall/reflect`, instead of losing them; a pair cutoff plus the neighbor skin must stay under half of every periodic box length.

## Bonds and angles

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

## Adding styles

Pair, fix, bond and angle styles are looked up by name in registries, and the built-ins are registered the same way, so a style of your own is used exactly like them.

- `registerPairStyle(name, { keys, species, coulomb, longRange, make })` declares the pair command's keys and the per-species coefficients with their dimensions (`'length'`, `'energy'`, ... as in `createUnits`, or `null`), and whether the style handles charges (`coulomb`) or is the real-space part of a `kspace` sum (`longRange`). `createSystem` rejects keys and coefficients the style does not declare, converts them from the input's units style, and calls `make(params, { sim, species, pairs, neighbor, checkCutoff, frozen, charged, molecules, weights, bonded, coupling })` with everything in internal real units (`params` is the pair input without `style`, `pairs` the cross terms keyed `'A-B'`, `coupling` the Coulomb constant over `dielectric` for its kernel, `checkCutoff(name, rc)` throws when `rc` plus the skin reaches half a periodic length). `make` validates the values and returns a force or an array of forces.
- `registerFixStyle(name, { keys, topology, make })` works the same way, with `make(params, { sim, rng, style, frozen })` returning a force, a thermostat, or `null` when the fix only changes the system; `topology: true` applies it before the pair style (as `freeze`), and `frozen` marks the atoms `freeze` fixed.
- `registerBondStyle(name, { keys, coeffs, make })` and `registerAngleStyle` declare the per-type coefficients and get `make(params, { sim, types, bonds })` (or `angles`), each entry `{ type, i, j[, k], ...coefficients }`.
- Dimensions may be expressions such as `'energy/length^2'`.
- Registering a name twice throws unless the third argument is `{ replace: true }`.
- A pair force that should honour `special` defines `setSpecial(special, { lj, coul })`; `createSystem` throws if bonds make it needed and the force lacks it.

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

## Per-atom properties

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
