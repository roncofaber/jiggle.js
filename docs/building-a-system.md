# Building a system

[README](../README.md) · [Installation](install.md) · [Scenes](scenes.md) · Building a system · [Reactions](reactions.md) · [Lattice Monte Carlo](lattice.md) · [Reference](reference.md) · [Units](units.md)

`createSystem` reads like a LAMMPS input and returns a `Simulation`. Unknown keys throw and name the accepted ones. `units` sets the style of every dimensioned value: `real` (default), `metal` or `lj` (see [Units and constants](units.md)). The comments below are for `real`.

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

A binary mixture with an explicit Ar-Kr cross term in place of Lorentz-Berthelot, run with a Nosé-Hoover chain:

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

A system from `createSystem` is an ordinary `Simulation`. Draw it with `CanvasRenderer`, which takes a look: which atoms to draw, and how (see [Renderers](reference.md#renderers)). Pace it with `SimulationClock`, which runs the same simulated time per real second at any refresh rate as long as `maxStepsPerFrame` covers a frame's worth of steps. Its default of 5 is enough only for 300 steps per second at 60 Hz.

```js
import { createSystem, CanvasRenderer, SimulationClock } from 'jiggle.js';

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

`mount` does this for the built-in scenes, in a worker, and handles resizing and the mouse (see [Scenes](scenes.md)).

## Input keys

| Key | What it sets |
|-----|--------------|
| `units` | `real` (default), `metal` or `lj`, for every dimensioned value in the input |
| `box` | required: `{ width, height }` |
| `boundary` | `'p p'` (default), `'f p'` or `'f f'`, x then y; non-periodic sides reflect |
| `timestep` | the step in time units; default 1 fs (in `lj`, about 0.02 τ, so give one) |
| `forceField` | required: species, cross terms (`pairs`) and bonded types (`bonds`, `angles`, `trigonals`) |
| `atoms` | required: counts per species on a jittered grid, or an explicit array (`[]` when `rigid` gives every molecule) |
| `pair` | required: the pair style, or `null` for none |
| `neighbor` | `{ skin }` |
| `velocity` | `{ temperature, seed }`: initial velocities |
| `fixes` | thermostats, freezing, fields, electrodes, restraints and velocity limits |
| `integrator` | `'baoab'` (default) or `'verlet'` |
| `groups` | named atom index lists |
| `constraints` | SHAKE bonds and recentred groups |
| `rigid` | rigid molecules |
| `kspace` | the reciprocal part of a long-range Coulomb sum |
| `dielectric` | relative permittivity dividing every Coulomb interaction |
| `limit` | speed and spin caps |
| `properties` | per-atom values |
| `bond`, `angle`, `trigonal`, `bonds`, `angles`, `trigonals`, `special` | bonded terms, see [Bonds and angles](#bonds-and-angles) |
| `seed` | the seed of every random number the build draws |

### Species and atoms

- A species takes `mass`, `q` and the per-species coefficients of the pair style. `forceField.pairs` entries take the same coefficients. With `pair: null` a species takes only `mass` and `q`.
- An explicit atom may set `q`, which overrides the species charge for that atom as a LAMMPS data file does, and integer image flags `ix`, `iy` (`store.imageX`, `store.imageY`).

### Pair styles

| Style | Keys | Coefficients | Energy, shifted to 0 at the cutoff | Mixing |
|-------|------|--------------|------------------------------------|--------|
| `lj/cut` | `cutoff` | `epsilon`, `sigma` | `4 epsilon [(sigma/r)^12 - (sigma/r)^6]` | Lorentz-Berthelot |
| `lj/cut/coul/dsf` | `cutoff`, `coulCutoff`, `alpha` | `epsilon`, `sigma` | as `lj/cut`, plus damped shifted force Coulomb | Lorentz-Berthelot |
| `lj/sf/coul/dsf` | `cutoff`, `coulCutoff`, `alpha`, `shellEvery`, `clamp` | `epsilon`, `sigma` | LJ with its force over r shifted to zero at the cutoff, plus damped shifted force Coulomb (see below) | Lorentz-Berthelot |
| `lj/sf/coul/long` | `cutoff`, `coulCutoff`, `shellEvery`, `clamp` | `epsilon`, `sigma` | as `lj/sf/coul/dsf` with the real-space part of an Ewald sum (`EwaldKernel`); needs `kspace` | Lorentz-Berthelot |
| `buck` | `cutoff` | `A`, `rho`, `C` | `A exp(-r/rho) - C/r^6` | none: give every unlike pair in `pairs` |
| `yukawa` | `kappa`, `cutoff` | `A` (energy x length) | `A exp(-kappa r)/r` | geometric |
| `soft` | `cutoff` | `A` | `A [1 + cos(pi r/rc)]` (already 0 at rc) | geometric |
| `wca` | none | `epsilon`, `sigma` | `lj/cut` cut at `2^(1/6) sigma`: purely repulsive | Lorentz-Berthelot |
| `morse` | `cutoff` | `D0`, `alpha`, `r0` | `D0 [exp(-2 alpha (r - r0)) - 2 exp(-alpha (r - r0))]` | geometric `D0`, `alpha`; arithmetic `r0` |

The `lj/sf/coul/*` styles run on one `PackedPairForce`, the water slab's:

- Force and energy both vanish at the cutoff. This differs from LAMMPS `lj/smooth/linear`, which shifts the force itself, so energies differ by a few percent inside the cutoff.
- A species with neither `epsilon` nor `sigma` has no LJ site.
- They need a boundary periodic in y and special weights of 0 or 1. A fractional weight throws, with or without bonds.
- Pairs within a rigid body (LJ and Coulomb) and bonded pairs whose weights are 0 are left out. Pairs between two frozen atoms are skipped.
- Below `clamp`, half the smallest sigma by default, the LJ force is held constant.
- They follow [topology edits](#changing-the-topology) and atoms added or removed after the build.

### Fixes

Thermostats. Each also takes `group`, a name from `groups`, and `every`, to act every n-th step:

| Style | Keys | Thermostat |
|-------|------|------------|
| `langevin` | `temperature`, `damp` (1/gamma) | `LangevinThermostat` |
| `nvt` | `temperature`, `damp` (tau) | `NoseHooverChainThermostat` |
| `temp/berendsen` | `temperature`, `damp` | `BerendsenThermostat` |
| `temp/csvr` | `temperature`, `damp` | `CSVRThermostat` |
| `temp/csvr/regional` | `temperature`, `damp`, `region` (length) | `RegionalCSVRThermostat` |
| `andersen` | `temperature`, `nu` (1/time; not a LAMMPS fix style) | `AndersenThermostat` |

Other fixes:

| Style | Keys | LAMMPS | Effect |
|-------|------|--------|--------|
| `freeze` | `group` | `fix setforce 0 0 0` | Fixes the group's atoms: zero velocity, not integrated. Refuses rigid-body members |
| `electrode/conp` | see below | `fix electrode/conp` | Makes two groups constant-potential electrodes |
| `nve/limit` | `group`, `xmax` (length) | `fix nve/limit` | Caps the speed of the group's free atoms at `xmax / dt` ([`VelocityLimit`](reactions.md#stabilization-and-velocitylimit)) |
| `restrain` | `entries` | `fix spring tether`, `fix restrain bond` | Adds a [`RestraintForce`](reference.md#restraintforce) |
| `efield` | `field` | `fix efield` | Applies a uniform field along +x to every charge |

- `electrode/conp` takes the group names `left` and `right`, `planeLeft`, `planeRight`, and `potential = 0`, `mode = 'potential'`, `charge = 0`, `sites = 'surface'`, `every = 1`, `selfRadius = 1` or `eta`, `invertEvery = 0`, `temperature = 300`, `thermoTau = 100`, as `ConstantPotential` does. It solves with the pair style's Coulomb kernel, so the pair style must have Coulomb, and with the `kspace` solver and the `efield` fix when they are present. With `kspace` it needs either the `efield` fix, which sets the drop across the periodic x boundary, or `kspace.slab` with a vacuum gap there, which makes the electrodes two conductors. It runs before every other force, and its groups count as charged for the pair force's lists even when neutral at build.
- `nve/limit` acts once a step between the drifts, so the kinetic energy it removes is tallied exactly as heat. The displacement per step is `xmax` to within about `dt² |F| / m`.
- `restrain` entries are tethers `{ atom, point: { x, y }, k, r0 = 0, w = 1 }` and distance restraints `{ atoms: [i, j], k, r0, w = 1 }`, with `k` in energy/length² and `r0` and the point in length.
- `efield` takes `field` in energy per length and charge, kcal/(mol Å e) in real. With a box periodic in x it holds a potential drop `field * width` across the cell, and `sim.energy()` takes each charge's x unwrapped by its image flags.

### Integrator, groups and constraints

- `integrator`: `'baoab'` (default) or `'verlet'`, which is NVE with no thermostat slot.
- `groups`: `{ name: [atom indices] }`, for the thermostats' `group`.
- `constraints`, SHAKE: `[{ style: 'shake', bonds: [type, ...], tolerance?, maxIter? }]` holds the bonds of those types at `r0` with SHAKE and RATTLE and drops their bond force. Entries whose bonds share atoms are iterated together until every length is within its tolerance.
- `constraints`, recentring: `[{ style: 'recenter', group }]` holds the group's centre of mass where it is after the first drift and removes its mean velocity (`GroupRecenter`).
- `rigid`: `{ templates: { name: [{ species, dx, dy }] }, molecules: [{ template, x, y, theta }] }`. Each molecule is a rigid body appended after the atoms. Offsets are taken about the template's centre of mass, and intramolecular pairs are excluded.

### Long-range Coulomb and limits

- `kspace` (LAMMPS `kspace_style`): `{ style: 'ewald' | 'pppm', accuracy = 1e-5, order?, mesh?, slab = false }`. It is the reciprocal part of the Coulomb sum (`EwaldForce` or `PPPMForce`) and needs a `coul/long` pair style and a `'p p'` box. `slab: true` adds a `SlabCorrection`, which removes the periodic images along x of a system with a vacuum gap at the x boundary.
- `dielectric` (LAMMPS `dielectric`): the relative permittivity, default 1. Every Coulomb interaction is divided by it, through the pair style's kernel, so `kspace` and `electrode/conp` too; `efield` is not. It stands in for a solvent left out of the model, such as water (about 78) around bare ions. With explicit water keep it at 1, since the water already screens.
- `limit`: `{ speed, omega }`, safety caps on every atom's and body's speed (`sim.maxSpeed`) and every rigid body's angular speed (`maxOmega`, rad per time unit). A capped step counts in `sim.stats`. Both default to no cap.

### Velocities, properties and energy

- `velocity` draws Maxwell-Boltzmann velocities, zeroes the total momentum and rescales so `sim.temperature()` equals the target.
- `properties` (LAMMPS `fix property/atom`): per-atom values. `{ spin: { type: 'int', value: 1 } }` makes `sim.store.properties.spin`. `type` is `'float'` (default) or `'int'`, and `value` defaults to 0, unitless. Explicit atoms may set it: `{ species: 'A', x, y, spin: -1 }`. See [Per-atom properties](#per-atom-properties).
- `sim.energy()` returns `{ kinetic, potential, total, heat, work, conserved, epoch }` in kcal/mol, with the potential summed over the enabled forces that have one. `sim.kineticEnergy()` stays in the internal amu Å²/fs².

### Differences from LAMMPS

- Every pair style is shifted so the energy is zero at the cutoff (LAMMPS `pair_modify shift yes`), so `energy().potential` differs from an unshifted LAMMPS `pe` by a constant.
- `morse` mixes; LAMMPS gives no rule.
- `wca` is jiggle's name for `lj/cut` at `2^(1/6) sigma`.
- A non-periodic side (`f`) reflects atoms, like `fix wall/reflect`, instead of losing them.
- A pair cutoff plus the neighbor skin must stay under half of every periodic box length.

## Bonds and angles

Bonded terms follow a LAMMPS data file: a style per kind, coefficients per type in `forceField.bonds`, `forceField.angles` and `forceField.trigonals`, and lists of `[type, atoms...]` with indices into an explicit `atoms` array.

- Pairs one, two and three bonds apart (1-2, 1-3, 1-4) are weighted by `special: { lj, coul }`, as LAMMPS `special_bonds`. The default `[0, 0, 0]` leaves them out of the pair forces.
- As in LAMMPS, the Lennard-Jones-like terms are multiplied by their weight. A Coulomb weight `w` gives the damped term less `(1 - w)` times the bare Coulomb `qq/r`. A pair is left out entirely only when both of its weights are 0.
- Bonded forces use the minimum image.
- Removing a bonded atom removes its terms and renumbers the atom that takes its slot.
- A term given twice is refused: a bond in either order, an angle with its ends swapped, a trigonal with its ligands in any order.
- Bonds and angles can change during a run (see [Changing the topology](#changing-the-topology)).

| Kind | Style | Coefficients | Energy |
|------|-------|--------------|--------|
| `bond` | `harmonic` | `K` (energy/length²), `r0` | `K (r - r0)^2` (LAMMPS's, without 1/2) |
| `bond` | `fene` | `K`, `R0`, `epsilon`, `sigma` | `-K R0^2/2 ln(1 - (r/R0)^2)` plus WCA below `2^(1/6) sigma` |
| `angle` | `harmonic` | `K` (energy), `theta0` (degrees) | `K (theta - theta0)^2`, the vertex the middle atom |
| `trigonal` | `cosine` | `K` (energy per rad²) | `K \|u1 + u2 + u3\|^2`, the `u` the unit vectors from the centre to its three ligands; `[type, centre, l1, l2, l3]` |

A `trigonal` term holds three ligands 120° apart around a centre in the plane, like the hydrogens of a planar hydronium.

- Its energy `K |u1 + u2 + u3|^2` equals `2K` times the sum over the three ligand pairs of `(cos theta + 1/2)`. It is smooth everywhere except with a ligand on the centre.
- Its only minimum is the three ligands at 120° gaps, where the sum of the `u` is 0. To second order the energy there is `K/2` times the sum of `(gap - 120°)^2` in radians, so `K` has the units of an angle's. Its other stationary points are collinear arrangements.
- Three harmonic angles cannot all hold in the plane and leave a minimum with every ligand on one side. This term has none.
- It adds no special pairs, since the ligands are bonded to the centre already.

Kremer-Grest bead-spring chains in reduced units. `fene` already holds the bonded pair's WCA repulsion, so the 1-2 pairs are left out of `wca`:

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

## Changing the topology

`sim.topology` is a `Topology`, always present and empty for a system without bonds. It owns the bond, angle and trigonal tables, their types, the species, the special-pair levels and the rigid membership. The bonded forces, the pair forces, SHAKE and the thermostats' degrees of freedom read it, so an edit reaches them at the next step with nothing to rebuild. `createSystem` fills it from its input.

Commands, with atoms as store indices at the time of the call and values in the units style:

| Command | Effect |
|---------|--------|
| `addBond(type, i, j)`, `addAngle(type, i, j, k)` | Add a term of a defined type; `j` is the angle's vertex |
| `removeBond(i, j)`, `removeAngle(i, j, k)` | Remove the term (every bond between `i` and `j`); throws if there is none |
| `addTerm(kind, atoms, type)`, `removeTerm(kind, atoms)` | The general form, for any kind (`'bond'`, `'angle'`, `'trigonal'`), atoms in the kind's order: `addTerm('trigonal', [centre, l1, l2, l3], type)`; a trigonal is the same term with its ligands in any order |
| `defineBondType(name, coeffs)`, `defineAngleType(name, coeffs)`, `defineTrigonalType(name, coeffs)` | A new type, with the coefficients of the style, checked as in `forceField` |
| `defineSpecies(name, { mass, q, ...pairCoefficients })` | A species `setSpecies` can name; in a `createSystem` system it pairs as if it had been in `forceField` (see below) |
| `setSpecies(i, name, { keepCharge = false })` | The atom takes the species' mass, charge (its charge stays with `keepCharge`) and drawn radius (half its sigma, or 1 Å, as `createSystem`) |
| `setCharge(i, q)` | An atom's charge; a nonzero charge under a pair style without Coulomb throws |
| `setPosition(i, x, y)` | Moves an atom, folded by the boundary as a step folds it, with the image counters of the shortest displacement; refused for rigid members, kinematic atoms and electrode atoms |
| `setVelocity(i, vx, vy)` | An atom's velocity; refused for rigid members and fixed atoms; the energy commit counts the kinetic energy it changes |
| `dissolve(set, b)` | Body `b` of a `RigidBodySet` becomes free atoms with the velocities they had in the body |
| `adopt(set, members, pose?)` | Free atoms, in template order, become a new body of `set`; without `pose` the one fitted to their positions and velocities (`set.fit(sim, members)`) |

Queries:

| Query | Returns |
|-------|---------|
| `partners(i, out?)` | The atoms bonded to `i`; with `out`, written into that array, emptied first |
| `bondCount(i)` | The number of bonds of `i` |
| `has(kind, ...atoms)` | Whether that `'bond'`, `'angle'` or `'trigonal'` term exists; throws on another kind or a wrong number of atoms |
| `terms(kind, i)` | `[{ type, atoms }]` for the terms of `i` |
| `level(i, j)` | The special level of a pair, read without compiling `special()`, so cheap between edits |
| `speciesOf(i)` | The definition of atom `i`'s species |
| `rigidAtoms` | The number of atoms in bodies |
| `typeNames(kind)`, `typeIndex(kind, name)` | Types in the order `table.type` stores them |
| `coefficientNames(kind)`, `coefficients(kind)` | The columns, and the type rows in internal units |
| `indexOf(id)` | The index of the atom with that `store.id`, or -1 |
| `special()` | The compiled `SpecialPairs`; `null` with no bonds and no bodies |
| `weights` | `{ lj, coul }`, the `special` input, three weights each |

- `partners`, `bondCount` and `has` allocate nothing, for scans over many candidates.
- Ids are assigned when an atom is added and follow it through removals.
- Assigning a new `{ lj, coul }` to `weights` checks and freezes it, advances `specialVersion` and starts a new `epoch`, as LAMMPS allows `special_bonds` only between runs. It is refused while a transaction is open, and `lj/sf/coul/*` refuses weights other than 0 and 1 at its next evaluation.

`version`, `specialVersion` and `speciesVersion` count the changes; a force that caches should watch them. Every command marks what it changes at once, so `sim.energy()` inside a transaction is that of the edited state.

- `specialVersion` advances when special levels change.
- `speciesVersion` advances on `defineSpecies`, `setSpecies` and `setCharge`.
- `version` advances once per committed or rolled-back transaction.
- `sim.topologyVersion` advances at once on every command and rollback, so a renderer redraws an atom whose species changed without a step.
- The term weights and pair blends (`setWeight`, `setBlend`, `clearBlend`; see [the reference](reference.md#topology-and-termtable)) change no topology and advance nothing.

`setPosition` details:

- Along a periodic axis the image counters take the shortest displacement from the atom's old position. A hop across the seam, to 0.3 or 40.3 from 39.8 in a 40 Å box, moves the unwrapped position by 0.5 Å either way.
- An energy transaction projects constraints at `dU()` and `commit()`, holding the atoms `setPosition` put where they were put, so SHAKE moves their partners. A placed atom that a constraint joins to another placed atom or to a fixed one takes its mass-weighted share.
- The velocities are then projected from where they were, with every atom taking its mass-weighted share.
- An atom the projection moves out of the box is folded along the periodic axes only and keeps its velocity. Past a wall it stays out until the next step's wall reflects it.
- A position edit makes the `lj/sf/coul/*` lists rebuild, and a rollback gives back the lists from before `begin()`. A rollback also gives back a generic `PairForce` Verlet list (`skin > 0`) that a force evaluation inside the transaction (`sim.computeForces()`) rebuilt.

A command outside a transaction is a transaction of one. `begin()` groups commands. They apply in order and validate one at a time, so `removeBond` then `addBond` on one pair works and the reverse throws. A throwing command leaves the transaction as it was.

| Call | Effect |
|------|--------|
| `tx.commit()` | Closes the transaction; returns `undefined`, or `{ dU }` with `energy` |
| `tx.rollback()` | Undoes every command in reverse, so the topology and the store are as before `begin()` |
| `topology.edit(fn, options)` | Runs `fn(tx)` and commits, returning what `commit` returns; rolls back and rethrows if `fn` throws |
| `begin({ energy: true })` | Takes the potential energy before the first command, so `tx.dU()` can report the change |
| `begin({ work: true })` | For a caller that measures the energy change of its edits itself |

`commit` and `rollback` take no arguments.

Rollback:

- It restores the store fields the commands changed: species, mass, charge, positions and velocities of body members, and membership.
- A `ConstantPotential` the transaction solved again gets back its whole state, its schedule and the `'thermo'` random stream included. The forces of the state before `begin()` stand.
- The neighbour lists of the state before `begin()` stand too. `lj/sf/coul/*` keeps them aside when an edit inside the transaction makes it rebuild, and a generic `PairForce` Verlet list is given back as well. The steps after a rollback are bit for bit those of a simulation that never began the transaction.

Energy transactions, `begin({ energy: true })` or `edit(fn, { energy: true })`:

- `tx.dU()` returns the change of the potential energy so far, in the units style, and leaves the transaction open. It throws without `{ energy: true }`.
- With a `ConstantPotential`, its charges are solved before the first command and at each `dU()` and `commit()`. `dU` is then the change of the energy it conserves, so a Metropolis test at constant potential is right.
- Constraints the edit added, such as a new bond of a shaken type, act at once, in `dU()` and in `commit()`. A commit that cannot satisfy them rolls back and throws.
- `rollback()` after `dU()` restores the atoms the constraints moved and the electrode charges, so the state is bit for bit the one before `begin()`.

Work transactions, `begin({ work: true })`, are what a [Switch](reference.md#switch) uses. The caller books its energy change with `tx.book(dU)`, and the commit adds the booked sum to the ledger without evaluating the potential. They take only weight, blend and force edits: `setWeight`, `setBlend`, `clearBlend` and `RestraintForce.set` (see [the reference](reference.md#topology-and-termtable)).

The ledger:

- The energy an edit adds goes to `sim.ledger.topology`, which `conserved` subtracts, so `conserved` stays flat across a commit with `energy`.
- Without `energy`, the commit starts a new `epoch`, as other discrete changes do, from the Nosé-Hoover reservoirs at the new degrees of freedom.
- A ledger term is also taken for the kinetic energy a mass change moves, and for the jump of a Nosé-Hoover chain's reservoir when the edit changes the degrees of freedom: a shaken bond added or removed, `dissolve`, `adopt`.

Adding or removing atoms inside a transaction throws. `sim.removeParticle(i)` is a transaction of its own and cannot be rolled back. It removes the atom's bonded terms, moves the last atom into slot `i`, and renumbers that atom's terms, special rows and id. A member of a rigid body cannot be removed; dissolve the body first.

The next example moves a proton from one flexible water to another and reads the energy it costs. The two waters are atoms 0 to 2 and 3 to 5, oxygen first. The oxygens are 2.5 Å apart, and proton 1 sits on the axis between them, 1.1 Å from oxygen 0 and 1.4 Å from oxygen 3, as in a Zundel-like O-H...O. The edit moves the proton to oxygen 3, so the first water becomes hydroxide and the second hydronium, and sets their charges to match. It drops the donor's H-O-H angle, adds the acceptor's two, and moves no atom:

```js
import { createSystem } from 'jiggle.js';

const sim = createSystem({
    box: { width: 30, height: 30 },
    timestep: 0.5,
    forceField: {
        O: { mass: 15.999, q: -0.834, epsilon: 0.152, sigma: 3.151 },
        H: { mass: 1.008, q: 0.417, epsilon: 0, sigma: 1 },
        bonds: { OH: { K: 450, r0: 0.9572 } },
        angles: { HOH: { K: 55, theta0: 104.52 } },
    },
    atoms: [
        { species: 'O', x: 10, y: 10 },                      // 0, donor oxygen
        { species: 'H', x: 11.1, y: 10 },                    // 1, the proton
        { species: 'H', x: 9.76, y: 10.93 },                 // 2
        { species: 'O', x: 12.5, y: 10 },                    // 3, acceptor oxygen
        { species: 'H', x: 12.98, y: 9.17 },                 // 4
        { species: 'H', x: 12.98, y: 10.83 },                // 5
    ],
    pair: { style: 'lj/cut/coul/dsf', cutoff: 10, coulCutoff: 10, alpha: 0.25 },
    bond: { style: 'harmonic' }, bonds: [['OH', 0, 1], ['OH', 0, 2], ['OH', 3, 4], ['OH', 3, 5]],
    angle: { style: 'harmonic' }, angles: [['HOH', 1, 0, 2], ['HOH', 4, 3, 5]],
    velocity: { temperature: 300, seed: 1 },
});

const { dU } = sim.topology.edit(tx => {
    tx.removeBond(0, 1);
    tx.removeAngle(1, 0, 2);
    tx.addBond('OH', 3, 1);
    tx.addAngle('HOH', 1, 3, 4);
    tx.addAngle('HOH', 1, 3, 5);
    tx.setCharge(0, -1.417);        // hydroxide: -1.417 + 0.417 = -1
    tx.setCharge(3, -0.251);        // hydronium: -0.251 + 3 * 0.417 = +1
}, { energy: true });
console.log(`dU = ${dU.toFixed(1)} kcal/mol`);
```

`dU` depends on the geometry the transfer starts from. With the proton far from oxygen 3, the new O-H bond would start stretched and `dU` would be mostly its strain. A reaction rule accepts or rejects the move on `dU`. A `Reaction` does this every few steps, moving the proton to the acceptor with `setPosition`, as in [the proton-hopping example](reactions.md#worked-example-proton-hopping).

A Monte Carlo reaction step makes the move, reads `dU` with the transaction open, and keeps or undoes it on a Metropolis test. Moving the proton back:

```js
// continues
const kT = 0.0019872067 * 300;                      // kcal/mol at 300 K
const tx = sim.topology.begin({ energy: true });
tx.removeAngle(1, 3, 4);
tx.removeAngle(1, 3, 5);
tx.removeBond(3, 1);
tx.addBond('OH', 0, 1);
tx.addAngle('HOH', 1, 0, 2);
tx.setCharge(0, -0.834);
tx.setCharge(3, -0.834);
if (sim.rng.random() < Math.exp(-tx.dU() / kT)) tx.commit();
else tx.rollback();                                 // the state before begin(), bit for bit
```

### Species defined during a run

In a system built by `createSystem`, `defineSpecies` makes the pair style's forces again for the whole species table, the new species included, and the forces take the new type tables. The result is the system a fresh build with the species in `forceField` gives.

- The new species is checked as `forceField` is. `lj/cut` and `lj/cut/coul/dsf` need its `epsilon` and `sigma`; `lj/sf/coul/dsf` takes it without them as a site with no Lennard-Jones; a charge needs a style with Coulomb.
- It is mixed with the others by the style's rule. Cross terms for a new species cannot be given, so a style without a mixing rule (`buck`) refuses one.
- A species the style cannot take throws, and the table is left as it was.
- A species defined during a run keeps the build's default `clamp` of `lj/sf/coul/*`, half the smallest sigma at build, so a species that is defined but unused changes nothing. A fresh build with a smaller-sigma species would pick a smaller default; pass `clamp` explicitly to match one exactly.
- In a hand-built system `defineSpecies` sets mass and charge, and hand-built pair forces keep their own tables.

### Rigid bodies

`dissolve` and `adopt` need the `RigidBodySet` to be registered with the simulation (`sim.addRigidBodies(set)`). `createSystem` registers only the sets that have bodies, so a template with no molecules cannot adopt until you add a set yourself.

A body carries exactly its members' momentum and energy only when its mass and inertia are the template's sums, so the commands refuse:

- a set built with `mass` or `inertia` overrides that differ from the template's sums;
- members whose masses differ from the template's, and `setSpecies` on a member that would change its mass (dissolve the body first);
- `adopt` of a fixed atom, an atom already in a body or another set, an atom of the wrong species, or atoms bonded to each other (remove those bonds first), and `addBond` or `addAngle` among the members of one body.

- Members of a body that `createSystem` built or `adopt` made are level 4 in the special levels. Like the intramolecular pairs of a rigid molecule, they are left out of the pair forces, Lennard-Jones and Coulomb.
- A body added with `set.add` to a set you built yourself has no level 4 pairs, so its members' pairs stay in the pair forces. They cancel in the body's force and torque, so only the energy differs by a constant. `adopt` into such a set makes the new body level 4 all the same.
- `RigidBodySet.remove(b)` swap-removes a body and frees its members. Use `topology.dissolve` instead, because `remove` leaves the level 4 rows behind.
- `RigidBodySet.fit(sim, atoms)` returns the pose that best fits free atoms to the template.

## Adding styles

Pair, fix, bond, angle and trigonal styles are looked up by name in registries. The built-ins are registered the same way, so a style of your own is used exactly like them. Dimensions may be expressions such as `'energy/length^2'`. Registering a name twice throws unless the third argument is `{ replace: true }`.

### Registering a pair style

`registerPairStyle(name, { keys, species, coulomb, longRange, make })` declares:

- `keys`: the pair command's keys, with their dimensions (`'length'`, `'energy'`, ... as in `createUnits`, or `null`);
- `species`: the per-species coefficients, with their dimensions;
- `coulomb`: whether the style handles charges;
- `longRange`: whether it is the real-space part of a `kspace` sum.

`createSystem` rejects keys and coefficients the style does not declare, converts them from the input's units style, and calls `make(params, context)` with everything in internal real units. `make` validates the values and returns a force or an array of forces.

- `params` is the pair input without `style`.
- `context` is `{ sim, species, pairs, neighbor, checkCutoff, frozen, charged, molecules, weights, bonded, coupling }`. `pairs` holds the cross terms keyed `'A-B'`, and `coupling` is the Coulomb constant over `dielectric`, for the style's kernel. `checkCutoff(name, rc)` throws when `rc` plus the skin reaches half a periodic length.
- `topology.defineSpecies` calls `make` again with the whole species table and hands each new force to the one made at build through `adoptTypes(newForce)`. `PairForce`, `PackedPairForce` and `CoulombPairForce` have it; a style whose forces lack it refuses species defined during a run.
- A pair force that should honour `special` defines `setSpecial(special, { lj, coul })`. If bonds make it needed and the force lacks it, `createSystem` throws, and so do `addBond` (unless every weight is 1) and `adopt` during a run. `setSpecial(sim.topology)` makes the force follow the topology's edits instead of a fixed snapshot.

### Registering a fix style

`registerFixStyle(name, { keys, topology, make })` works the same way. `make(params, { sim, rng, style, frozen })` returns a force, a thermostat, or `null` when the fix only changes the system. `topology: true` applies the fix before the pair style, as `freeze` is applied, and `frozen` marks the atoms `freeze` fixed.

### Registering a bonded style

`registerBondStyle(name, { keys, coeffs, check, make })`, `registerAngleStyle` and `registerTrigonalStyle` declare the per-type coefficients.

- `make(params, { sim, types, bonds, topology, skipTypes })` gets `angles` or `trigonals` in place of `bonds` for those kinds, and no `skipTypes`. Each entry is `{ type, i, j[, k[, l]], ...coefficients }`, with a trigonal's centre at `i`.
- `skipTypes` is the set of bond types a SHAKE constraint holds, which the bond force leaves out.
- Every coefficient must be a finite number. `check(coeffs, where)` throws on a type whose coefficients, in internal units, are out of range, for `forceField` types and `defineBondType`, `defineAngleType` or `defineTrigonalType` alike.

`topology` is `sim.topology`. A bonded force can follow it or keep its own list:

- A force that reads `topology.tables.bond` (or `angle`, `trigonal`) and `topology.coefficients(kind)` on every call follows edits. It says so with `force.topology === topology`.
- Such a force multiplies each term's energy and force by `table.weight[t]` and says so with `force.weighted = true`, as the built-in styles do. `setWeight` refuses a kind whose force does not.
- A subclass of a built-in style that replaces its term loops (`applyTerms`, `potentialEnergy`) is not weighted until it says so itself.
- A force that does not follow the topology is taken to keep the list it was built from (`bonds`). The topology then refuses to add or remove terms of that kind during a run, and the force should refuse to remove a particle.

### Writing a force

A force is any object with `apply(store, sim)`, which adds forces in kcal/(mol Å) to `store.fx` and `store.fy`, and optionally `potentialEnergy(store, sim)` in kcal/mol for `sim.energy()`. A species pair style is easiest as a `PairForce`, which brings mixing, explicit pairs, the Verlet list and special weights. The style supplies its per-pair entry (`null` for a pair that does not interact), `force(entry, r2)` (the force over r) and `energy(entry, r2)`. The LAMMPS `gauss` pair style:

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

A per-atom value that the interaction reads, such as a spin or a fluctuating charge, is a property. `createSystem({ properties })` or `store.addProperty(name, { type, value })` makes a typed array at `store.properties[name]`. It grows with the store, follows swap-remove, and is set from the descriptor of each added atom.

- A `PairForce` built with `indexed: true` gets the atom indices as `force(entry, r2, i, j)` and `energy(entry, r2, i, j)`, so it can read the property. Fetch the array in `apply` and `potentialEnergy` before calling `super`, because growing the store replaces it.
- A fix placed before the pair force can update the values from each atom's surroundings every step; forces run in the order they were added.
- Neither costs anything when unused: indices are passed only to an `indexed` style.

A spin-coupled soft pair, `E = -A s_i s_j [1 + cos(pi r/rc)]`:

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

Forces stay central. If a value is a plain function of the surroundings, neither a dynamical variable nor one that minimises the energy, the forces also need the chain-rule term `dE/dvalue * dvalue/dr`, or the energy is not conserved. A style can accumulate `dE/dvalue` per atom from `i` and `j`.
