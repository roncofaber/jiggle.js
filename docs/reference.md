# Reference

[README](../README.md) · [Installation](install.md) · [Scenes](scenes.md) · [Building a system](building-a-system.md) · [Reactions](reactions.md) · [Lattice Monte Carlo](lattice.md) · Reference · [Units](units.md)

The classes behind `createSystem` and the scenes, for building a simulation by hand or extending one. Everything is exported from the package root.

- [Simulation and ParticleStore](#simulation-and-particlestore)
- [Forces](#forces): [pair](#pair-srcpair), [bond and angle](#bond-and-angle-srcbond-srcangle), [kspace](#kspace-srckspace), [fix](#fix-srcfix), [compute](#compute-srccompute), [effects](#effects-srceffects), [boundary](#boundary-srcboundary)
- [Dynamics](#dynamics): [integrators](#integrators), [integrable sets](#integrable-sets), [thermostats](#thermostats), [constraints](#constraints), [energy ledger](#energy-ledger)
- [Renderers](#renderers)
- [Analysis](#analysis)

## Simulation and ParticleStore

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
| `sim.step()` | Advance one fixed-`dt` tick through `sim.integrator`; see [Dynamics](#dynamics) |
| `sim.relax({ steps = 500, temperature, gamma = 0.1, every = 1, dt = 0.5, maxSpeed = 0.02, maxOmega = 0.1 })` | Damped steps that remove overlaps (see below) |
| `sim.resize(width, height)` | Rescale the box and particle positions |
| `sim.addForce(force)` / `removeForce(force)` | Chainable; `removeForce` refuses the only force that blends species while atoms have blends |
| `sim.addConstraint(constraint)` / `sim.removeConstraint(constraint)` | Chainable; a `Constraint` instance, applied inside the step |
| `sim.addThermostat(t)` / `sim.removeThermostat(t)` | Chainable; `conserved` stays continuous (see below) |
| `sim.addGroup(name, indices)` | Chainable; a named `Group` that thermostats select with `group` |
| `sim.addRigidBodies(set)` / `sim.addSet(set)` / `sim.removeSet(set)` | Chainable; integrable sets besides the default `AtomSet` |
| `sim.setFixed(indices, on = true)` | Fix or free atoms; the default atom set is rebuilt |
| `sim.hooks` | `{ postForce: [], endOfStep: [] }`, functions called with `sim` |
| `sim.addSwitch(sw)` / `removeSwitch(sw)`, `sim.switches` | Chainable; starts or stops a [Switch](#switch); `switches` lists the running ones (see below) |
| `sim.addReaction(reaction)` / `removeReaction(reaction)`, `sim.reactions` | Chainable; runs a [Reaction](reactions.md#reactions) from `endOfStep` every `every` steps until removed; `reactions` lists those added (see below) |
| `sim.addVelocityLimit(limit)` / `removeVelocityLimit(limit)`, `sim.velocityLimits` | Chainable; a [VelocityLimit](reactions.md#stabilization-and-velocitylimit) caps a group's speed at `maxDisplacement / dt`; `velocityLimits` includes those of running stabilizations |
| `sim.query` | The [neighbour query](#neighbour-query), built on first use |
| `sim.staleMarks` | A counter that advances each time the forces are marked stale: an atom, set or force added or removed, or the special weights changed. A rollback keeps a mark made while its transaction was open. A cache of force state can watch it |
| `sim.addParticle(desc)` / `removeParticle(index)` | O(1) removal. The atom's bonded terms go with it and the moved atom is renumbered in the topology. A rigid-body member throws; dissolve the body first |
| `sim.topology` | The `Topology`: bonds, angles, trigonals, species, special levels and rigid membership, edited with commands and transactions; see [Changing the topology](building-a-system.md#changing-the-topology) |
| `sim.temperature()` | Instantaneous temperature, `2 KE / (dof kB)`, in the units style (K for real) |
| `sim.degreesOfFreedom(group?)` | Two per free atom and three per planar rigid body, less those the constraints and the total momentum remove (see below) |
| `sim.initVelocities(temperature)` | Chainable Maxwell-Boltzmann velocity initialization in K |
| `sim.kineticEnergy()` | Total kinetic energy in amu Å²/fs², the integrator's internal units |
| `sim.energy()` | `{ kinetic, potential, total, heat, work, conserved, epoch }` in the units style (kcal/mol for real); the potential sums `potentialEnergy(store, sim)` of every enabled force that has one (see [the ledger](#energy-ledger)) |
| `sim.timeFs` | Simulated time in fs, advanced by every step |
| `sim.particleCount` | Live particle count |
| `sim.store` | Structure-of-arrays backing store; `store.addProperty(name, { type, value })` adds a per-atom array at `store.properties[name]` |
| `sim.zeroCOMVelocity` | Off by default. Subtracts the free atoms' centre-of-mass velocity each step, and in a box with no periodic direction their rotation about the centre of mass |
| `sim.dt`, `sim.maxSpeed`, `sim.width`, `sim.height`, `sim.boundary` | The constructor options, as properties |
| `sim.units` | The units style's converter (`style`, `toInternal(dim, v)`, `toUser(dim, v)`, `label(dim)`); the store and `dt` stay in real units |
| `sim.rng` | Random source of `initVelocities` and the `from*` initialisers |

Notes on the members:

- `relax`: a strong Langevin thermostat under BAOAB replaces the thermostats and integrator, with a shorter step and tighter speed and spin caps. All are restored afterwards, also when a step throws, and the clock is unchanged. It starts a new energy epoch. Running Switches do not advance during it. `temperature` defaults to the first enabled thermostat's.
- `removeThermostat` keeps the heat the thermostat exchanged and its reservoir in the ledger. When adding or removing one changes `sim.momentumDof()`, the jump of a Nosé-Hoover chain's reservoir is kept there too.
- A Switch runs from `endOfStep` and leaves `switches` when it completes. One added during a step, from a hook or a reaction's listener, first advances at the next step. `removeSwitch` stops a running Switch where it is: what it set keeps its value, a blend included (`topology.clearBlend` clears it), nothing more is booked, its atoms are free again and `onDone` does not run.
- Removing a reaction ends its stabilizations, also from one of its listeners; the rest of its round then holds no atoms.
- `addSwitch` and `addReaction` are refused while a topology transaction is open.
- A VelocityLimit acts between the drifts, bounds the displacement per step approximately, and keeps the kinetic energy it removes as heat.
- `degreesOfFreedom` removes two for the total momentum when the box is periodic in x and y, every atom is free or in a body, and every thermostat conserves momentum. With `zeroCOMVelocity` it removes two, or three in a box with no periodic direction.

`createRng(seed)` returns a seeded generator (mulberry32) with `random()` in [0, 1) and `gaussian()`. `Simulation`, the thermostats and the scenes take one as `rng` (scenes take `seed`), so a run given a seed never calls `Math.random`.

### Charge and fixed particles

Particle descriptors and `ParticleStore.add` accept `charge` in e (default `0`) and `fixed` (default `false`). Fixed particles do not move and are left out of the temperature and kinetic energy. Charges and fixed flags can be changed directly in the store and take effect on the next step.

```js
const i = sim.store.add({ x: 20, y: 30, charge: -1, fixed: true });
sim.store.fixed[i] = 0;
```

### Particle store fields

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
| `imageX`, `imageY` | Image flags: the box lengths each atom has wrapped through, as in LAMMPS |
| `id` | Stable atom id, assigned when the atom is added and carried through swap-removal; `sim.topology.indexOf(id)` gives the current index |
| `body` | The rigid body an atom belongs to, `-1` for none |
| `kinematic` | `1` for an atom moved by code (`KinematicSite`), never integrated |
| `properties` | Per-atom arrays added with `addProperty` |

### SimulationClock

Decouples simulation speed from the display refresh rate: the simulation advances `stepsPerSecond × dt` per real second on a 60, 120 or 144 Hz screen.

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

## Neighbour query

`sim.query` is built on first use and finds candidates for reactions, with the boundary's minimum image. Lengths are in the units style, angles in degrees. Its cell grid is rebuilt when the simulation has stepped, atoms were added or removed, or a topology edit moved an atom.

| Method | Returns |
|--------|---------|
| `within(i, r)` | `Int32Array` of atoms `j != i` within `r` of atom `i` |
| `pairs(a, b, rmin, rmax)` | flat `Int32Array` `[i0, j0, i1, j1, ...]` with species `a` at `i` and `b` at `j`, distance in `[rmin, rmax]`; `i < j` when `a === b` |
| `distance(i, j)` | minimum-image distance |
| `angle(i, j, k)` | angle at vertex `j`, in degrees |

- `within` and `pairs` return views of a buffer that the next call of either overwrites, so copy what you keep.
- Writing `store.x` or `store.y` directly between steps is not seen until the next step or topology edit.

## Forces

The sources follow LAMMPS's categories: `src/pair`, `src/bond`, `src/angle`, `src/kspace`, `src/fix`, `src/compute` and `src/boundary`, with the non-physical demo forces in `src/effects`. Everything is exported from the package root, the only entry an install exposes. The folders matter only in a checkout (see [Source layout](../CONTRIBUTING.md#source-layout)).

### pair (`src/pair`)

Pair interactions, and the Coulomb kernels `DSFKernel` and `EwaldKernel`.

#### LJForce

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

#### ScreenedCoulomb2DForce

Two-dimensional screened Coulomb interactions between particles with nonzero `charge`: `U = coupling * qi * qj * K0(r / lambda)`, with charges in e, energies in kcal/mol and distances in Å.

- The force has a shifted-force cutoff at `rcMult * lambda`, where force and energy both go smoothly to zero.
- A box periodic in a direction must be at least twice the cutoff long in it, or `apply()` throws.
- Charges changed at runtime are used on the next `apply()`.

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

#### MorseForce

Morse pair potential with the same species and mixing API: `{ De, re, a }` per species, `overrides` for cross terms, `cutoffMult` (default `4`, a multiple of `re`) or `cutoff` (Å), `minDistMult` (default `0.3`, of `re`) and `skin`.

#### PairForce and the other species pair styles

`LJForce` and `MorseForce` are built on `PairForce`. It holds the per-pair table (species coefficients, a mixing rule, `overrides`), the cell list or Verlet list (`skin`) and the special-pair weights (`setSpecial(special, { lj })`). Every force built on it shifts its energy to zero at the cutoff.

| Class | Style |
|-------|-------|
| `BuckinghamForce({ species: { X: { A, rho, C } }, cutoff, overrides })` | `buck`; no mixing rule, so unlike pairs go in `overrides` |
| `YukawaForce({ species: { X: { A } }, kappa, cutoff })` | `yukawa` |
| `SoftForce({ species: { X: { A } }, cutoff })` | `soft` |
| `LJForce` with `cutoffMult: 2 ** (1 / 6)` | `wca` |

#### Coulomb kernels

`DSFKernel` (damped shifted force) and `EwaldKernel` (the real-space part of an Ewald sum, `C erfc(alpha r) / r`) tabulate the energy and the force over r, linear in r². They are the real-space parts of the Coulomb solvers (see [Long-range electrostatics](scenes.md#long-range-electrostatics)).

| Option | Default | Description |
|--------|---------|-------------|
| `cutoff` | `6` | Cutoff in Å |
| `alpha` | `2 / cutoff` (DSF), from `accuracy` (Ewald) | Damping or splitting parameter in 1/Å |
| `accuracy` | `1e-5` | Ewald only: `erfc(alpha * cutoff)`, which sets `alpha` when it is not given |
| `coupling` | `332.0637` | Coulomb constant in kcal Å/(mol e²) |
| `tableSize` | `16384` | Table entries over [0, cutoff²]; the default grows with cutoff² past a cutoff of 20, and a cutoff past 226 needs it given |
| `rMin` | `0.3` | Inner end of the table in Å |

#### Other pair forces

- `CoulombPairForce({ kernel })`: real-space Coulomb pairs for any `Simulation`, with a `DSFKernel` or `EwaldKernel`.
- `PackedPairForce({ kernel, ljCutoff, skin, shellEvery, topology, ljTypes, ljPairs, alwaysCharged, anchored, clamp })`: the water slab's cell-sorted Verlet-list Coulomb and shifted-force Lennard-Jones, behind the `lj/sf/coul/*` styles.
  - `clamp` sets the distance below which the LJ force is held, default r² = 3 Å².
  - `ljTypes` is `{ speciesName: { epsilon, sigma } }`, and `ljPairs` lists `{ types: [nameA, nameB], epsilon, sigma }`.
  - With a `topology` it leaves out pairs within a rigid body (level 4, LJ and Coulomb) and bonded pairs whose weights are 0, and requires weights of 0 or 1. It reads species, charges, exclusions and the atom count at each list build, so topology edits, `setSpecies` and added or removed atoms take effect at the next evaluation.

### bond and angle (`src/bond`, `src/angle`)

The forces of the built-in bond, angle and trigonal styles:

| Class | Terms |
|-------|-------|
| `HarmonicBondForce({ bonds: [{ i, j, K, r0 }] })` | Harmonic bonds |
| `FENEBondForce({ bonds: [{ i, j, K, R0, epsilon, sigma }] })` | FENE bonds |
| `HarmonicAngleForce({ angles: [{ i, j, k, K, theta0 }] })` | Harmonic angles, `theta0` in radians here, `j` the vertex |
| `TrigonalForce({ trigonals: [{ i, j, k, l, K }] })` | Trigonal terms, centre `i`: `E = K \|u1 + u2 + u3\|^2` with `u` the unit vectors from the centre to the ligands, `(K/2) Σ (gap - 2π/3)^2` near its minimum, K per rad² |

`SpecialPairs(count, bonds, rigid?)`, in `src/core`, lists the 1-2, 1-3 and 1-4 pairs of a bond graph for `setSpecial`, along the shortest bond path through every atom. With `rigid`, groups of atom indices, it gives the members of one group level 4 to each other.

- Built by `createSystem`, or with `{ topology, kind, skipTypes }` in place of a list, a bonded force reads `sim.topology`'s table and coefficient rows on every call and so follows edits. `skipTypes`, a `Set` of type names, leaves out the types SHAKE holds. Only a force on a topology survives `sim.removeParticle`.
- Built with an explicit list, a bonded force keeps a private table, and the fields `.i`, `.j`, `.K`, `.r0`, `.bonds` and `.angles` no longer exist.
- A bonded style of your own that sets `weighted = true` must multiply each term's energy and force by `table.weight[t]`. It must implement `applyTerms(store, sim, from, to)`, the forces, which `apply` calls for every term, and `potentialEnergy(store, sim, from, to)`, each taking only the terms in the given range. `termEnergy` and `termForces` read one term that way.
- The built-in styles are weighted only while their own term loops run, so a subclass that replaces `applyTerms` or `potentialEnergy` sets `weighted` itself.
- A Switch reads single terms only from the built-in styles. For another style its work is the whole energy before and after, and its forces are evaluated again.

#### Topology and TermTable

`sim.topology` is a `Topology` (`src/core/Topology.js`), and its bond, angle and trigonal tables are `TermTable`s (`src/core/TermTable.js`). The commands, transactions and queries are in [Changing the topology](building-a-system.md#changing-the-topology); these are the parts a force or fix of your own reads.

| Member | Meaning |
|--------|---------|
| `topology.tables.bond`, `.angle`, `.trigonal` | `TermTable`s |
| `topology.coefficients(kind)` | One `Float64Array` row of coefficients per type, in internal units, in the order of the style's `coeffs` |
| `topology.special()` | The `SpecialPairs` snapshot with `level(i, j)`: 1 to 3 along the bonds (all bond types, shaken ones too, through rigid bodies), 4 within one rigid body, 0 otherwise; `null` with no bonds and no bodies. Recompiled when `specialVersion` or the atom count changes |
| `topology.weights` | `{ lj, coul }`, three weights each for levels 1 to 3 (the `special` input); level 4 is always left out. Assigning a new one checks and freezes it, advances `specialVersion` and starts a new ledger epoch; refused while a transaction is open |
| `topology.version`, `specialVersion`, `speciesVersion` | Counters to watch in a cache: `version` once per committed or rolled-back transaction, `specialVersion` when special levels change, `speciesVersion` on `defineSpecies`, `setSpecies` and `setCharge`; the last two at the command, inside a transaction too |
| `topology.indexOf(id)` | The index of the atom with that `store.id`, -1 if it was removed |
| `topology.defineStyle(kind, spec)` | Sets the bond, angle, trigonal or pair style the types and species are checked against; createSystem does it, and a hand-built system does it before `defineBondType` or `defineSpecies` |
| `topology.species(name)` | The frozen record of a species (`mass`, `q`, pair coefficients, internal units) |
| `topology.setWeight(kind, atoms, w)` | A command: the weight of the term on those atoms (in the kind's order, as `removeTerm`), dimensionless from 0 to 1 (default 1, kept in `table.weight`). Its bonded force multiplies the term's energy and force by it, and skips a term of weight 0. Refused on a shaken bond type and on a style whose force does not weight its terms |
| `topology.setBlend(i, species, w)`, `clearBlend(i)`, `blends()` | Commands for pair blends (see below); `blends()` lists `[{ atom, species, w }]` in atom order |
| `begin({ work: true })`, `tx.book(dU)` | A transaction whose energy change the caller measures (see below) |
| `force.termEnergy(store, sim, t)` | On the bonded styles: the energy of term `t` at weight 1 (kcal/mol, 0 for a skipped type), which is the derivative of the energy in the term's weight. A weight change `dw` at fixed positions changes the energy by `dw` times it. It relies on `potentialEnergy(store, sim, from, to)` summing the terms `from` to `to - 1` only, which a style that sets `weighted` must honour; a Switch uses it on the built-in styles only |
| `force.termForces(store, sim, t, scale)` | On the bonded styles: adds `scale` times the forces of term `t` at weight 1 to `store.fx` and `fy`, through `applyTerms(store, sim, t, t + 1)`; with the weight change as `scale`, the force change of that `setWeight` at fixed positions |
| `topology.inTransaction` | Whether a transaction is open |
| `tx.touched()` | The atoms the transaction's commands so far edited (terms, weights, blends, species, charges, positions, velocities, bodies), in index order, without those a constraint projection moved; a reaction reads them to find the atoms a candidate's edit touches |
| `tx.dU()` | With `{ energy: true }`: the change of the potential energy so far (units style), with the electrode charges solved again and new constraints applied, leaving the transaction open for `commit()` or an exact `rollback()` |
| `force.blendCorrection(store, sim, fx, fy)` | On `PairForce`, `PackedPairForce` and `CoulombPairForce` (which returns 0): the blend correction for the present positions, which `apply` and `potentialEnergy` add after the main kernel. With `fx` and `fy` it adds the forces, otherwise it returns the energy. `PackedPairForce` brings its lists up to date first |
| `force.adoptTypes(from)` | On `PairForce`, `PackedPairForce` and `CoulombPairForce`: takes the type tables of a force the same pair style made for a larger species table; `defineSpecies` calls it. `PackedPairForce` keeps its own `clamp`, the build's default unless given |
| `table.kind`, `arity`, `count`, `version`, `match` | Bond tables have arity 2, angle tables arity 3 with the vertex in the middle, trigonal tables arity 4 with the centre first; `match` is the rule `find` uses, `'reversed'` or `'centre'` (`new TermTable({ kind, arity, match })`) |
| `table.atoms`, `table.type`, `table.weight` | Flat arrays: the atoms of term `t` at `atoms[t * arity ...]`, its type index at `type[t]` and its weight at `weight[t]` (a `Float64Array`, 1 unless `setWeight` changed it); valid below `count` |
| `table.add(type, atoms)`, `removeAt(t)` | Add a term, or swap-remove one (the last term takes index `t`) |
| `table.find(atoms)` | The index of the term on those atoms, or -1. With `'reversed'`, in order or reversed (a bond either way, an angle with its ends swapped); with `'centre'`, the same first atom and the others in any order (a trigonal) |
| `table.termsOf(i)`, `countOf(i)` | A copy of the terms an atom is in, and their number |
| `table.renumber(from, to)`, `removeAtom(i)` | What atom removal uses: atom `from` becomes `to`, and the terms of an atom are removed |

Pair blends are dual-topology alchemical LJ:

- Atom `i` of species A blended to species B with weight `w` (0 to 1) interacts with each partner `j` as `(1 - w) U(A, j) + w U(B, j)`.
- With a blended partner it interacts as the weighted sum over the four pairs of species: `(1 - wi)(1 - wj) U(Ai, Aj) + wi (1 - wj) U(Bi, Aj) + (1 - wi) wj U(Ai, Bj) + wi wj U(Bi, Bj)`.
- U is every pair term but Coulomb, with the style's own coefficients, cutoffs, shifts and clamp, and its special levels and weights. A pair of LJ weight 0, or within one rigid body, gets none.
- Charges are not blended; interpolate them with `setCharge`.
- B must be defined, in `forceField` or by `defineSpecies`, and differ from the atom's species, which stays A.
- The pair forces add the correction after their main kernel, over the blended atoms' partners within the list radius. With no blends nothing extra runs.
- `setBlend` refuses a pair style that made a force without `blendCorrection`, and a simulation with no pair force but a `CoulombPairForce`, such as one with `pair: null`.

Weights and blends in a transaction:

- `setWeight`, `setBlend` and `clearBlend` validate before they change anything, act at once on `sim.energy()` and `tx.dU()`, and are undone by `rollback()`.
- They change no topology: no version advances, `sim.topologyVersion` included, and no neighbour list rebuilds, so a schedule can set them every step.
- Outside an energy transaction they start a new ledger epoch, as other unaccounted changes do.

Work transactions, `begin({ work: true })`:

- `tx.book(dU)` adds `dU`, the change at fixed positions of the edits the caller made, in the units style.
- `commit()` adds the booked sum to `sim.ledger.topology`, starts no new epoch and returns `{ dU }` with the sum, without evaluating the potential. An edit not booked is not accounted.
- They take `setWeight`, `setBlend`, `clearBlend` and the edits a force registers with `onRollback` (`RestraintForce.set`). Commands that change masses, charges, positions or degrees of freedom throw, since only `{ energy: true }` measures what they change.
- `energy` and `work` exclude each other. A transaction with neither starts a new epoch on commit.

A `ConstantPotential` also has:

- `resolve(store, sim)`, which solves the electrode charges for the present positions, charges and topology at once, keeping a `'thermo'` mode's charge instead of stepping its thermostat. A transaction with `{ energy: true }` calls it.
- `saveState()` and `restoreState(state)`, which keep and put back the solver's whole state. A rolled-back energy transaction uses them, so the next steps are as if it had never begun.

A transaction finds the solvers as the forces with `resolve` and `gold`, the indices of the atoms whose charges they set.

### kspace (`src/kspace`)

`EwaldForce` and `PPPMForce`, the reciprocal-space solvers of the water slab's `'ewald'` and `'pppm'` modes; see [Long-range electrostatics](scenes.md#long-range-electrostatics).

### fix (`src/fix`)

Fixes act on the particles every step: external and cursor forces, the kinematic site and the constant-potential solve. Thermostats and constraints are under [Dynamics](#dynamics).

#### MouseForce / MouseLJForce

Cursor interaction, with periodic minimum-image distances. `MouseForce` repels particles from the cursor. An optional drag also relaxes nearby particle velocities toward the cursor's velocity, exactly and stably at any strength, so a stationary cursor damps local motion.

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

#### Others

Each of these defines `potentialEnergy`, so `sim.energy()` includes it:

- `GravityForce({ gx, gy })`.
- `FiniteFieldForce` (LAMMPS `fix efield`): a uniform field along x, which the long-range water slab uses for the potential difference. It takes each charge's x unwrapped through the image flags, `x + imageX * width`.
- `RestraintForce`, `ConstantPotential` and `KinematicSite`, below.

#### RestraintForce

`RestraintForce({ entries })` holds atoms with harmonic restraints, `E = w (k/2) (r - r0)^2`, with the boundary's minimum image.

- A tether `{ atom, point: { x, y }, k, r0 = 0, w = 1 }` holds an atom to a point of the box (LAMMPS `fix spring tether`).
- A distance restraint `{ atoms: [i, j], k, r0, w = 1 }` holds two atoms apart (LAMMPS `fix restrain bond`).
- The class takes internal units (kcal/(mol Å²), Å). The `restrain` fix style in `createSystem`, `{ style: 'restrain', entries }`, takes the units style, with `k` in energy/length².
- `restraint.set(index, { point, k, r0, w })` edits an entry and adds the energy change at fixed positions to the ledger, so `conserved` stays flat. Inside an open topology transaction the transaction's energy commit takes it in, and a rollback undoes the edit.
- A particle with a restraint cannot be removed.

#### Switch

`new Switch({ duration, shape = 'smooth', terms, charges, blends, restraints, onDone })` ramps quantities over `duration`, in the units style's time (LAMMPS `fix adapt`). `sim.addSwitch(sw)` starts it.

At the end of every step (`sim.hooks.endOfStep`, after the second half-kick) the progress `s` advances by `dt / duration`, and every quantity is set to `from + w (to - from)`. `w` is `s` for `shape: 'linear'` and `3s^2 - 2s^3` for `'smooth'`. Each step is then velocity Verlet (or BAOAB) on one Hamiltonian followed by a jump of the parameters at fixed positions, so the work is exactly the jump's energy change and `conserved` keeps the integrator's second-order accuracy.

| Entry | Sets |
|-------|------|
| `terms: [{ kind, atoms, from, to }]` | The weight (0 to 1) of a bonded term, by `setWeight`. A FENE bond with a small nonzero weight still throws when stretched past `R0`, so a fading FENE bond can throw before its weight reaches 0 |
| `charges: [{ atom, from, to }]` | A charge (units style), by `setCharge` |
| `blends: [{ atom, species, from, to }]` | A pair blend (0 to 1) of the atom to `species`, by `setBlend` |
| `restraints: [{ force, index, from, to }]` | Entry `index` of a `RestraintForce` added to the simulation, by `set`. `from` and `to` give the same keys of `{ point: { x, y }, k, r0, w }`, in the internal units `RestraintForce` takes (kcal/(mol Å²), Å), not the units style |

Each step's changes are one topology transaction. Their energy change at fixed positions, the work the schedule does, goes to `sim.ledger.topology`, so `conserved` stays flat.

How a step is measured:

- Without charges, a step is measured locally and booked with `begin({ work: true })`. It takes the blend corrections before and after, the weight changes times `termEnergy`, and the restraints' energies before and after, and evaluates no full potential. For a bonded style other than the built-in ones it takes that style's whole energy before and after.
- A charge moves Coulomb, k-space and constant-potential energies, so each step of a Switch with charges is an energy transaction: two potential evaluations, and a force evaluation before the next half-kick.
- `addSwitch` sets the start values (`w = 0`) at once, with their work accounted.

How the forces follow:

- Before the next half-kick the forces are patched locally instead of evaluated again. The blend corrections', the changed terms' (`termForces`) and the restraints' forces after minus before are added to the atoms' forces, and the rigid sets gather them again. This equals a full evaluation at those positions.
- The forces are left for the next step to evaluate when the step finds them already stale (an earlier hook edited something), when the simulation has `postForce` hooks (which may set or cap forces a patch would undo), and when the step changes the weights of a bonded style other than the built-in ones.

Completion, at `s = 1`:

- A blend that ends at 0 is cleared. One that ends between 0 and 1 stays; `topology.clearBlend` clears it.
- An atom whose blend ends at 1 takes that species with `setSpecies`, keeping its charge, which the charge entries own. A species change can change the mass and so the kinetic energy, so that last step is an energy transaction.
- The Switch then leaves `sim.switches` and `onDone(sim)` runs, so `onDone` can start the next Switch on the same atoms.

Reporting:

| Member | Description |
|--------|-------------|
| `sw.progress` | 0 to 1 |
| `sw.done` | Whether it has completed |
| `sw.work` | The potential work at fixed positions so far, in the units style; it leaves out the kinetic energy a mass change moves at completion, which the ledger takes |
| `sw.atoms`, `sw.holds(i)` | The atoms of its entries, held while it runs |

Refusals:

- `addSwitch` refuses an atom another running Switch holds, a blend on an atom that already has one (whoever set it), and two entries for one quantity.
- It refuses an open topology transaction: the start is a transaction of its own, which a rollback of the open one could not undo. A step with a transaction open throws.
- A held atom cannot be removed. Another atom's removal renumbers the entries.

#### Reaction and VelocityLimit

`Reaction`, `bondBreak`, `bondCreate` and `VelocityLimit`, their options and refusals are in [Reactions and switching](reactions.md#reactions). These notes are on how they run.

A reaction's `apply(tx, candidate, sim)` runs twice for a candidate:

1. In a plain transaction that is rolled back, to read the atoms it edits before any draw, so `tx.dU()` is not available there.
2. In the energy transaction that is committed.

So `apply` must make the same edits for a given state, and must not draw from `sim.rng`. Its side effects outside the transaction happen at least twice, held and rejected candidates included, and again for a candidate tried a second time (below).

- The second run is checked against the first, atom by atom: the atoms edited, their positions, velocities, charges, masses, species, blends and terms. A difference throws, except under `choose: 'all'`.
- Under `choose: 'all'` without Metropolis, the second run follows the edits of the candidates accepted before it in the round. A candidate that also edits their atoms, or leaves its own atoms otherwise, is dropped without being counted and gives its atoms back. The candidates that only its atoms kept out are then tried again, `accept` included, on the state the commit left.

Stabilization:

- A reaction's stabilization adds its thermostat alongside the simulation's own, which keeps acting on the stabilized atoms. LAMMPS `fix bond/react` takes them out of the thermostatted group instead.
- While a thermostat on a group runs, `sim.momentumDof()` is 0, so a global thermostat targets two more degrees of freedom for the stabilization's duration. The ledger keeps the jump this gives a global Nosé-Hoover chain's reservoir, and a removed stabilization chain's reservoir, so `conserved` stays continuous.

`VelocityLimit`:

- It caps free atoms only, leaving rigid-body members, fixed and kinematic atoms alone, so a stabilization of atoms in rigid bodies limits nothing.
- It caps once a step, between the drifts after the thermostats, where its heat is exact. Its displacement bound is therefore approximate: a step can exceed `maxDisplacement` by about `dt² |F| / m` from the kicks around the cap.

#### ConstantPotential

`ConstantPotential` is the constant-potential electrode solve; see [Constant-potential electrodes](scenes.md#constant-potential-electrodes-dsf-and-screened-coulomb).

#### KinematicSite

An atom moved along a prescribed path (LAMMPS `fix move`). It is not integrated or thermostatted.

- It interacts with every other atom through shifted-force Lennard-Jones (`sigma`, `epsilon`, mixed with `types[ljType[j]]` by `mix`) and, with `kernel` and `charge`, Coulomb.
- The work its motion does on the system goes into `sim.ledger.work`.
- `setTarget({ x, y }, steps = 1)` activates it at the point, and afterwards moves it there linearly over `steps` steps. `setTarget(null)` removes it.
- Its charge grows over `growSteps` steps after activation.
- `extraForce`, `{ fx, fy }`, such as a k-space solver's push on it, is taken off the force it reports and cleared at each evaluation.

```js
const site = new KinematicSite({ index: i, cutoff: 8, sigma: 3, epsilon: 0.2, types, ljType, kernel, charge: 1, growSteps: 20 });
sim.addForce(site);
site.setTarget({ x: 10, y: 5 }, 4);
```

### compute (`src/compute`)

Measurements: `RollingProfile`, `RadialDistribution`, `MeanSquaredDisplacement`, `wham`, `harmonicRestraint` and the potential helpers `yAveragedKernel` and `potentialProfile`; see [Analysis](#analysis).

### effects (`src/effects`)

Demo forces with no physical model behind them: `RepulsionForce({ dist, strength, minDistFrac })`, `SpringForce({ bonds: [[i, j, restLength?]], stiffness, damping })`, `AttractorForce`, `VortexForce`, `BoundaryForce` and `FlockForce`. `SpringForce` makes damped springs; `calibrate(store)` takes a missing rest length from the current positions.

### boundary (`src/boundary`)

Pass a boundary to the constructor or the `from*` initialisers. Default is `PeriodicBoundary`.

| Class | Behavior |
|-------|----------|
| `PeriodicBoundary` | Wrap-around with minimum image convention in forces |
| `ReflectiveBoundary` | Elastic bounce off walls |
| `AbsorbingBoundary` | Particles that leave the box are removed |

Each boundary declares `periodicX` and `periodicY`; forces and `degreesOfFreedom()` read those rather than the class.

#### SlabBoundary

`SlabBoundary` reflects particles at the x walls and wraps them periodically in y. Pair interactions use the minimum-image convention only along y. Its public `resets` counter records each recovery of a non-finite x or y coordinate.

```js
const sim = new Simulation({ width: 160, height: 100, boundary: new SlabBoundary() });
```

## Dynamics

The sources are in `src/integrate`, `src/thermostat` and `src/constrain`.

A step is a composition, in the way of GROMACS and OpenMM: an `Integrator` that fixes the scheme, the `IntegrableSet`s it moves, the thermostats in its velocity slot, the constraints, and the forces. Each is a class with one job, so a thermostat works on atoms and rigid bodies alike, and constraints work under any thermostat.

```js
const sim = new Simulation({ width: 60, height: 60, rng: createRng(1) });
sim.addGroup('solvent', solventIndices)
   .addThermostat(new CSVRThermostat({ temperature: 300, tau: 100, group: 'solvent' }))
   .addConstraint(new RattleConstraint({ pairs: [[0, 1, 1.0]] }));
```

### Integrators

`BAOABIntegrator`, the default, is Leimkuhler and Matthews' scheme with their constrained variant: half kick, half drift, thermostats, half drift, forces, half kick.

- Holonomic constraints project positions after each drift, and velocities after each kick and thermostat (SHAKE and RATTLE).
- After the drifts the sets wrap through the boundary, with image flags counting the box lengths crossed as in LAMMPS. Then non-holonomic constraints act, rigid sets place their members and kinematic sites move.
- Then come the forces in the order added, the `postForce` hooks, and the sets gathering forces onto their bodies.

`VelocityVerletIntegrator` is the same without the thermostat slot (NVE). `new Simulation({ integrator })` or `createSystem({ integrator: 'baoab' | 'verlet' })` chooses one.

### Integrable sets

| Class | Moves | Channels |
|-------|-------|----------|
| `AtomSet` | Every atom that is not fixed, kinematic or owned by another set; built and rebuilt by `sim` | `atoms` |
| `RigidBodySet({ template, mass?, inertia?, maxOmega? })` | Planar rigid bodies of central-particle form (as HOOMD): each body is a centre of mass, an angle and their velocities, its members stored as fixed atoms placed every step; `template` lists `{ species, mass, charge, radius, dx, dy }` with offsets about the centre of mass | `translation`, `rotation` |

- `set.add(store, { x, y, theta }, members?)` adds a body, creating its member atoms or adopting `members`.
- `set.remove(b)` swap-removes body `b`, so the last body takes index `b`. It frees the members and returns what `topology.dissolve` needs to undo it. It leaves the topology's level 4 rows behind, so use `sim.topology.dissolve` and `adopt` instead.
- `set.fit(sim, atoms)` returns the `{ x, y, theta, vx, vy, omega }` that best fits free atoms, in template order, to the template, in internal units.
- A thermostat acts on channels, so it sees the translation and rotation of bodies and the velocities of atoms as separate degrees of freedom. CSVR rescales each channel separately by default; `partition: 'all'` rescales them together.

### Thermostats

Every thermostat takes `temperature` (K), `group` (a name given to `sim.addGroup`; default every atom), `every` (act every n-th step, with the time step scaled to match) and `rng`, and tallies the energy it exchanged as heat.

| Class | Method | Own options |
|-------|--------|-------------|
| `LangevinThermostat` | Exact Ornstein-Uhlenbeck per degree of freedom | `gamma` (1/fs) |
| `CSVRThermostat` | Stochastic velocity rescaling (Bussi, Donadio and Parrinello 2007) | `tau` (fs), `partition` |
| `RegionalCSVRThermostat` | CSVR per slab along an axis, slabs with fewer than `minDof` degrees of freedom merged with a neighbour | `tau`, `region` (Å), `axis`, `minDof` |
| `NoseHooverChainThermostat` | Nosé-Hoover chain (Martyna, Tuckerman and Klein 1996) with Suzuki-Yoshida sub-steps (see below) | `tau`, `chain`, `nRespa` |
| `BerendsenThermostat` | Weak coupling (no canonical ensemble) | `tau` |
| `AndersenThermostat` | Maxwell-Boltzmann redraws at a collision rate | `nu` (1/fs) |

- The Nosé-Hoover chain doubles its `nRespa` sub-steps within a step while the chain moves too fast for them. Its energy is `reservoir()`, whose first mass follows the degrees of freedom at an energy commit (`followDof(sim)`, a no-op on other thermostats).
- A subclass of `Thermostat` implements `apply(channels, dt, sim)`.

### Constraints

`RattleConstraint({ pairs: [[i, j, d], ...], tolerance = 1e-10, maxIter = 500 })` holds fixed distances, SHAKE on positions and RATTLE on velocities, and removes one degree of freedom per pair.

- `pairs` is a getter. It returns the explicit list or, for the constraint `createSystem` makes (`RattleConstraint.fromTopology(topology, types)`), the bonds of the shaken types in `sim.topology`, each held at its type's `r0`. A bond added or removed adds or removes a constraint.
- `project(sim)` puts positions and then velocities on the constraints at once, as at setup. Every `Constraint` has it, a no-op by default, and a topology commit with `energy` calls it.

`GroupRecenter({ indices })` is non-holonomic. After the drifts it moves a group back so its mass-weighted centre stays where it was at its first step, and removes the group's centre-of-mass velocity, two degrees of freedom. `offset(store, sim)` returns the current displacement in Å.

Writing a constraint:

- A subclass of `Constraint` sets `holonomic` and implements `positions(sim, reference, h)` and `velocities(sim)`, or `adjust(sim)`, and `dof(group)`.
- With more than one holonomic constraint the step repeats the passes over all of them until none moves an atom, so constraints that share atoms hold together.
- `positions`, `velocities` and `project` return whether they moved anything. A constraint that returns nothing counts as converged.

### Energy ledger

`sim.ledger` keeps what makes `conserved = kinetic + potential - heat - work + reservoir - topology` constant up to integration error:

| Term | Source |
|------|--------|
| `heat` | The thermostats and velocity limits, removed ones included: `heat([...sim.thermostats, ...sim.velocityLimits])` |
| `work` | Kinematic sites |
| `reservoir(sim.thermostats)` | A Nosé-Hoover chain's energy, plus what `keepReservoir(e)` kept when a thermostat was added or removed: a removed chain's reservoir, and the jump of one whose degrees of freedom changed |
| `topology` | The energy that topology edits committed with `{ energy: true }` added, and that booked by `{ work: true }` ones |
| `epoch` | Advanced by `bump()` at discrete external changes, topology edits committed without `energy` included; `conserved` jumps across them |

## Renderers

### CanvasRenderer

`CanvasRenderer` draws a look, a description of which atoms to draw and how, on WebGL2, or on the 2D canvas where WebGL2 is missing or rendered in software:

```js
const renderer = new CanvasRenderer(canvas, {
    scale: 8,                       // px per Å
    dpr: devicePixelRatio,          // set canvas.width = cssWidth * dpr
    origin: { x: 0, y: 0 },         // CSS px of the box's top-left corner
    look: {
        background: '#1e2a44',      // null: transparent
        marks: [
            { mark: 'box', color: 'rgba(255,255,255,0.2)' },
            { mark: 'links', within: 4.5, color: '#78b4a5', opacity: 0.4 },
            { mark: 'disc', fill: { by: 'species', values: { Na: '#9b5de0', Cl: '#3dbe5a' } },
              radius: { by: 'species', values: { Na: 1.22, Cl: 1.79 } }, stroke: '#111', glyph: { by: 'charge' } },
        ],
    },
});
renderer.render(sim, { elapsedMs });   // a Simulation, or { store, width, height, boundary }
```

| Method | Description |
|--------|-------------|
| `render(source, { elapsedMs })` | Draws a frame; `elapsedMs` (default 1000/60) paces smoothed encodings |
| `resize({ scale, dpr, origin })` | Changes the view; a new scale or dpr redraws the sprites |
| `setLook(look)` | Replaces the look, validated first |
| `setMark(id, patch)` | Changes channels of the mark with that `id`, such as `{ visible, glyph, fill }` |
| `backend` | `'webgl2'` or `'canvas2d'` |
| `destroy()` | Frees the GPU resources |

| Option | Default | Description |
|--------|---------|-------------|
| `look` | | The look (below) |
| `scale` | | px per Å |
| `dpr` | `1` | Device pixel ratio |
| `origin` | `{ x: 0, y: 0 }` | CSS px of the box's top-left corner |
| `backend` | `'auto'` | `'auto'`, `'webgl2'` or `'canvas2d'` |
| `makeCanvas(w, h)` | an `OffscreenCanvas` | Makes the 2D canvases the sprites are drawn on |

- `'auto'` takes WebGL2 unless the browser has none or renders it in software (SwiftShader, llvmpipe), where the 2D canvas is several times faster. A canvas holds one context type, so the choice is made before the canvas is opened.
- Selections and per-species sprites are resolved when the look, the scale, the store, its atom count or `sim.topologyVersion` changes. Topology commands (`setSpecies`, `setCharge`, bonds, bodies, rollback) and `sim.markTopologyStale()` advance `sim.topologyVersion` at once, so their changes show in the next frame. Species or `fixed` edited in place in the store show after the next step's topology refresh, or at once after `setLook`.
- Charge encodings read the charges every frame.
- A lost WebGL context is waited out: frames draw nothing until it is restored, then the resources are rebuilt.
- Unknown keys anywhere in the look throw a `RangeError` naming the accepted ones.

The look is `{ background, referenceScale, marks }`, with the marks drawn in order.

- A sprite mark (`disc`, `square`, `triangle`, `glow`) draws one sprite per distinct look, drawn once with the 2D canvas API and reused, on whole device pixels.
- `links` draws lines between atoms closer than `within` Å, by minimum image, fading to 0 at `within`.
- `box` outlines the box.
- A mark draws the atoms its `select` matches, `{ species, kinematic, fixed, indices }`, where every given key must match and an omitted `select` matches every atom. It can draw fixed `points: [[x, y], ...]` in Å instead, with constant channels.
- Sprites near a periodic edge are drawn again across it.

| Channel | Marks | Value |
|---------|-------|-------|
| `fill`, `stroke` | sprites but glow | CSS colour or `null` (none) |
| `strokeWidth`, `glyphWidth` | sprites but glow | px (`glyphWidth` defaults to `strokeWidth`) |
| `radius` | sprites | Å, or `{ by: 'radius' }` for each atom's `store.radius` (read every frame) |
| `inset` | sprites but glow | px taken off the radius, so touching discs keep their outlines |
| `opacity` | sprites, links | 0 to 1: the fill's opacity (outlines stay opaque), or a whole glow's |
| `glyph` | sprites but glow | `'+'`, `'-'` or `null`, drawn in the stroke colour |
| `hatch` | sprites but glow | px between diagonal hatch lines, 0 for none |
| `wobble` | disc | `{ amplitude (px), variants: 4, seed }`: hand-drawn outlines, variant by atom index |
| `shadow` | sprites but glow | px of a hard offset shadow in the stroke colour |
| `angle` | sprites | radians (triangles point along +x), or `{ by: 'velocity' }` |
| `color` | glow, links, box | CSS colour |
| `within`, `width` | links; links and box | Å; px |
| `visible` | all | `false` draws nothing |

Encodings replace a constant:

| Encoding | Value |
|----------|-------|
| `{ by: 'species', values, default }` | A value per species |
| `{ by: 'property', name, values, default }` | A value per `store.properties[name]` value, read every frame, such as the lattice state |
| `{ by: 'charge', values: { positive, negative, zero } }` | A colour by the sign of each atom's charge, every frame |
| `glyph: { by: 'charge' }` | A glyph by the sign of the charge, every frame |
| `opacity: { by: 'charge', abs: true, normalize: { fraction: 0.35, smoothMs: 325, min: 0.005 }, cutoff: 0 }` | Each atom at `\|q\| / max(min, fraction * M)`, clamped to 1, with `M` the largest `\|q\|` of the mark smoothed over `smoothMs`; not drawn below `cutoff` |
| `angle: { by: 'velocity' }` | The direction of motion |

A mark encodes by charge or by one property, not both. With `referenceScale` (px/Å, default 0) the widths in px (`strokeWidth`, `glyphWidth`, `hatch`, `wobble`, `shadow`, `width`) are those at that scale and follow the drawing scale, never below 1 px for strokes and 2 px for hatching.

`waterSlabLook({ palette, sizes, forceField, cursorSigma })` and `latticeLook({ palette, lattice, model })` build the looks of the [scenes](scenes.md).

## Analysis

### RollingProfile

`RollingProfile` accumulates per-group position histograms and returns exact means over the most recent samples.

| Method | Description |
|--------|-------------|
| `sample(store, indices)` | Bins the current particles, only the given store slots if `indices` is passed |
| `push(hists)` | Adds precomputed histograms |
| `mean(group)` | A `Float64Array` of counts, or summed weights, per bin and sample |
| `density(group, span)` | `mean` divided by the bin area `bin * span`, with `span` the box length across the binned axis |
| `setWindow(window)` | Changes the window length and resets the buffer |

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

### Other analysis

| Export | Description |
|--------|-------------|
| `new RadialDistribution({ rMax, bin, height, region: [x0, x1] })` | g(r) in a slab: x bounded, y periodic. `sample(store, a, b, exclude?)` counts partners of the index list `b` around origins in `a` that lie at least `rMax` inside the region, normalised per frame by the density of `b` in the region; `exclude(i, j)` skips pairs (the same molecule, say). `r` and `g` are the bin centres and values |
| `new MeanSquaredDisplacement({ maxLag, width?, height? })` | `sample(store, indices)` unwraps positions against the given periods (omit a bounded axis) and uses every sample as an origin; `msd[lag]` in Å² per lag in samples. Sample before any particle has moved half a period |
| `wham(windows, { min, max, bin, kT })` | Weighted histogram analysis of umbrella windows `{ samples, center, k }` with biases `0.5 k (x - center)^2`; returns `{ x, F, f, iterations }`, F the free energy per bin (minimum 0, `NaN` where unsampled) and f the window offsets, in the units of `kT` |
| `harmonicRestraint({ index, center, k, axis = 'x' })` | A `setBias` function for one particle's coordinate; `center` and `k` can change between steps (to steer it) and `energy(store)` returns the spring energy |
| `yAveragedKernel(kernel, { bin, height })`, `potentialProfile(charge, table)` | The y-averaged potential of a charge profile, in the kernel's units: `table[m]` is the potential of a unit charge spread over one bin, averaged over y and over a bin `m` bins away |
