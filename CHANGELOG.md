# Changelog

## [Unreleased]

## [0.31.0] - 2026-12-23

### Added
- `eta` on `ConstantPotential`, the `electrode/conp` fix and `createWaterSlab`: Gaussian electrode charges, as LAMMPS `fix electrode`.
- `createWaterSlab` `vacuum`: a gap behind the electrodes under `'ewald'` or `'pppm'`, which makes them two conductors.
- `chargeMode: 'charge'` with a long-range solver, given `vacuum`.
- `SlabCorrection`, `kspace: { slab: true }` in `createSystem` and `slab` on `ConstantPotential`: removes the periodic images along x of a system with a vacuum gap.
- `selfLimit` on `DSFKernel` and `EwaldKernel`.

### Changed
- `ConstantPotential.potentialEnergy` takes `(store, sim)`; it needs `sim` with `eta`.
- The `electrode/conp` fix with `kspace` accepts `slab: true` in place of the `efield` fix.

## [0.30.2] - 2026-12-23

### Added
- `CoulombPairForce` takes a Verlet list `skin`, and `lj/cut/coul/dsf` passes it `neighbor.skin`.
- `SpringForce.calibrate(store, sim)` measures rest lengths with minimum images.

### Changed
- `BoundaryForce` gives every atom the acceleration `strength` at the wall; before, it was divided by the atom's mass.
- Removing an atom of a `ConstantPotential` electrode throws.
- `sim.removeSet` dissolves the bodies of a rigid-body set into free atoms.
- `sim.setFixed`, `addParticle`, `removeParticle` and `resize` start a new ledger epoch.
- `sim.resize` and `sim.removeSet` throw while a transaction is open, and `resize` throws on a size that is not positive.
- `RadialDistribution` throws on an `rMax` past half the periodic height.
- `PPPMForce` throws on a `mesh` that is not two powers of two.
- `PPPMForce` takes a finer mesh when the charges grow past what its mesh resolves to the accuracy.
- `mount` sends a `warning` when a `start` URL cannot be loaded.
- Pair forces share one cell-sorted neighbour list, `LJForce` skips pairs with no well depth, and the FFT behind PPPM uses the charges being real.

### Fixed
- Atoms added to a rigid body after the first force evaluation, or freed after a build that fixed them, have their Lennard-Jones forces under `lj/sf/coul/*`.
- Removing an atom keeps a `ConstantPotential` solver on its electrode atoms.
- `CoulombPairForce` and `ScreenedCoulomb2DForce` find the neighbours of a rigid-body member past a periodic edge.
- `sim.resize` scales rigid bodies, tether points and kinematic targets, keeps constrained bonds at their length and refreshes forces and neighbour queries.
- `ScreenedCoulomb2DForce` sizes its table with the cutoff, so a long screening length conserves energy.
- `PPPMForce` set up with no or small charges meets its accuracy once they grow.
- `SpringForce` takes the minimum image and follows removed atoms.
- `KinematicSite` stays inside a box that is not periodic in y.
- `RepulsionForce`, `FlockForce` and the renderers' links find neighbours of atoms past a periodic edge.
- The water slab's `temperatures()` gives 0 for a group without atoms.

## [0.30.1] - 2026-12-07

### Changed
- `DSFKernel` and `EwaldKernel` size their tables by default with the square of the cutoff past 20, so the force stays the gradient of the energy, and refuse a cutoff past 226 without an explicit `tableSize`.
- `CellGrid` clears and visits only the cells that hold atoms, so a few atoms in a large box no longer pay for every cell; pairs come in the same order as before.

### Fixed
- A Coulomb cutoff of tens to hundreds of angstroms no longer heats the system: its table was too coarse for the force to match the energy at short range.

## [0.30.0] - 2026-12-07

### Changed
- `setPosition` gives the image counters of the shortest displacement from the old position, so a hop across a periodic seam keeps unwrapped trajectories continuous with a folded target.
- An energy transaction's constraint projection holds the atoms `setPosition` put where they were put, and folds what it moves along periodic axes only, keeping velocities.
- A Switch blend that ends between 0 and 1 stays at its end value instead of being cleared.
- A Switch measures a bonded style other than the built-in ones from its whole energy, instead of trusting its single-term energies.
- The built-in bonded styles report `weighted` only while their own term loops run, so a subclass that replaces them must set it itself.
- Under `choose: 'all'`, a candidate the commit drops gives its atoms back, and the candidates its atoms alone kept out are tried again in the same round.
- A reaction's second run of `apply` must also leave the same values on the atoms it edits; under `'all'` a candidate whose values depend on an earlier one is dropped.
- `topology.has` throws on an unknown kind or a wrong number of atoms.
- `sim.removeForce` refuses the only force that blends species while atoms have blends.

### Fixed
- A rollback gives a generic `PairForce` Verlet list back the list of the state before `begin()`, so the steps after it are bit for bit those of a simulation that never began the transaction.
- A rollback restores the order in which `partners` and `terms` list an atom's terms; before, an undone removal reordered them, so an `apply` that read them could differ between its two runs.
- `ReflectiveBoundary` folds a point more than a box length outside back into the box; before, it could leave it outside.
- `TopologyWorkTransaction` types only the commands a work transaction takes.

### Upgrade notes
- Set `weighted = true` on a subclass of a built-in bonded style that replaces `applyTerms` or `potentialEnergy` and still weights its terms.
- Clear a blend a Switch leaves between 0 and 1 with `topology.clearBlend` where the old snap back to the plain species was wanted.

## [0.29.0] - 2026-12-07

### Added
- `topology.partners(i, out)` fills `out`, and `TermTable.countOf(i)` counts an atom's terms; `bondCount`, `partners` with `out` and `has` allocate nothing, for reaction scans.
- Topology commands `setPosition(i, x, y)` and `setVelocity(i, vx, vy)`.
- `tx.touched()`, the atoms a transaction's commands edited, and `topology.inTransaction`.
- `sim.query`, a neighbour query with minimum images: `within(i, r)`, `pairs(a, b, rmin, rmax)`, `distance(i, j)` and `angle(i, j, k)`.
- The `trigonal` term kind with style `cosine` (`TrigonalForce`, `E = K |u1 + u2 + u3|^2`), holding three ligands 120° apart in the plane without a false minimum.
- `createSystem` `trigonal`, `trigonals` and `forceField.trigonals`, `topology.addTerm`, `removeTerm` and `defineTrigonalType`, and `registerTrigonalStyle`.
- `RestraintForce` and the `restrain` fix style: tethers to a point and distance restraints, as LAMMPS `fix spring tether` and `fix restrain bond`, edited by `set` with the energy change accounted.
- `topology.setWeight(kind, atoms, w)` and `TermTable.weight`: per-term weights the bonded styles multiply energy and force by, with `termEnergy`, `termForces` and `applyTerms` on the bonded forces.
- `topology.setBlend(i, species, w)`, `clearBlend(i)` and `blends()`: pair blends between two species.
- `topology.begin({ work: true })` with `tx.book(dU)`, for edits whose energy change the caller measures, and `tx.onRollback(fn)`.
- `Switch`, `sim.addSwitch`, `removeSwitch` and `sim.switches`: term weights, charges, pair blends and restraints ramped over time, as LAMMPS `fix adapt`, with the work in `sim.ledger.topology`.
- `Reaction`, `sim.addReaction`, `removeReaction` and `sim.reactions`, as LAMMPS `fix bond/react` without templates.
- `bondBreak` and `bondCreate`, reactions after LAMMPS `fix bond/break` and `fix bond/create`.
- `VelocityLimit`, `sim.addVelocityLimit`, `removeVelocityLimit` and `sim.velocityLimits`, and the `nve/limit` fix style, as LAMMPS `fix nve/limit`, with the kinetic energy removed tallied as heat.
- `sim.staleMarks`, which advances each time the forces are marked stale.
- `TermTable({ match })` (`'reversed'` or `'centre'`), and a weight argument to `add` and `insertAt`.
- A Reactions and switching page in the docs, with a proton-hopping example (MOBHY).

### Changed
- `ledger.retire(part)` and `ledger.heat(parts)` take anything with a `heat`, velocity limits as well as thermostats.
- A rollback leaves the neighbour lists of `lj/sf/coul/*` as they were before `begin()`, so the steps after it are bit for bit those of a simulation that never began the transaction.
- Topology edits rebuild only what they change: a charge edit that keeps charged atoms charged no longer rebuilds the `lj/sf/coul/*` lists, and edits that leave the integrated atoms alone no longer rebuild the free-atom set or the thermostats' channels.
- `begin({ energy: true })` evaluates the potential once when re-solving a `ConstantPotential` leaves the electrode charges as they were, and `ConstantPotential.saveState()` keeps the factorization instead of copying it.
- `sim.addThermostat` and `removeThermostat` keep in the ledger a removed Nose-Hoover chain's reservoir and the reservoir jump of a chain whose degrees of freedom they change (`ledger.keepReservoir(e)`), so `conserved` stays continuous.

### Fixed
- `createSystem` places rigid-body members before it returns, so `sim.query`, `store.x` and `computeForces()` see them before the first step.

## [0.28.0] - 2026-12-07

### Added
- `dist/jiggle.esm.min.js`, the ESM build minified, with its source map `dist/jiggle.esm.min.js.map`.
- `createSystem` `dielectric`, as LAMMPS `dielectric`: a relative permittivity dividing every Coulomb interaction, for implicit solvent.
- `sim.topology` (`Topology`), which owns the bond and angle tables (`TermTable`), their types, the species, the special levels and the rigid membership; the bonded forces, the pair forces and SHAKE read it.
- Topology commands `addBond`, `removeBond`, `addAngle`, `removeAngle`, `defineBondType`, `defineAngleType`, `defineSpecies`, `setSpecies` and `setCharge`, and queries `partners`, `bondCount`, `has`, `terms`, `indexOf` and `special()`.
- `topology.begin()`, `commit()`, `rollback()` and `edit(fn, options)`: transactions that undo exactly; with `{ energy: true }`, `tx.dU()` gives the energy change with the transaction still open and the commit returns `{ dU }`, re-solving a `ConstantPotential` first; a rollback gives the solver back its whole state (`ConstantPotential.saveState()` and `restoreState(state)`), so the next steps are as if the transaction had never begun.
- `sim.ledger.topology`, which `conserved` subtracts, so `conserved` stays flat across a committed edit with `energy`, including the jump of a Nose-Hoover chain's reservoir when the degrees of freedom change (`Thermostat.followDof(sim)`); an edit without it starts a new epoch.
- `topology.dissolve(set, b)` and `adopt(set, members, pose?)`, with `RigidBodySet.remove(b)` and `RigidBodySet.fit(sim, atoms)`.
- `store.id`, a stable atom id carried through removals, and `topology.indexOf(id)`.
- `ConstantPotential.resolve(store, sim)` and `Constraint.project(sim)`, used by an energy commit.
- Bond and angle style `make` gets `topology` (and, for bonds, `skipTypes`); `PairForce` and `CoulombPairForce` follow a topology through `setSpecial(sim.topology)`.
- `PackedPairForce` (the `lj/sf/coul/*` styles) follows topology, species and atom count changes.
- A species defined with `topology.defineSpecies` in a `createSystem` system pairs as if it had been in `forceField`: the pair style makes its forces again and they take the new type tables (`adoptTypes`); a species the style cannot take throws.
- Bond and angle style `check(coeffs, where)`, run on `forceField` types and on `defineBondType` and `defineAngleType`.
- `topology.setSpecies` sets the atom's drawn radius as `createSystem` does; `setCharge` refuses a nonzero charge under a pair style without Coulomb; terms of a kind whose `createSystem` force keeps its own list (`force.topology` is not the topology) cannot be added or removed during a run.
- `topology.weights` is checked and frozen when assigned, which starts a new epoch; refused inside a transaction.
- Topology queries `level(i, j)` (without compiling `special()`), `speciesOf(i)`, `rigidAtoms`, `typeNames(kind)`, `typeIndex(kind, name)` and `coefficientNames(kind)`, which the bonded forces, SHAKE and the pair forces now read.
- `TermTable` takes any arity of at least 2, matching a term in order or reversed.
- `RigidBodySet({ name })`, set by `createSystem` to the template's name, which errors about a body name with its set.

### Changed
- Breaking: `createSystem` refuses a bond or angle given twice, in either order.
- Breaking: the bonded forces no longer have `.i`, `.j`, `.K`, `.r0`, `.bonds` or `.angles`; they read the topology.
- Breaking: `RattleConstraint.pairs` is a getter.
- Breaking: custom bond and angle styles need every coefficient to be a finite number.
- Breaking: the `PackedPairForce` constructor takes `topology` and `ljTypes` by species name, and `molId`, `ljType` and `excludesMolecules` are gone.
- Breaking: special level 4 (the same rigid body) excludes Lennard-Jones as well as Coulomb in `PackedPairForce`.
- Breaking: special weights other than 0 and 1 are refused for `lj/sf/coul/*` even without bonds.
- Breaking: removing a bonded atom no longer throws; its terms go with it and the atom that takes its slot is renumbered through the topology.
- `sim.markTopologyStale()` advances `sim.topologyVersion` at once, so a renderer redraws a topology edit without a step.
- `Constraint.positions`, `velocities` and `project` return whether they moved anything.

### Fixed
- Holonomic constraints that share atoms (two `shake` entries over one molecule) are iterated together until every length is within tolerance, in the step and in an energy commit; before, the later one left the earlier one off by its own correction.
- `CoulombPairForce` with an `EwaldKernel` corrects a special pair of Coulomb weight 0 as an exclusion whatever its Lennard-Jones weight, as `PackedPairForce` does.
- Special levels follow the shortest bond path through every atom, rigid-body members included, and are symmetric, as LAMMPS `special_bonds`; level 4 overrides them only between members of one body. Before, another member of a body cut the path, so levels differed by direction when bonds joined members of a body.

### Upgrade notes
- Remove repeated bonds and angles (the same atoms, in either order) from `createSystem` input.
- Read bonded terms from `sim.topology` (`tables`, `terms(kind, i)`, `coefficients(kind)`) instead of a bonded force's `.i`, `.j`, `.K`, `.r0`, `.bonds` or `.angles`.
- Make a new `RattleConstraint({ pairs })` instead of assigning `pairs`.
- Give every coefficient of a custom bond or angle style as a finite number.
- Pass `PackedPairForce` the simulation's `topology` and `ljTypes` keyed by species name, drop `molId` and `ljType`, and stop reading `excludesMolecules`.
- Re-baseline reference energies of `lj/sf/coul/*` systems with rigid templates of two or more Lennard-Jones sites.
- Use `lj/cut/coul/dsf` for special weights other than 0 and 1.
- Drop code that worked around `removeParticle` refusing a bonded atom.

## [0.27.0] - 2026-12-07

### Added
- Water slab `setThermostat(kind, { tau, gamma, ionGamma })` sets the thermostat time constants of the running scene, reported in `state.tau`, `state.gamma` and `state.ionGamma`.

## [0.26.0] - 2026-12-07

### Changed
- Breaking: the water slab's `setChargeMode('uniform')` sets the gold charges to 0 instead of keeping their last solved values.

### Fixed
- `NoseHooverChainThermostat` doubles its sub-steps within a step while the chain moves too fast for them, so a sudden heat spike (a fast cursor, a long thermostat interval) no longer overflows the chain and turns every velocity to NaN.

## [0.25.0] - 2026-12-07

### Added
- Water slab `setThermostat(kind)`, `setChargeMode(mode)` and `setChargeScale(k, { ions })`, applied to the running scene and available as mount calls.

### Changed
- Breaking: `ScreenedCoulomb2DForce`, `CoulombPairForce` and `ConstantPotential` throw when a periodic box length is under twice the cutoff, where they missed a pair's second image; the electrode slab needs `height >= 8 * lambda` (48 Å by default).
- Breaking: `createSystem` refuses `electrode/conp` with `kspace` but no `efield` fix.
- Breaking: the random generator is xoshiro128** (period 2^128 - 1) with paired Box-Muller Gaussians, so every seeded trajectory differs from 0.24.0.
- `zeroCOMVelocity` keeps the rotation in a box with a periodic direction, and `degreesOfFreedom()` leaves out the momentum it removes.
- The trimmed cell stencil and smaller loops make the water slab step about 4% faster; trajectories differ only by summation order.
- `CanvasRenderer`'s backend probe reads `RENDERER` and asks for the debug renderer extension only where `RENDERER` is masked, and no longer loses its probe context, which silences two Firefox warnings.
- `npm run ci` runs the docs' examples and checks their links (`npm run check-docs`).

### Fixed
- The default CSVR thermostat (`partition: 'channel'`) leaves the conserved momentum out of the temperature and its target, which ran N/(N-1) warm.
- Rigid bodies: `initVelocities` and `createSystem`'s `velocity` remove the total momentum of free atoms and bodies and rescale the bodies too, and `degreesOfFreedom()` counts the bodies' conserved momentum in a periodic box.
- A rigid member past a periodic x edge is placed in its image's cell, so pairs near the cutoff across that edge are no longer missed.
- `GroupRecenter` unwraps x as well as y in a periodic box.
- Docs: `lj/sf` is not LAMMPS `lj/smooth/linear`; Coulomb is the 3D 1/r law between in-plane charges; the constant-potential `selfRadius` diagonal with `'ewald'` and `'pppm'`, and the DSF capacitance caveat.

## [0.24.0] - 2026-12-07

### Changed
- Breaking: `CanvasRenderer` draws a look description (marks, selections, encodings) on WebGL2, or on the 2D canvas where WebGL2 is missing or software-rendered; its old options, `viewX`, `viewY`, callbacks and mouse links are removed, and `render` takes the simulation.
- Breaking: `createWaterSlabRenderer`, `WATER_SLAB_THEME`, `createLatticeRenderer` and `LATTICE_THEME` are removed; the scenes draw with `CanvasRenderer` and `waterSlabLook` or `latticeLook`.
- Breaking: mount's `renderer` option is `{ palette, sizes }` for the water slab and `{ palette }` for the lattice (or `{ look }`), and `handle.setTheme` is `handle.setLook`, which replaces the data instead of merging it.
- Breaking: the water slab no longer draws gold in the side bands or the concentration profiles; a page module wrapping `createWaterSlabScene` adds them.
- Breaking: a scene's `renderer(canvas, extras, data)` gets the main canvas instead of a 2D context, and returns `drawExtras` instead of `drawProfiles` and `setLook` instead of `setTheme`.
- Breaking: `FiniteFieldForce.energy` and `ConstantPotential.energy` are renamed `potentialEnergy`, so `sim.energy()` includes them.
- Breaking: the water slab is built by `createSystem` from `waterSlabInput(options)`; each water's sites are stored together (O, H, H), so its trajectories match the old scene statistically, not bit for bit, and its `thermostat` member is `null` when `'langevin'` has `gamma` and `ionGamma` 0.
- `createSystem` thermostat fixes accept `temperature: 0`.
- The reference moved from the README to `docs/` (scenes, building a system, lattice Monte Carlo, reference, units).

### Added
- `waterSlabLook`, `WATER_SLAB_PALETTE`, `latticeLook`, `LATTICE_PALETTE` and `createWaterSlabScene(options, view, { extendLook, drawExtras })`.
- `bench/render.check.mjs`, a browser check of the renderer's pixels and speed (not run in CI).
- `LICENSE` (MIT) and `CONTRIBUTING.md`.
- `waterSlabInput(options)`, the water slab as a `createSystem` input.
- `sim.relax({ steps, temperature, gamma, every, dt, maxSpeed, maxOmega })`, damped steps that restore everything afterwards; both slab scenes use it.
- `createSystem` fix styles `freeze`, `efield` and `electrode/conp`, and the constraint style `recenter`.
- `createSystem` pair styles `lj/sf/coul/dsf` and `lj/sf/coul/long` on the packed pair force, and the top-level `kspace` (`ewald`, `pppm`).
- `createSystem` atom fields `ix`, `iy` and `q`, and the top-level `limit: { speed, omega }`.
- `GravityForce.potentialEnergy`.
- `PackedPairForce` option `clamp`.
- Fix styles may declare `topology: true` to run before the pair style; pair styles may declare `longRange`; the build context carries `frozen`, `charged`, `molecules`, `weights`, `bonded`, `coulomb`, `kspace` and `field`.

### Upgrade notes
- Replace `CanvasRenderer` options with a `look`, `viewX` and `viewY` with `origin`, and call `renderer.render(sim)`; see [Renderers](docs/reference.md#renderers).
- Pass mount's water slab `renderer` as `{ palette, sizes }`: rename `bg` to `background`, drop `guide`, `waterLine`, `NaLine`, `ClLine` and the profile sizes (`profileAlpha`, `pad`, `dash`, `guideLine`, `profWater`, `profIon`).
- Pass the lattice `renderer` as `{ palette: { background, states } }`.
- Replace `handle.setTheme(...)` with `handle.setLook(...)`, passing the whole renderer data.
- Draw side-band gold and profile strips from a scene module wrapping `createWaterSlabScene`; see [Mounting the water slab](docs/scenes.md#mounting-the-water-slab).
- Rename calls to `FiniteFieldForce.energy` and `ConstantPotential.energy` to `potentialEnergy`.
- Check `scene.thermostat` for `null` when running the water slab without a thermostat.

## [0.23.0]

### Changed
- Breaking: thermostats are components added with `sim.addThermostat`, not forces: `ThermalForce`, `BerendsenForce`, `AndersenForce` and `NoseHooverForce` are removed in favour of `LangevinThermostat`, `BerendsenThermostat`, `AndersenThermostat` and `NoseHooverChainThermostat`; `isLangevin` now only marks velocity-acting effects (`FlockForce`).
- Breaking: constraints are `Constraint` instances applied inside the step (holonomic ones after each drift and kick, `GroupRecenter` after the drifts, before the forces) instead of an `apply` call at the end of the step; `sim.addConstraint` refuses other objects.
- Breaking: `FiniteFieldForce` drops `shift` and unwraps x through the new image flags (`store.imageX`); `energy` takes `(store, sim)`.
- Breaking: deep imports moved: `GroupRecenter` is `src/constrain/GroupRecenter.js`, `BondedForce` is `src/force/BondedForce.js`, `csvr.js` is `src/thermostat/csvr.js`; the package exports are unchanged.
- Breaking: the water slab's `thermostat` member is the first of `sim.thermostats` (the gold CSVR by default), and `scene.step()` is `scene.sim.step()`.
- `sim.energy()` adds `heat`, `work`, `conserved` and `epoch` from the new `sim.ledger`; `sim.degreesOfFreedom()` subtracts constraints and keeps the momentum degrees of freedom when a thermostat does not conserve momentum.
- `sim.initVelocities` projects the drawn velocities onto the constraints.
- `sim.removeParticle` asks every force, constraint and set whether the removal is allowed before any of them renumbers.
- Boundaries fold only atoms that left the box.
- The water slab and the electrode slab run on the engine (`RigidBodySet`, `KinematicSite`, the thermostat classes); their trajectories are unchanged up to rounding.

### Added
- `Integrator`, `BAOABIntegrator` (default) and `VelocityVerletIntegrator`; the `integrator` option of `Simulation` and `createSystem`.
- `IntegrableSet`, `AtomSet` and `RigidBodySet` (planar rigid bodies, central-particle form), with `sim.addSet`, `sim.addRigidBodies`, `sim.removeSet` and `sim.setFixed`; `Channel`.
- `Thermostat`, `CSVRThermostat` and `RegionalCSVRThermostat`; every thermostat takes `group` and `every`.
- `Constraint` and `RattleConstraint` (SHAKE and RATTLE).
- `KinematicSite`, an atom moved along a prescribed path whose work is accounted, as LAMMPS `fix move`.
- `Group` and `sim.addGroup`, `EnergyLedger`, `sim.hooks` (`postForce`, `endOfStep`), `sim.timeFs`, and `Force`, the base of every force.
- Image flags `store.imageX` and `store.imageY`, and `store.body` and `store.kinematic`.
- `createSystem` keys `integrator`, `groups`, `constraints` (`shake`) and `rigid`, and fix styles `temp/csvr` and `temp/csvr/regional`.
- Water slab thermostats `'csvr/regional'` (with `region`) and `'nose-hoover'`, or any `Thermostat` instances.

### Upgrade notes
- Replace `new ThermalForce(...)` and `sim.addForce` with `new LangevinThermostat(...)` and `sim.addThermostat`, and likewise for the Berendsen, Andersen and Nose-Hoover forces.
- Make custom constraints subclasses of `Constraint`.
- Set `store.imageX` instead of passing `shift` to `FiniteFieldForce`.
- Update deep imports to the moved paths above.

## [0.22.0]

### Added
- `LatticeSimulation.setHeat(values)`: a per-site temperature factor for the single-site sweeps, so part of a lattice can run hotter.
- `cursor.heat` on the `lattice` mount scene: the cursor is a Gaussian hot spot that melts the order under it, instead of or as well as a field.

## [0.21.0]

### Added
- Per-atom properties, as LAMMPS `fix property/atom`: `ParticleStore.addProperty(name, { type, value })` and `store.properties`, and the `createSystem` key `properties`, with values settable per explicit atom.
- `PairForce` option `indexed`: `force` and `energy` also get the atom indices, so a pair style can read per-atom properties.

## [0.20.0]

### Added
- `stepsPerSweep` on the `lattice` mount scene: one engine step is that fraction of a single-site sweep, so a slow lattice changes a little every frame; `LatticeSimulation.runMoves(moves)` runs part of a sweep, and the single-site sweeps take a move count.

## [0.19.0]

### Added
- Water slab layout `maxScale` (px/Å, default no cap): past it the box keeps its zoom and sits in the middle of the canvas, `offsetPx` in from each side.
- Water slab renderer `offsetPx`: the box and the profiles shift right by it, and the bands beside the box get more gold that continues each electrode's lattice, drawn but not simulated; the mount cursor is off over those bands.

## [0.18.0]

### Added
- The `swendsen-wang` sweep (`swendsenWang`), which resamples every cluster each sweep and so keeps changing the lattice above the critical temperature, where a Wolff sweep of one cluster changes almost nothing.
- `staticFs` on a mount scene sets the simulated time run before the single reduced-motion frame; the `lattice` scene uses its `staticSweeps` option (default 100) instead of 8000 sweeps.

## [0.17.0]

### Added
- Lattice Monte Carlo: `createLattice` with lattice styles `sq`, `tri` and `hex`, models `ising`, `potts` and `latticegas`, and sweeps `metropolis`, `glauber`, `wolff` and `kawasaki`, in any units style, with sample averages (energy, order, susceptibility, heat capacity, Binder cumulant) and a per-site field (`setBias`).
- `registerLatticeStyle`, `registerModelStyle` and `registerSweepStyle`; `Lattice`, `squareLattice`, `triangularLattice`, `honeycombLattice`, `LatticeModel`, `IsingModel`, `PottsModel`, `LatticeGasModel`, `LatticeSimulation` and the sweep functions are exported.
- The `lattice` mount scene, one sweep per step with a cursor that adds a local field, drawn by `createLatticeRenderer` (`LATTICE_THEME`); `createLatticeScene` for scene modules that register their own styles.

### Fixed
- A scene module given to `mount` by URL that imports jiggle no longer breaks the worker: only the copy of jiggle the worker was started with installs the host.

## [0.16.1]

### Fixed
- `special` Coulomb weights follow LAMMPS `coul/dsf`: a special pair gets the damped term less `(1 - w)` times the bare Coulomb, and is left out only when its `lj` weight is 0 too (it was scaled as a whole, and left out whenever `coul` was 0).
- `setSpecial` checks its weights, and a pair force with special pairs refuses particle removal.
- `createSystem` errors name the pair (`'X-Y'`) for bad `buck`, `yukawa` and `soft` coefficients, report a missing `kappa` as a pair key, and say so when `pair`, `bond`, `angle` or a fix is not an object.

## [0.16.0]

### Changed
- Breaking: deep imports moved: `src/scenes/system.js` is `src/input/createSystem.js`, the style registries are in `src/input/registry.js`, `src/forcefields.js` is `src/scenes/forcefields.js`, `compute/rdf.js` and `compute/msd.js` are `compute/RadialDistribution.js` and `compute/MeanSquaredDisplacement.js`, `core/Clock.js` is `core/SimulationClock.js`, and `AttractorForce`, `VortexForce`, `FlockForce`, `BoundaryForce`, `RepulsionForce` and `SpringForce` are in `src/effects`; the package exports are unchanged.
- Breaking: `bonds` and `angles` are reserved in `createSystem`'s `forceField` and can no longer name species.
- `LJForce` and `MorseForce` share the new `PairForce` engine; `MorseForce` gains `cutoff`, `skin`, `potentialEnergy` and an energy shifted to zero at the cutoff.

### Added
- Pair styles `buck`, `yukawa`, `soft`, `wca` and `morse`, with `BuckinghamForce`, `YukawaForce`, `SoftForce` and `PairForce` exported.
- Bonds and angles in `createSystem` (`bond`, `angle`, `bonds`, `angles`, `forceField.bonds`, `forceField.angles`) with the `harmonic` and `fene` bond styles and the `harmonic` angle style, and LAMMPS-style `special` weights for 1-2, 1-3 and 1-4 pairs; `HarmonicBondForce`, `FENEBondForce`, `HarmonicAngleForce` and `SpecialPairs`.
- `registerBondStyle` and `registerAngleStyle`; `setSpecial` on `PairForce` and `CoulombPairForce`.
- Dimension expressions such as `'energy/length^2'` in `createUnits`.
- `BondedForce`, the base of the bonded forces, whose `onRemove` refuses particle removal.

### Fixed
- `AbsorbingBoundary` removes particles through `sim.removeParticle`, so forces and constraints renumber (a pair list with `skin` no longer keeps stale indices).
- `sim.removeParticle` notifies forces before constraints, so a force that refuses the removal throws before any constraint changes.
- `createUnits` throws on dimension names such as `'constructor'` instead of returning `NaN`.

### Upgrade notes
- Update deep imports to the moved paths above.

## [0.15.0]

### Changed
- Breaking: with `pair: null`, `createSystem` species accept only `mass` and `q`; per-species coefficients come from the pair style.

### Added
- `registerPairStyle` and `registerFixStyle`: user pair and fix styles for `createSystem`, with validated keys and unit conversion; the built-in styles are registered the same way.

## [0.14.0]

### Added
- Unit styles `real`, `metal` and `lj`: `createSystem({ units })` converts its input, and `sim.energy()` and `sim.temperature()` report in the style; the engine stays in real units.
- `createUnits(style)`, `UNIT_STYLES`, `COULOMB_K` and the `units` option and property of `Simulation`.

### Fixed
- Water slab sprites and charge halos land on whole device pixels, and `mount` sets the canvas CSS height to its rounded backing height, so outlines stay sharp at fractional zooms and pixel ratios.

## [0.13.0]

### Added
- Water slab renderer size `referenceScale` (px/Å): stroke, shadow, wobble and hatch sizes hold at that zoom and follow the drawing scale, with 1 px line and 2 px hatch floors; 0 (default) keeps them fixed.

## [0.12.0]

### Removed
- The package's `require` entry; Node loads the ESM build with `require`, and `exports` names the types.

### Changed
- Breaking: `new Simulation()` starts with no particles (`count` defaulted to 60).
- Breaking: water slab `forceField.pairs` merge key by key with the default pairs, in either key order, instead of replacing them all; the string `'mix'` removes a default pair.
- Breaking: unknown options throw a `RangeError` naming the key and the accepted ones in `Simulation`, `Simulation.fromMixture` and its groups, `LJForce`, `MorseForce`, `createWaterSlab`, `createElectrodeSlab` and `forceField.pairs` entries; `LJForce` species need a finite `epsilon >= 0` and `sigma > 0`.
- Breaking: `ELECTRODE_FF` has a `pairs` entry, so drop it before passing `ELECTRODE_FF` to `LJForce` as `species`.
- Breaking: `createWaterSlabRenderer` needs `scene.indices`, `scene.relativeProfiles()` and `scene.forceField` from the scene it draws.
- Breaking: sources follow LAMMPS categories (`src/pair`, `src/bond`, `src/kspace`, `src/fix`, `src/compute`, `src/boundary`), so deep imports from `src/forces`, `src/analysis`, `src/constraints` and `src/boundaries` moved; the package exports are unchanged.
- `LJForce` and `MorseForce` cross terms apply whichever order their key names the species; a key naming an unknown species, or a pair given twice, throws, as does a water slab `forceField.pairs` entry given in both orders.
- `createElectrodeSlab` rejects a non-finite `charge`, as an option or in `setCharge`, as the water slab does.
- `BerendsenForce` targets the degrees of freedom `Simulation.temperature()` divides by.
- `ConstantPotential` requires `selfRadius > 0` and a `kspace` solver that uses its `coulomb` kernel.
- `ParticleStore` holds positions, velocities, forces, masses and charges in double precision.
- Water slab states are version 3 and store the resolved `forceField`; a start must equal the scene's, and the error names the first difference. Version 2 starts still load on the charge check.
- The electrode modes, charge and potential setters, validators and fluid placement of both slab scenes live in one module.

### Added
- `createSystem(input)` builds a `Simulation` from one LAMMPS-style input (`units`, `box`, `boundary`, `timestep`, `forceField`, `atoms`, `pair`, `neighbor`, `velocity`, `fixes`, `seed`); unknown keys throw.
- `Simulation.energy()` returns `{ kinetic, potential, total }` in kcal/mol.
- `KCAL_PER_VOLT` (23.0605 kcal/(mol e) per volt).
- `createElectrodeSlab({ forceField })` takes the same shape as the water slab's, and `ELECTRODE_FF.pairs` (empty); the scene's masses, charges and Lennard-Jones terms come from the resolved `scene.forceField`.
- Water slab scenes expose `indices` (store indices per species) and `relativeProfiles()` (bulk-normalised mean profiles at bin centres between the electrodes).

### Fixed
- `Simulation.step` kicks with the forces at the starting positions on the first step, and after particles or forces are added or removed (it used zero).
- Inside the close-contact clamp (r² < 3 Å²) the pair and cursor Lennard-Jones energies continue linearly, so they stay consistent with the clamped force.
- `waterSlabLayout` and mounted water slabs size the box from the scene's gold (`forceField.Au`, `latticeA`), not the default gold.
- `RollingProfile.density` divides a partial last bin by its own width.
- Type declarations: `ParticleStore` is a class, `SpringForce` bonds are `[i, j, restLength?]`, and `MouseForce` (`drag`, `dragMax`, `dragThreshold`) and `PackedPairForce` (`ljPairs`) list all their options, with defaults in the doc comments.

### Upgrade notes
- Pass `count` to `new Simulation()`, or use `addParticle`, `fromMixture` or `createSystem`, where a Simulation relied on 60 default particles.
- Set a default pair (`'Au-Na'`, `'Au-Cl'`) to `'mix'` in `forceField.pairs` where an input relied on its pairs replacing the defaults.
- Fix any option that `Simulation`, `LJForce`, `MorseForce`, `createWaterSlab` or `createElectrodeSlab` now rejects; the error names the accepted ones.
- Load the package with `import`; the `require` entry is gone.
- Update deep imports from `src/forces`, `src/analysis`, `src/constraints` and `src/boundaries` to `src/pair`, `src/bond`, `src/kspace`, `src/fix`, `src/compute` and `src/boundary`, and import `relaxGoldSlab` from `src/scenes/gold.js` (or the package).
- Pass `{ ...ELECTRODE_FF }` without `pairs` where it was used as `LJForce` species.
- Give a custom scene drawn by `createWaterSlabRenderer` the `indices`, `relativeProfiles()` and `forceField` members.

## [0.11.0]

### Added
- `mount` handle `setTheme({ theme, sizes })` and renderer `setTheme`: restyle a running scene without restarting it; the new look is kept for later rebuilds.
- Water slab renderer sizes `shadow` (hard offset shadow in the outline colour), `wobble` (hand-drawn outlines, four variants per species chosen by particle index) and `hatch` (45 degree hatching over the gold), all off by default.
- Water slab theme colours `NaLine` and `ClLine` for the profile lines, so pale atom fills can keep saturated lines; unset, they follow `Na` and `Cl`.

### Changed
- `PPPMForce` computes each charge's stencil once per pass, transforms both field components together and sums `madelung` directly: about 1.5 times faster in the hero box (3.5 to 2.2 ms/step at cutoff 10, accuracy 1e-4) and no second pair table at setup.

## [0.10.0]

### Removed
- `createWaterSlab` options `ionScale`, `waterScale`, `ionMassScale` and `auIon`; they throw and name `forceField`.

### Changed
- The water slab's ions default to ±0.48 e (were ±0.6), 0.8 of the water's charge scale, which stops NaCl clustering at 2.5 mol/kg.
- Stored states are format version 2 and record the charges they were made with; version 1 starts are refused.

### Added
- `createWaterSlab` option `forceField`: explicit charges, masses, Lennard-Jones terms and cross terms per species, defaulting to the exported `WATER_SLAB_FF`; `scene.forceField` holds the resolved model.
- `relaxGoldSlab` option `gold` for the gold Lennard-Jones terms.

### Fixed
- Under `'ewald'` and `'pppm'` the cursor's real-space pairs take the minimum image in x, so it reaches sites across the x boundary.

### Upgrade notes
- Replace `ionScale`, `waterScale` and `ionMassScale` with charges and masses in `forceField` (`{ Na: { ...WATER_SLAB_FF.Na, q: 0.6 }, Cl: { ...WATER_SLAB_FF.Cl, q: -0.6 } }` restores the old ions).
- Replace `auIon: { Na, Cl }` with `forceField: { pairs: { 'Au-Na': Na, 'Au-Cl': Cl } }`, and `auIon: null` with `pairs: {}`.
- Regenerate stored starts with `exportState()`.

## [0.9.0]

### Changed
- `PackedPairForce` wraps pairs across x when the boundary is periodic in x (as the default `PeriodicBoundary` is), and throws a `RangeError` for a box narrower than 2.5 times (cutoff + skin); before, x was treated as walled.

### Added
- Long-range electrostatics in `createWaterSlab`: `coulomb: 'ewald'` or `'pppm'` (default `'dsf'`, unchanged), with `accuracy`, `pppmOrder` and `pppmMesh`, in a box periodic in x and y.
- Finite-field constant potential: under `'ewald'` or `'pppm'` the electrodes are one conductor and a uniform field holds the potential difference, in `chargeMode` `'potential'` and `'thermo'`.
- `EwaldKernel`, `EwaldForce`, `PPPMForce`, `CoulombPairForce` and `FiniteFieldForce`.
- `ConstantPotential` options `kspace` and `field`.
- `PackedPairForce` applies the Ewald exclusion correction for pairs within a molecule.
- `potentialProfile` option `periodic`.

### Upgrade notes
- Pass a `SlabBoundary` to `PackedPairForce`'s simulation to keep x walled.

## [0.8.0]

### Removed
- `createWaterSlab` and `PackedPairForce` options `nearRadius`, `farEvery` and `farScheme` (with the drifting `'hold'` scheme), and `PackedPairForce.invalidateFar()`; see `shellEvery`.
- `NoseHooverForce.xi` and its friction clamp; see the chain below.
- The unused `Particle` class.

### Changed
- `createWaterSlab` splits the Coulomb pairs at the cutoff when the list is built and evaluates the skin shell every `shellEvery`-th step as an impulse (default 2, `1` is exact); this is what the r-RESPA option did at its defaults, now named for what it is and independent of `skin`.
- `createWaterSlab` uses DSF damping `coulombAlpha = 0.2` Å^-1 (was `2 / coulombCutoff`), which halves the Coulomb force error; the electrode charge at a given potential drops by about 20%.
- Constant-potential charges are solved every step by default (`cpmEvery: 1`, was 4 in both slab scenes): holding them made the energy drift.
- `NoseHooverForce` is a Nose-Hoover chain (Martyna-Tuckerman-Klein, `chain: 3`) with Suzuki-Yoshida sub-steps and `energy()`; its chain state is `eta` and `vEta`.
- `Simulation.temperature()` leaves out the two degrees of freedom of the conserved momentum in a fully periodic box without fixed particles.
- `KB` is 0.0019872067 kcal/(mol K), as LAMMPS real units (was 0.001987).
- `RollingProfile` moved to the analysis modules; force-field constants live in their own module (exports unchanged).

### Added
- `createWaterSlab` `chargeMode: 'charge'` (constant charge, `electrodeCharge`, `setElectrodeCharge`) and `'thermo'` (thermo-potentiostat, `thermoTau`), from a 2 x 2 capacitance matrix as LAMMPS `fix electrode`; `cpm.charge`, `cpm.potentialDifference`, `cpm.vacuumCapacitance` and `cpm.energy(store)`.
- `scene.energy()`: kinetic, potential, thermostat heat, cursor work and a conserved energy with an `epoch` counter; `potentialEnergy()` includes the constant-potential and cursor terms, and the mount scene reports `conserved`.
- `scene.potentialProfile()`, `scene.capacitance()` and `profiles.charge`.
- `seed` for both slab scenes, `createRng(seed)`, and `rng` options for `Simulation`, `ThermalForce` and `AndersenForce`.
- `RadialDistribution`, `MeanSquaredDisplacement`, `wham`, `harmonicRestraint`, `yAveragedKernel` and `potentialProfile`.
- `RollingProfile` `weight` option and `density(group, span)`; `Simulation.degreesOfFreedom()`; boundaries declare `periodicX` and `periodicY`.

### Upgrade notes
- Replace `farEvery` with `shellEvery` and drop `nearRadius` and `farScheme`.
- Pass `coulombAlpha: 2 / coulombCutoff` and `cpmEvery: 4` to keep the old water-slab physics.
- Read `vEta[0]` instead of `NoseHooverForce.xi`.
- Set `periodicX` and `periodicY` on custom periodic boundaries.

## [0.7.1]

### Added
- `jiggle.js/worker` entry and a `worker` factory option, for apps whose bundler inlines jiggle.

### Fixed
- Calls and speed changes made while a scene rebuilds reach the new scene.
- Reduced motion: a change during a rebuild no longer cancels it, and errors in the still frame are reported.
- A worker that fails before it starts leaves the page's canvases in place; a canvas that cannot be handed over runs on the main thread; messages the worker cannot receive raise `error` instead of throwing.
- A hidden canvas waits for a width before building; a device pixel ratio change resizes without a rebuild.
- The probe keeps its place after a rebuild at another scale, halo smoothing gets the time since the last draw, and a destroyed handle ignores later calls.

## [0.7.0]

### Added
- `mount(canvas, options)`: runs a scene in a worker started from jiggle's own file, or on the main thread, with fixed-step catch-up paced by the wall clock, a per-frame compute budget, pausing when hidden or off screen, resizing and mouse probe; settings changed through the handle survive rebuilds.
- `createWaterSlabRenderer`, `WATER_SLAB_THEME` and `WATER_SLAB_SIZES`: themable water-slab drawing with charge halos, periodic copies and an optional concentration-profile strip.
- `waterSlabLayout` and the built-in `'waterSlab'` scene module with profile sampling and temperature ramps in simulated time.
- `createWaterSlab` `scene.cursor.charge`.

## [0.6.0]

### Changed
- About 12% faster water slab steps: far Coulomb pairs beyond the cutoff and uncharged sites are skipped, Lennard-Jones pairs store a type index, profiles reuse their histograms, and the constant-potential solve skips the liquid out of reach of the gold.
- `createWaterSlab` integrates the far Coulomb pairs with impulse r-RESPA by default (`farScheme: 'respa'`; `'hold'` keeps the previous reuse of the last far force), so without a thermostat the energy no longer drifts, and its default `skin` is 2.5 Å.
- Gold Lennard-Jones `sigma` in `ELECTRODE_FF` is 2.629 Å (Heinz et al. 2008, was 2.951 Å), and the default `latticeA` of the electrode scene is 2.94 Å to match.

### Added
- `createWaterSlab`: gold electrodes (defaults: `dt` 2 fs, water and ion charge scale 0.6, thermostat every 6th step) with rigid two-dimensional TIP3P-Ewald water and NaCl, damped shifted force Coulomb, constant-potential electrodes, and a probe. `scene.step()` advances one `dt` (default 2 fs); `scene.water` lists each molecule's O and H store indices.
- `scene.exportState()` and the `start` and `healSteps` options of `createWaterSlab`: build the scene from a stored equilibrated state for any box up to the stored size, cropped, neutralised and softly healed.
- `createWaterSlab` option `selfRadius` (constant-potential capacitance) and a cursor: `setProbe({ x, y }, steps)` pins an extra Lennard-Jones and Coulomb site (options `cursorSigma`, `cursorEpsilon`, `cursorCharge`, `cursorCutoff`, `cursorGrowSteps`) that acts on every species alike and enters the constant-potential solve; `setProbe` only marks the charges stale; `setCursorCharge(q)` changes the cursor charge.
- `DSFKernel` (damped shifted force 1/r Coulomb, usable as the `ConstantPotential` kernel) and `PackedPairForce` (cell-sorted Verlet-list Coulomb and Lennard-Jones).
- `ConstantPotential` accepts any kernel with `rc`, `rc2`, `probe`, `energy` and `energyR2`.
- `ConstantPotential` option `invertEvery` (and `createWaterSlab` option `cpmInvertEvery`): factorize the matrix every N steps and reuse it in between instead of iterating; `createWaterSlab` `setTemperature(T)`.
- `createWaterSlab` option `auIon`, `AU_ION_3D` and `AU_ION_2D`: explicit gold-ion Lennard-Jones terms from Roncoroni et al. (J. Chem. Phys. 2026), refitted to the 2D scene by umbrella sampling; and `scene.setBias(fn)` for external forces.
- `relaxGoldSlab`: cell and layer relaxation of the bare gold slab. `createWaterSlab` builds both electrodes as one relaxed slab stacked ABAB through the x boundary, and `latticeA` defaults to its relaxed row spacing.
- `RollingProfile.sample(store, indices)` limits the scan to the given store slots.
- `createWaterSlab` options `thermostat` (`'csvr'`, the default, for stochastic velocity rescaling per group, or `'langevin'`) and `tau`.

### Fixed
- A non-finite force no longer spreads from a reset molecule to its neighbours, and the factorized constant-potential solve keeps the previous charges instead of writing NaN.
- `exportState` no longer rounds a y coordinate up to the box height, which dropped that molecule on loading.
- The cursor stays inside the periodic box while it moves across the y boundary, and `setCursorCharge` updates the electrode charges at the next step.

## [0.5.0]

### Breaking
- `ConstantPotential` takes all gold of each electrode in `left` and `right` plus required `planeLeft` and `planeRight`, and recomputes the charged set at every update. Upgrade: pass every gold index and the plane offsets from each electrode's mean x (see the README).

### Added
- Electrode scene option `cpmSites` (`'surface'` default, `'all'`) and the `setCpmSites(mode)` method.

### Changed
- Gold outside the charged set has charge exactly 0.

## [0.4.0]

### Changed
- The electrode scene's probe repulsion no longer acts on electrode atoms, in both charge modes; the probe's Coulomb term still does.

### Added
- `ConstantPotential` force (surface gold layer only in the scene): constant-potential electrodes solved by warm-started conjugate gradients.
- Electrode scene options `chargeMode`, `potential` and `cpmEvery`, and the `setPotential(dV)` method.
- `ScreenedCoulomb2DForce.energyR2(r2)`, a tabulated energy lookup.
