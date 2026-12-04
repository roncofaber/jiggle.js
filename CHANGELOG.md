# Changelog

## [0.6.0]

### Changed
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
- `createWaterSlab` options `thermostat` (`'csvr'`, the default, for stochastic velocity rescaling per group, or `'langevin'`) and `tau`.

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
