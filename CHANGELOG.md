# Changelog

## [0.6.0]

### Added
- `createWaterSlab`: gold electrodes with rigid two-dimensional TIP3P water and NaCl, damped shifted force Coulomb, constant-potential electrodes, and a probe. `scene.step()` advances one `dt` (default 3 fs); `scene.water` lists each molecule's O and H store indices.
- `scene.exportState()` and the `start` and `healSteps` options of `createWaterSlab`: build the scene from a stored equilibrated state for any box up to the stored size, cropped, neutralised and softly healed.
- `createWaterSlab` options `selfRadius` (constant-potential capacitance), `probeCutoff` and `probeCore`: the probe has its own 16 Å damped shifted force kernel with a clamped core, used in the constant-potential solve; `setProbe` only marks the charges stale. `probeLiquidScale` and `probeStiffness` tune the probe's pull on the liquid and its soft repulsion.
- `DSFKernel` (damped shifted force 1/r Coulomb, usable as the `ConstantPotential` kernel) and `PackedPairForce` (cell-sorted Verlet-list Coulomb and Lennard-Jones).
- `ConstantPotential` accepts any kernel with `rc`, `rc2`, `probe`, `energy` and `energyR2`.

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
