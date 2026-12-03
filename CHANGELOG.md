# Changelog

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
