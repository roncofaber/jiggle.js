# Changelog

## [0.4.0]

### Changed
- The electrode scene's probe repulsion no longer acts on electrode atoms, in both charge modes; the probe's Coulomb term still does.

### Added
- `ConstantPotential` force (surface gold layer only in the scene): constant-potential electrodes solved by warm-started conjugate gradients.
- Electrode scene options `chargeMode`, `potential` and `cpmEvery`, and the `setPotential(dV)` method.
- `ScreenedCoulomb2DForce.energyR2(r2)`, a tabulated energy lookup.
