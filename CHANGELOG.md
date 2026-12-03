# Changelog

## [Unreleased]

### Changed
- The electrode scene's probe repulsion no longer acts on gold atoms; the probe's Coulomb term still does.

## [0.4.0]

### Added
- `ConstantPotential` force (surface gold layer only in the scene): constant-potential electrodes solved by warm-started conjugate gradients.
- Electrode scene options `chargeMode`, `potential` and `cpmEvery`, and the `setPotential(dV)` method.
- `ScreenedCoulomb2DForce.energyR2(r2)`, a tabulated energy lookup.
