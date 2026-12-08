# Units and constants

[README](../README.md) · [Installation](install.md) · [Scenes](scenes.md) · [Building a system](building-a-system.md) · [Reactions](reactions.md) · [Lattice Monte Carlo](lattice.md) · [Reference](reference.md) · Units

## Unit styles

The engine works in LAMMPS "real" units only: distance Å, time fs, energy kcal/mol, mass amu, charge e, force kcal/(mol·Å), temperature K. Other styles are translated at the edges: `createSystem({ units })` converts its input once, and `sim.energy()` and `sim.temperature()` report in that style, while `sim.store`, `sim.dt` and every force, fix and scene stay in real units (`sim.units.toUser(dim, v)` converts what you read from them). `sim.kineticEnergy()` is in the internal amu Å²/fs².

| Style | Length | Time | Mass | Energy | Charge | Temperature |
|-------|--------|------|------|--------|--------|-------------|
| `real` | Å | fs | amu | kcal/mol | e | K |
| `metal` | Å | ps | amu | eV (`KCAL_PER_VOLT` kcal/mol) | e | K |
| `lj` | σ | τ | m | ε | q* | T* |

`lj` takes σ = 1 Å, ε = 1 kcal/mol and m = 1 amu, so τ = 1/√`FORCE_CONV` ≈ 48.89 fs, T* = kB T/ε and q* = q √`COULOMB_K`. `createUnits(style)` returns the converter for dimensions `length`, `time`, `mass`, `energy`, `charge`, `temperature`, `velocity`, `force`, `inverseLength` and `frequency`; `UNIT_STYLES` holds the factors.

## Constants

| Constant | Value | Description |
|----------|-------|-------------|
| `KB` | `0.0019872067` | Boltzmann constant, kcal/(mol·K), as LAMMPS |
| `FORCE_CONV` | `4.184e-4` | (Å/fs)² per (kcal/mol)/amu |
| `KCAL_PER_VOLT` | `23.0605` | kcal/(mol e) per volt, the unit of `potential` in the constant-potential scenes, and kcal/mol per eV |
| `COULOMB_K` | `332.0637` | Coulomb constant, kcal Å/(mol e²) |

Coulomb is the 3D law, U = `COULOMB_K` qi qj / r, between charges confined to the plane, and the Ewald and PPPM sums are the quasi-2D sums of that potential. `ScreenedCoulomb2DForce` is the exception: a genuinely 2D screened interaction, U = C qi qj K0(r/λ).

## Units in the scenes

- The water slab and the electrode slab work in real units: Å, fs, amu, kcal/mol, e.
- An electrode `potential` is in kcal/(mol e). Multiply volts by `KCAL_PER_VOLT`, so a 0.4 V difference is `potential: 0.4 * KCAL_PER_VOLT`.
- `electrodeCharge` and `charge` are in e (`charge` per surface atom).
- Concentration: molality = 55.51 x `pairsPerWater`, so the default `1 / 22` is 2.5 mol/kg. `scene.timeFs` is simulated time in fs.
- An energy in kcal/mol is `1000 / KCAL_PER_VOLT` (43.364) meV, since `KCAL_PER_VOLT` is also kcal/mol per eV.
- The lattice scene speaks the units style of its input (`units: 'lj'` gives reduced temperatures T* = kB T/ε). Its time counts sweeps, not fs.
- `mount`'s `speed` is simulated time per real second in the scene's time unit: fs per second for the water slab (600 fs/s is 0.6 ps/s), sweeps per second for the lattice. See [Time and speed](scenes.md#time-and-speed).
