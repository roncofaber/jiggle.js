# Contributing

Bug reports, questions and pull requests are welcome at [github.com/roncofaber/jiggle.js](https://github.com/roncofaber/jiggle.js/issues). For a change larger than a fix, open an issue first so we can agree on the approach.

## Setup

jiggle needs Node 22 or later for development; the library itself has no runtime dependencies.

```bash
npm install
npm test          # node:test: physics invariants, golden trajectories, scenes, mount
npm run check-docs  # run the docs' examples, check their links and anchors
npm run build     # rollup -> dist/
npm run ci        # all three, as CI runs them
npm run dev       # rebuild on change
npm run demo      # serve the demos on :3000, then open demo/index.html
```

## Checks a change must pass

- `npm run ci`: the tests, the docs check and the build. CI (GitHub Actions) also fails if `dist/` differs from a fresh build, so run `npm run build` and commit `dist/` with any source change.
- `dist/jiggle.d.ts` is written by hand: update it with any change to the public API.
- Golden trajectories (`tests/golden.test.js`) compare 200 steps of fixed cases with stored positions and velocities, exactly or to 1e-9 relative. A change that is meant to alter a trajectory re-records only the affected cases with `node tests/fixtures/golden/record.mjs <case ...>`, and says why in the commit.
- The water slab's statistics test compares mean temperatures and profiles over independent seeds with `tests/fixtures/golden/statistics.json`, recorded from the scene before the modular rebuild. It must pass unchanged: a failure there means the physics changed.
- Performance: `node bench/waterSlab.bench.mjs --check` exits 1 if a water slab case is more than 10% slower than `bench/baseline.json` (`--record` stores a new baseline on the same machine). `node bench/sfPair.bench.mjs --check` does the same for the `lj/sf/coul/dsf` pair force.
- Tests: add them for a fixed bug or new behaviour, in the existing test file for that part.

## Style

- Inputs read like LAMMPS: one explicit model per species, and unknown options throw a `RangeError` that names the accepted ones.
- Internal units are LAMMPS real; other unit styles are converted at the edges only.
- Comments explain why, not what.
- Commit messages: one imperative, sentence-case subject with no prefix and no trailing period, such as "Add the shifted-force lj/sf/coul/dsf pair style"; a short body only when the reason is not obvious.
- User-visible changes get a line in `CHANGELOG.md` under `[Unreleased]` ([Keep a Changelog](https://keepachangelog.com/)), breaking changes first.

## Source layout

| Folder | Holds |
|--------|-------|
| `src/core` | `Simulation`, `ParticleStore`, `SimulationClock`, `SpecialPairs`, `Group`, `EnergyLedger` |
| `src/integrate` | `Integrator` and its schemes, `IntegrableSet` and its kinds (`AtomSet`, `RigidBodySet`), `Channel` |
| `src/thermostat` | `Thermostat` and its kinds |
| `src/constrain` | `Constraint` and its kinds (`RattleConstraint`, `GroupRecenter`) |
| `src/force` | `Force`, the base of every force, and `BondedForce` |
| `src/input` | `createSystem`, `createLattice`, the style registries and the built-in styles |
| `src/pair`, `src/kspace`, `src/bond`, `src/angle`, `src/fix`, `src/compute`, `src/boundary` | The building blocks, by LAMMPS category |
| `src/lattice` | Lattice Monte Carlo: lattices, models, sweeps and `LatticeSimulation` |
| `src/scenes` | Ready-made scenes (water slab, electrode slab) and their force fields |
| `src/effects` | Non-physical demo forces |
| `src/renderers`, `src/mount` | Drawing, and running a scene on a canvas with its worker |
| `src/utils` | Units, random numbers, cell list, mixing rules, FFT and other helpers |

A file holding a class is named after it in PascalCase (`LJForce.js`); a module of functions is named in camelCase after its main function or topic (`createSystem.js`, `wham.js`, `units.js`).

## Build outputs

The build writes `jiggle.esm.js`, `jiggle.esm.min.js` with its source map, `jiggle.umd.js` and `jiggle.worker.js` to `dist/`; [Installation](docs/install.md) says what each is for. `jiggle.d.ts` sits beside them but is written by hand.

## Demos

`demo/index.html` (served with `npm run demo`) links the binary mixture, crystal, flocking and ideal gas demos, the `mount` demo and the playground, with live energy graphs, force and thermostat sliders, and the Electrode preset (surface charge, screening length, coupling and electrode-mode controls).

## Performance

The website hero (3551 atoms, rigid water, constant-potential gold) steps in about 0.55 ms in Node, and its frame takes about 0.3 ms on a GPU. In a step, the packed pair force takes 40-50% and its Verlet-list rebuilds 15% (35% while the cursor stirs the water). The pair kernels run at about 4.4 ns per pair, close to what plain JavaScript reaches: interleaved memory layouts, larger tables, branchless loops and other skins were measured and gave nothing.

Measured and not adopted: deferring rebuilds by evaluating the few fast-moving sites from a separate list (about -20% per step with the cursor, -4% without) costs too much complexity for the gain.

Possible future work, if a larger system needs it:

- WebAssembly SIMD for the pair kernel: two doubles or four floats per instruction, an estimated 2-3x on the kernel and about 1.5x per step. It needs a second toolchain (Rust or C) and a second copy of the kernel kept in step with the JavaScript one. Prototype and measure it before committing.
- Threads: workers sharing memory through `SharedArrayBuffer`, which needs the page to be cross-origin isolated (`Cross-Origin-Opener-Policy` and `Cross-Origin-Embedder-Policy` headers). Synchronising every step costs tens of microseconds, so it pays only for systems about ten times the hero's, and it keeps a seed's trajectory only if forces are summed in a fixed order.
- WebGPU compute for systems of 10^5 atoms and more: a rewrite of the engine rather than an optimisation.
