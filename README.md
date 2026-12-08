# jiggle.js

[![CI](https://github.com/roncofaber/jiggle.js/actions/workflows/ci.yml/badge.svg)](https://github.com/roncofaber/jiggle.js/actions/workflows/ci.yml) [![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Two-dimensional molecular dynamics for the browser and Node, in LAMMPS units. jiggle builds a simulation from an input that reads like a LAMMPS input file, runs it with a BAOAB Langevin integrator, and draws it on a canvas. It ships ready-made scenes, which `mount` runs in a worker at the same simulated pace on any screen: water and NaCl between constant-potential gold electrodes, with long-range electrostatics, and lattice Monte Carlo (Ising, Potts, lattice gas) beside the MD engine. One ES module, no runtime dependencies.

## Install

jiggle is not on npm yet. There are two ways to get it:

- copy [`dist/jiggle.esm.js`](dist/jiggle.esm.js) into your site and import it; that one file is the whole library and starts its own worker. Keep a note of the version it came from (`package.json`, `CHANGELOG.md`).
- `npm install github:roncofaber/jiggle.js` (add `#<commit>` to pin one), then `import { createSystem } from 'jiggle.js'` (ESM only; with a bundler, see [Worker](docs/scenes.md#worker)).

`dist/jiggle.esm.min.js` is the same library minified, with a source map beside it; copy both and import it in place of `jiggle.esm.js` (a scene module must then import the same file).

A script tag can load `dist/jiggle.umd.js`, which defines a global `Jiggle` and runs scenes on the main thread.

## Quick start

Run a scene on a canvas. `mount` handles the frame loop, the worker, resizing, pausing off screen and the mouse:

```js
import { mount } from './jiggle.esm.js';

const handle = mount(document.querySelector('canvas'), {
    scene: 'waterSlab',
    options: { potential: 9.2 },          // electrode potential difference, kcal/(mol e): 0.4 V
});
handle.call('setTemperature', 350);       // K
handle.on('stats', s => console.log(`${s.simSpeed.toFixed(2)} ps/s`));
```

The quick starts import `'./jiggle.esm.js'` when you copied the file and a bare `'jiggle.js'` when you installed the package; a browser without a bundler needs the first form or an import map.

Or build a system and step it yourself, in the browser or in Node:

```js
import { createSystem } from 'jiggle.js';

const sim = createSystem({
    units: 'real',                        // Å, fs, kcal/mol, amu, e, K
    box: { width: 60, height: 60 },
    boundary: 'p p',
    timestep: 2,
    forceField: { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 } },
    atoms: { Ar: 100 },
    pair: { style: 'lj/cut', cutoff: 8.5 },
    velocity: { temperature: 120, seed: 1 },
    fixes: [{ style: 'langevin', temperature: 120, damp: 100 }],
    seed: 1,
});
for (let i = 0; i < 1000; i++) sim.step();
console.log(sim.temperature(), sim.energy().total);   // K, kcal/mol
```

Unknown keys throw and name the accepted ones, so a typo never passes silently. To draw a system like this one, see [Drawing a system](docs/building-a-system.md#drawing-a-system).

## Features

- **Input like LAMMPS:** `createSystem` with `real`, `metal` and `lj` units; pair styles `lj/cut`, `lj/cut/coul/dsf`, `lj/sf/coul/dsf`, `lj/sf/coul/long`, `buck`, `yukawa`, `soft`, `wca`, `morse`; harmonic and FENE bonds, harmonic angles and special-bond weights; your own styles through registries.
- **Dynamics:** BAOAB and velocity Verlet; Langevin, CSVR (global and regional), Nosé-Hoover chain, Berendsen and Andersen thermostats on any group; SHAKE and RATTLE; planar rigid bodies; an energy ledger whose conserved quantity stays flat under a thermostat.
- **Electrostatics:** damped shifted force, Ewald and PPPM; finite fields; constant-potential electrodes, as LAMMPS `fix electrode`.
- **Drawing:** one `CanvasRenderer` for any system, driven by a look described as data (marks, selections, encodings), on WebGL2 with a 2D canvas fallback.
- **Scenes:** the water slab (themable, with stored starts) and the lattice scene, which `mount` runs in a worker, as it does your own scene module; the electrode slab, a simpler single-site sibling, runs headless.
- **Lattice Monte Carlo:** square, triangular and honeycomb lattices; Ising, Potts and lattice gas; Metropolis, Glauber, Kawasaki, Wolff and Swendsen-Wang sweeps.
- **Analysis:** rolling profiles, g(r), mean squared displacement, WHAM, umbrella restraints.
- **Reproducible:** every random number comes from a seeded generator when a seed is given.

## Documentation

| Page | Covers |
|------|--------|
| [Scenes](docs/scenes.md) | `mount` (options, speed, worker, handle, events, observing), the water slab, the electrode slab, the lattice scene |
| [Building a system](docs/building-a-system.md) | `createSystem` and every input key, bonds and angles, drawing, adding styles, per-atom properties |
| [Reactions and switching](docs/reactions.md) | `Reaction`, `bondBreak` and `bondCreate`, stabilization and `VelocityLimit`, `Switch`, restraints, trigonal terms, a proton-hopping example |
| [Lattice Monte Carlo](docs/lattice.md) | `createLattice`, models, sweeps, adding lattice styles |
| [Reference](docs/reference.md) | `Simulation`, `ParticleStore`, forces by LAMMPS category, dynamics, renderers, analysis |
| [Units and constants](docs/units.md) | Unit styles, constants, and the units the scenes use |

The full API is typed in [`dist/jiggle.d.ts`](dist/jiggle.d.ts). Older links into this README: Mount a scene, The water slab and The electrode slab are in [Scenes](docs/scenes.md); Building a system, Lattice Monte Carlo and Reference have their own pages; Development is in [Contributing](CONTRIBUTING.md).

## Demos

`npm run demo` serves the repository on port 3000 (through `npx serve`, fetched on first use); open `demo/index.html` for the binary mixture, crystal, flocking and ideal gas demos, the `mount` demo and a playground with live energy graphs and force and thermostat controls.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for setup, the checks a change must pass and the source layout. Changes are listed in [CHANGELOG.md](CHANGELOG.md).

## License

[MIT](LICENSE) © 2026 Fabrice Roncoroni
