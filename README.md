# jiggle.js

[![CI](https://github.com/roncofaber/jiggle.js/actions/workflows/ci.yml/badge.svg)](https://github.com/roncofaber/jiggle.js/actions/workflows/ci.yml) [![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Two-dimensional molecular dynamics for the browser and Node.

jiggle reads LAMMPS-style input, integrates it with Langevin dynamics and draws it on a canvas. It is a single ES module with no runtime dependencies.

## Features

- LAMMPS-style input with `real`, `metal` and `lj` units, pair, bond and angle styles, and your own styles
- BAOAB and velocity Verlet integrators; Langevin, CSVR, Nosé-Hoover, Berendsen and Andersen thermostats; SHAKE, RATTLE and rigid bodies
- Damped shifted force, Ewald and PPPM electrostatics, and constant-potential electrodes
- Editable topology, Monte Carlo reactions and smooth switching between force fields
- Ising, Potts and lattice gas Monte Carlo on square, triangular and honeycomb lattices
- WebGL2 rendering with a 2D canvas fallback, and ready-made scenes that run in a worker
- g(r), mean squared displacement, density profiles and WHAM

## Installation

jiggle is not on npm yet. Install it from GitHub:

```sh
npm install github:roncofaber/jiggle.js
```

or copy [`dist/jiggle.esm.js`](dist/jiggle.esm.js) into your site. See [Installation](docs/install.md) for the other builds.

## Usage

Run a simulation in Node or the browser:

```js
import { createSystem } from 'jiggle.js';

const sim = createSystem({
    units: 'real',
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
console.log(sim.temperature(), sim.energy().total);
```

Mount a ready-made scene on a canvas:

```js
import { mount } from 'jiggle.js';

const handle = mount(document.querySelector('canvas'), { scene: 'waterSlab' });
handle.call('setTemperature', 350);
```

## Documentation

- [Installation](docs/install.md): builds, package and bundlers
- [Building a system](docs/building-a-system.md): `createSystem`, its input keys, drawing and custom styles
- [Scenes](docs/scenes.md): `mount` and the water, electrode and lattice scenes
- [Reactions and switching](docs/reactions.md): topology edits, reactions and switches
- [Lattice Monte Carlo](docs/lattice.md): `createLattice`, models and sweeps
- [Reference](docs/reference.md): the full API by category
- [Units and constants](docs/units.md)

Types for the whole API are in [`dist/jiggle.d.ts`](dist/jiggle.d.ts).

## Demos

```sh
npm run demo
```

Then open <http://localhost:3000/demo/>.

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md). Changes are listed in the [changelog](CHANGELOG.md).

## License

[MIT](LICENSE) © 2026 Fabrice Roncoroni
