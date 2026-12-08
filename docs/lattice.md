# Lattice Monte Carlo

[README](../README.md) · [Installation](install.md) · [Scenes](scenes.md) · [Building a system](building-a-system.md) · [Reactions](reactions.md) · Lattice Monte Carlo · [Reference](reference.md) · [Units](units.md)

`createLattice` builds a lattice Monte Carlo simulation the way SPPARKS composes one: a lattice, a model (the Hamiltonian) and a sweep (the moves), each a style looked up by name. It works in any units style.

```js
import { createLattice } from 'jiggle.js';

const mc = createLattice({
    units: 'lj',                                     // J, h, epsilon, mu are energies; temperature a temperature
    lattice: { style: 'sq', nx: 64, ny: 64 },        // 'sq' (4 neighbours), 'tri' (6), 'hex' (honeycomb, 3); periodic
    model: { style: 'ising', J: 1, h: 0 },
    sweep: { style: 'wolff' },
    temperature: 2.0,
    init: { style: 'uniform', value: 1 },            // or { style: 'random' } (the default: values equally likely; fraction for two-state models)
    seed: 1,
});
mc.run(200);                                         // sweeps
for (let k = 0; k < 2000; k++) { mc.run(1); mc.sample(); }
mc.averages();   // { energy, order: <|m|>, susceptibility, heatCapacity (in kB), binder, samples }
```

| Model | Coefficients | Hamiltonian | Order |
|-------|--------------|-------------|-------|
| `ising` | `J`, `h` | -J sum s_i s_j - sum (h + b_i) s_i, s = +-1 | magnetisation per site |
| `potts` | `q`, `J`, `h` | -J sum delta(s_i, s_j) - sum (h + b_i) delta(s_i, 0), s = 0 .. q-1 | (q max_k N_k / N - 1)/(q - 1) |
| `latticegas` | `epsilon`, `mu` | -epsilon sum n_i n_j - sum (mu + b_i) n_i, n = 0, 1 | coverage |

The sums run over nearest-neighbour bonds and sites.

- b_i is a per-site field, set with `mc.setBias(array | i => value | null)` in energy units.
- `mc.setHeat(array | i => factor | null)` sets a per-site temperature factor for the single-site sweeps `metropolis`, `glauber` and `kawasaki` (which uses the mean of its two sites). A move at site i is accepted at that factor times the temperature, so a factor above 1 makes a hot spot. It leaves the energy alone, and `averages()` still divides by the uniform temperature. The cluster sweeps throw.

| Sweep | Moves |
|-------|-------|
| `metropolis` | N single-site moves (a flip, or another Potts state), Metropolis acceptance |
| `glauber` | the same with acceptance 1/(1 + exp(dE/kT)) (heat bath for two-state models; for Potts with q > 2, Barker acceptance of a random other state) |
| `wolff` | `clusters` Wolff cluster flips per sweep (default 1), for models whose bond energy depends only on whether the two states match (`ising`, `potts`) with J >= 0; fields and the bias enter through a Metropolis acceptance of each cluster flip |
| `swendsen-wang` | every bond between matching neighbours kept with p = 1 - exp(-dE_bond/kT), then every cluster resampled from its site energies: all N sites per sweep at any temperature; same models as `wolff` |
| `kawasaki` | N exchanges of a random site with a random neighbour, which keeps the number of sites in each state fixed |

- A Wolff sweep is a fixed number of clusters, not "clusters until N sites flipped", because stopping on a count that depends on the cluster sizes samples biased states. Above the critical temperature clusters are small and a Wolff sweep changes almost nothing, so raise `clusters` there or use `swendsen-wang`.
- `averages()` divides by the current kT, so call `mc.resetAverages()` after changing the temperature.
- The Binder cumulant is the usual one for the Ising magnetisation. For coverage and the Potts order it is only the same formula.
- `mc.temperature` can be changed between sweeps. `mc.energy()` and `mc.order()` give the current values, and `mc.sweeps` counts sweeps.
- The pieces are exported too (`squareLattice`, `IsingModel`, `wolff`, `LatticeSimulation`, ...) for use without `createLattice`.

To show a lattice on a canvas, mount it as `scene: 'lattice'` (see [The lattice scene](scenes.md#the-lattice-scene)).

## Adding lattice styles

`registerLatticeStyle`, `registerModelStyle` and `registerSweepStyle` take `{ keys, make }` like the MD registries, with the parameters converted to internal real units. `make(params)` returns a `Lattice`, `make(params, { lattice })` a model, and `make(params, { model })` a sweep function.

A model extends `LatticeModel` with its states (integers from -128 to 127), a bond energy `pair(a, b)`, a site energy `site(i, v, bias)` (bias in kcal/mol) and `order(state)`. Energy changes, totals and every sweep follow from those. A model that overrides `propose(state, i, random)` must keep the proposal symmetric. The Blume-Capel model:

```js
import { createLattice, registerModelStyle, LatticeModel } from 'jiggle.js';

// Blume-Capel: spins -1, 0, +1 with a crystal field D
class BlumeCapelModel extends LatticeModel {
    constructor({ lattice, J, D }) {
        super(lattice);
        Object.assign(this, { J, D, values: [-1, 0, 1] });
    }
    pair(a, b) { return -this.J * a * b; }
    site(i, v, bias) { return this.D * v * v - bias[i] * v; }
    order(state) { return state.reduce((m, s) => m + s, 0) / state.length; }
}

registerModelStyle('blume-capel', {
    keys: { J: 'energy', D: 'energy' },
    make: (params, { lattice }) => new BlumeCapelModel({ lattice, ...params }),
});

const mc = createLattice({
    units: 'lj', lattice: { style: 'sq', nx: 32, ny: 32 },
    model: { style: 'blume-capel', J: 1, D: 0.5 }, sweep: { style: 'metropolis' },
    temperature: 1.2, init: { style: 'uniform', value: 1 }, seed: 1,
});
```

A sweep is `sim => { ... }`, which changes `sim.state` and adds the energy change of what it accepted to `sim.rawEnergy`. `sim.model.delta(state, i, v, sim.bias)` gives the change for one site, and `sim.kT` and `sim.random` give the rest.
