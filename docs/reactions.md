# Reactions and switching

[README](../README.md) · [Installation](install.md) · [Scenes](scenes.md) · [Building a system](building-a-system.md) · Reactions · [Lattice Monte Carlo](lattice.md) · [Reference](reference.md) · [Units](units.md)

Tools that change a running simulation's chemistry. Each is a general tool after its LAMMPS namesake, and you combine them into the model you study:

| Tool | LAMMPS |
|------|--------|
| [Reactions](#reactions) that edit the topology and accept on the energy they cost | `fix bond/react`, `fix bond/break`, `fix bond/create` |
| [Stabilization](#stabilization-and-velocitylimit) after a reaction | `fix nve/limit` |
| [Switches](#switching-over-time) that ramp terms over time | `fix adapt` |
| [Restraints](#restraints) | `fix spring`, `fix restrain` |
| A planar [trigonal term](#trigonal-terms) | |

Every energy they put in or take out goes to `sim.ledger.topology` or the heat, so `conserved` stays meaningful (see [the ledger](reference.md#energy-ledger)). The [worked example](#worked-example-proton-hopping) combines them into proton hopping in water.

- [Moving atoms in a transaction](#moving-atoms-in-a-transaction)
- [Finding candidates](#finding-candidates)
- [Reactions](#reactions): [bondBreak and bondCreate](#bondbreak-and-bondcreate), [stabilization and VelocityLimit](#stabilization-and-velocitylimit)
- [Switching over time](#switching-over-time)
- [Restraints](#restraints)
- [Trigonal terms](#trigonal-terms)
- [Worked example: proton hopping](#worked-example-proton-hopping)

## Moving atoms in a transaction

`setPosition(i, x, y)` and `setVelocity(i, vx, vy)` are topology commands (see [Changing the topology](building-a-system.md#changing-the-topology)). A transaction can put atoms where the product has them, read `tx.dU()` there, and roll back exactly.

- `setPosition` folds the target through the boundary as a step does. Along a periodic axis the image counters take the shortest displacement from the atom's old position, so a hop across the seam keeps unwrapped trajectories continuous whether the target is given folded or not.
- `setPosition` marks the neighbour lists stale. An energy transaction projects the constraints at `dU()` and `commit()` and leaves the atom where it was put, unless a constraint joins it to another atom placed in the same transaction or to a fixed atom; it then takes its mass-weighted share.
- `setPosition` refuses rigid-body members, kinematic atoms and electrode atoms.
- `setVelocity` refuses rigid-body members and fixed atoms. An energy commit counts the kinetic energy it changes.
- `tx.touched()` lists the atoms the commands so far edited (terms, weights, blends, species, charges, positions, velocities, bodies), in index order. Atoms a constraint projection moved are not in it. `topology.inTransaction` says whether a transaction is open.
- Adding or removing atoms inside a transaction throws.
- A transaction begun with `{ work: true }` takes only `setWeight`, `setBlend`, `clearBlend` and force edits. Position and velocity edits need `{ energy: true }`, which measures what they change.

## Finding candidates

`sim.query` finds candidates with minimum images (see [Neighbour query](reference.md#neighbour-query)). A reaction's `candidates` gets it as its second argument.

- `within(i, r)` finds the atoms near an atom.
- `pairs(a, b, rmin, rmax)` finds the pairs of two species in a distance range.
- `distance(i, j)` and `angle(i, j, k)` measure, the angle in degrees at vertex `j`.
- `within` and `pairs` return views of a buffer the next call of either overwrites, so copy what you keep.
- They refuse a negative `r`, a range that is not `0 <= rmin <= rmax`, and an atom index out of range.

## Reactions

`new Reaction(options)` makes instant topology edits accepted by probability or by Metropolis. It is LAMMPS `fix bond/react` without templates: the candidates come from a function, and the edit is code.

- `sim.addReaction(reaction)` runs it from the end-of-step hooks, after the step's second half-kick, every `every` steps.
- `sim.removeReaction(reaction)` stops it and ends its stabilizations. `sim.reactions` lists those added. Both methods are chainable.
- A reaction does not run while `sim.relax` does.

| Option | Default | Meaning |
|--------|---------|---------|
| `every` | `1` | Steps between rounds, a positive integer; convert a time with `Math.round(t / dt)` |
| `candidates(sim, query)` | required | The round's candidates, an iterable of objects of any shape |
| `accept(candidate, sim)` | `null` | A filter applied before choosing, such as an angle criterion |
| `apply(tx, candidate, sim)` | required | The edit, made with the transaction's commands; it leaves the transaction open |
| `choose` | `'one'` | `'one'` or `'all'` (see below) |
| `probability` | `1` | The chance of accepting, drawn once the candidate is found eligible, before the Metropolis test |
| `metropolis` | `null` | `{ temperature, offset = 0 }`: accept with `min(1, exp(-(dU - offset) / kT))`, `dU` from `tx.dU()`, temperature and offset in the units style; the offset is the reaction's free-energy shift |
| `stabilize` | `null` | `{ steps, maxDisplacement, thermostat }` (see [below](#stabilization-and-velocitylimit)) |
| `rng` | `createRng()` | The reaction's own generator or an integer seed; it draws the choices and acceptances, never `sim.rng` |

- `choose: 'one'` tries one candidate at random, and another if its edit touches a held atom.
- `choose: 'all'` tries each in order, skipping those that touch a held atom or an atom an earlier accepted candidate of the round edits.

### A round

1. The round takes the candidates and keeps those `accept` passes.
2. For each candidate tried, `apply` first runs in a plain transaction that is rolled back, to read the atoms it edits before any draw. A candidate that touches an atom a running Switch or stabilization holds is not counted, so it takes no draw.
3. An eligible candidate then passes the probability.
4. Under Metropolis, it is applied again in an energy transaction of its own, and committed or rolled back on its `dU`.
5. Without Metropolis, the round's accepted candidates are applied again in one energy transaction, committed once, so a round with no acceptance evaluates no potential.

Either way, the energy of a committed edit goes to `sim.ledger.topology`.

### What `apply` must do

`apply` runs twice for an accepted candidate, so:

- It must make the same edits for a given state.
- It must not draw from `sim.rng`.
- Its side effects outside the transaction happen at least twice, held and rejected candidates included, and again for a candidate tried a second time (below).
- `tx.dU()` is not available in its first run.

The second run is checked against the first, atom by atom: the atoms edited, their positions, velocities, charges, masses, species, blends and the terms on them. A difference throws, with one exception. Under `choose: 'all'` without Metropolis, the second run follows the edits of the candidates accepted before it in the round. A candidate that also edits their atoms, or leaves its own atoms otherwise than its first run did, depends on them. It is dropped without being counted and gives its atoms back, and the candidates that only its atoms kept out are tried again, `accept` included, on the state the round's commit left.

### Events and stats

- `reaction.on('react', fn)` and `on('reject', fn)` call `fn({ candidate, dU })` once per accepted or rejected attempt. They run after the round's edits are committed or rolled back, with no transaction open, so a listener may start a Switch on the atoms. `dU` is `null` without Metropolis.
- `reaction.stats` holds `attempts`, `accepted`, `rejected` and the last attempt's `dU`.
- `reaction.holds(i)` says whether atom `i` is under one of its stabilizations.

### Refusals

The constructor throws on:

- an unknown option, or a `metropolis` or `stabilize` that is not an object or has an unknown key;
- `every` or `stabilize.steps` that is not a positive integer;
- `choose` other than `'one'` or `'all'`, or `probability` outside 0 to 1;
- `candidates`, `apply`, `accept` or `thermostat` that is not a function;
- a `metropolis` temperature that is not positive, or an offset that is not finite;
- a `maxDisplacement` that is not positive;
- an `rng` that is neither a generator nor an integer.

`reaction.on` refuses an event other than `'react'` or `'reject'`, and a listener that is not a function.

`addReaction` refuses anything but a `Reaction`, a reaction added already, an open topology transaction, and a stabilization thermostat under `VelocityVerletIntegrator`, which has no thermostat step.

During a round, these throw:

- `candidates` that returns no iterable;
- an `apply` that closes the transaction, or that edits other atoms or leaves them otherwise when applied again;
- a `thermostat` function that returns no `Thermostat`;
- a step with a transaction open.

### bondBreak and bondCreate

Two ready-made reactions, run with `sim.addReaction` like any other, with `choose: 'all'` and the energy of each edit in the ledger:

- `bondBreak({ type, rmax, probability = 1, every = 1, rng })` (LAMMPS `fix bond/break`): each atom picks its longest bond of the type longer than `rmax`, a length in the units style. A bond whose two atoms both picked it breaks with the probability, and the angle and trigonal terms over the bond go with it.
- `bondCreate({ species: [a, b], rmin = 0, rmax, type, probability = 1, maxBonds = Infinity, every = 1, rng })` (LAMMPS `fix bond/create`): each atom of a pair of species `a` and `b` from `rmin` to `rmax` apart picks its nearest such partner that it is not bonded to, when both have fewer than `maxBonds` bonds of the type. A pair that picked each other bonds with the probability.

They refuse an unknown option, a `type` that is not a string, a negative `rmin` or `rmax`, `rmax` below `rmin`, `species` that is not two names, and a `maxBonds` that is not a positive integer. A bond type the topology does not define throws at the first round.

Beads that bond on contact into chains of at most two bonds each, and break when stretched:

```js
import { createSystem, bondCreate, bondBreak } from 'jiggle.js';

const atoms = Array.from({ length: 36 }, (_, k) => ({ species: 'A', x: 2 + 3 * (k % 6), y: 2 + 3 * Math.floor(k / 6) }));
const sim = createSystem({
    units: 'lj',
    box: { width: 18, height: 18 },
    timestep: 0.005,
    forceField: { A: { mass: 1, epsilon: 1, sigma: 1 }, bonds: { AA: { K: 50, r0: 1.1 } } },
    atoms,
    pair: { style: 'lj/cut', cutoff: 2.5 },
    bond: { style: 'harmonic' }, bonds: [],
    fixes: [{ style: 'langevin', temperature: 1, damp: 1 }],
    velocity: { temperature: 1, seed: 1 },
    seed: 1,
});
const create = bondCreate({ species: ['A', 'A'], rmax: 1.3, type: 'AA', maxBonds: 2, every: 20, rng: 1 });
const stretch = bondBreak({ type: 'AA', rmax: 1.45, every: 20, rng: 2 });
sim.addReaction(create).addReaction(stretch);
for (let s = 0; s < 4000; s++) sim.step();
console.log(`${sim.topology.tables.bond.count} bonds: ${create.stats.accepted} made, ${stretch.stats.accepted} broken`);
```

### Stabilization and VelocityLimit

With `stabilize: { steps, maxDisplacement, thermostat = null }`, the atoms an accepted edit touched are stabilized for `steps` steps, like `fix bond/react`'s stabilization:

- They are put in a group with a `VelocityLimit` of `maxDisplacement`, a length in the units style that bounds the displacement per step approximately.
- If `thermostat` is given, the thermostat that `thermostat(group, sim)` returns is added alongside the simulation's own for that time.
- Reactions skip the atoms meanwhile.
- The simulation's thermostats keep acting on them. LAMMPS takes them out of the thermostatted group instead.
- While a thermostat on a group runs, `sim.momentumDof()` is 0, so a global thermostat targets two more degrees of freedom for the stabilization's duration. The ledger keeps the jump this gives a global Nosé-Hoover chain's reservoir, and a removed stabilization chain's reservoir, so `conserved` stays continuous.

`new VelocityLimit({ group, maxDisplacement })` caps the speed of the group's atoms at `maxDisplacement / dt` (LAMMPS `fix nve/limit xmax`).

- It caps once a step, between the drifts after the thermostats, where only the kinetic energy changes, so the heat it tallies (the kinetic energy removed) is exact.
- The displacement bound is therefore approximate: the kicks around the cap let a step exceed `maxDisplacement` (Å) by about `dt² |F| / m`.
- It does not hold atoms back from forces past velocity Verlet's stability limit. For an edit that creates overlaps, run `sim.relax` or use a smaller `dt`.
- It caps free atoms only, leaving rigid-body members, fixed and kinematic atoms alone, so a stabilization of atoms in rigid bodies limits nothing.
- An atom held by holonomic constraints is slowed with every atom they join it to, by one factor, which keeps their velocities on the constraints.
- `group` is a `Group`, a name of `sim.groups` or atom indices, copied at `sim.addVelocityLimit(limit)`.
- `sim.removeVelocityLimit(limit)` keeps its heat in the ledger. `sim.velocityLimits` lists the limits, those of running stabilizations included.
- In `createSystem`, the fix style `nve/limit` (`{ style: 'nve/limit', group, xmax }`, `xmax` in length) adds one (see [Fixes](building-a-system.md#fixes)).

It refuses an unknown option, a `maxDisplacement` that is not positive and a `group` of another kind. At `addVelocityLimit` it refuses a limit added already, an unknown group name, an atom index out of range, and a holonomic constraint that holds atoms of the group but lists no atom pairs. A holonomic constraint without `pairs` is read through `dof(group)`: one that reports 0 for the group is taken to hold none of its atoms.

## Switching over time

`new Switch({ duration, shape, terms, charges, blends, restraints, onDone })`, started with `sim.addSwitch(sw)`, ramps quantities over `duration` (LAMMPS `fix adapt`): bonded term weights (`topology.setWeight`), charges, pair blends between two species (`topology.setBlend`) and restraint entries. The work each step's change does at fixed positions goes to `sim.ledger.topology` (see [Switch](reference.md#switch)). The commands it uses, `setWeight`, `setBlend`, `clearBlend` and `begin({ work: true })` with `tx.book(dU)`, are in [Topology and TermTable](reference.md#topology-and-termtable).

A reaction and a Switch combine. The reaction makes an instant edit and accepts on its `dU`, and a Switch started from its `'react'` event brings terms in from weight 0 over time, as the worked example does.

## Restraints

`RestraintForce({ entries })` holds atoms with harmonic restraints, `E = w (k/2) (r - r0)^2`:

- a tether of an atom to a point, `{ atom, point: { x, y }, k, r0 = 0, w = 1 }` (LAMMPS `fix spring tether`);
- a distance restraint between two atoms, `{ atoms: [i, j], k, r0, w = 1 }` (LAMMPS `fix restrain bond`).

`restraint.set(index, changes)` edits an entry with its energy change accounted, and a Switch can ramp an entry. In `createSystem`, the fix style `restrain` (`{ style: 'restrain', entries }`) takes the entries in the units style. See [RestraintForce](reference.md#restraintforce) for the units and refusals.

## Trigonal terms

The `trigonal` term kind, style `cosine`, holds three ligands 120° apart around a centre in the plane: `E = K |u1 + u2 + u3|^2`, with the `u` the unit vectors from the centre to the ligands. It is the 2D form of a planar centre such as a hydronium.

Three harmonic angles leave a false minimum with every ligand on one side at any `theta0`: at 120°, the ligands at 0°, 80° and 160°. With the hydronium's 113.4° they cannot all hold in the plane. This term has neither problem.

It is given in `createSystem` as `trigonal`, `trigonals` and `forceField.trigonals`, and edited with `addTerm('trigonal', [centre, l1, l2, l3], type)`, `removeTerm` and `defineTrigonalType` (see [Bonds and angles](building-a-system.md#bonds-and-angles)).

## Worked example: proton hopping

Proton hopping in water by MOBHY (Lazaridis and Hummer, J. Chem. Inf. Model. 2017), with the hydroxide's hole hopping the same way (Dutta and Lazaridis, J. Phys. Chem. B 2024). Six flexible SPC/Fw waters lie between a hydronium and a hydroxide built by hand, and every 1.7 ps a hop is tried for each ion.

The interval and the offsets are illustrative choices for a small, slow demonstration, not the papers' calibration. MOBHY attempts hops every 10 steps and calibrates C for its own models: 20 kcal/mol for its svH3O hydronium, and 35 for its three-auxiliary-particle hydroxide, not the 2-site hydroxide used here. The example reproduces no measured proton diffusion.

- The candidates are the pairs of a donor and an acceptor oxygen within 2.9 Å, from `query.pairs`: a hydronium giving to a water, or a water giving to the hydroxide. The donor's hydrogen nearest the acceptor is the one that moves.
- `accept` keeps the candidates whose O-H...O angle is at least 90°.
- `apply` moves the hydrogen to one bond length from the acceptor, along the line from it, and zeroes its velocity as MOBHY does. It changes the two molecules' species, bonds, angles and trigonal term, so donor and acceptor swap kinds.
- The hop is accepted by Metropolis at 300 K with offset C = 20 kcal/mol for the hydronium and 35 kcal/mol for the hydroxide.
- The atoms a hop touched are stabilized for 100 fs with a displacement limit of about 0.03 Å per 0.5 fs step, and a Langevin thermostat of their own at 300 K (damping 10 fs).

The parameters are SPC/Fw for water (Wu, Tepper and Voth, J. Chem. Phys. 2006), the hydroxide of the Netz group (J. Chem. Phys. 2016) and the hydronium of Kusaka et al. (J. Phys. Chem. B 2003).

- Their bond and angle constants are given as (k/2)(x - x0)². jiggle's harmonic styles are K (x - x0)², as in LAMMPS, so K = k/2.
- In the plane, the hydronium's angle constant k = 79.0263 kcal/(mol rad²) acts on the three gaps between its hydrogens, (k/2) Σ (gap - 120°)². The `cosine` trigonal is (K/2) Σ (gap - 120°)² to second order, so K = k matches its small-oscillation stiffness.

The angle and trigonal terms a hop adds start at weight 0, and a Switch started from the `'react'` event brings them in over 100 fs, with its work in the ledger.

- Added at full weight, their strain at the moment of the hop (tens of kcal/mol, with the new molecule's hydrogens off their angles) would reject nearly every hop. The Metropolis test therefore sees the change of the pair and bond energies, less the strain of the angle and trigonal terms the hop removes.
- That Switch puts some 50 kcal/mol into the few atoms of a hop. The stabilization gives them a thermostat of their own, which drains it where it lands instead of through the whole system's weak Langevin. It roughly halves the excess temperature of the 26 atoms in the 200 fs after a hop.
- The ions never neutralise each other here, since a hydronium next to the hydroxide is not a candidate.

```js
import { createSystem, Reaction, Switch, LangevinThermostat } from 'jiggle.js';

const dt = 0.5;                                           // fs
const MOLECULE = {
    water:     { O: 'Ow', H: 'Hw', bond: 'OHw', r0: 1.012, arms: [-56.62, 56.62] },
    hydroxide: { O: 'Oh', H: 'Ho', bond: 'OHh', r0: 1, arms: [0] },
    hydronium: { O: 'O3', H: 'H3', bond: 'OH3', r0: 0.982, arms: [0, 120, 240] },
};
const KIND = { Ow: 'water', Oh: 'hydroxide', O3: 'hydronium' };
const GIVES = { hydronium: 'water', water: 'hydroxide' }, TAKES = { water: 'hydronium', hydroxide: 'water' };

// A hydronium, six waters and a hydroxide on a 4 x 2 grid 2.9 A apart
const atoms = [], bonds = [], angles = [], trigonals = [];
['hydronium', 'water', 'water', 'water', 'water', 'water', 'water', 'hydroxide'].forEach((kind, k) => {
    const m = MOLECULE[kind], o = atoms.length, x = 8 + 2.9 * (k % 4), y = 10 + 2.9 * Math.floor(k / 4);
    atoms.push({ species: m.O, x, y });
    for (const arm of m.arms) {
        const a = (97 * k + arm) * Math.PI / 180;
        bonds.push([m.bond, o, atoms.length]);
        atoms.push({ species: m.H, x: x + m.r0 * Math.cos(a), y: y + m.r0 * Math.sin(a) });
    }
    if (kind === 'water') angles.push(['HOH', o + 1, o, o + 2]);
    if (kind === 'hydronium') trigonals.push(['H3O', o, o + 1, o + 2, o + 3]);
});

const sim = createSystem({
    box: { width: 24, height: 24 },
    timestep: dt,
    forceField: {
        Ow: { mass: 15.999, q: -0.82, epsilon: 0.1554, sigma: 3.1655 },
        Hw: { mass: 1.008, q: 0.41, epsilon: 0, sigma: 1 },
        Oh: { mass: 15.999, q: -1, epsilon: 0.01195, sigma: 3.81 },
        Ho: { mass: 1.008, q: 0, epsilon: 0, sigma: 1 },
        O3: { mass: 15.999, q: -0.3818, epsilon: 0.1848, sigma: 3.1655 },
        H3: { mass: 1.008, q: 0.4606, epsilon: 0.01, sigma: 0.8018 },
        bonds: { OHw: { K: 529.581, r0: 1.012 }, OHh: { K: 542.97825, r0: 1 }, OH3: { K: 542.97825, r0: 0.982 } },
        angles: { HOH: { K: 37.95, theta0: 113.24 } },
        trigonals: { H3O: { K: 79.0263 } },
    },
    atoms,
    pair: { style: 'lj/cut/coul/dsf', cutoff: 10, alpha: 0.2 },
    bond: { style: 'harmonic' }, bonds,
    angle: { style: 'harmonic' }, angles,
    trigonal: { style: 'cosine' }, trigonals,
    fixes: [{ style: 'langevin', temperature: 300, damp: 500 }],
    velocity: { temperature: 300, seed: 3 },
    seed: 3,
});

// A donor and an acceptor oxygen within 2.9 A, and the donor's hydrogen nearest the acceptor
const near = (donor, acceptor) => (sim, query) => {
    const p = Array.from(query.pairs(donor, acceptor, 0, 2.9)), out = [];
    for (let k = 0; k < p.length; k += 2) {
        const d = p[k], a = p[k + 1];
        out.push({ d, a, h: sim.topology.partners(d).reduce((h, x) => (query.distance(x, a) < query.distance(h, a) ? x : h)) });
    }
    return out;
};

// Oxygen o and its hydrogens become a molecule of this kind; its new angle or trigonal starts at weight 0
function retype(tx, sim, o, kind) {
    const m = MOLECULE[kind], hs = sim.topology.partners(o);
    for (const t of ['angle', 'trigonal']) for (const { atoms } of sim.topology.terms(t, o)) tx.removeTerm(t, atoms);
    tx.setSpecies(o, m.O);
    for (const h of hs) {
        tx.setSpecies(h, m.H);
        tx.removeBond(o, h);
        tx.addBond(m.bond, o, h);
    }
    const term = kind === 'water' ? ['angle', [hs[0], o, hs[1]], 'HOH'] : kind === 'hydronium' ? ['trigonal', [o, ...hs], 'H3O'] : null;
    if (term) {
        tx.addTerm(...term);
        tx.setWeight(term[0], term[1], 0);
    }
}

// The hydrogen goes to one bond length from the acceptor, along the line from it
function apply(tx, { d, a, h }, sim) {
    const { x, y, species } = sim.store, from = GIVES[KIND[species[d]]], to = TAKES[KIND[species[a]]];
    const [dx, dy] = sim.boundary.minImage(x[h] - x[a], y[h] - y[a], sim), s = MOLECULE[to].r0 / Math.hypot(dx, dy) - 1;
    tx.removeBond(d, h);
    tx.addBond(MOLECULE[to].bond, a, h);
    tx.setPosition(h, x[h] + s * dx, y[h] + s * dy);
    tx.setVelocity(h, 0, 0);
    retype(tx, sim, d, from);
    retype(tx, sim, a, to);
}

// The terms a hop added come in over 100 fs
const fadeIn = ({ candidate: { d, a } }) => sim.addSwitch(new Switch({
    duration: 100,
    terms: [d, a].flatMap(o => ['angle', 'trigonal'].flatMap(kind => sim.topology.terms(kind, o).map(({ atoms }) => ({ kind, atoms, from: 0, to: 1 })))),
}));
const hop = (donor, acceptor, offset, rng) => new Reaction({
    every: Math.round(1700 / dt),
    candidates: near(donor, acceptor),
    accept: ({ d, a, h }, sim) => sim.query.angle(d, h, a) >= 90,
    apply,
    metropolis: { temperature: 300, offset },
    stabilize: {
        steps: Math.round(100 / dt), maxDisplacement: 0.03,
        thermostat: group => new LangevinThermostat({ temperature: 300, gamma: 0.1, group }),     // damping 10 fs
    },
    rng,
}).on('react', fadeIn);
const proton = hop('O3', 'Ow', 20, 1), hole = hop('Ow', 'Oh', 35, 2);

sim.relax();
sim.addReaction(proton).addReaction(hole);
const start = sim.energy().conserved;
for (let s = 0; s < 20000 / dt; s++) sim.step();
const tried = proton.stats.attempts + hole.stats.attempts;
console.log(`hops in 20 ps: ${proton.stats.accepted} of the hydronium, ${hole.stats.accepted} of the hydroxide, of ${tried} tried`);
console.log(`conserved drift: ${(sim.energy().conserved - start).toFixed(2)} kcal/mol, with ${sim.ledger.topology.toFixed(0)} kcal/mol booked by the hops and switches`);
```

It prints the hops each ion made over the 20 ps and the drift of `conserved`, next to the energy the hops and their Switches put in `sim.ledger.topology`, and takes about a second.

- `every` and `stabilize.steps` count steps, so the times are divided by `dt`.
- `apply` reads only the state and edits only through `tx`, so its two runs agree.
- Each ion tries one hop per round, from its own reaction and generator.
- A hop's atoms are held by its Switch and stabilization while they last, so neither reaction picks them meanwhile.
