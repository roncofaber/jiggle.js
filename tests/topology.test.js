import test from 'node:test';
import assert from 'node:assert/strict';
import { ParticleStore, TermTable, Simulation, SpecialPairs, createRng, createSystem } from '../src/index.js';
import { bondStyle, pairStyle } from '../src/input/registry.js';
import { createUnits } from '../src/utils/units.js';

test('atom ids survive swap-removal', () => {
    const s = new ParticleStore(2);
    for (let k = 0; k < 4; k++) s.add({ x: k, y: 0 });
    assert.deepEqual([...s.id.subarray(0, 4)], [0, 1, 2, 3]);
    s.remove(1);
    assert.deepEqual([...s.id.subarray(0, 3)], [0, 3, 2]);
    const i = s.add({ x: 9, y: 0 });
    assert.equal(s.id[i], 4);
});

test('TermTable finds, swap-removes and renumbers terms', () => {
    const bonds = new TermTable({ kind: 'bond', arity: 2 });
    bonds.add(0, [0, 1]); bonds.add(0, [1, 2]); bonds.add(0, [2, 3]);
    assert.equal(bonds.find([1, 0]), 0);
    assert.equal(bonds.termsOf(2).length, 2);
    bonds.removeAt(0);
    assert.equal(bonds.count, 2);
    assert.equal(bonds.find([0, 1]), -1);
    assert.equal(bonds.termsOf(1).length, 1);
    assert.deepEqual(bonds.removeAtom(3).map(t => t.atoms.slice().sort()), [[2, 3]]);
    bonds.add(0, [2, 3]);
    bonds.removeAtom(0);
    bonds.renumber(3, 0);
    assert.ok(bonds.find([2, 0]) >= 0);
    assert.equal(bonds.termsOf(3).length, 0);
    bonds.renumber(2, 2);
    assert.equal(bonds.termsOf(2).length, 2);
    assert.ok(bonds.find([2, 0]) >= 0);
    assert.throws(() => bonds.renumber(2, 0), RangeError);

    const angles = new TermTable({ kind: 'angle', arity: 3 });
    angles.add(1, [0, 1, 2]);
    assert.equal(angles.find([2, 1, 0]), 0);
    assert.equal(angles.find([1, 0, 2]), -1);
});

test('incremental special levels match a from-scratch build after random edits', () => {
    const n = 40, sim = new Simulation({ count: n, rng: createRng(1) }), top = sim.topology, rng = createRng(7);
    assert.equal(top.special(), null);
    const bonds = [], rigid = [];
    const pick = () => Math.floor(rng.random() * n);
    // A bond path through a rigid body counts both ways: 2-1 bonded, 1 in a body with 0, 0-3 bonded.
    const through = new SpecialPairs(4, [[0, 1], [1, 2], [0, 3]], [[0, 1]]);
    assert.deepEqual([through.level(0, 2), through.level(2, 0), through.level(2, 3), through.level(0, 1)], [2, 2, 3, 4]);
    const check = () => {
        const ref = new SpecialPairs(n, bonds, rigid), got = top.special();
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
            if ((got?.level(i, j) ?? 0) !== ref.level(i, j)) assert.fail(`level(${i}, ${j}) is ${got?.level(i, j)}, expected ${ref.level(i, j)}`);
            if (ref.level(i, j) !== ref.level(j, i)) assert.fail(`level(${i}, ${j}) is ${ref.level(i, j)} but level(${j}, ${i}) is ${ref.level(j, i)}`);
        }
    };
    for (let step = 0; step < 300; step++) {
        if (step === 150) for (const g of [[0, 1, 2], [20, 21, 22]]) { rigid.push(g); top._setRigid(g, g); }
        if (step === 250) { top._setRigid(null, rigid.pop()); }
        if (bonds.length && (bonds.length >= 50 || rng.random() < 0.4)) {
            const [i, j] = bonds.splice(Math.floor(rng.random() * bonds.length), 1)[0];
            top._removeTerm('bond', top.tables.bond.find([i, j]));
        } else {
            const i = pick(), j = pick();
            if (i === j || top.has('bond', i, j)) continue;
            bonds.push([i, j]);
            top._addTerm('bond', 0, [i, j]);
        }
        check();
    }
});

const chain = (count, bonds) => {
    const sim = new Simulation({ count, rng: createRng(1) }), top = sim.topology;
    top.defineStyle('bond', bondStyle('harmonic'));
    top.defineBondType('AA', { K: 100, r0: 1 });
    for (let i = 0; i < bonds; i++) top.addBond('AA', i, i + 1);
    return sim;
};

test('a transaction rolls back exactly, also after a command threw', () => {
    const sim = chain(6, 5), top = sim.topology, store = sim.store, b = top.tables.bond;
    top.defineSpecies('A', { mass: 12 });
    top.defineSpecies('B', { mass: 16, q: -0.8 });
    for (let i = 0; i < 6; i++) top.setSpecies(i, 'A');
    const snap = () => ({
        atoms: [...b.atoms.subarray(0, 2 * b.count)], type: [...b.type.subarray(0, b.count)],
        levels: Array.from({ length: 36 }, (_, n) => top.special()?.level(Math.floor(n / 6), n % 6) ?? 0),
        species: store.species.slice(0, 6), mass: [...store.mass.subarray(0, 6)], charge: [...store.charge.subarray(0, 6)],
        epoch: sim.ledger.epoch,
    });
    const before = snap(), versions = { version: top.version, species: top.speciesVersion };
    top.begin().commit();
    assert.deepEqual(snap(), before);
    assert.equal(top.version, versions.version);
    const tx = top.begin();
    tx.removeBond(2, 3);
    tx.setSpecies(3, 'B');
    tx.setCharge(4, 0.5);
    const mid = snap();
    assert.throws(() => tx.addBond('AA', 0, 1), /^RangeError: topology\.addBond: atoms 0 and 1 are already bonded/);
    assert.deepEqual(snap(), mid);
    tx.addBond('AA', 0, 5);
    tx.rollback();
    assert.deepEqual(snap(), before);
    assert.equal(top.version, versions.version + 1);
    assert.equal(top.speciesVersion, versions.species + 1);
    assert.throws(() => tx.commit(), RangeError);
    top.removeBond(0, 1);
    assert.equal(top.version, versions.version + 2);
    assert.deepEqual(top.terms('bond', 1), [{ type: 'AA', atoms: [1, 2] }]);
});

test('bond types and species convert coefficients from the units style', () => {
    const sim = new Simulation({ units: 'metal' }), top = sim.topology, u = createUnits('metal');
    top.defineStyle('bond', bondStyle('harmonic'));
    top.defineBondType('X', { K: 1, r0: 1 });
    assert.deepEqual([...top.coefficients('bond')[0]], [u.toInternal('energy/length^2', 1), u.toInternal('length', 1)]);
    assert.throws(() => top.defineSpecies('C', { mass: 12, epsilon: 1, sigma: 3 }), /unknown option 'epsilon'/);
    top.defineSpecies('C', { mass: 12 });
    assert.throws(() => top.defineStyle('pair', pairStyle('lj/cut')), /before any species/);

    const lj = new Simulation({ units: 'metal' }).topology;
    lj.defineStyle('pair', pairStyle('lj/sf/coul/dsf'));
    lj.defineSpecies('O', { mass: 16, q: -0.8, epsilon: 1, sigma: 3 });
    assert.equal(lj.species('O').epsilon, u.toInternal('energy', 1));
    lj.defineSpecies('H', { mass: 1, q: 0.4 });
});

test('removing a bonded atom keeps the other bonds on the same atoms', () => {
    const sim = chain(6, 4), top = sim.topology, store = sim.store;
    top._setRigid([0, 5], [0, 5]);
    assert.throws(() => top._setRigid(null, [0]), /every member/);
    assert.throws(() => sim.removeParticle(5), /rigid body; dissolve/);
    sim.removeParticle(1);
    const byId = new Set();
    for (let i = 0; i < store.count; i++) for (const { atoms } of top.terms('bond', i)) byId.add(atoms.map(a => store.id[a]).sort().join('-'));
    assert.deepEqual([...byId].sort(), ['2-3', '3-4']);
    const same = bonds => {
        const ref = new SpecialPairs(5, bonds, [[0, 1]]);
        for (let i = 0; i < 5; i++) for (let j = 0; j < 5; j++) assert.equal(top.special().level(i, j), ref.level(i, j), `level(${i}, ${j})`);
    };
    same([[2, 3], [3, 4]]);
    top.addBond('AA', 0, 2);
    same([[2, 3], [3, 4], [0, 2]]);
    sim.addParticle({ x: 0, y: 0 });
    assert.equal(top.special().count, store.count);
    for (let j = 0; j < 6; j++) assert.equal(top.special().level(5, j) + top.special().level(j, 5), 0);
    for (let i = 0; i < store.count; i++) assert.equal(top.indexOf(store.id[i]), i);
    assert.equal(top.indexOf(1), -1);
    const moved = chain(4, 0);
    moved.topology.addBond('AA', 2, 3);
    const version = moved.topology.version;
    moved.removeParticle(0);
    assert.equal(moved.topology.version, version + 1, 'renumbering a bonded atom is a topology change');
});

test('bonds added by command give the same system as bonds in the input', () => {
    const atoms = [[5, 5], [6.4, 5.5], [7.6, 4.6], [9.1, 5.2], [10.2, 4.1], [11.8, 4.7]].map(([x, y], n) => ({ species: n % 2 ? 'B' : 'A', x, y }));
    const bonds = [['AB', 0, 1], ['AB', 2, 1], ['AB', 2, 3], ['AB', 4, 3], ['AB', 4, 5]];
    const angles = [['ABA', 0, 1, 2], ['BAB', 1, 2, 3], ['ABA', 2, 3, 4], ['BAB', 3, 4, 5]];
    const input = {
        box: { width: 30, height: 30 }, atoms, pair: { style: 'lj/cut/coul/dsf', cutoff: 9 }, special: { lj: [0, 0, 0.5], coul: [0, 0, 0.5] },
        forceField: {
            A: { mass: 12, q: -0.3, epsilon: 0.1, sigma: 3 }, B: { mass: 14, q: 0.3, epsilon: 0.15, sigma: 3.2 },
            bonds: { AB: { K: 300, r0: 1.45 } }, angles: { ABA: { K: 50, theta0: 115 }, BAB: { K: 40, theta0: 125 } },
        },
        bond: { style: 'harmonic' }, angle: { style: 'harmonic' }, bonds, angles,
    };
    const a = createSystem(input), b = createSystem({ ...input, bonds: [], angles: [] });
    b.topology.edit(tx => {
        for (const [type, i, j] of bonds) tx.addBond(type, i, j);
        for (const [type, i, j, k] of angles) tx.addAngle(type, i, j, k);
    });
    const near = (x, y, what) => assert.ok(Math.abs(x - y) <= 1e-12 * Math.max(1, Math.abs(y)), `${what}: ${x} vs ${y}`);
    near(b.energy().potential, a.energy().potential, 'potential');
    a.computeForces(); b.computeForces();
    for (let i = 0; i < atoms.length; i++) { near(b.store.fx[i], a.store.fx[i], `fx[${i}]`); near(b.store.fy[i], a.store.fy[i], `fy[${i}]`); }
});

test('bonded exclusions in lj/sf/coul/dsf match the input-built system', () => {
    const atoms = [[5, 5], [6.4, 5.5], [7.6, 4.6], [9.1, 5.2], [10.2, 4.1], [11.8, 4.7]].map(([x, y], n) => ({ species: n % 2 ? 'B' : 'A', x, y }));
    const bonds = [['AB', 0, 1], ['AB', 2, 1], ['AB', 2, 3], ['AB', 4, 3], ['AB', 4, 5]];
    const input = {
        box: { width: 30, height: 30 }, atoms, pair: { style: 'lj/sf/coul/dsf', cutoff: 9 }, special: { lj: [0, 0, 0], coul: [0, 0, 0] },
        forceField: { A: { mass: 12, q: -0.3, epsilon: 0.1, sigma: 3 }, B: { mass: 14, q: 0.3, epsilon: 0.15, sigma: 3.2 }, bonds: { AB: { K: 300, r0: 1.45 } } },
        bond: { style: 'harmonic' }, bonds,
    };
    const a = createSystem(input), b = createSystem({ ...input, bonds: [] });
    b.computeForces();
    b.topology.edit(tx => { for (const [type, i, j] of bonds) tx.addBond(type, i, j); });
    const near = (x, y, what) => assert.ok(Math.abs(x - y) <= 1e-12 * Math.max(1, Math.abs(y)), `${what}: ${x} vs ${y}`);
    near(b.energy().potential, a.energy().potential, 'potential');
    a.computeForces(); b.computeForces();
    for (let i = 0; i < atoms.length; i++) { near(b.store.fx[i], a.store.fx[i], `fx[${i}]`); near(b.store.fy[i], a.store.fy[i], `fy[${i}]`); }
    // The pair energy is a sum over pairs, so leaving out the pairs within three bonds subtracts what each gives alone.
    const pairEnergy = sim => { const u = sim.forces.find(f => f.constructor.name === 'PackedPairForce').potentialEnergy(sim.store, sim); return u.coulomb + u.lj; };
    let expected = pairEnergy(createSystem({ ...input, bonds: [] }));
    for (let i = 0; i < atoms.length; i++) for (let j = i + 1; j <= i + 3 && j < atoms.length; j++) expected -= pairEnergy(createSystem({ ...input, atoms: [atoms[i], atoms[j]], bonds: [] }));
    const got = pairEnergy(a);
    assert.ok(Math.abs(got - expected) <= 1e-9 * Math.abs(expected), `pair energy ${got} vs ${expected}`);
});

test('a bond or angle inside one rigid body is refused', () => {
    const sim = createSystem({
        box: { width: 30, height: 30 }, forceField: { O: { mass: 16, q: -0.8, epsilon: 0.1, sigma: 3 }, H: { mass: 1, q: 0.4 }, bonds: { OH: { K: 450, r0: 1 } }, angles: { HOH: { K: 55, theta0: 109.5 } } },
        atoms: [{ species: 'O', x: 20, y: 20 }, { species: 'H', x: 20.8, y: 20.6 }, { species: 'H', x: 19.2, y: 20.6 }], pair: { style: 'lj/sf/coul/dsf', cutoff: 8 },
        bond: { style: 'harmonic' }, angle: { style: 'harmonic' }, bonds: [], angles: [],
        rigid: { templates: { w: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: 0.8, dy: 0.6 }, { species: 'H', dx: -0.8, dy: 0.6 }] }, molecules: [{ template: 'w', x: 10, y: 10 }] },
    });
    const top = sim.topology, set = sim._userSets[0], [o, h1, h2] = set.members;
    assert.throws(() => top.addBond('OH', o, h1), /^RangeError: topology\.addBond: atoms 3, 4 are members of rigid body 0/);
    assert.throws(() => top.addAngle('HOH', h1, o, h2), /rigid body 0/);
    top.addAngle('HOH', 1, o, h2);
    top.addBond('OH', 0, 1);
    assert.throws(() => top.adopt(set, [0, 1, 2]), /atoms 0 and 1 are bonded/);
    set.remove(0);
    assert.throws(() => top.adopt(set, [o, h1, h2]), /atom 3 still has the same-body pairs/);
    assert.equal(set.count, 0);
});
