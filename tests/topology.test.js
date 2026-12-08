import test from 'node:test';
import assert from 'node:assert/strict';
import { ParticleStore, TermTable, Simulation, SpecialPairs, createRng, createSystem, registerPairStyle, registerBondStyle, HarmonicBondForce } from '../src/index.js';
import { bondStyle, angleStyle, pairStyle } from '../src/input/registry.js';
import { createUnits, COULOMB_K } from '../src/utils/units.js';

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

    const dihedrals = new TermTable({ kind: 'dihedral', arity: 4 });
    dihedrals.add(0, [0, 1, 2, 3]);
    assert.deepEqual([dihedrals.find([3, 2, 1, 0]), dihedrals.find([0, 2, 1, 3])], [0, -1]);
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
            if (top.level(i, j) !== ref.level(i, j)) assert.fail(`topology.level(${i}, ${j}) is ${top.level(i, j)}, expected ${ref.level(i, j)}`);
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
    sim.addForce(new HarmonicBondForce({ topology: top }));
    const forces = () => { sim.computeForces(); return [...store.fx.subarray(0, 6), ...store.fy.subarray(0, 6)]; };
    top.defineSpecies('A', { mass: 12 });
    top.defineSpecies('B', { mass: 16, q: -0.8 });
    for (let i = 0; i < 6; i++) top.setSpecies(i, 'A');
    const snap = () => ({
        atoms: [...b.atoms.subarray(0, 2 * b.count)], type: [...b.type.subarray(0, b.count)], partners: Array.from({ length: 6 }, (_, i) => top.partners(i)),
        levels: Array.from({ length: 36 }, (_, n) => top.special()?.level(Math.floor(n / 6), n % 6) ?? 0),
        species: store.species.slice(0, 6), mass: [...store.mass.subarray(0, 6)], charge: [...store.charge.subarray(0, 6)],
        epoch: sim.ledger.epoch,
    });
    const before = snap(), versions = { version: top.version, species: top.speciesVersion }, f0 = forces();
    const empty = top.begin();
    assert.throws(() => empty.commit({ energy: true }), /^RangeError: topology\.commit: takes no arguments; .*begin\(\{ energy: true \}\)/);
    empty.commit();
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
    assert.notDeepEqual(forces(), f0);
    tx.rollback();
    assert.deepEqual(snap(), before);
    assert.deepEqual(forces(), f0);
    assert.equal(top.version, versions.version + 1);
    assert.ok(top.speciesVersion > versions.species);
    assert.throws(() => tx.commit(), RangeError);
    top.removeBond(0, 1);
    assert.equal(top.version, versions.version + 2);
    assert.deepEqual(top.terms('bond', 1), [{ type: 'AA', atoms: [1, 2] }]);
    sim.computeForces();
    const added = top.begin();
    added.setCharge(0, 0.1);
    sim.addForce(new HarmonicBondForce({ topology: top }));
    added.rollback();
    assert.equal(sim._forcesStale, true, 'a force added during the transaction still needs the forces computed');
});

test('bond types and species convert coefficients from the units style', () => {
    const sim = new Simulation({ units: 'metal' }), top = sim.topology, u = createUnits('metal');
    top.defineStyle('bond', bondStyle('harmonic'));
    top.defineBondType('X', { K: 1, r0: 1 });
    assert.deepEqual([...top.coefficients('bond')[0]], [u.toInternal('energy/length^2', 1), u.toInternal('length', 1)]);
    assert.throws(() => top.defineBondType('bad', { K: 1, r0: -1 }), /^RangeError: topology\.defineBondType 'bad': r0 must be finite and non-negative/);
    top.defineStyle('angle', angleStyle('harmonic'));
    assert.throws(() => top.defineAngleType('bad', { K: 1, theta0: 500 }), /^RangeError: topology\.defineAngleType 'bad': theta0 must be between 0 and 180 degrees/);
    assert.equal(top.coefficients('angle').length, 0);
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

test('removing an atom renumbers the angles of the atom that takes its slot, and every incidence list stays whole', () => {
    const sim = chain(6, 5), top = sim.topology, store = sim.store;
    top.defineStyle('angle', angleStyle('harmonic'));
    top.defineAngleType('A', { K: 1, theta0: 120 });
    for (let j = 1; j < 5; j++) top.addAngle('A', j - 1, j, j + 1);
    const whole = () => {
        for (const table of Object.values(top.tables)) for (let i = 0; i < store.count; i++) {
            const want = [];
            for (let t = 0; t < table.count; t++) if (table.atoms.subarray(t * table.arity, (t + 1) * table.arity).includes(i)) want.push(t);
            assert.deepEqual(table.termsOf(i).sort((a, b) => a - b), want, `${table.kind} terms of atom ${i}`);
        }
    };
    top.removeAngle(1, 2, 3);
    whole();
    sim.removeParticle(0);
    whole();
    assert.deepEqual(top.terms('angle', 0), [{ type: 'A', atoms: [3, 4, 0] }]);
    const ids = new Set();
    for (let i = 0; i < store.count; i++) for (const { atoms } of top.terms('angle', i)) ids.add(atoms.map(a => store.id[a]).join('-'));
    assert.deepEqual([...ids].sort(), ['2-3-4', '3-4-5']);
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
    // Weights are checked when set, frozen, and checked again by the force that needs 0 or 1.
    assert.throws(() => { a.topology.weights = { lj: [0, 0, 2], coul: [0, 0, 0] }; }, /^RangeError: topology\.weights lj: special weights must be three numbers from 0 to 1/);
    assert.throws(() => { a.topology.weights.lj[0] = 1; }, TypeError);
    const tx = a.topology.begin();
    assert.throws(() => { a.topology.weights = { lj: [0, 0, 1], coul: [0, 0, 1] }; }, /^RangeError: topology\.weights: a transaction is open/);
    tx.rollback();
    a.computeForces();
    const epoch = a.ledger.epoch;
    a.topology.weights = { lj: [0, 0, 0.5], coul: [0, 0, 0.5] };
    assert.deepEqual([a.ledger.epoch, a._forcesStale], [epoch + 1, true], 'a weight change is a new epoch and stales the forces');
    assert.throws(() => a.energy(), /^RangeError: PackedPairForce: special lj weights must be 0 or 1/);
});

test('under lj/sf/coul/long with Ewald, bonded pairs of weight 0 are corrected as rigid pairs are, and a Coulomb weight 1 keeps the bare pair', () => {
    const w = [{ species: 'O', dx: 0, dy: -0.0656 }, { species: 'H', dx: 0.8, dy: 0.5204 }, { species: 'H', dx: -0.8, dy: 0.5204 }];
    const cy = (16 * w[0].dy + w[1].dy + w[2].dy) / 18;
    for (const m of w) m.dy -= cy;
    const poses = [[6, 6, 0.3], [15, 9, 1.2], [9, 17, 2.5], [20, 20, 4]], ff = { O: { mass: 16, q: -0.8, epsilon: 0.15, sigma: 3.1 }, H: { mass: 1, q: 0.4 } };
    const base = { box: { width: 26, height: 26 }, pair: { style: 'lj/sf/coul/long', cutoff: 8 }, kspace: { style: 'ewald', accuracy: 1e-8 } };
    const rigid = createSystem({ ...base, forceField: ff, atoms: [], rigid: { templates: { w }, molecules: poses.map(([x, y, theta]) => ({ template: 'w', x, y, theta })) } });
    const atoms = [], bonds = [];
    for (const [x, y, th] of poses) {
        const c = Math.cos(th), sn = Math.sin(th), o = atoms.length;
        for (const m of w) atoms.push({ species: m.species, x: x + c * m.dx - sn * m.dy, y: y + sn * m.dx + c * m.dy });
        bonds.push(['OH', o, o + 1], ['OH', o, o + 2]);
    }
    const flexible = coul => createSystem({ ...base, forceField: { ...ff, bonds: { OH: { K: 0, r0: 1 } } }, atoms, bond: { style: 'harmonic' }, bonds, special: { lj: [0, 0, 0], coul } });
    const flex = flexible([0, 0, 0]), mixed = flexible([1, 0, 0]);
    assert.equal(flex.energy().potential, rigid.energy().potential);
    rigid.computeForces(); flex.computeForces();
    assert.deepEqual([...flex.store.fx.subarray(0, 12), ...flex.store.fy.subarray(0, 12)], [...rigid.store.fx.subarray(0, 12), ...rigid.store.fy.subarray(0, 12)]);
    // With Coulomb weight 1 a 1-2 pair keeps its real-space term and its reciprocal part: the bare C qi qj / r in all,
    // to the interpolation of the kernel tables.
    const { x, y, charge } = mixed.store;
    const bare = bonds.reduce((e, [, i, j]) => e + COULOMB_K * charge[i] * charge[j] / Math.hypot(x[i] - x[j], y[i] - y[j]), 0);
    const got = mixed.energy().potential - flex.energy().potential;
    assert.ok(Math.abs(got - bare) <= 1e-5 * Math.abs(bare), `${got} vs ${bare}`);
});

test('a bond or angle inside one rigid body is refused', () => {
    const sim = createSystem({
        box: { width: 30, height: 30 }, forceField: { O: { mass: 16, q: -0.8, epsilon: 0.1, sigma: 3 }, H: { mass: 1, q: 0.4 }, bonds: { OH: { K: 450, r0: 1 } }, angles: { HOH: { K: 55, theta0: 109.5 } } },
        atoms: [{ species: 'O', x: 20, y: 20 }, { species: 'H', x: 20.8, y: 20.6 }, { species: 'H', x: 19.2, y: 20.6 }], pair: { style: 'lj/sf/coul/dsf', cutoff: 8 },
        bond: { style: 'harmonic' }, angle: { style: 'harmonic' }, bonds: [], angles: [],
        rigid: { templates: { w: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: 0.8, dy: 0.6 }, { species: 'H', dx: -0.8, dy: 0.6 }] }, molecules: [{ template: 'w', x: 10, y: 10 }] },
    });
    const top = sim.topology, set = sim._userSets[0], [o, h1, h2] = set.members;
    assert.throws(() => top.addBond('OH', o, h1), /^RangeError: topology\.addBond: atoms 3, 4 are members of rigid body 0 of set 'w', which keeps them rigid/);
    assert.throws(() => top.addAngle('HOH', h1, o, h2), /rigid body 0/);
    assert.throws(() => top.setPosition(h1, 5, 5), /^RangeError: topology\.setPosition: atom 4 is a member of rigid body 0 of set 'w'/);
    assert.throws(() => top.setVelocity(h1, 0, 0), /topology\.setVelocity: atom 4 is a member of rigid body 0/);
    top.addAngle('HOH', 1, o, h2);
    top.addBond('OH', 0, 1);
    assert.throws(() => top.adopt(set, [0, 1, 2]), /atoms 0 and 1 are bonded/);
    set.remove(0);
    assert.throws(() => top.adopt(set, [o, h1, h2]), /atom 3 still has the same-body pairs/);
    assert.equal(set.count, 0);
});

test('conserved energy is flat across a committed bond break in NVE', () => {
    const atoms = Array.from({ length: 8 }, (_, n) => ({ species: 'A', x: 10 + 1.5 * n, y: 20 + 0.4 * (n % 2) }));
    const bonds = atoms.slice(1).map((_, n) => ['AA', n, n + 1]);
    const run = edit => {
        const sim = createSystem({
            box: { width: 40, height: 40 }, boundary: 'p p', seed: 3, integrator: 'verlet', timestep: 0.5, velocity: { temperature: 300 },
            forceField: { A: { mass: 12, epsilon: 0.1, sigma: 1 }, bonds: { AA: { K: 100, r0: 1.5 } } },
            atoms, pair: { style: 'lj/cut', cutoff: 8 }, special: { lj: [0, 1, 1], coul: [0, 1, 1] }, bond: { style: 'harmonic' }, bonds,
        });
        const e0 = sim.energy().conserved;
        let drift = 0;
        for (let k = 0; k < 400; k++) {
            if (k === 200 && edit) {
                const tx = sim.topology.begin({ energy: true });
                tx.removeBond(3, 4);
                assert.ok(Math.abs(tx.commit().dU) > 1e-3);
                assert.equal(sim.ledger.epoch, 0);
            }
            sim.step();
            drift = Math.max(drift, Math.abs(sim.energy().conserved - e0));
        }
        return drift;
    };
    const plain = run(false), edited = run(true);
    assert.ok(edited < 2 * plain, `drift ${edited} with the edit, ${plain} without`);
});

test('a species defined at runtime pairs as in a fresh build, and one the pair style cannot take is refused', () => {
    const ff = { A: { mass: 12, q: 0.5, epsilon: 0.1, sigma: 3 }, B: { mass: 12, q: -0.5, epsilon: 0.1, sigma: 3 } }, C = { mass: 12, q: -0.5, epsilon: 0.3, sigma: 3.3 };
    const atoms = [{ species: 'A', x: 10, y: 10 }, { species: 'B', x: 13.5, y: 10 }, { species: 'A', x: 10, y: 14 }];
    for (const style of ['lj/cut/coul/dsf', 'lj/sf/coul/dsf']) {
        const base = { box: { width: 30, height: 30 }, pair: { style, cutoff: 8 } };
        const sim = createSystem({ ...base, forceField: ff, atoms });
        sim.topology.defineSpecies('C', C);
        sim.topology.setSpecies(1, 'C');
        const ref = createSystem({ ...base, forceField: { ...ff, C }, atoms: atoms.map((a, n) => (n === 1 ? { ...a, species: 'C' } : a)) });
        const got = sim.energy().potential, want = ref.energy().potential;
        assert.ok(Math.abs(got - want) <= 1e-12 * Math.abs(want), `${style}: ${got} vs ${want}`);
    }
    const sim = createSystem({ box: { width: 30, height: 30 }, pair: { style: 'lj/cut/coul/dsf', cutoff: 8 }, forceField: ff, atoms });
    assert.throws(() => sim.topology.defineSpecies('D', { mass: 12 }), /^RangeError: topology\.defineSpecies 'D': pair style 'lj\/cut\/coul\/dsf' cannot take it: .*sigma/);
    assert.equal(sim.topology.species('D'), undefined);
    // An unused species leaves the system bit for bit as it was: the default clamp (half the smallest sigma) and the
    // cell radius (the largest wca cutoff) are the build's.
    const unchanged = (input, values) => {
        const s = createSystem(input), state = () => { s.computeForces(); return [s.energy().potential, ...s.store.fx.subarray(0, s.store.count), ...s.store.fy.subarray(0, s.store.count)]; };
        const before = state();
        s.topology.defineSpecies('X', { mass: 1, ...values });
        assert.deepEqual(state(), before, input.pair.style);
    };
    unchanged({ box: { width: 30, height: 30 }, pair: { style: 'lj/sf/coul/dsf', cutoff: 8 }, forceField: { O: { mass: 16, epsilon: 0.1, sigma: 3 } }, atoms: [{ species: 'O', x: 10, y: 10 }, { species: 'O', x: 11.3, y: 10 }] }, { epsilon: 0.1, sigma: 1 });
    unchanged({ units: 'lj', box: { width: 20, height: 20 }, seed: 4, pair: { style: 'wca' }, forceField: { M: { mass: 1, epsilon: 1, sigma: 1 } }, atoms: { M: 300 } }, { epsilon: 1, sigma: 3 });
});

test('commands act at once: the energy inside a transaction and the species version follow them', () => {
    const sim = createSystem({
        box: { width: 30, height: 30 }, pair: { style: 'lj/sf/coul/dsf', cutoff: 8 },
        forceField: { A: { mass: 12, q: 0.5, epsilon: 0.1, sigma: 3 }, B: { mass: 12, q: -0.5, epsilon: 0.1, sigma: 3 }, N: { mass: 12 } },
        atoms: [{ species: 'A', x: 10, y: 10 }, { species: 'B', x: 13.5, y: 10 }, { species: 'N', x: 10, y: 14 }],
    });
    const state = () => { sim.computeForces(); return [sim.energy().potential, ...sim.store.fx.subarray(0, 3), ...sim.store.fy.subarray(0, 3)]; };
    const top = sim.topology, version = top.speciesVersion;
    sim.computeForces();
    const tx = top.begin();
    tx.setCharge(2, 0.7);
    const inside = sim.energy().potential;
    tx.commit();
    assert.equal(inside, sim.energy().potential);
    assert.ok(top.speciesVersion > version, 'a committed charge change advances speciesVersion');
    // A charge change that leaves every charged atom charged keeps the lists, which agree with lists built for it; a
    // species change that gives an atom an LJ type does not keep them.
    for (const edit of [() => top.setCharge(0, 0.8), () => top.setSpecies(2, 'A', { keepCharge: true })]) {
        edit();
        const kept = state();
        sim.forces[0].invalidate();
        const built = state();
        kept.forEach((v, k) => assert.ok(Math.abs(v - built[k]) <= 1e-12 * Math.max(1, Math.abs(built[k])), `${k}: ${v} vs ${built[k]}`));
    }
});

test('a pair style refuses the runtime edits its forces cannot take: bonds without setSpecial, charges without Coulomb', () => {
    class Plain { apply() {} }
    registerPairStyle('test/plain', { keys: {}, make: () => new Plain() }, { replace: true });
    const sim = createSystem({
        box: { width: 30, height: 30 }, forceField: { A: { mass: 12 }, bonds: { b: { K: 1, r0: 1 } } },
        atoms: [{ species: 'A', x: 10, y: 10 }, { species: 'A', x: 11, y: 10 }], pair: { style: 'test/plain' }, bond: { style: 'harmonic' }, bonds: [],
    });
    assert.throws(() => sim.topology.addBond('b', 0, 1), /^RangeError: topology\.addBond: pair style 'test\/plain' made a Plain without setSpecial, so it cannot weight bonded pairs/);
    assert.equal(sim.topology.has('bond', 0, 1), false);
    assert.throws(() => sim.topology.setCharge(0, 0.5), /^RangeError: topology\.setCharge: pair style 'test\/plain' has no Coulomb, so atom 0 cannot be charged/);
    sim.topology.setCharge(0, 0);

    registerBondStyle('test/list', { coeffs: { K: 'energy/length^2', r0: 'length' }, make: (params, { bonds }) => new HarmonicBondForce({ bonds }) }, { replace: true });
    const listed = createSystem({
        box: { width: 30, height: 30 }, forceField: { A: { mass: 12, epsilon: 0.1, sigma: 1 }, bonds: { b: { K: 1, r0: 1 } } },
        atoms: [{ species: 'A', x: 10, y: 10 }, { species: 'A', x: 11, y: 10 }, { species: 'A', x: 12, y: 10 }], pair: { style: 'lj/cut', cutoff: 8 },
        bond: { style: 'test/list' }, bonds: [['b', 0, 1]],
    });
    assert.throws(() => listed.topology.addBond('b', 1, 2), /^RangeError: topology\.addBond: bond style 'test\/list' made a HarmonicBondForce that keeps its own list of bonds, so bonds cannot change during a run/);
    assert.throws(() => listed.topology.removeBond(0, 1), /keeps its own list of bonds/);
});

// Two gold electrodes (left x = 2, 5; right x = 35, 38) at a potential difference of 2 V, and four ions between them.
const CELL = (extra = {}, fix = {}) => {
    const atoms = [], left = [], right = [];
    for (const [x, side] of [[2, left], [5, left], [35, right], [38, right]]) {
        for (let r = 0; r < 8; r++) { side.push(atoms.length); atoms.push({ species: 'Au', x, y: 3 * r + (x === 5 || x === 35 ? 1.5 : 0) }); }
    }
    atoms.push({ species: 'Na', x: 8, y: 13.5 }, { species: 'Cl', x: 25, y: 6 }, { species: 'Na', x: 20, y: 18 }, { species: 'Cl', x: 14, y: 2 });
    return createSystem({
        box: { width: 40, height: 24 }, boundary: 'f p', seed: 1, ...extra,
        forceField: { Au: { mass: 197, epsilon: 0.5, sigma: 2.6 }, Na: { mass: 23, q: 1, epsilon: 0.1, sigma: 2.4 }, Cl: { mass: 35.5, q: -1, epsilon: 0.1, sigma: 4 }, ...extra.forceField },
        atoms, groups: { left, right }, pair: extra.pair ?? { style: 'lj/sf/coul/dsf', cutoff: 6 },
        fixes: [{ style: 'electrode/conp', left: 'left', right: 'right', potential: 2, planeLeft: 0, planeRight: 0, ...fix }],
    });
};

test('dU at constant potential uses re-solved electrode charges, and rollback restores them', () => {
    const sim = CELL(), ref = CELL(), gold = () => [...sim.store.charge.subarray(0, 32)];
    sim.computeForces();
    const solved = gold();
    const tx = sim.topology.begin({ energy: true });
    tx.setCharge(32, 0.5);
    const { dU } = tx.commit();
    assert.ok(gold().some((q, a) => Math.abs(q - solved[a]) > 1e-4), 'the commit re-solves the electrode charges');
    const cpm = ref.forces[0];
    cpm.resolve(ref.store, ref);
    const before = ref.energy().potential;
    ref.topology.setCharge(32, 0.5);
    cpm.resolve(ref.store, ref);
    const expected = ref.energy().potential - before;
    assert.ok(Math.abs(dU - expected) <= 1e-9 * Math.abs(expected), `dU ${dU}, expected ${expected}`);

    sim.store.x[33] -= 16;
    const stale = gold(), next = sim.topology.begin({ energy: true });
    assert.notDeepEqual(gold(), stale, 'begin re-solves the electrode charges');
    assert.ok(Math.abs(next.dU()) <= 1e-9 * Math.abs(sim.energy().potential), `dU before any command ${next.dU()}`);
    next.setCharge(33, -0.5);
    next.rollback();
    assert.deepEqual(gold(), stale);
});

test('a rolled-back energy transaction leaves the thermo-potentiostat stepping as if it never began', () => {
    const cell = () => CELL({ velocity: { temperature: 300, seed: 2 } }, { mode: 'thermo', every: 3 });
    const a = cell(), b = cell(), n = a.store.count;
    for (let k = 0; k < 4; k++) { a.step(); b.step(); }
    const tx = b.topology.begin({ energy: true });
    tx.setCharge(32, 0.5);
    tx.dU();
    tx.rollback();
    for (let k = 0; k < 6; k++) { a.step(); b.step(); }
    for (const key of ['x', 'y', 'vx', 'vy', 'charge']) assert.deepEqual([...b.store[key].subarray(0, n)], [...a.store[key].subarray(0, n)], key);
});

test('dU() reads the change with the transaction open; a rollback after it restores the state bit for bit', () => {
    const cell = () => CELL({ forceField: { bonds: { C: { K: 10, r0: 12 } } }, bond: { style: 'harmonic' }, bonds: [], constraints: [{ style: 'shake', bonds: ['C'] }], velocity: { temperature: 300, seed: 2 } });
    const propose = sim => {
        const tx = sim.topology.begin({ energy: true });
        tx.setCharge(32, 0.5);
        tx.addBond('C', 33, 34);
        return { tx, dU: tx.dU() };
    };
    const sim = cell(), store = sim.store, n = store.count;
    sim.computeForces();
    const state = () => ['x', 'y', 'vx', 'vy', 'charge'].map(k => [...store[k].subarray(0, n)]);
    const before = state(), energy = sim.energy().potential;
    const rejected = propose(sim);
    const pair = s => s.slice(0, 4).map(v => [v[33], v[34]]);
    assert.notDeepEqual(pair(state()), pair(before), 'dU() projected the new constraint');
    rejected.tx.rollback();
    assert.deepEqual(state(), before);
    assert.equal(sim.energy().potential, energy);

    const other = cell();
    other.computeForces();
    const accepted = propose(other);
    assert.equal(accepted.dU, rejected.dU);
    const { dU } = accepted.tx.commit();
    assert.ok(Math.abs(dU - accepted.dU) <= 1e-12 * Math.abs(dU), `commit dU ${dU}, dU() ${accepted.dU}`);
    assert.throws(() => other.topology.begin().dU(), /^RangeError: topology\.dU: needs a transaction begun with \{ energy: true \}/);
});

test('a rollback gives lj/sf/coul/dsf back the lists of the state before begin(), so the steps after it are bit for bit those of a twin', () => {
    const waters = () => {
        const atoms = [], bonds = [];
        for (let m = 0; m < 49; m++) {
            const x = 3.6 * (m % 7) + 1.8, y = 3.6 * Math.floor(m / 7) + 1.8, t = 0.7 * m;
            atoms.push({ species: 'O', x, y }, ...[-0.9, 0.9].map(d => ({ species: 'H', x: x + 0.96 * Math.cos(t + d), y: y + 0.96 * Math.sin(t + d) })));
            bonds.push(['OH', 3 * m, 3 * m + 1], ['OH', 3 * m, 3 * m + 2]);
        }
        return createSystem({
            box: { width: 25.2, height: 25.2 }, timestep: 0.5, seed: 1, velocity: { temperature: 300, seed: 1 },
            forceField: { O: { mass: 16, q: -0.8, epsilon: 0.15, sigma: 3.15 }, H: { mass: 1, q: 0.4, epsilon: 0, sigma: 1 }, bonds: { OH: { K: 450, r0: 0.96 } } },
            atoms, pair: { style: 'lj/sf/coul/dsf', cutoff: 6, coulCutoff: 6, alpha: 0.2 }, bond: { style: 'harmonic' }, bonds,
        });
    };
    const a = waters(), b = waters(), n = a.store.count;
    for (let k = 0; k < 37; k++) { a.step(); b.step(); }
    const tx = b.topology.begin({ energy: true });
    tx.removeBond(0, 1);
    tx.addBond('OH', 3, 1);
    tx.setSpecies(4, 'O', { keepCharge: true });
    tx.dU();
    tx.rollback();
    for (let k = 0; k < 20; k++) { a.step(); b.step(); }
    for (const key of ['x', 'y', 'vx', 'vy']) assert.deepEqual([...b.store[key].subarray(0, n)], [...a.store[key].subarray(0, n)], key);
});

test('a rollback gives a generic pair force with a Verlet list back its list, so the steps after it are bit for bit those of a twin', () => {
    const make = () => createSystem({
        box: { width: 30, height: 30 }, timestep: 1, seed: 3, velocity: { temperature: 600, seed: 3 },
        forceField: { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 } }, atoms: { Ar: 120 }, pair: { style: 'lj/cut', cutoff: 8 }, neighbor: { skin: 1 },
    });
    const a = make(), b = make(), n = a.store.count;
    for (let k = 0; k < 13; k++) { a.step(); b.step(); }
    const tx = b.topology.begin({ energy: true });
    tx.setPosition(5, b.store.x[5] + 9, b.store.y[5] + 4);
    b.computeForces();
    tx.rollback();
    b.topology.begin().rollback();
    for (let k = 0; k < 100; k++) { a.step(); b.step(); }
    for (const key of ['x', 'y', 'vx', 'vy']) assert.deepEqual([...b.store[key].subarray(0, n)], [...a.store[key].subarray(0, n)], key);
});

test('a constrained bond added in an energy commit acts at once and keeps conserved flat', () => {
    const sim = createSystem({
        box: { width: 40, height: 40 }, boundary: 'p p', integrator: 'verlet', timestep: 0.5,
        forceField: { A: { mass: 12, epsilon: 0.01, sigma: 1 }, bonds: { C: { K: 100, r0: 1.5 } } },
        atoms: [{ species: 'A', x: 10, y: 20, vx: -0.01, vy: 0.002 }, { species: 'A', x: 11.6, y: 20.1, vx: 0.01 }, { species: 'A', x: 25, y: 20 }, { species: 'A', x: 26.5, y: 20 }],
        pair: { style: 'lj/cut', cutoff: 8 }, bond: { style: 'harmonic' }, bonds: [['C', 2, 3]], constraints: [{ style: 'shake', bonds: ['C'] }],
    });
    for (let k = 0; k < 5; k++) sim.step();
    const before = sim.energy().conserved;
    sim.topology.edit(tx => tx.addBond('C', 0, 1), { energy: true });
    for (let k = 0; k < 5; k++) sim.step();
    const { x, y } = sim.store;
    assert.ok(Math.abs(Math.hypot(x[1] - x[0], y[1] - y[0]) - 1.5) < 1e-8);
    assert.ok(Math.abs(sim.energy().conserved - before) < 1e-4, `conserved ${sim.energy().conserved}, before ${before}`);
});

test('a constrained bond added in an energy commit under Nose-Hoover chains keeps conserved flat', () => {
    const sim = createSystem({
        box: { width: 40, height: 40 }, boundary: 'p p', timestep: 0.5, seed: 2, velocity: { temperature: 300 },
        forceField: { A: { mass: 12, epsilon: 0.01, sigma: 1 }, bonds: { C: { K: 100, r0: 1.5 } } },
        atoms: [[10, 20], [11.6, 20.1], [25, 20], [26.5, 20], [18, 30], [30, 8]].map(([x, y]) => ({ species: 'A', x, y })),
        pair: { style: 'lj/cut', cutoff: 8 }, bond: { style: 'harmonic' }, bonds: [['C', 2, 3]], constraints: [{ style: 'shake', bonds: ['C'] }],
        fixes: [{ style: 'nvt', temperature: 300, damp: 10 }],
    });
    for (let k = 0; k < 100; k++) sim.step();
    const before = sim.energy().conserved;
    sim.topology.edit(tx => tx.addBond('C', 0, 1), { energy: true });
    for (let k = 0; k < 5; k++) sim.step();
    assert.ok(Math.abs(sim.energy().conserved - before) < 1e-4, `conserved ${sim.energy().conserved}, before ${before}`);
    // A plain commit starts a new epoch whose baseline already holds the reservoir at the new degrees of freedom.
    sim.topology.removeBond(0, 1);
    const start = sim.energy().conserved;
    for (let k = 0; k < 5; k++) sim.step();
    assert.ok(Math.abs(sim.energy().conserved - start) < 1e-4, `conserved ${sim.energy().conserved}, epoch start ${start}`);
});

const dsfWaters = (n = 49, extra = {}) => {
    const atoms = [], bonds = [];
    for (let m = 0; m < n; m++) {
        const x = 3.6 * (m % 7) + 1.8, y = 3.6 * Math.floor(m / 7) + 1.8, t = 0.7 * m;
        atoms.push({ species: 'O', x, y }, ...[-0.9, 0.9].map(d => ({ species: 'H', x: x + 0.96 * Math.cos(t + d), y: y + 0.96 * Math.sin(t + d) })));
        bonds.push(['OH', 3 * m, 3 * m + 1], ['OH', 3 * m, 3 * m + 2]);
    }
    return createSystem({
        box: { width: 25.2, height: 25.2 }, timestep: 0.5, seed: 1, velocity: { temperature: 300, seed: 1 }, ...extra,
        forceField: { O: { mass: 16, q: -0.8, epsilon: 0.15, sigma: 3.15 }, H: { mass: 1, q: 0.4, epsilon: 0, sigma: 1 }, bonds: { OH: { K: 450, r0: 0.96 } } },
        atoms, pair: { style: 'lj/sf/coul/dsf', cutoff: 6, coulCutoff: 6, alpha: 0.2 }, bond: { style: 'harmonic' }, bonds,
    });
};

test('a position edit rolls back exactly and dU after it equals a fresh evaluation', () => {
    const a = dsfWaters(), b = dsfWaters(), n = a.store.count;
    for (let k = 0; k < 11; k++) { a.step(); b.step(); }
    const snap = () => ['x', 'y', 'vx', 'vy', 'imageX', 'imageY'].map(key => [...b.store[key].subarray(0, n)]);
    const before = snap(), u0 = b.energy().potential, s = b.store, L = 25.2, unwrapped = () => [s.x[3] + L * s.imageX[3], s.y[3] + L * s.imageY[3]];
    const [ux, uy] = unwrapped(), target = [-2.3, 28.1], from = [s.x[3], s.y[3]];
    const tx = b.topology.begin({ energy: true });
    tx.setPosition(3, ...target);
    const dU = tx.dU(), [vx, vy] = unwrapped();
    assert.ok(s.x[3] >= 0 && s.x[3] < L && s.y[3] >= 0 && s.y[3] < L, `${s.x[3]}, ${s.y[3]}`);
    [vx - ux, vy - uy].forEach((d, k) => {
        const turns = (d - (target[k] - from[k])) / L;
        assert.ok(Math.abs(d) <= L / 2 && Math.abs(turns - Math.round(turns)) < 1e-9, `the unwrapped position moves by the shortest image of the edit, got ${d}`);
    });
    const fresh = dsfWaters();
    for (const key of ['x', 'y']) fresh.store[key].set(b.store[key].subarray(0, n));
    assert.ok(Math.abs(dU - (fresh.energy().potential - u0)) <= 1e-12 * Math.max(1, Math.abs(dU)), `dU ${dU}`);
    tx.rollback();
    assert.deepEqual(snap(), before);
    for (let k = 0; k < 20; k++) { a.step(); b.step(); }
    for (const key of ['x', 'y', 'vx', 'vy']) assert.deepEqual([...b.store[key].subarray(0, n)], [...a.store[key].subarray(0, n)], key);
});

test('a velocity edit enters the energy commit\'s kinetic change', () => {
    const run = edit => {
        const sim = dsfWaters(49, { integrator: 'verlet' }), e0 = sim.energy().conserved;
        let drift = 0;
        for (let k = 0; k < 100; k++) {
            if (k === 50 && edit) {
                const tx = sim.topology.begin({ energy: true });
                tx.setVelocity(0, 0.02, -0.03);
                tx.commit();
                assert.equal(sim.ledger.epoch, 0);
            }
            sim.step();
            drift = Math.max(drift, Math.abs(sim.energy().conserved - e0));
        }
        return drift;
    };
    const plain = run(false), edited = run(true);
    assert.ok(edited < 2 * plain, `drift ${edited} with the edit, ${plain} without`);
});

test('the velocity of a fixed atom is refused and its position can be moved', () => {
    const sim = dsfWaters(), top = sim.topology;
    sim.store.fixed[1] = 1;
    sim.markTopologyStale();
    assert.throws(() => top.setVelocity(1, 0, 0), /atom 1 is fixed/);
    top.setPosition(1, 5, 5);
    assert.equal(sim.store.x[1], 5);
});

test('setPosition refuses kinematic and electrode atoms', () => {
    const sim = dsfWaters();
    sim.store.kinematic[2] = 1;
    assert.throws(() => sim.topology.setPosition(2, 5, 5), /atom 2 is moved by a KinematicSite/);
    const cell = CELL();
    assert.throws(() => cell.topology.setPosition(0, 3, 3), /atom 0 is an electrode atom/);
    cell.topology.setPosition(32, 9, 14);
});

test('the projection of a position edit keeps the atom where it was put, folds what it moves along periodic axes only, and rolls back', () => {
    for (const boundary of ['p p', 'f f']) {
        const sim = createSystem({
            box: { width: 40, height: 40 }, boundary, integrator: 'verlet', timestep: 0.5, velocity: { temperature: 300, seed: 2 },
            forceField: { A: { mass: 12, epsilon: 0.01, sigma: 1 }, bonds: { C: { K: 100, r0: 1.5 } } },
            atoms: [{ species: 'A', x: 0.1, y: 20 }, { species: 'A', x: 1.5, y: 20 }, { species: 'A', x: 25, y: 20 }],
            pair: { style: 'lj/cut', cutoff: 8 }, bond: { style: 'harmonic' }, bonds: [['C', 0, 1]], constraints: [{ style: 'shake', bonds: ['C'] }],
        });
        const store = sim.store, keys = ['x', 'y', 'vx', 'vy', 'imageX', 'imageY'], snap = () => keys.map(k => [...store[k].subarray(0, 3)]);
        const before = snap(), tx = sim.topology.begin({ energy: true });
        tx.setPosition(1, 0.9, 20);
        tx.dU();
        assert.deepEqual([store.x[1], store.y[1]], [0.9, 20], boundary);
        if (boundary === 'p p') {
            assert.equal(store.imageX[0], -1);
            for (let i = 0; i < 3; i++) assert.ok(store.x[i] >= 0 && store.x[i] < 40, `x[${i}] = ${store.x[i]}`);
        } else assert.ok(store.x[0] < 0 && Math.sign(store.vx[0]) === Math.sign(before[2][0]), `a wall leaves x[0] = ${store.x[0]} and its velocity to the next step`);
        tx.rollback();
        assert.deepEqual(snap(), before);
        store.fixed[0] = 1;
        sim.markTopologyStale();
        sim.topology.edit(t => t.setPosition(1, 3, 20), { energy: true });
        assert.ok(Math.abs(Math.hypot(...sim.boundary.minImage(store.x[1] - store.x[0], store.y[1] - store.y[0], sim)) - 1.5) < 1e-9, `${boundary}: a set atom joined to a fixed one moves onto the constraint`);
    }
});

const blendSystem = style => createSystem({
    box: { width: 30, height: 30 }, pair: { style, cutoff: 8 }, special: { lj: [0, 1, 1], coul: [0, 1, 1] },
    forceField: {
        A: { mass: 12, q: -0.3, epsilon: 0.1, sigma: 3 }, B: { mass: 14, q: 0.3, epsilon: 0.15, sigma: 3.2 }, C: { mass: 16, epsilon: 0.3, sigma: 2.6 },
        bonds: { AB: { K: 300, r0: 1.45 } },
    },
    atoms: [[10, 10, 'A'], [11.5, 10, 'B'], [13, 10.5, 'A'], [10.5, 13, 'C'], [14, 13.5, 'B'], [8, 12.5, 'A'], [12, 7.5, 'C']].map(([x, y, species]) => ({ species, x, y })),
    bond: { style: 'harmonic' }, bonds: [['AB', 0, 1], ['AB', 1, 2]],
});
const stateOf = sim => { sim.computeForces(); const n = sim.store.count; return [sim.energy().potential, ...sim.store.fx.subarray(0, n), ...sim.store.fy.subarray(0, n)]; };
const allNear = (got, want, what) => got.forEach((v, k) => assert.ok(Math.abs(v - want[k]) <= 1e-12 * Math.max(1, Math.abs(want[k])), `${what} [${k}]: ${v} vs ${want[k]}`));
const asSpecies = (style, changes) => {
    const s = blendSystem(style);
    for (const [i, name] of changes) s.topology.setSpecies(i, name, { keepCharge: true });
    return stateOf(s);
};

test('a pair blend at w = 0 and w = 1 equals the plain species exactly, and is linear in between', () => {
    for (const style of ['lj/cut/coul/dsf', 'lj/sf/coul/dsf']) {
        const sim = blendSystem(style), top = sim.topology, plain = stateOf(sim), other = asSpecies(style, [[1, 'C']]);
        const versions = () => [top.version, sim.topologyVersion, sim.forces.find(f => f.rebuilds !== undefined)?.rebuilds];
        const before = versions();
        top.setBlend(1, 'C', 0);
        assert.deepEqual(stateOf(sim), plain, `${style}: w = 0`);
        top.setBlend(1, 'C', 1);
        allNear(stateOf(sim), other, `${style}: w = 1`);
        top.setBlend(1, 'C', 0.3);
        const blended = stateOf(sim);
        allNear(blended, plain.map((v, k) => 0.7 * v + 0.3 * other[k]), `${style}: w = 0.3`);
        assert.deepEqual(top.blends(), [{ atom: 1, species: 'C', w: 0.3 }]);
        assert.deepEqual(versions(), before, `${style}: a blend is not a topology change and rebuilds no list`);
        const tx = top.begin({ energy: true });
        tx.clearBlend(1);
        assert.ok(Math.abs(tx.dU() - (plain[0] - blended[0])) <= 1e-12 * Math.abs(plain[0]), `${style}: dU`);
        tx.rollback();
        assert.deepEqual(stateOf(sim), blended, `${style}: rollback`);
        assert.deepEqual(versions(), before);
        for (const [args, message] of [[[1, 'B', 0.5], /atom 1 is species 'B' already/], [[1, 'C', 1.5], /w must be a number from 0 to 1/], [[1, 'Z', 0.5], /unknown species 'Z'/]]) {
            assert.throws(() => top.setBlend(...args), new RegExp(`^RangeError: topology\\.setBlend: ${message.source}`));
        }
        assert.throws(() => top.clearBlend(0), /^RangeError: topology\.clearBlend: atom 0 has no blend/);
        top.clearBlend(1);
        assert.deepEqual([stateOf(sim), top.blends()], [plain, []], `${style}: cleared`);
    }
});

test('a blend under lj/sf/coul/dsf follows neighbours that close in from beyond its partner scan', () => {
    const run = blend => {
        const atoms = [{ species: 'A', x: 20, y: 20 }];
        for (let k = 0; k < 8; k++) { const t = 2 * Math.PI * k / 8, r = 13 + 0.1 * k; atoms.push({ species: 'C', x: 20 + r * Math.cos(t), y: 20 + r * Math.sin(t) }); }
        const sim = createSystem({
            box: { width: 40, height: 40 }, integrator: 'verlet', timestep: 1, pair: { style: 'lj/sf/coul/dsf', cutoff: 8 }, atoms,
            forceField: { A: { mass: 12, epsilon: 0.2, sigma: 3 }, B: { mass: 12, epsilon: 0.15, sigma: 3.2 }, C: { mass: 1000, epsilon: 0.3, sigma: 2.6 } },
        });
        const { x, y, vx, vy } = sim.store;
        for (let k = 1; k <= 8; k++) { const r = Math.hypot(20 - x[k], 20 - y[k]); vx[k] = 0.15 * (20 - x[k]) / r; vy[k] = 0.15 * (20 - y[k]) / r; }
        if (blend) sim.topology.setBlend(0, 'B', 1); else sim.topology.setSpecies(0, 'B');
        for (let k = 0; k < 50; k++) sim.step();
        assert.ok(Math.hypot(x[1] - x[0], y[1] - y[0]) < 7, 'the ring is inside the cutoff');
        return [...x.subarray(0, 9), ...y.subarray(0, 9)];
    };
    allNear(run(true), run(false), 'positions');
});

test('two blended partners are bilinear', () => {
    for (const style of ['lj/cut/coul/dsf', 'lj/sf/coul/dsf']) {
        const sim = blendSystem(style), wi = 0.3, wj = 0.6;
        sim.topology.setBlend(3, 'A', wj);
        sim.topology.setBlend(1, 'C', wi);
        const c = [[], [[1, 'C']], [[3, 'A']], [[1, 'C'], [3, 'A']]].map(changes => asSpecies(style, changes));
        const f = [(1 - wi) * (1 - wj), wi * (1 - wj), (1 - wi) * wj, wi * wj];
        allNear(stateOf(sim), c[0].map((_, k) => f.reduce((s, fk, n) => s + fk * c[n][k], 0)), style);
    }
});

test('a term weight scales energy and force and rolls back', () => {
    const build = () => createSystem({
        box: { width: 30, height: 30 }, pair: null,
        forceField: { O: { mass: 16 }, H: { mass: 1 }, bonds: { OH: { K: 300, r0: 1 } }, angles: { HOH: { K: 50, theta0: 115 } }, trigonals: { T: { K: 20 } } },
        atoms: [[10, 10, 'O'], [11.1, 10, 'H'], [9.5, 10.9, 'H'], [9.4, 9.2, 'H']].map(([x, y, species]) => ({ species, x, y })),
        bond: { style: 'harmonic' }, angle: { style: 'harmonic' }, trigonal: { style: 'cosine' },
        bonds: [['OH', 0, 1], ['OH', 0, 2], ['OH', 0, 3]], angles: [['HOH', 1, 0, 2]], trigonals: [['T', 0, 1, 2, 3]],
    });
    for (const [kind, atoms] of [['bond', [0, 1]], ['angle', [1, 0, 2]], ['trigonal', [0, 1, 2, 3]]]) {
        const sim = build(), top = sim.topology, full = stateOf(sim), without = build();
        without.topology.removeTerm(kind, atoms);
        const none = stateOf(without), versions = [top.version, sim.topologyVersion], epoch = sim.ledger.epoch;
        top.setWeight(kind, atoms, 0);
        allNear(stateOf(sim), none, `${kind}: w = 0`);
        top.setWeight(kind, atoms, 0.25);
        const quarter = stateOf(sim);
        allNear(quarter, none.map((v, k) => 0.75 * v + 0.25 * full[k]), `${kind}: w = 0.25`);
        assert.deepEqual([top.version, sim.topologyVersion, sim.ledger.epoch], [...versions, epoch + 2], `${kind}: a weight is not a topology change, and outside an energy transaction a new epoch`);
        const tx = top.begin({ energy: true });
        tx.setWeight(kind, atoms, 1);
        assert.ok(Math.abs(tx.dU() - (full[0] - quarter[0])) <= 1e-12 * Math.abs(full[0]), `${kind}: dU`);
        tx.removeTerm(kind, atoms);
        tx.rollback();
        assert.deepEqual(stateOf(sim), quarter, `${kind}: rollback`);
        top.setWeight(kind, atoms, 1);
        assert.deepEqual(stateOf(sim), full, `${kind}: w = 1`);
    }
    const top = build().topology;
    assert.throws(() => top.setWeight('bond', [0, 1], -0.1), /^RangeError: topology\.setWeight: w must be a number from 0 to 1/);
    assert.throws(() => top.setWeight('bond', [1, 2], 0.5), /^RangeError: topology\.setWeight: there is no bond 1-2/);
    assert.throws(() => top.setBlend(1, 'O', 0.5), /^RangeError: topology\.setBlend: no pair force of the simulation blends species/);
});
