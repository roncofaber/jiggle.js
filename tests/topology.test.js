import test from 'node:test';
import assert from 'node:assert/strict';
import { ParticleStore, TermTable, Simulation, SpecialPairs, createRng } from '../src/index.js';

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
    const check = () => {
        const ref = new SpecialPairs(n, bonds, rigid), got = top.special();
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++)
            if ((got?.level(i, j) ?? 0) !== ref.level(i, j)) assert.fail(`level(${i}, ${j}) is ${got?.level(i, j)}, expected ${ref.level(i, j)}`);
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
