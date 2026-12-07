import test from 'node:test';
import assert from 'node:assert/strict';
import { ParticleStore, TermTable } from '../src/index.js';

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
