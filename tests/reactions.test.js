import test from 'node:test';
import assert from 'node:assert/strict';
import { Simulation, PeriodicBoundary, ReflectiveBoundary, SlabBoundary, createRng } from '../src/index.js';

function box(boundary, seed) {
    const sim = new Simulation({ width: 40, height: 30, boundary, rng: createRng(seed) });
    const rng = createRng(seed + 1);
    for (let k = 0; k < 200; k++) sim.store.add({ x: rng.random() * 40, y: rng.random() * 30, species: k % 2 ? 'A' : 'B' });
    return sim;
}

function minimum(sim, i, j) {
    const { x, y } = sim.store;
    let dx = x[j] - x[i], dy = y[j] - y[i];
    const bc = sim.boundary;
    if (bc.periodicX) dx -= sim.width * Math.round(dx / sim.width);
    if (bc.periodicY) dy -= sim.height * Math.round(dy / sim.height);
    return [dx, dy];
}

test('the neighbour query matches a brute-force search under periodic and open boundaries', () => {
    const cases = [new PeriodicBoundary(), new ReflectiveBoundary(), new SlabBoundary()];
    cases.forEach((bc, c) => {
        const sim = box(bc, 10 + c), q = sim.query, n = sim.store.count, sp = sim.store.species;
        const d = (i, j) => Math.hypot(...minimum(sim, i, j));
        for (const r of [3, 7.5, 16]) {
            for (const i of [0, 5, 77, 199]) {
                const want = []; for (let j = 0; j < n; j++) if (j !== i && d(i, j) <= r) want.push(j);
                assert.deepEqual([...q.within(i, r)].sort((a, b) => a - b), want);
            }
            for (const [a, b] of [['A', 'B'], ['A', 'A']]) {
                const want = [];
                for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
                    if (i === j || sp[i] !== a || sp[j] !== b || (a === b && j < i)) continue;
                    if (d(i, j) >= 1 && d(i, j) <= r) want.push(`${i},${j}`);
                }
                const got = q.pairs(a, b, 1, r), keys = [];
                for (let k = 0; k < got.length; k += 2) keys.push(`${got[k]},${got[k + 1]}`);
                assert.deepEqual(keys.sort(), want.sort());
            }
        }
        const [ax, ay] = minimum(sim, 3, 4), [bx, by] = minimum(sim, 3, 9);
        const deg = Math.acos((ax * bx + ay * by) / (Math.hypot(ax, ay) * Math.hypot(bx, by))) * 180 / Math.PI;
        assert.ok(Math.abs(q.angle(4, 3, 9) - deg) < 1e-9);
        assert.ok(Math.abs(q.distance(3, 4) - d(3, 4)) < 1e-12);
    });
});

test('the neighbour query follows atoms moved by a position edit', () => {
    const sim = box(new PeriodicBoundary(), 3), q = sim.query;
    const before = [...q.within(0, 2)];
    sim.topology.setPosition(0, sim.store.x[1] + 0.5, sim.store.y[1]);
    assert.ok(q.within(0, 2).includes(1));
    assert.ok(!before.includes(1));
});
