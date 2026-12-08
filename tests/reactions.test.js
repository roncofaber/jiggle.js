import test from 'node:test';
import assert from 'node:assert/strict';
import { Simulation, PeriodicBoundary, ReflectiveBoundary, SlabBoundary, RestraintForce, createRng, createSystem } from '../src/index.js';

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

test('within returns every neighbour of a fresh query, past the first buffer size', () => {
    const sim = box(new PeriodicBoundary(), 10);
    let want = 0;
    for (let j = 1; j < 200; j++) if (Math.hypot(...minimum(sim, 0, j)) <= 16) want++;
    assert.ok(want > 64);
    assert.equal(sim.query.within(0, 16).length, want);
});

test('the neighbour query sees an atom removed and another added at the same count', () => {
    const sim = new Simulation({ width: 40, height: 30 });
    for (const [x, y] of [[10, 10], [30, 20], [11, 10]]) sim.store.add({ x, y });
    assert.deepEqual([...sim.query.within(1, 2)], []);
    sim.removeParticle(2);
    sim.addParticle({ x: 31, y: 20.5 });
    assert.deepEqual([...sim.query.within(1, 2)], [2]);
});

test('the neighbour query follows a transaction edit and its rollback', () => {
    const sim = box(new PeriodicBoundary(), 3), q = sim.query;
    const tx = sim.topology.begin();
    assert.ok(!q.within(0, 2).includes(1));
    tx.setPosition(0, sim.store.x[1] + 0.5, sim.store.y[1]);
    assert.ok(q.within(0, 2).includes(1));
    tx.rollback();
    assert.ok(!q.within(0, 2).includes(1));
});

test('the neighbour query bounds its grid for a long thin box and r = 0', () => {
    const sim = new Simulation({ width: 10000, height: 10 });
    for (let k = 0; k < 20; k++) sim.store.add({ x: k * 500, y: 5 });
    assert.equal(sim.query.within(0, 0).length, 0);
    assert.ok(sim.query._nx * sim.query._ny <= 1024 * 1024);
});

function restrained(boundary) {
    const sim = new Simulation({ width: 20, height: 20, boundary, rng: createRng(5) });
    for (const [x, y] of [[1, 1.5], [19, 2.2], [10, 10], [11.4, 10.7]]) sim.store.add({ x, y, mass: 12 });
    const r = new RestraintForce({ entries: [
        { atom: 0, point: { x: 19.4, y: 0.6 }, k: 3, r0: 0.5, w: 0.7 },
        { atoms: [1, 3], k: 2, r0: 4, w: 1.3 },
        { atoms: [2, 3], k: 5, r0: 1, w: 1 },
    ] });
    sim.addForce(r);
    return { sim, r };
}

test('restraint forces are minus the energy gradient', () => {
    for (const boundary of [new PeriodicBoundary(), new ReflectiveBoundary()]) {
        const { sim } = restrained(boundary), s = sim.store, h = 1e-6;
        s.fx.fill(0); s.fy.fill(0);
        for (const f of sim.forces) f.apply(s, sim);
        for (let i = 0; i < 4; i++) for (const [pos, force] of [[s.x, s.fx], [s.y, s.fy]]) {
            const p = pos[i], f = force[i];
            pos[i] = p + h; const up = sim._potentialEnergy();
            pos[i] = p - h; const down = sim._potentialEnergy();
            pos[i] = p;
            assert.ok(Math.abs(f + (up - down) / (2 * h)) < 1e-6, `atom ${i}: force ${f}, gradient ${-(up - down) / (2 * h)}`);
        }
    }
});

test('moving a tether point is accounted, so conserved stays flat', () => {
    const drift = move => {
        const sim = createSystem({
            box: { width: 30, height: 30 }, forceField: { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 } }, atoms: { Ar: 30 },
            pair: { style: 'lj/cut', cutoff: 8 }, velocity: { temperature: 100 }, seed: 4, timestep: 1,
            fixes: [{ style: 'restrain', entries: [{ atom: 0, point: { x: 5, y: 5 }, k: 0.5, r0: 0 }] }],
        });
        const r = sim.forces.find(f => f instanceof RestraintForce);
        const c0 = sim.energy().conserved;
        let worst = 0;
        for (let n = 0; n < 100; n++) {
            if (move) r.set(0, { point: { x: 5 + 0.1 * n, y: 5 + 0.05 * n }, k: 0.5 + 0.01 * n });
            sim.step();
            worst = Math.max(worst, Math.abs(sim.energy().conserved - c0));
        }
        return worst;
    };
    const base = drift(false), moved = drift(true);
    assert.ok(moved < 2 * base + 1e-9, `conserved drifted ${moved} against ${base} without moving`);
});

test('a restraint edit inside a transaction is rolled back and committed with its energy', () => {
    const { sim, r } = restrained(new PeriodicBoundary());
    const u0 = sim._potentialEnergy(), c0 = sim.energy().conserved;
    const tx = sim.topology.begin({ energy: true });
    r.set(1, { k: 9, r0: 1, w: 0.2 });
    r.set(0, { point: { x: 2, y: 3 } });
    assert.ok(Math.abs(tx.dU() - (sim._potentialEnergy() - u0)) < 1e-12);
    tx.rollback();
    assert.equal(sim._potentialEnergy(), u0);
    assert.deepEqual(r.entries[1], { k: 2, r0: 4, w: 1.3, i: 1, j: 3 });
    sim.topology.edit(t => r.set(1, { w: 0 }), { energy: true });
    assert.ok(Math.abs(sim.energy().conserved - c0) < 1e-12);
    assert.throws(() => r.set(1, { point: { x: 1, y: 1 } }), /no point/);
    assert.throws(() => r.set(0, { r0: -1 }), /r0/);
    assert.throws(() => r.set(0, { w: -1 }), /w must/);
    const v = [sim.topology.version, sim.topologyVersion];
    sim.topology.edit(t => r.set(0, { k: 4 }));
    const tx2 = sim.topology.begin(); r.set(0, { k: 5 }); tx2.rollback();
    assert.deepEqual([sim.topology.version, sim.topologyVersion], v);
    assert.ok(!sim.topology.inTransaction);
});
