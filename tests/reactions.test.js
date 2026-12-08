import test from 'node:test';
import assert from 'node:assert/strict';
import { Simulation, PeriodicBoundary, ReflectiveBoundary, SlabBoundary, RestraintForce, Switch, createRng, createSystem } from '../src/index.js';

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

const waterDimer = ({ style = 'lj/cut/coul/dsf', timestep = 0.25, temperature = 300, rigid = false } = {}) => {
    const h = (ox, oy, deg) => ({ species: 'Hw', x: ox + 0.9572 * Math.cos(deg * Math.PI / 180), y: oy + 0.9572 * Math.sin(deg * Math.PI / 180) });
    return createSystem({
        box: { width: 30, height: 30 }, integrator: 'verlet', timestep, seed: 3,
        pair: { style, cutoff: 9 }, special: { lj: [0, 0, 0], coul: [0, 0, 0] },
        forceField: {
            Ow: { mass: 15.9994, q: -0.83, epsilon: 0.102, sigma: 3.188 },
            Hw: { mass: 1.008, q: 0.415, epsilon: 0.01, sigma: 1 },
            Hx: { mass: 2.016, q: 0.415, epsilon: 0.05, sigma: 1.6 },
            bonds: { OH: { K: 450, r0: 0.9572 } }, angles: { HOH: { K: 55, theta0: 104.52 } },
        },
        atoms: [{ species: 'Ow', x: 12, y: 15 }, h(12, 15, 0), h(12, 15, 104.52), { species: 'Ow', x: 14.9, y: 15 }, h(14.9, 15, 52.26), h(14.9, 15, -52.26)],
        bond: { style: 'harmonic' }, angle: { style: 'harmonic' },
        bonds: [['OH', 0, 1], ['OH', 0, 2], ['OH', 3, 4], ['OH', 3, 5]], angles: [['HOH', 1, 0, 2], ['HOH', 4, 3, 5]],
        ...(temperature && { velocity: { temperature } }),
        ...(rigid && { rigid: {
            templates: { water: [{ species: 'Ow', dx: 0, dy: 0 }, { species: 'Hw', dx: 0.7570, dy: 0.5859 }, { species: 'Hw', dx: -0.7570, dy: 0.5859 }] },
            molecules: [{ template: 'water', x: 18, y: 16 }],
        } }),
    });
};

test('conserved stays flat across a switch in NVE', () => {
    const drift = withSwitch => {
        const sim = waterDimer(), c0 = sim.energy().conserved, evaluations = [];
        let worst = 0;
        for (let n = 0; n < 600; n++) {
            if (withSwitch && n === 1) sim.addSwitch(new Switch({ duration: 100, terms: [{ kind: 'bond', atoms: [0, 1], from: 1, to: 0 }], blends: [{ atom: 1, species: 'Hx', from: 0, to: 1 }] }));
            evaluations.push(sim._forceEvaluations);
            sim.step();
            worst = Math.max(worst, Math.abs(sim.energy().conserved - c0));
        }
        if (withSwitch) assert.deepEqual([evaluations[2] - evaluations[1], evaluations[300] - evaluations[2]], [2, 298], 'the start values are evaluated at the next step, then one evaluation per step');
        if (withSwitch) assert.deepEqual([sim.switches.length, sim.store.species[1], sim.topology.blends().length, sim.topology.tables.bond.weight[0]], [0, 'Hx', 0, 0]);
        return worst;
    };
    const base = drift(false), switched = drift(true);
    assert.ok(switched < 2 * base, `conserved drifted ${switched} across the switch against ${base} without it`);
});

test('a finished switch leaves the same state as instant edits', () => {
    const build = () => {
        const sim = waterDimer({ timestep: 0.5 });
        sim.addForce(new RestraintForce({ entries: [{ atoms: [1, 3], k: 0, r0: 2 }] }));
        return sim;
    };
    const sim = build(), restraint = sim.forces.at(-1);
    let done = 0;
    sim.addSwitch(new Switch({
        duration: 40, shape: 'linear', onDone: s => { done++; assert.equal(s, sim); },
        terms: [{ kind: 'bond', atoms: [0, 1], from: 1, to: 0 }, { kind: 'angle', atoms: [4, 3, 5], from: 1, to: 0.5 }],
        charges: [{ atom: 1, from: 0.415, to: 0.2 }, { atom: 3, from: -0.83, to: -0.615 }],
        blends: [{ atom: 1, species: 'Hx', from: 0, to: 1 }, { atom: 4, species: 'Hx', from: 0.3, to: 0 }],
        restraints: [{ force: restraint, index: 0, from: { k: 0, r0: 2 }, to: { k: 5, r0: 1.5 } }],
    }));
    for (let n = 0; n < 80 && sim.switches.length; n++) sim.step();
    assert.deepEqual([done, sim.switches.length, sim.hooks.endOfStep.length], [1, 0, 0]);
    const twin = build(), s = sim.store, t = twin.store;
    for (const k of ['x', 'y', 'vx', 'vy']) t[k].set(s[k].subarray(0, s.count));
    twin.topology.edit(tx => {
        tx.setWeight('bond', [0, 1], 0);
        tx.setWeight('angle', [4, 3, 5], 0.5);
        tx.setSpecies(1, 'Hx');
        tx.setCharge(1, 0.2);
        tx.setCharge(3, -0.615);
        twin.forces.at(-1).set(0, { k: 5, r0: 1.5 });
    });
    const state = x => [[...x.store.species.slice(0, 6)], [...x.store.charge.subarray(0, 6)], [...x.store.mass.subarray(0, 6)],
        [...x.topology.tables.bond.weight.subarray(0, 4)], [...x.topology.tables.angle.weight.subarray(0, 2)], x.topology.blends()];
    assert.deepEqual(state(sim), state(twin));
    const u = sim.energy().potential, v = twin.energy().potential;
    assert.ok(Math.abs(u - v) <= 1e-12 * Math.abs(v), `${u} vs ${v}`);
});

test('a switch step patches the forces to those of a full evaluation, rigid bodies included', () => {
    for (const style of ['lj/cut/coul/dsf', 'lj/sf/coul/dsf']) {
        const sim = waterDimer({ style, rigid: true });
        sim.addForce(new RestraintForce({ entries: [{ atoms: [1, 3], k: 2, r0: 2 }, { atom: 7, point: { x: 18, y: 14 }, k: 1 }] }));
        sim.addSwitch(new Switch({
            duration: 50, terms: [{ kind: 'bond', atoms: [0, 1], from: 1, to: 0 }],
            blends: [{ atom: 1, species: 'Hx', from: 0, to: 1 }, { atom: 7, species: 'Hx', from: 0, to: 1 }],
            restraints: [{ force: sim.forces.at(-1), index: 0, from: { k: 2 }, to: { k: 8 } }],
        }));
        for (let n = 0; n < 5; n++) sim.step();
        const set = sim.sets.find(s => s.torque), n = sim.store.count, b = set.count;
        const forces = () => [...sim.store.fx.subarray(0, n), ...sim.store.fy.subarray(0, n), ...set.fx.subarray(0, b), ...set.fy.subarray(0, b), ...set.torque.subarray(0, b)];
        const patched = forces();
        sim.computeForces();
        const fresh = forces(), scale = Math.max(...fresh.map(Math.abs));
        patched.forEach((v, k) => assert.ok(Math.abs(v - fresh[k]) <= 1e-9 * scale, `${style} [${k}]: patched ${v}, evaluated ${fresh[k]}`));
    }
});

test('a switch leaves the forces a postForce hook set', () => {
    const sim = waterDimer();
    sim.hooks.postForce.push(s => { s.store.fx[3] = 0; s.store.fy[3] = 0; });
    sim.addSwitch(new Switch({ duration: 50, blends: [{ atom: 1, species: 'Hx', from: 0, to: 1 }] }));
    for (let n = 0; n < 3; n++) {
        sim.step();
        assert.deepEqual([sim.store.fx[3], sim.store.fy[3]], [0, 0], `step ${n}`);
    }
});

test('the work a switch books equals the potential change at fixed positions', () => {
    for (const style of ['lj/cut/coul/dsf', 'lj/sf/coul/dsf']) {
        const sim = waterDimer({ style, temperature: 0 });
        sim.addForce(new RestraintForce({ entries: [{ atom: 2, point: { x: 10, y: 17 }, k: 1, r0: 0.5 }] }));
        const u0 = sim.energy().potential, l0 = sim.ledger.topology, sw = new Switch({
            duration: 10,
            terms: [{ kind: 'bond', atoms: [0, 1], from: 1, to: 0.2 }, { kind: 'angle', atoms: [1, 0, 2], from: 0.7, to: 0 }],
            blends: [{ atom: 1, species: 'Hx', from: 0, to: 1 }, { atom: 5, species: 'Hx', from: 0.1, to: 0.8 }],
            restraints: [{ force: sim.forces.at(-1), index: 0, from: { k: 1, point: { x: 10, y: 17 } }, to: { k: 6, point: { x: 11, y: 16 } } }],
        });
        sim.addSwitch(sw);
        const potential = sim._potentialEnergy.bind(sim);
        let full = 0;
        sim._potentialEnergy = () => { full++; return potential(); };
        while (sim.switches.length) for (const h of sim.hooks.endOfStep) h(sim);
        sim._potentialEnergy = potential;
        const du = sim.energy().potential - u0;
        assert.equal(full, 2, `${style}: the full potential is evaluated only by the species change at completion`);
        assert.ok(Math.abs(sw.work - du) <= 1e-9 * Math.abs(u0), `${style}: booked ${sw.work}, potential change ${du}`);
        assert.ok(Math.abs(sim.ledger.topology - l0 - du) <= 1e-9 * Math.abs(u0), `${style}: ledger`);
    }
});

test('a switch refuses held atoms, foreign blends and an open transaction, and a work transaction only soft edits', () => {
    const sim = waterDimer(), top = sim.topology, ring = kind => [{ kind, atoms: [0, 1, 2], from: 1, to: 0 }, { kind, atoms: [1, 0, 2], from: 1, to: 0 }];
    assert.doesNotThrow(() => new Switch({ duration: 10, terms: ring('angle') }));
    assert.throws(() => new Switch({ duration: 10, terms: [...ring('angle'), { kind: 'angle', atoms: [2, 1, 0], from: 1, to: 0 }] }), /^RangeError: Switch: angle 2-1-0 is set by two entries/);
    sim.addSwitch(new Switch({ duration: 10, terms: [{ kind: 'bond', atoms: [0, 1], from: 1, to: 0 }] }));
    assert.throws(() => sim.addSwitch(new Switch({ duration: 10, charges: [{ atom: 1, from: 0.415, to: 0 }] })), /^RangeError: addSwitch: atom 1 is held by another active Switch/);
    top.setBlend(4, 'Hx', 0.5);
    assert.throws(() => sim.addSwitch(new Switch({ duration: 10, blends: [{ atom: 4, species: 'Hx', from: 0, to: 1 }] })), /^RangeError: addSwitch: atom 4 has a blend another owner set/);
    const tx = top.begin();
    assert.throws(() => sim.addSwitch(new Switch({ duration: 10, blends: [{ atom: 5, species: 'Hx', from: 0, to: 1 }] })), /^RangeError: addSwitch: a topology transaction is open/);
    assert.throws(() => tx.book(1), /^RangeError: topology\.book: needs a transaction begun with \{ work: true \}/);
    tx.rollback();
    const epoch = sim.ledger.epoch, l0 = sim.ledger.topology, work = top.begin({ work: true });
    assert.throws(() => work.setCharge(5, 0), /^RangeError: topology\.setCharge: a transaction begun with \{ work: true \} takes only/);
    work.setWeight('bond', [3, 4], 0.5);
    work.book(2);
    assert.deepEqual(work.commit(), { dU: 2 });
    assert.deepEqual([sim.ledger.epoch, sim.ledger.topology - l0], [epoch, 2]);
});
