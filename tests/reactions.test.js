import test from 'node:test';
import assert from 'node:assert/strict';
import { Simulation, LJForce, HarmonicBondForce, RattleConstraint, VelocityVerletIntegrator, PeriodicBoundary, ReflectiveBoundary, SlabBoundary, RestraintForce, Switch, Reaction, VelocityLimit, LangevinThermostat, NoseHooverChainThermostat, bondBreak, bondCreate, createRng, createSystem } from '../src/index.js';
import { FORCE_CONV } from '../src/utils/units.js';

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
    tx.setPosition(3, 5, 5);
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

test('a restrained atom cannot be removed, and removing another renumbers the restraints', () => {
    const sim = new Simulation({ width: 20, height: 20, boundary: new PeriodicBoundary(), rng: createRng(5) });
    for (const [x, y] of [[1, 1], [5, 5], [9, 9]]) sim.addParticle({ x, y, mass: 12 });
    const r = new RestraintForce({ entries: [{ atoms: [0, 2], k: 2, r0: 4 }] });
    sim.addForce(r);
    assert.throws(() => sim.removeParticle(2), /^RangeError: RestraintForce: cannot remove atom 2, which has a restraint/);
    sim.removeParticle(1);
    assert.deepEqual([r.entries[0].i, r.entries[0].j, sim.store.x[1]], [0, 1, 9]);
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

test('removeSwitch stops a running switch where it is, also from an earlier hook of the step', () => {
    const sim = waterDimer(), sw = new Switch({ duration: 100, terms: [{ kind: 'bond', atoms: [0, 1], from: 1, to: 0 }] });
    let stop = false;
    sim.hooks.endOfStep.push(s => { if (stop) s.removeSwitch(sw); });
    sim.addSwitch(sw);
    for (let k = 0; k < 100; k++) sim.step();
    const kept = [sw.progress, sim.topology.tables.bond.weight[0], sim.ledger.topology];
    stop = true;
    for (let k = 0; k < 50; k++) sim.step();
    assert.deepEqual([sw.progress, sim.topology.tables.bond.weight[0], sim.ledger.topology, sim.switches.length, sw.holds(0)], [...kept, 0, false]);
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
        assert.deepEqual(sim.topology.blends(), [{ atom: 5, species: 'Hx', w: 0.8 }], `${style}: a blend that ends between 0 and 1 stays`);
    }
});

test('a switch measures a bonded style that replaces the term loops from its whole energy, and such a style weights only by declaring it', () => {
    class Whole extends HarmonicBondForce {
        weighted = true;
        potentialEnergy(store, sim) { return super.potentialEnergy(store, sim); }
    }
    const assigned = new HarmonicBondForce();
    assigned.weighted = false;
    assert.deepEqual([new HarmonicBondForce().weighted, new (class extends HarmonicBondForce { applyTerms() {} })().weighted, new Whole().weighted, assigned.weighted], [true, false, true, false]);
    const sim = waterDimer({ temperature: 0 });
    sim.removeForce(sim.forces.find(f => f instanceof HarmonicBondForce));
    sim.addForce(new Whole({ topology: sim.topology }));
    const u0 = sim.energy().potential, sw = new Switch({ duration: 10, terms: [{ kind: 'bond', atoms: [0, 1], from: 1, to: 0.2 }] });
    sim.addSwitch(sw);
    while (sim.switches.length) for (const h of sim.hooks.endOfStep) h(sim);
    const du = sim.energy().potential - u0;
    assert.ok(Math.abs(sw.work - du) <= 1e-9 * Math.abs(u0), `booked ${sw.work}, potential change ${du}`);
});

test('a switch refuses held atoms, foreign blends and an open transaction, and a work transaction only soft edits', () => {
    const sim = waterDimer(), top = sim.topology, ring = kind => [{ kind, atoms: [0, 1, 2], from: 1, to: 0 }, { kind, atoms: [1, 0, 2], from: 1, to: 0 }];
    assert.doesNotThrow(() => new Switch({ duration: 10, terms: ring('angle') }));
    assert.throws(() => new Switch({ duration: 10, terms: [...ring('angle'), { kind: 'angle', atoms: [2, 1, 0], from: 1, to: 0 }] }), /^RangeError: Switch: angle 2-1-0 is set by two entries/);
    sim.addSwitch(new Switch({ duration: 10, terms: [{ kind: 'bond', atoms: [0, 1], from: 1, to: 0 }] }));
    assert.throws(() => sim.addSwitch(new Switch({ duration: 10, charges: [{ atom: 1, from: 0.415, to: 0 }] })), /^RangeError: addSwitch: atom 1 is held by another active Switch/);
    top.setBlend(4, 'Hx', 0.5);
    assert.throws(() => sim.addSwitch(new Switch({ duration: 10, blends: [{ atom: 4, species: 'Hx', from: 0, to: 1 }] })), /^RangeError: addSwitch: atom 4 has a blend another owner set/);
    assert.throws(() => sim.removeForce(sim.forces.find(f => f.blendCorrection && f.blendsSpecies !== false)), /^RangeError: removeForce: the \w+ is the only force that blends species/);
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

test('Metropolis acceptance follows exp(-(dU - offset)/kT)', () => {
    const sim = new Simulation({ width: 20, height: 20, rng: createRng(1) });
    sim.store.add({ x: 10, y: 10, mass: 12 });
    sim.addForce(new RestraintForce({ entries: [{ atom: 0, point: { x: 10, y: 10 }, k: 2, r0: 0 }] }));
    const temperature = 300, offset = 0.4, r = new Reaction({
        candidates: () => [0], apply: (tx, i) => tx.setPosition(i, 11, 10), metropolis: { temperature, offset }, rng: createRng(7),
    });
    r.on('react', () => sim.topology.setPosition(0, 10, 10));
    sim.addReaction(r);
    const N = 4000;
    for (let n = 0; n < N; n++) sim.step();
    const p = Math.exp(-(1 - offset) / (0.0019872067 * temperature)), rate = r.stats.accepted / N, sigma = Math.sqrt(p * (1 - p) / N);
    assert.deepEqual([r.stats.attempts, r.stats.accepted + r.stats.rejected], [N, N]);
    assert.ok(Math.abs(r.stats.dU - 1) < 1e-12, `dU ${r.stats.dU}`);
    assert.ok(Math.abs(rate - p) < 3 * sigma, `acceptance ${rate}, expected ${p} +- ${sigma}`);
});

const waters = fixes => {
    const atoms = [], bonds = [];
    for (let m = 0; m < 49; m++) {
        const x = 3.6 * (m % 7) + 1.8, y = 3.6 * Math.floor(m / 7) + 1.8, t = 0.7 * m;
        atoms.push({ species: 'O', x, y }, ...[-0.9, 0.9].map(d => ({ species: 'H', x: x + 0.96 * Math.cos(t + d), y: y + 0.96 * Math.sin(t + d) })));
        bonds.push(['OH', 3 * m, 3 * m + 1], ['OH', 3 * m, 3 * m + 2]);
    }
    return createSystem({
        box: { width: 25.2, height: 25.2 }, timestep: 0.5, seed: 1, velocity: { temperature: 300, seed: 1 }, fixes,
        forceField: { O: { mass: 16, q: -0.8, epsilon: 0.15, sigma: 3.15 }, H: { mass: 1, q: 0.4, epsilon: 0, sigma: 1 }, bonds: { OH: { K: 450, r0: 0.96 } } },
        atoms, pair: { style: 'lj/sf/coul/dsf', cutoff: 6, coulCutoff: 6, alpha: 0.2 }, bond: { style: 'harmonic' }, bonds,
    });
};

test('a rejected reaction leaves the next steps bit-identical to never trying', () => {
    const fixes = [{ style: 'langevin', temperature: 300, damp: 100 }];
    const a = waters(fixes), b = waters(fixes), c = waters(fixes), n = a.store.count;
    const hop = acceptance => new Reaction({
        every: 5,
        candidates: (sim, query) => {
            const p = query.pairs('O', 'O', 0, 4), out = [];
            for (let k = 0; k < p.length; k += 2) out.push([p[k], p[k + 1]]);
            return out;
        },
        apply: (tx, [d, acc], sim) => {
            tx.removeBond(d, d + 1);
            tx.addBond('OH', acc, d + 1);
            tx.setPosition(d + 1, sim.store.x[acc] + 0.96, sim.store.y[acc]);
            tx.setSpecies(acc + 1, 'O', { keepCharge: true });
        },
        ...acceptance, rng: createRng(3),
    });
    const tried = [hop({ metropolis: { temperature: 300, offset: -1e4 } }), hop({ probability: 0 })];
    b.addReaction(tried[0]);
    c.addReaction(tried[1]);
    const potential = c._potentialEnergy.bind(c);
    let evaluated = 0;
    c._potentialEnergy = () => { evaluated++; return potential(); };
    for (let k = 0; k < 50; k++) { a.step(); b.step(); c.step(); }
    for (const r of tried) assert.deepEqual([r.stats.attempts, r.stats.rejected], [10, 10]);
    assert.deepEqual([evaluated, c._forceEvaluations], [0, a._forceEvaluations], 'a round with no acceptance evaluates no potential and no extra forces');
    for (const sim of [b, c]) for (const key of ['x', 'y', 'vx', 'vy']) assert.deepEqual([...sim.store[key].subarray(0, n)], [...a.store[key].subarray(0, n)], key);
});

const chain = (extra = {}) => createSystem({
    box: { width: 60, height: 20 }, timestep: 1, seed: 2, integrator: 'verlet',
    forceField: { A: { mass: 12, epsilon: 0.01, sigma: 1 }, B: { mass: 12, epsilon: 0.01, sigma: 1 }, bonds: { AA: { K: 10, r0: 1.5 } } },
    atoms: Array.from({ length: 8 }, (_, i) => ({ species: 'A', x: 5 + 1.5 * i, y: 10 })),
    pair: { style: 'lj/cut', cutoff: 3 }, bond: { style: 'harmonic' }, bonds: [], ...extra,
});

test('choose all applies each atom once per round', () => {
    const sim = chain(), seen = [];
    const r = new Reaction({
        choose: 'all', candidates: () => [[0, 1], [1, 2], [2, 3], [4, 5], [5, 6]],
        accept: ([i, j], s) => !s.topology.has('bond', i, j), apply: (tx, [i, j]) => tx.addBond('AA', i, j),
    });
    r.on('react', ({ candidate, dU }) => seen.push([...candidate, dU]));
    sim.addReaction(r);
    sim.step();
    assert.deepEqual(seen, [[0, 1, null], [2, 3, null], [4, 5, null]]);
    sim.step();
    assert.deepEqual(seen.slice(3), [[1, 2, null], [5, 6, null]]);
    assert.deepEqual(r.stats, { attempts: 5, accepted: 5, rejected: 0, dU: null });

    const twice = chain(), late = new Reaction({
        choose: 'all', candidates: () => [[0, 1], [2, 3], [3, 4], [5, 6], [6, 7]],
        apply: (tx, [i, j], s) => {
            tx.addBond('AA', i, j);
            if (i === 2 && s.topology.has('bond', 0, 1)) tx.setVelocity(1, 0, 0);
            if (i === 5) tx.setVelocity(5, s.topology.has('bond', 0, 1) ? 1 : 0, 0);
        },
    });
    twice.store.vx[1] = 0.3;
    twice.addReaction(late);
    for (const h of twice.hooks.endOfStep) h(twice);
    const bonds = [[0, 1], [2, 3], [3, 4], [5, 6], [6, 7]].map(([i, j]) => twice.topology.has('bond', i, j));
    assert.deepEqual([bonds, twice.store.vx[1], twice.store.vx[5], late.stats.attempts], [[true, false, true, false, true], 0.3, 0, 3],
        'a second run that edits an atom of an earlier accepted candidate, or leaves its own otherwise, drops the candidate, and the candidates its atoms kept out are tried');

    let calls = 0;
    const drifting = chain();
    drifting.addReaction(new Reaction({ candidates: () => [[0, 1]], apply: tx => tx.setVelocity(0, ++calls, 0) }));
    assert.throws(() => drifting.step(), /^RangeError: Reaction: apply left atoms 0 otherwise when applied again than at first/);
});

test('an accepted reaction stabilizes the atoms it edited, and reactions skip atoms a Switch or a stabilization holds', () => {
    const sim = chain({ bonds: [['AA', 6, 7]], integrator: 'baoab' }), made = [];
    sim.store.vx.fill(0.2, 0, 8);
    sim.addSwitch(new Switch({ duration: 100, terms: [{ kind: 'bond', atoms: [6, 7], from: 1, to: 0.5 }] }));
    const r = new Reaction({
        choose: 'all', candidates: () => [[5, 6], [1, 2], [2, 3], [0, 3]],
        accept: ([i, j], s) => !s.topology.has('bond', i, j),
        apply: (tx, [i, j]) => { tx.addBond('AA', i, j); if (i === 0) tx.setVelocity(4, 0.2, 0); },
        stabilize: { steps: 3, maxDisplacement: 0.01, thermostat: group => made[made.length] = new LangevinThermostat({ temperature: 0, gamma: 0.1, group, rng: createRng(4) }) },
    });
    assert.throws(() => chain().addReaction(r), /^RangeError: addReaction: the stabilization thermostat needs an integrator with a thermostat step; the simulation's VelocityVerletIntegrator has none/);
    sim.addReaction(r);
    sim.step();
    assert.equal(r.stats.attempts, 2, '5-6 touches the Switch\'s atom 6, 2-3 the atom 2 that 1-2 edited');
    const limits = sim.velocityLimits;
    assert.deepEqual(limits.map(l => [...l.group.indices]), [[1, 2], [0, 3, 4]]);
    assert.deepEqual(sim.thermostats, made);
    assert.ok(made[1].group === limits[1].group);
    for (let k = 0; k < 3; k++) {
        const x = [...sim.store.x.subarray(0, 8)];
        sim.step();
        // The first step's first half-drift still carries the speed from before the stabilization.
        if (k) for (const i of [0, 1, 2, 3, 4]) assert.ok(Math.abs(sim.store.x[i] - x[i]) <= 0.012, `step ${k}: atom ${i} moved ${sim.store.x[i] - x[i]}`);
        assert.ok(Math.abs(sim.store.x[5] - x[5]) > 0.1, 'atom 5 is not limited');
    }
    assert.deepEqual([r.stats.attempts, sim.velocityLimits.map(l => [...l.group.indices]), sim.thermostats.length], [3, [[2, 3]], 1], 'released after 3 steps, 2-3 reacts');
    const heat = [...made, ...limits].reduce((h, p) => h + p.heat, 0);
    assert.ok(made[0].heat < 0 && made[1].heat < 0, 'the stabilization thermostats ran');
    assert.ok(heat < 0 && Math.abs(sim.energy().heat - heat) <= 1e-12 * -heat, 'the released parts keep their heat in the ledger');

    const once = chain({ bonds: [['AA', 6, 7]] }), N = 1000;
    once.addSwitch(new Switch({ duration: 1e6, terms: [{ kind: 'bond', atoms: [6, 7], from: 1, to: 0.5 }] }));
    const pick = new Reaction({ candidates: () => [[5, 6], [1, 2]], apply: (tx, [i, j]) => tx.addBond('AA', i, j), probability: 0.5, rng: 11 });
    pick.on('react', () => once.topology.removeBond(1, 2));
    once.addReaction(pick);
    for (let n = 0; n < N; n++) for (const h of once.hooks.endOfStep) h(once);
    assert.ok(pick.stats.attempts === N && Math.abs(pick.stats.accepted / N - 0.5) < 3 * Math.sqrt(0.25 / N), `the held 5-6 takes no draw: ${pick.stats.accepted} of ${pick.stats.attempts}`);
});

const round = sim => {
    const e = sim.energy();
    for (const h of sim.hooks.endOfStep) h(sim);
    const after = sim.energy();
    assert.ok(Math.abs(after.conserved - e.conserved) < 1e-9 && after.epoch === e.epoch, `conserved ${after.conserved - e.conserved}, epoch ${e.epoch} to ${after.epoch}`);
};

test('bondBreak breaks a bond stretched past rmax, and bondCreate bonds a pair inside rmax up to maxBonds', () => {
    const atoms = [[10, 10], [13, 10], [15.8, 10], [30, 10], [32.5, 10], [30, 11.5], [28.7, 9.25]].map(([x, y]) => ({ species: 'A', x, y }));
    const ff = { A: { mass: 12, epsilon: 0.01, sigma: 1 }, bonds: { AA: { K: 10, r0: 1.5 } }, angles: { AAA: { K: 10, theta0: 180 } }, trigonals: { T: { K: 5 } } };
    const sim = chain({
        atoms, forceField: ff, angle: { style: 'harmonic' }, trigonal: { style: 'cosine' },
        bonds: [['AA', 0, 1], ['AA', 1, 2], ['AA', 3, 4], ['AA', 3, 5], ['AA', 3, 6]], angles: [['AAA', 0, 1, 2]], trigonals: [['T', 3, 4, 5, 6]],
    });
    sim.addReaction(bondBreak({ type: 'AA', rmax: 2 }));
    round(sim);
    const top = sim.topology;
    assert.deepEqual([[0, 1], [1, 2], [3, 4], [3, 5]].map(([i, j]) => top.has('bond', i, j)), [false, true, false, true], 'atom 1 picks its longer bond, 0-1, so 1-2 is not mutual');
    assert.deepEqual([top.tables.angle.count, top.tables.trigonal.count], [0, 0], 'the terms over a broken bond go with it');

    const half = chain({ atoms: atoms.slice(0, 3), bonds: [['AA', 0, 1], ['AA', 1, 2]] }), N = 1000;
    const r = bondBreak({ type: 'AA', rmax: 2, probability: 0.5, rng: 9 });
    r.on('react', () => half.topology.addBond('AA', 0, 1));
    half.addReaction(r);
    for (let n = 0; n < N; n++) {
        for (const h of half.hooks.endOfStep) h(half);
        assert.ok(half.topology.has('bond', 1, 2), 'never the shorter bond');
    }
    assert.ok(Math.abs(r.stats.accepted / N - 0.5) < 3 * Math.sqrt(0.25 / N) && r.stats.attempts === N, `broke ${r.stats.accepted} of ${r.stats.attempts}`);

    const grow = chain({ atoms: [[20, 10, 'A'], [21.2, 10, 'B'], [20, 11.4, 'B'], [18.4, 10, 'B'], [20, 8, 'B'], [30, 10, 'B']].map(([px, py, species]) => ({ species, x: px, y: py })) });
    const create = bondCreate({ species: ['A', 'B'], rmin: 0, rmax: 1.9, type: 'AA', maxBonds: 2 });
    grow.addReaction(create);
    for (let k = 0; k < 4; k++) round(grow);
    assert.deepEqual(grow.topology.partners(0).sort((a, b) => a - b), [1, 2]);
    assert.deepEqual(create.stats, { attempts: 2, accepted: 2, rejected: 0, dU: null });
});

test('the velocity limit caps displacement and tallies the heat', () => {
    const sim = createSystem({
        box: { width: 200, height: 20 }, timestep: 1, integrator: 'verlet', groups: { fast: [0, 1] },
        forceField: { A: { mass: 12, epsilon: 0.01, sigma: 1 } }, pair: { style: 'lj/cut', cutoff: 3 },
        atoms: [{ species: 'A', x: 10, y: 10, vx: 0.5 }, { species: 'A', x: 50, y: 10, vx: -0.3, vy: 0.2 }, { species: 'A', x: 90, y: 10, vx: 0.5 }],
        fixes: [{ style: 'nve/limit', group: 'fast', xmax: 0.05 }],
    });
    const limit = sim.velocityLimits[0], c0 = sim.energy().conserved, k0 = sim.kineticEnergy();
    assert.ok(limit instanceof VelocityLimit);
    for (let k = 0; k < 10; k++) {
        const x = [...sim.store.x.subarray(0, 3)], y = [...sim.store.y.subarray(0, 3)];
        sim.step();
        const d = i => Math.hypot(sim.store.x[i] - x[i], sim.store.y[i] - y[i]);
        if (k) assert.ok(Math.abs(d(0) - 0.05) < 1e-12 && Math.abs(d(1) - 0.05) < 1e-12, `step ${k}: ${d(0)}, ${d(1)}`);
        assert.ok(Math.abs(d(2) - 0.5) < 1e-12);
    }
    const removed = (k0 - sim.kineticEnergy()) / FORCE_CONV, e = sim.energy();
    assert.ok(removed > 0 && Math.abs(e.heat + removed) < 1e-12 * removed, `heat ${e.heat}, removed ${removed}`);
    assert.ok(Math.abs(e.conserved - c0) < 1e-14 * Math.abs(c0), `conserved ${e.conserved - c0}`);
    sim.removeVelocityLimit(limit);
    assert.equal(sim.energy().heat, e.heat);

    const stretched = dt => {
        const bond = createSystem({
            box: { width: 40, height: 40 }, timestep: dt, integrator: 'verlet',
            forceField: { A: { mass: 12, epsilon: 0, sigma: 1 }, bonds: { AA: { K: 100, r0: 1.5 } } },
            atoms: [{ species: 'A', x: 18, y: 20 }, { species: 'A', x: 21, y: 20 }],
            pair: { style: 'lj/cut', cutoff: 3 }, bond: { style: 'harmonic' }, bonds: [['AA', 0, 1]],
        });
        bond.addVelocityLimit(new VelocityLimit({ group: [0, 1], maxDisplacement: 0.03 * dt }));
        const b0 = bond.energy().conserved;
        for (let k = 0; k < 200 / dt; k++) bond.step();
        return Math.abs(bond.energy().conserved - b0);
    };
    const coarse = stretched(0.25), fine = stretched(0.125);
    assert.ok(fine < coarse / 3 && coarse < 1e-3, `conserved drift ${coarse} at dt 0.25, ${fine} at 0.125: the cap's heat is exact`);
});

test('a velocity limit on constrained atoms keeps conserved flat and the displacement bound', () => {
    const dimers = xmax => {
        const sim = new Simulation({ width: 30, height: 30, dt: 1, rng: createRng(1), integrator: new VelocityVerletIntegrator() }), pairs = [];
        for (let k = 0; k < 9; k++) {
            const cx = 10 * (k % 3) + 5, cy = 10 * Math.floor(k / 3) + 5, a = 0.7 * k;
            sim.addParticle({ x: cx - 1.7 * Math.cos(a), y: cy - 1.7 * Math.sin(a), mass: 16, species: 'A' });
            sim.addParticle({ x: cx + 1.7 * Math.cos(a), y: cy + 1.7 * Math.sin(a), mass: 16, species: 'A' });
            pairs.push([2 * k, 2 * k + 1, 3.4]);
        }
        sim.addForce(new LJForce({ species: { A: { epsilon: 0.2, sigma: 3 } } }));
        sim.addConstraint(new RattleConstraint({ pairs }));
        sim.initVelocities(300);
        if (xmax) sim.addVelocityLimit(new VelocityLimit({ group: Array.from({ length: 9 }, (_, k) => 2 * k), maxDisplacement: xmax }));
        return sim;
    };
    const run = xmax => {
        const sim = dimers(xmax), c0 = sim.energy().conserved;
        let moved = 0;
        for (let k = 0; k < 200; k++) {
            const x = [...sim.store.x.subarray(0, 18)], y = [...sim.store.y.subarray(0, 18)];
            sim.step();
            if (k) for (let i = 0; i < 18; i += 2) moved = Math.max(moved, Math.hypot(...sim.boundary.minImage(sim.store.x[i] - x[i], sim.store.y[i] - y[i], sim)));
        }
        const e = sim.energy();
        return { drift: Math.abs(e.conserved - c0), heat: e.heat, moved };
    };
    const free = run(0), limited = run(0.002);
    assert.ok(limited.heat < -1 && limited.drift < 10 * free.drift + 1e-5, `drift ${limited.drift} against ${free.drift} unlimited, heat ${limited.heat}`);
    assert.ok(limited.moved <= 0.002 * 1.001, `moved ${limited.moved}`);
});

test('a stabilization thermostat keeps conserved continuous beside a global Nose-Hoover chain', () => {
    const sim = waters([{ style: 'nvt', temperature: 300, damp: 50 }]);
    sim.addReaction(new Reaction({
        every: 100, candidates: () => [15], apply: (tx, o) => tx.setVelocity(o + 1, 0.05, 0), rng: 1,
        stabilize: { steps: 50, maxDisplacement: 1, thermostat: group => new NoseHooverChainThermostat({ temperature: 1000, tau: 20, group }) },
    }));
    let prev = sim.energy().conserved, worst = 0;
    for (let k = 0; k < 500; k++) {
        sim.step();
        const c = sim.energy().conserved;
        worst = Math.max(worst, Math.abs(c - prev));
        prev = c;
    }
    assert.ok(worst < 0.5, `conserved jumped by ${worst} in one step`);
});
