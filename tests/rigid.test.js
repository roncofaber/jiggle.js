import test from 'node:test';
import assert from 'node:assert/strict';
import {
    Simulation, RigidBodySet, LJForce, LangevinThermostat, CSVRThermostat, NoseHooverChainThermostat, VelocityVerletIntegrator,
    PeriodicBoundary, SlabBoundary, ReflectiveBoundary, createRng, createSystem, KB, FORCE_CONV,
} from '../src/index.js';

// An equilateral triangle of three equal masses, 1.5 Å from its centre
const TRIANGLE = [0, 1, 2].map(k => ({ species: 'A', mass: 10, radius: 1, dx: 1.5 * Math.cos(2 * Math.PI * k / 3), dy: 1.5 * Math.sin(2 * Math.PI * k / 3) }));

function bodies({ n = 30, width = 60, height = width, boundary, integrator, seed = 1, lj = true, speed = 0 } = {}) {
    const rng = createRng(seed);
    const sim = new Simulation({ width, height, dt: 1, rng, ...(boundary && { boundary }), ...(integrator && { integrator }) });
    const set = new RigidBodySet({ template: TRIANGLE });
    const side = Math.ceil(Math.sqrt(n)), cx = width / side, cy = height / side;
    for (let b = 0; b < n; b++) {
        const a = 2 * Math.PI * rng.random();
        set.add(sim.store, { x: (b % side + 0.5) * cx, y: (Math.floor(b / side) + 0.5) * cy, theta: 2 * Math.PI * rng.random(), vx: speed * Math.cos(a), vy: speed * Math.sin(a) });
    }
    sim.addRigidBodies(set);
    if (lj) sim.addForce(new LJForce({ species: { A: { epsilon: 0.2, sigma: 2.2 } } }));
    if (!speed) sim.initVelocities(300);
    return { sim, set };
}

function assertRigid(sim, set) {
    const { x, y } = sim.store, t = set.template.length;
    for (let b = 0; b < set.count; b++) {
        for (let p = 0; p < t; p++) for (let q = p + 1; q < t; q++) {
            const i = set.members[b * t + p], j = set.members[b * t + q];
            const [dx, dy] = sim.boundary.minImage(x[i] - x[j], y[i] - y[j], sim);
            const want = Math.hypot(set.template[p].dx - set.template[q].dx, set.template[p].dy - set.template[q].dy);
            assert.ok(Math.abs(Math.hypot(dx, dy) - want) < 1e-9, `body ${b}: ${Math.hypot(dx, dy)} Å, want ${want}`);
        }
    }
}

test('bodies stay rigid', () => {
    const { sim, set } = bodies();
    sim.addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.01 }));
    for (let k = 0; k < 1000; k++) sim.step();
    assertRigid(sim, set);
});

test('rigid NVE conserves energy', () => {
    const { sim } = bodies({ integrator: new VelocityVerletIntegrator() });
    const e0 = sim.energy().total;
    let kin = 0;
    for (let k = 0; k < 2000; k++) { sim.step(); kin += sim.energy().kinetic; }
    assert.ok(Math.abs(sim.energy().total - e0) < 1e-3 * kin / 2000, `drift ${sim.energy().total - e0} kcal/mol`);
});

// The bodies start on a lattice and trade energy between translation and rotation over picoseconds, so a Langevin
// run equilibrates them first. A single global scale (Nose-Hoover) leaves that split to the dynamics, which this dilute
// gas samples too slowly for one run to pin; its test checks the total.
function bodyTemperatures(thermostat, { total = false } = {}) {
    const { sim, set } = bodies({ n: 100, width: 70 });
    const warm = new LangevinThermostat({ temperature: 300, gamma: 0.05 });
    sim.addThermostat(warm);
    for (let k = 0; k < 3000; k++) sim.step();
    sim.removeThermostat(warm);
    sim.addThermostat(thermostat);
    const [translation, rotation] = set.channels(), sum = [0, 0];
    const dof = [translation.dof - sim.momentumDof(), rotation.dof];
    for (let k = 0; k < 4000; k++) {
        sim.step();
        sum[0] += translation.kinetic() / FORCE_CONV;
        sum[1] += rotation.kinetic() / FORCE_CONV;
    }
    const T = (s, n) => s / 4000 / (0.5 * n * KB);
    const checks = total ? [[T(sum[0] + sum[1], dof[0] + dof[1]), 'total']] : [[T(sum[0], dof[0]), 'translation'], [T(sum[1], dof[1]), 'rotation']];
    for (const [t, label] of checks) assert.ok(Math.abs(t / 300 - 1) < 0.04, `${label} at ${t} K`);
}

test('translation and rotation reach the target temperature under Langevin', () => {
    bodyTemperatures(new LangevinThermostat({ temperature: 300, gamma: 0.02 }));
});

test('translation and rotation reach the target temperature under CSVR', () => {
    bodyTemperatures(new CSVRThermostat({ temperature: 300, tau: 50 }));
});

test('rigid bodies reach the target temperature under Nose-Hoover', () => {
    bodyTemperatures(new NoseHooverChainThermostat({ temperature: 300, tau: 50 }), { total: true });
});

test('bodies cross periodic and slab boundaries intact', () => {
    for (const boundary of [new PeriodicBoundary(), new SlabBoundary()]) {
        const { sim, set } = bodies({ n: 16, width: 30, boundary, lj: false, speed: 0.05 });
        for (let b = 0; b < set.count; b++) set.omega[b] = 0.01;
        for (let k = 0; k < 2000; k++) sim.step();
        assertRigid(sim, set);
        const t = set.template.length;
        let moved = 0;
        for (let b = 0; b < set.count; b++) {
            moved += Math.abs(set.imageX[b]) + Math.abs(set.imageY[b]);
            for (let p = 0; p < t; p++) {
                const i = set.members[b * t + p];
                const H = sim.height, uy = set.y[b] + H * set.imageY[b] + set.sin[b] * set.dx[p] + set.cos[b] * set.dy[p];
                assert.equal(sim.store.imageX[i], set.imageX[b]);
                assert.ok(Math.abs(sim.store.y[i] + H * sim.store.imageY[i] - uy) < 1e-9, `body ${b} member ${p} unwraps off its body`);
            }
        }
        assert.ok(moved > 0, `${boundary.constructor.name}: no body crossed`);
    }
});

test('removing a member atom throws', () => {
    const { sim, set } = bodies({ n: 4, lj: false });
    sim.addParticle({ x: 1, y: 1, mass: 10 });
    assert.throws(() => sim.removeParticle(set.members[5]), /RigidBodySet/);
    assert.equal(sim.store.count, 13);
    sim.removeParticle(12);
    assert.equal(sim.store.count, 12);
});

test('member image flags unwrap to the rigid geometry', () => {
    const sim = new Simulation({ width: 30, height: 30, boundary: new PeriodicBoundary(), rng: createRng(1) });
    const set = new RigidBodySet({ template: [{ mass: 10, dx: 0, dy: 1.5 }, { mass: 10, dx: 0, dy: -1.5 }] });
    set.add(sim.store, { x: 15, y: 29, vy: 0.05 });
    sim.addRigidBodies(set);
    const [a, b] = set.members, { y, imageY } = sim.store;
    for (let k = 0; k < 200; k++) {
        sim.step();
        assert.ok(Math.abs(Math.abs(y[a] + 30 * imageY[a] - y[b] - 30 * imageY[b]) - 3) < 1e-9, `step ${k}`);
    }
});

test('atoms adopted into a body after the set was added leave the free atoms', () => {
    const sim = new Simulation({ width: 40, height: 40, boundary: new ReflectiveBoundary(), rng: createRng(4) });
    const set = new RigidBodySet({ template: [{ mass: 10, dx: 0, dy: 1 }, { mass: 10, dx: 0, dy: -1 }] });
    sim.addRigidBodies(set);
    for (let i = 0; i < 4; i++) sim.addParticle({ x: 10 + 5 * i, y: 20, mass: 10 });
    sim.step();
    set.add(sim.store, { x: 20, y: 10 }, [0, 1]);
    assert.equal(sim.degreesOfFreedom(), 2 * 2 + 3);
});

test('starting velocities leave no total momentum and a periodic box counts the bodies\' conserved momentum', () => {
    const { sim, set } = bodies({ boundary: new PeriodicBoundary() });
    let px = 0, py = 0, p = 0;
    for (let b = 0; b < set.count; b++) { px += set.mass[b] * set.vx[b]; py += set.mass[b] * set.vy[b]; p += set.mass[b] * Math.hypot(set.vx[b], set.vy[b]); }
    assert.ok(Math.hypot(px, py) < 1e-12 * p, `total momentum ${px}, ${py}`);
    assert.equal(sim.degreesOfFreedom(), 3 * 30 - 2);
    assert.equal(bodies({ boundary: new SlabBoundary() }).sim.degreesOfFreedom(), 3 * 30);
});

test('a rigid member past the periodic x edge still meets its neighbours across it', () => {
    const sim = new Simulation({ width: 36, height: 36, boundary: new PeriodicBoundary() });
    const set = new RigidBodySet({ template: [{ species: 'B', mass: 10, dx: -1, dy: 0 }, { species: 'A', mass: 10, dx: 1, dy: 0 }] });
    set.add(sim.store, { x: 35.5, y: 18 });
    sim.addRigidBodies(set);
    sim.store.add({ x: 9.2, y: 18, species: 'A', mass: 10 });
    sim.addForce(new LJForce({ species: { A: { epsilon: 0.2, sigma: 3.4 } }, cutoff: 9 }));
    const u = r => 0.8 * ((3.4 / r) ** 12 - (3.4 / r) ** 6);
    assert.ok(Math.abs(sim.energy().potential - (u(8.7) - u(9))) < 1e-9, `energy ${sim.energy().potential}`);
});

test('a template without rotational inertia needs an explicit one', () => {
    assert.throws(() => new RigidBodySet({ template: [{ mass: 10, dx: 0, dy: 0 }] }), /inertia/);
    assert.equal(new RigidBodySet({ template: [{ mass: 10, dx: 0, dy: 0 }], inertia: 5 }).bodyInertia, 5);
});

test('dissolving and re-adopting a rigid water leaves the next step unchanged', () => {
    const input = {
        box: { width: 30, height: 30 }, timestep: 1, seed: 5, velocity: { temperature: 300 },
        forceField: { O: { mass: 16, q: -0.8, epsilon: 0.1, sigma: 3 }, H: { mass: 1, q: 0.4 } },
        atoms: [], pair: { style: 'lj/sf/coul/dsf', cutoff: 8 },
        rigid: {
            templates: { w: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: 0.8, dy: 0.6 }, { species: 'H', dx: -0.8, dy: 0.6 }] },
            molecules: Array.from({ length: 16 }, (_, k) => ({ template: 'w', x: 3.75 + 7.5 * (k % 4), y: 3.75 + 7.5 * Math.floor(k / 4), theta: k })),
        },
    };
    const a = createSystem(input), b = createSystem(input), top = b.topology, { store } = b, n = store.count;
    a.step(); b.step();
    const set = b.sets.find(s => s instanceof RigidBodySet), members = [...set.members.subarray(0, 3)];
    const pose = { x: set.x[0], y: set.y[0], theta: set.theta[0], vx: set.vx[0], vy: set.vy[0], omega: set.omega[0] };
    const state = () => ({
        bodies: ['x', 'y', 'theta', 'vx', 'vy', 'omega', 'fx', 'fy', 'torque', 'imageX', 'imageY'].map(k => [...set[k].subarray(0, set.count)]),
        members: [...set.members.subarray(0, 3 * set.count)],
        atoms: ['x', 'y', 'vx', 'vy', 'imageX', 'imageY', 'fixed', 'body'].map(k => [...store[k].subarray(0, n)]),
        levels: Array.from({ length: n * n }, (_, k) => top.special()?.level(Math.floor(k / n), k % n) ?? 0),
    });
    const near = (x, y, what, tol = 1e-12) => assert.ok(Math.abs(x - y) <= tol * Math.max(1, Math.abs(y)), `${what}: ${x} vs ${y}`);
    const before = state(), dof = b.degreesOfFreedom();
    const tx = top.begin();
    tx.dissolve(set, 0);
    tx.rollback();
    assert.deepEqual(state(), before);

    top.dissolve(set, 0);
    assert.equal(set.count, 15);
    assert.deepEqual(members.map(i => store.body[i]), [-1, -1, -1]);
    for (let k = 0; k < set.count; k++) for (const i of set.members.subarray(3 * k, 3 * k + 3)) assert.equal(store.body[i], k);
    assert.equal(top.special().level(members[0], members[1]), 0);
    assert.equal(b.degreesOfFreedom(), dof + 3);
    let px = 0, py = 0, L = 0, ke = 0;
    for (const i of members) {
        const m = store.mass[i], [rx, ry] = b.boundary.minImage(store.x[i] - pose.x, store.y[i] - pose.y, b);
        px += m * store.vx[i]; py += m * store.vy[i]; L += m * (rx * store.vy[i] - ry * store.vx[i]);
        ke += 0.5 * m * (store.vx[i] ** 2 + store.vy[i] ** 2);
    }
    near(px, set.bodyMass * pose.vx, 'px'); near(py, set.bodyMass * pose.vy, 'py'); near(L, set.bodyInertia * pose.omega, 'L');
    near(ke, 0.5 * set.bodyMass * (pose.vx ** 2 + pose.vy ** 2) + 0.5 * set.bodyInertia * pose.omega ** 2, 'kinetic energy');

    const free = state().atoms, fit = top.begin();
    fit.adopt(set, members);
    const k = set.count - 1;
    for (const [got, want] of [[set.x[k], pose.x], [set.y[k], pose.y], [Math.cos(set.theta[k]), Math.cos(pose.theta)], [Math.sin(set.theta[k]), Math.sin(pose.theta)],
        [set.vx[k], pose.vx], [set.vy[k], pose.vy], [set.omega[k], pose.omega]]) near(got, want, 'fitted pose', 1e-9);
    for (const i of members) { near(store.x[i], free[0][i], `x[${i}]`); near(store.y[i], free[1][i], `y[${i}]`); }
    fit.rollback();

    top.adopt(set, members, pose);
    a.step(); b.step();
    for (let i = 0; i < n; i++) for (const key of ['x', 'y', 'vx', 'vy']) near(b.store[key][i], a.store[key][i], `${key}[${i}]`);
});

test('free atoms adopted across the periodic edges make a body whole in unwrapped coordinates', () => {
    const w = [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: 0.8, dy: 0.6 }, { species: 'H', dx: -0.8, dy: 0.6 }];
    for (const [cx, cy] of [[29.6, 15], [15, 29.6]]) {
        const sim = createSystem({
            box: { width: 30, height: 30 }, forceField: { O: { mass: 16, q: -0.8, epsilon: 0.1, sigma: 3 }, H: { mass: 1, q: 0.4 } }, pair: { style: 'lj/sf/coul/dsf', cutoff: 8 },
            atoms: w.map(m => ({ species: m.species, x: (cx + m.dx) % 30, y: (cy + m.dy) % 30 })),
            rigid: { templates: { w }, molecules: [{ template: 'w', x: 10, y: 10 }] },
        });
        const set = sim._userSets[0], { x, y, imageX, imageY } = sim.store, n = sim.store.count;
        const state = () => ({
            dof: sim.degreesOfFreedom(), atoms: ['x', 'y', 'vx', 'vy', 'imageX', 'imageY', 'fixed', 'body'].map(k => [...sim.store[k].subarray(0, n)]),
            bodies: set.count, levels: Array.from({ length: n * n }, (_, k) => sim.topology.level(Math.floor(k / n), k % n)),
        });
        const before = state(), tx = sim.topology.begin();
        tx.adopt(set, [0, 1, 2]);
        tx.rollback();
        assert.deepEqual(state(), before, 'a rolled-back adopt leaves the state exact');
        sim.topology.adopt(set, [0, 1, 2]);
        const b = set.count - 1, c = Math.cos(set.theta[b]), s = Math.sin(set.theta[b]), wrap = v => ((v % 30) + 30) % 30;
        const fitted = [wrap(set.x[b]), wrap(set.y[b]), c];
        [cx, wrap(cy + 1.2 / 18), 1].forEach((want, k) => assert.ok(Math.abs(fitted[k] - want) < 1e-9, `fitted pose ${fitted} vs ${cx}, ${cy}`));
        for (let p = 0; p < 3; p++) {
            assert.equal(imageX[p], set.imageX[b]);
            assert.ok(Math.abs(x[p] + 30 * imageX[p] - (set.x[b] + 30 * set.imageX[b] + c * set.dx[p] - s * set.dy[p])) < 1e-9, `member ${p} x unwraps off its body`);
            assert.ok(Math.abs(y[p] + 30 * imageY[p] - (set.y[b] + 30 * set.imageY[b] + s * set.dx[p] + c * set.dy[p])) < 1e-9, `member ${p} y unwraps off its body`);
        }
    }
});

test('dissolve and adopt refuse what they cannot hand over exactly', () => {
    const sim = new Simulation({ width: 40, height: 40, rng: createRng(1) });
    const heavy = new RigidBodySet({ template: TRIANGLE, mass: 50 }), spun = new RigidBodySet({ template: TRIANGLE, inertia: 100 }), set = new RigidBodySet({ template: TRIANGLE });
    heavy.add(sim.store, { x: 10, y: 10 });
    for (const s of [heavy, spun, set]) sim.addRigidBodies(s);
    TRIANGLE.forEach((m, k) => sim.addParticle({ x: 30 + m.dx, y: 30 + m.dy, species: 'A', mass: k ? 10 : 12 }));
    assert.throws(() => sim.topology.dissolve(heavy, 0), /mass or inertia/);
    assert.throws(() => sim.topology.adopt(spun, [3, 4, 5]), /mass or inertia/);
    assert.throws(() => sim.topology.adopt(set, [3, 4, 5]), /atom 3 has mass 12/);
    sim.store.mass[3] = 10;
    sim.setFixed(4);
    assert.throws(() => sim.topology.adopt(set, [3, 4, 5]), /atom 4 is fixed/);
    sim.setFixed(4, false);
    sim.topology.adopt(set, [3, 4, 5]);
    sim.topology.defineSpecies('B', { mass: 20 });
    assert.throws(() => sim.topology.setSpecies(3, 'B'), /rigid body 0.*dissolve the body first/);
    sim.store.mass[3] = 12;
    assert.throws(() => sim.topology.dissolve(set, 0), /atom 3 has mass 12/);
});
