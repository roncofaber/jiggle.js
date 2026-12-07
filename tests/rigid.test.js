import test from 'node:test';
import assert from 'node:assert/strict';
import {
    Simulation, RigidBodySet, LJForce, LangevinThermostat, CSVRThermostat, NoseHooverChainThermostat, VelocityVerletIntegrator,
    PeriodicBoundary, SlabBoundary, ReflectiveBoundary, createRng, KB, FORCE_CONV,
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

test('translation and rotation reach the target temperature under every thermostat', () => {
    const make = {
        langevin: () => new LangevinThermostat({ temperature: 300, gamma: 0.02 }),
        csvr: () => new CSVRThermostat({ temperature: 300, tau: 50 }),
        'nose-hoover': () => new NoseHooverChainThermostat({ temperature: 300, tau: 50 }),
    };
    for (const [name, thermostat] of Object.entries(make)) {
        const { sim, set } = bodies({ n: 100, width: 70 });
        sim.addThermostat(thermostat());
        const [translation, rotation] = set.channels(), sum = [0, 0];
        for (let k = 0; k < 6000; k++) {
            sim.step();
            if (k < 2000) continue;
            sum[0] += translation.kinetic() / (0.5 * translation.dof * KB * FORCE_CONV);
            sum[1] += rotation.kinetic() / (0.5 * rotation.dof * KB * FORCE_CONV);
        }
        for (const [c, label] of [[0, 'translation'], [1, 'rotation']]) {
            const T = sum[c] / 4000;
            assert.ok(Math.abs(T / 300 - 1) < 0.04, `${name}: ${label} at ${T} K`);
        }
    }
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

test('a template without rotational inertia needs an explicit one', () => {
    assert.throws(() => new RigidBodySet({ template: [{ mass: 10, dx: 0, dy: 0 }] }), /inertia/);
    assert.equal(new RigidBodySet({ template: [{ mass: 10, dx: 0, dy: 0 }], inertia: 5 }).bodyInertia, 5);
});
