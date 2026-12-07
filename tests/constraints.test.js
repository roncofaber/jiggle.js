import test from 'node:test';
import assert from 'node:assert/strict';
import {
    Simulation, GroupRecenter, LJForce, LangevinThermostat, SlabBoundary,
} from '../src/index.js';

test('GroupRecenter holds the COM within 1e-6 Å over 10^4 steps', () => {
    const rows = 20, spacing = 1.5;
    const sim = new Simulation({
        count: 0, width: 20, height: rows * spacing,
        boundary: new SlabBoundary(), dt: 0.75, maxSpeed: 0.25,
    });
    const indices = [];
    for (let layer = 0; layer < 3; layer++) {
        for (let row = 0; row < rows; row++) {
            indices.push(sim.store.add({
                x: 5 + layer * spacing * Math.sqrt(3) / 2,
                y: (row + (layer % 2 ? 0.5 : 0)) * spacing,
                radius: 1.35 / 2, mass: 196.97, species: 'Au',
            }));
        }
    }
    const recenter = new GroupRecenter({ indices });
    sim.addForce(new LJForce({ species: { Au: { epsilon: 5.29, sigma: 1.35 } } }))
       .addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.01 }))
       .addConstraint(recenter);

    for (let step = 0; step < 10000; step++) {
        sim.step();
        const offset = recenter.offset(sim.store, sim);
        assert.ok(offset < 1e-6, `COM offset ${offset} Å at step ${step}`);
    }
});

test('GroupRecenter is not fooled by the periodic y boundary', () => {
    const H = 20;
    const sim = new Simulation({ count: 0, width: 40, height: H, dt: 1 });
    const indices = [];
    for (const [x, y] of [[10, H - 1], [12, H - 0.25], [14, 0.25], [16, 1]]) {
        indices.push(sim.store.add({ x, y }));
    }
    const recenter = new GroupRecenter({ indices });
    const drift = {
        apply(store) {
            for (const i of indices) store.vy[i] += 0.02;
        },
    };
    sim.addConstraint(recenter).addConstraint(drift);

    const previousY = Array.from({ length: sim.store.count }, (_, i) => sim.store.y[i]);
    for (let step = 0; step < 2000; step++) {
        sim.step();
        const offset = recenter.offset(sim.store, sim);
        assert.ok(offset < 1e-6, `COM offset ${offset} Å at step ${step}`);
        for (const i of indices) {
            const dy = sim.store.y[i] - previousY[i];
            const jump = sim.boundary.minImage(0, dy, sim)[1];
            assert.ok(Math.abs(jump) <= 1, `atom ${i} jumped ${jump} Å at step ${step}`);
            previousY[i] = sim.store.y[i];
        }
    }
});

test('GroupRecenter leaves fixed members unchanged', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 100, dt: 1 });
    const fixed = sim.store.add({ x: 10, y: 10, fixed: true });
    const indices = [
        fixed,
        sim.store.add({ x: 20, y: 10, vx: 0.2 }),
        sim.store.add({ x: 30, y: 15, vx: -0.05, vy: 0.1 }),
        sim.store.add({ x: 40, y: 20, vy: -0.1 }),
    ];
    sim.addConstraint(new GroupRecenter({ indices }));

    for (let step = 0; step < 20; step++) sim.step();

    assert.equal(sim.store.x[fixed], 10);
    assert.equal(sim.store.y[fixed], 10);
    assert.equal(sim.store.vx[fixed], 0);
    assert.equal(sim.store.vy[fixed], 0);
});

test('GroupRecenter drops a removed member in the last slot', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 100, dt: 1 });
    for (const x of [2, 4, 6]) sim.store.add({ x, y: 10 });
    const recenter = new GroupRecenter({ indices: [0, 1, 2] });
    sim.addConstraint(recenter);
    recenter.apply(sim.store, sim);
    sim.store.vx[1] = 0.2;

    sim.removeParticle(2);
    const before = (sim.store.x[0] + sim.store.x[1]) / 2;
    sim.step();
    const after = (sim.store.x[0] + sim.store.x[1]) / 2;
    assert.deepEqual(recenter.indices, [0, 1]);
    assert.ok(Math.abs(after - before) < 1e-5, `COM ${before} -> ${after}`);
});

test('GroupRecenter remaps a member swapped into a removed non-member slot', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 100, dt: 1 });
    sim.store.add({ x: 100, y: 10 });
    sim.store.add({ x: 2, y: 10 });
    sim.store.add({ x: 6, y: 10, vx: 0.2 });
    const recenter = new GroupRecenter({ indices: [1, 2] });
    sim.addConstraint(recenter);
    recenter.apply(sim.store, sim);

    sim.removeParticle(0);
    const before = (sim.store.x[0] + sim.store.x[1]) / 2;
    sim.step();
    const after = (sim.store.x[0] + sim.store.x[1]) / 2;
    assert.deepEqual(recenter.indices, [1, 0]);
    assert.ok(Math.abs(after - before) < 1e-5, `COM ${before} -> ${after}`);
});

test('GroupRecenter scales its references on resize', () => {
    const sim = new Simulation({ count: 1, width: 100, height: 100, dt: 1 });
    sim.store.x[0] = 20;
    sim.store.y[0] = 10;
    const recenter = new GroupRecenter({ indices: [0] });
    sim.addConstraint(recenter);
    recenter.apply(sim.store, sim);

    sim.resize(200, 100);
    sim.step();
    assert.ok(Math.abs(sim.store.x[0] - 40) < 1e-4, `x = ${sim.store.x[0]}`);
});

test('constraints run after the step', () => {
    const sim = new Simulation({ count: 1, width: 100, height: 100, dt: 1 });
    sim.store.x[0] = 10;
    sim.store.y[0] = 10;
    sim.store.vx[0] = 2;
    const seen = [];
    const constraint = { apply(store) { seen.push(store.x[0]); } };
    assert.equal(sim.addConstraint(constraint), sim);
    sim.step();
    assert.equal(seen[0], 12);
    assert.equal(sim.removeConstraint(constraint), sim);
    sim.step();
    assert.equal(seen.length, 1);
});
