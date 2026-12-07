import test from 'node:test';
import assert from 'node:assert/strict';
import {
    Simulation, GroupRecenter, LJForce, LangevinThermostat, RegionalCSVRThermostat, SlabBoundary, RattleConstraint, VelocityVerletIntegrator, Force,
    SpecialPairs, createRng,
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

test('GroupRecenter is not fooled by the periodic boundaries', () => {
    const W = 40, H = 20;
    const sim = new Simulation({ count: 0, width: W, height: H, dt: 1 });
    const indices = [];
    for (const [x, y] of [[W - 1, H - 1], [W - 0.25, H - 0.25], [0.25, 0.25], [1, 1]]) {
        indices.push(sim.store.add({ x, y }));
    }
    sim.store.vx[indices[1]] = 0.01;
    sim.store.vx[indices[0]] = -0.01;
    const recenter = new GroupRecenter({ indices });
    sim.addConstraint(recenter);
    sim.hooks.endOfStep.push(s => { for (const i of indices) s.store.vy[i] += 0.02; });

    const previous = Array.from({ length: sim.store.count }, (_, i) => [sim.store.x[i], sim.store.y[i]]);
    for (let step = 0; step < 2000; step++) {
        sim.step();
        const offset = recenter.offset(sim.store, sim);
        assert.ok(offset < 1e-6, `COM offset ${offset} Å at step ${step}`);
        for (const i of indices) {
            const jump = Math.hypot(...sim.boundary.minImage(sim.store.x[i] - previous[i][0], sim.store.y[i] - previous[i][1], sim));
            assert.ok(jump <= 1, `atom ${i} jumped ${jump} Å at step ${step}`);
            previous[i] = [sim.store.x[i], sim.store.y[i]];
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

test('recentering runs before the force evaluation', () => {
    const sim = new Simulation({ count: 1, width: 100, height: 100, dt: 1 });
    sim.store.x[0] = 10;
    sim.store.y[0] = 10;
    sim.store.vx[0] = 2;
    const seen = [];
    sim.addForce(new class extends Force { apply(store) { seen.push(store.x[0]); store.fx[0] += 1; } }());
    const recenter = new GroupRecenter({ indices: [0] });
    assert.equal(sim.addConstraint(recenter), sim);
    for (let k = 0; k < 3; k++) sim.step();
    assert.equal(seen.length, 4);
    assert.ok(seen.slice(2).every(x => x === seen[1]), `forces saw ${seen}`);
    assert.equal(sim.removeConstraint(recenter), sim);
    sim.step();
    assert.equal(seen.length, 5);
});

// n dimers of bond length d in a Lennard-Jones fluid, held by a RattleConstraint
function dimers({ n = 30, d = 3.4, width = 60, integrator, seed = 1 } = {}) {
    const rng = createRng(seed);
    const sim = new Simulation({ width, height: width, dt: 1, rng, ...(integrator && { integrator }) });
    const side = Math.ceil(Math.sqrt(n)), cell = width / side, pairs = [];
    for (let k = 0; k < n; k++) {
        const cx = (k % side + 0.5) * cell, cy = (Math.floor(k / side) + 0.5) * cell, a = 2 * Math.PI * rng.random();
        sim.addParticle({ x: cx - 0.5 * d * Math.cos(a), y: cy - 0.5 * d * Math.sin(a), mass: 16, species: 'A' });
        sim.addParticle({ x: cx + 0.5 * d * Math.cos(a), y: cy + 0.5 * d * Math.sin(a), mass: 16, species: 'A' });
        pairs.push([2 * k, 2 * k + 1, d]);
    }
    sim.addForce(new LJForce({ species: { A: { epsilon: 0.2, sigma: 3 } } }));
    const rattle = new RattleConstraint({ pairs });
    sim.addConstraint(rattle);
    sim.initVelocities(300);
    return { sim, rattle, pairs };
}

test('RATTLE holds bond lengths', () => {
    const { sim, pairs } = dimers();
    sim.addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.01 }));
    for (let k = 0; k < 2000; k++) sim.step();
    const { x, y, vx, vy } = sim.store;
    for (const [i, j, d] of pairs) {
        const [dx, dy] = sim.boundary.minImage(x[i] - x[j], y[i] - y[j], sim);
        const r = Math.hypot(dx, dy);
        assert.ok(Math.abs(r / d - 1) < 1e-8, `bond ${i}-${j} at ${r} Å`);
        assert.ok(Math.abs((dx * (vx[i] - vx[j]) + dy * (vy[i] - vy[j])) / r) < 1e-8, `bond ${i}-${j} stretching`);
    }
});

test('constrained NVE conserves energy', () => {
    const { sim } = dimers({ integrator: new VelocityVerletIntegrator() });
    const e0 = sim.energy().total;
    let kin = 0;
    for (let k = 0; k < 2000; k++) { sim.step(); kin += sim.energy().kinetic; }
    assert.ok(Math.abs(sim.energy().total - e0) < 1e-3 * kin / 2000, `drift ${sim.energy().total - e0} kcal/mol`);
});

test('temperature counts constrained degrees of freedom', () => {
    const { sim } = dimers({ n: 100, width: 80 });
    assert.equal(sim.degreesOfFreedom(), 2 * 200 - 100 - 2);
    sim.addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.05 }));
    assert.equal(sim.degreesOfFreedom(), 2 * 200 - 100);
    let sum = 0;
    for (let k = 0; k < 4000; k++) { sim.step(); if (k >= 2000) sum += sim.temperature(); }
    assert.ok(Math.abs(sum / 2000 / 300 - 1) < 0.03, `mean temperature ${sum / 2000} K`);
});

test('removing a constrained atom throws', () => {
    const { sim, rattle } = dimers({ n: 4 });
    sim.addParticle({ x: 1, y: 1, mass: 16, species: 'A' });
    assert.throws(() => sim.removeParticle(3), /RattleConstraint/);
    assert.equal(sim.store.count, 9);
    sim.removeParticle(8);
    assert.equal(rattle.pairs.length, 4);
});

test('a removal a force refuses leaves the constraints untouched', () => {
    const sim = new Simulation({ width: 30, height: 30, rng: createRng(1) });
    for (let i = 0; i < 4; i++) sim.addParticle({ x: 5 + 3 * i, y: 5, mass: 10, species: 'A' });
    sim.addForce(new LJForce({ species: { A: { epsilon: 0.1, sigma: 2 } } }).setSpecial(new SpecialPairs(4, [[0, 3]]), { lj: [0, 0, 0] }));
    const rattle = new RattleConstraint({ pairs: [[0, 3, 9]] });
    sim.addConstraint(rattle);
    assert.throws(() => sim.removeParticle(1), /special/);
    assert.deepEqual(rattle.pairs, [[0, 3, 9]]);
});

test('regional CSVR counts constrained degrees of freedom', () => {
    const { sim } = dimers({ n: 100, width: 80 });
    sim.addThermostat(new RegionalCSVRThermostat({ temperature: 300, tau: 50, region: 20 }));
    let sum = 0;
    for (let k = 0; k < 4000; k++) { sim.step(); if (k >= 2000) sum += sim.temperature(); }
    assert.ok(Math.abs(sum / 2000 / 300 - 1) < 0.03, `mean temperature ${sum / 2000} K`);
});
