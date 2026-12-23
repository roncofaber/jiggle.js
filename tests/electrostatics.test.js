import test from 'node:test';
import assert from 'node:assert/strict';
import { besselK0, besselK1 } from '../src/utils/bessel.js';
import { Simulation, ScreenedCoulomb2DForce, CoulombPairForce, DSFKernel, EwaldKernel, createElectrodeSlab } from '../src/index.js';

test('besselK0/K1 match reference values', () => {
    const values = [
        [besselK0, 1,   0.4210],
        [besselK1, 1,   0.6019],
        [besselK0, 2.5, 0.0623],
        [besselK1, 2.5, 0.0739],
        [besselK1, 0.5, 1.6564],
    ];
    for (const [fn, x, expected] of values) {
        assert.ok(Math.abs(fn(x) - expected) < 1e-4, `${fn.name}(${x}) = ${fn(x)}`);
    }
});

test('line of K0 integrates to the electrode field', () => {
    const x = 30, lambda = 38, dy = 0.05;
    let integral = 0;
    for (let y = -2000; y <= 2000; y += dy) {
        integral += besselK0(Math.hypot(x, y) / lambda) * dy;
    }
    const expected = Math.PI * lambda * Math.exp(-x / lambda);
    assert.ok(Math.abs(integral - expected) / expected < 1e-3);
});

test('table interpolation within 1% of direct evaluation', () => {
    const coupling = 2, lambda = 6;
    const force = new ScreenedCoulomb2DForce({ coupling, lambda });
    const fc = coupling * besselK1(force.rc / lambda) / lambda;
    for (let r = 2; r < force.rc; r += 0.1) {
        const direct = (coupling * besselK1(r / lambda) / lambda - fc) / r;
        assert.ok(Math.abs(force.fOverR(r * r) - direct) / direct < 0.01, `r = ${r}`);
    }
});

test('a Coulomb table keeps its force at short range within 0.1% of the exact gradient whatever the cutoff, and refuses one too long to hold', () => {
    for (const make of [rc => new DSFKernel({ cutoff: rc, alpha: 0 }), rc => new EwaldKernel({ cutoff: rc })]) for (const rc of [6, 90, 212]) {
        const k = make(rc), h = 1e-6;
        for (const r of [1, 1.8, 3]) {
            const gradient = -(k.energy(r + h) - k.energy(r - h)) / (2 * h), force = k.fOverR(r * r) * r;
            assert.ok(Math.abs(gradient - force) <= 1e-3 * Math.abs(force), `${k.constructor.name} rc ${rc}, r ${r}: force ${force}, -dU/dr ${gradient}`);
        }
    }
    assert.equal(new DSFKernel({ cutoff: 20 }).n, 16384);
    assert.throws(() => new DSFKernel({ cutoff: 240 }), /^RangeError: DSFKernel: a cutoff of 240 needs a table of \d+ entries/);
});

test('shifted force vanishes at rc', () => {
    const lambda = 6;
    const force = new ScreenedCoulomb2DForce({ coupling: 2, lambda });
    const nearCutoff = Math.abs(force.fOverR(force.rc * force.rc * 0.9999));
    const atLambda = Math.abs(force.fOverR(lambda * lambda));
    assert.ok(nearCutoff < 1e-5 * atLambda);
    assert.equal(force.fOverR(force.rc * force.rc), 0);
});

test('energy derivative matches the applied force across rMin and near the cutoff', () => {
    const force = new ScreenedCoulomb2DForce({ coupling: 2, lambda: 6 });
    const h = 1e-5;
    for (const r of [0.75, 3, 0.9 * force.rc]) {
        const sim = new Simulation({ count: 0, width: 100, height: 100 });
        sim.store.add({ x: 40, y: 50, charge: 1 });
        sim.store.add({ x: 40 + r, y: 50, charge: 1 });
        force.apply(sim.store, sim);

        const derivative = -(force.energy(r + h) - force.energy(r - h)) / (2 * h);
        const applied = sim.store.fx[1];
        assert.ok(
            Math.abs(derivative - applied) <= 0.01 * Math.abs(applied),
            `r = ${r}: -dU/dr = ${derivative}, applied force = ${applied}`,
        );
    }
});

test('pair forces are equal and opposite', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 100 });
    sim.store.add({ x: 30, y: 30, charge: 1 });
    sim.store.add({ x: 37, y: 35, charge: -0.5 });
    sim.store.add({ x: 43, y: 28, charge: 0.75 });
    new ScreenedCoulomb2DForce({ coupling: 2, lambda: 6 }).apply(sim.store, sim);
    let fx = 0, fy = 0, maxForce = 0;
    for (let i = 0; i < sim.store.count; i++) {
        fx += sim.store.fx[i];
        fy += sim.store.fy[i];
        maxForce = Math.max(maxForce, Math.hypot(sim.store.fx[i], sim.store.fy[i]));
    }
    assert.ok(Math.abs(fx) < 1e-6 * maxForce, `net fx = ${fx}`);
    assert.ok(Math.abs(fy) < 1e-6 * maxForce, `net fy = ${fy}`);
});

test('neutral particles are untouched', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 100 });
    sim.store.add({ x: 45, y: 50, charge: 1 });
    sim.store.add({ x: 50, y: 50, charge: 0 });
    new ScreenedCoulomb2DForce({ coupling: 2, lambda: 6 }).apply(sim.store, sim);
    assert.equal(sim.store.fx[1], 0);
    assert.equal(sim.store.fy[1], 0);
});

test('charge change applies on the next apply()', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 100 });
    sim.store.add({ x: 45, y: 50, charge: 1 });
    sim.store.add({ x: 50, y: 50, charge: 0 });
    const force = new ScreenedCoulomb2DForce({ coupling: 2, lambda: 6 });
    force.apply(sim.store, sim);
    assert.equal(sim.store.fx[1], 0);
    sim.store.resetForces();
    sim.store.charge[1] = 1;
    force.apply(sim.store, sim);
    assert.notEqual(sim.store.fx[1], 0);
});

test('fewer than 3 y-cells: same forces as all-pairs', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 60 });
    sim.store.add({ x: 25, y: 3, charge: 1 });
    sim.store.add({ x: 37, y: 27, charge: -0.5 });
    sim.store.add({ x: 64, y: 16, charge: 0.75 });
    const force = new ScreenedCoulomb2DForce({ coupling: 2, lambda: 6 });
    force.apply(sim.store, sim);

    const expected = new Float64Array(sim.store.count * 2);
    const { x, y, charge } = sim.store;
    for (let i = 0; i < sim.store.count; i++) {
        for (let j = i + 1; j < sim.store.count; j++) {
            const mi = sim.boundary.minImage(x[i] - x[j], y[i] - y[j], sim);
            const dx = mi[0], dy = mi[1], d2 = dx * dx + dy * dy;
            if (d2 >= force.rc * force.rc) continue;
            const f = charge[i] * charge[j] * force.fOverR(d2);
            expected[2 * i] += f * dx; expected[2 * i + 1] += f * dy;
            expected[2 * j] -= f * dx; expected[2 * j + 1] -= f * dy;
        }
    }
    for (let i = 0; i < sim.store.count; i++) {
        assert.ok(Math.abs(sim.store.fx[i] - expected[2 * i]) < 1e-5);
        assert.ok(Math.abs(sim.store.fy[i] - expected[2 * i + 1]) < 1e-5);
    }
});

test('a cutoff above half a periodic box length is refused, since the pairs would miss their second image', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 36 });
    sim.store.add({ x: 30, y: 5, charge: 1 });
    sim.store.add({ x: 32, y: 30, charge: -1 });
    assert.throws(() => new ScreenedCoulomb2DForce({ coupling: 2, lambda: 6 }).apply(sim.store, sim), /half/);
    assert.throws(() => new CoulombPairForce({ kernel: new DSFKernel({ cutoff: 20 }) }).apply(sim.store, sim), /half/);
    assert.throws(() => createElectrodeSlab({ width: 90, height: 36, chargeMode: 'potential' }), /half/);
});

test('a rigid member past the periodic edge meets its neighbours across it', () => {
    const sim = new Simulation({ width: 40, height: 40 });
    sim.addParticle({ x: 40.7, y: 20, charge: 1 }).addParticle({ x: 8.4, y: 20, charge: -1 });
    for (const force of [new CoulombPairForce({ kernel: new DSFKernel({ cutoff: 8 }) }), new ScreenedCoulomb2DForce({ coupling: 100, lambda: 2 })]) {
        sim.store.resetForces();
        force.apply(sim.store, sim);
        assert.ok(sim.store.fx[0] > 0 && sim.store.fx[1] < 0, force.constructor.name);
    }
});

test('a screened Coulomb table with a long screening length keeps its force the gradient of its energy', () => {
    const f = new ScreenedCoulomb2DForce({ coupling: 100, lambda: 20 }), sim = new Simulation({ width: 1000, height: 1000 });
    sim.addParticle({ x: 500, y: 500, charge: 1 }).addParticle({ x: 502, y: 500, charge: -1 });
    const energy = x => { sim.store.x[1] = x; return f.potentialEnergy(sim.store, sim); };
    for (let r = 2; r < 5; r += 0.13) {
        const h = 1e-4, slope = (energy(500 + r + h) - energy(500 + r - h)) / (2 * h);
        sim.store.x[1] = 500 + r;
        sim.store.resetForces();
        f.apply(sim.store, sim);
        assert.ok(Math.abs(sim.store.fx[1] + slope) < 2e-3 * Math.abs(slope), `r ${r}: ${sim.store.fx[1]} vs ${-slope}`);
    }
});
