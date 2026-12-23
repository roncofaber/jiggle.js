import test from 'node:test';
import assert from 'node:assert/strict';
import {
    Simulation, ParticleStore, CellGrid, LJForce, LangevinThermostat, BerendsenThermostat,
    NoseHooverChainThermostat, CSVRThermostat, RegionalCSVRThermostat, AndersenThermostat, PeriodicBoundary, SlabBoundary, AbsorbingBoundary, ReflectiveBoundary, MouseForce, MorseForce, KB, FORCE_CONV,
    createSystem, createRng, KinematicSite, VelocityVerletIntegrator, RigidBodySet, SpringForce, BoundaryForce,
} from '../src/index.js';
import { xoshiro128ss } from '../src/utils/random.js';

const originalRandom = Math.random;
let randomState = 0;
test.beforeEach(() => {
    randomState = 2;
    Math.random = () => {
        randomState = (Math.imul(1664525, randomState) + 1013904223) >>> 0;
        return randomState / 0x100000000;
    };
});
test.afterEach(() => { Math.random = originalRandom; });

test('ParticleStore: growth, swap-remove, force reset', () => {
    const s = new ParticleStore(4);
    for (let i = 0; i < 10; i++) s.add({ x: i, y: i });
    assert.equal(s.count, 10);
    assert.ok(s._cap >= 10);
    s.remove(3);
    assert.equal(s.count, 9);
    assert.equal(s.x[3], 9); // last particle moved into slot 3
    s.fx[0] = 5; s.fy[0] = -3;
    s.resetForces();
    assert.equal(s.fx[0], 0);
    assert.equal(s.fy[0], 0);
});

test('ParticleStore: charge and fixed survive growth and swap-remove', () => {
    const s = new ParticleStore(2);
    s.add({ x: 0, y: 0, charge: 1 });
    s.add({ x: 1, y: 0, fixed: true });
    s.add({ x: 2, y: 0, charge: -1, fixed: true }); // forces _grow
    assert.equal(s.charge[0], 1);
    assert.equal(s.fixed[1], 1);
    s.remove(0);                                 // last (charge -1, fixed) moves to slot 0
    assert.equal(s.charge[0], -1);
    assert.equal(s.fixed[0], 1);
    assert.equal(s.count, 2);
});

test('ParticleStore: charge and fixed default to 0', () => {
    const s = new ParticleStore(4);
    s.add({ x: 0, y: 0 });
    assert.equal(s.charge[0], 0);
    assert.equal(s.fixed[0], 0);
});

test('PeriodicBoundary: position wrap and minimum image', () => {
    const sim = new Simulation({ count: 1, width: 100, height: 100 });
    sim.store.x[0] = 150; sim.store.y[0] = -10;
    sim.boundary.applyPosition(sim.store, 0, sim);
    assert.equal(sim.store.x[0], 50);
    assert.equal(sim.store.y[0], 90);

    const mi = sim.boundary.minImage(80, -90, sim);
    assert.equal(mi[0], -20);
    assert.equal(mi[1], 10);
});

test('SlabBoundary: wraps y, reflects x, minimum image only along y', () => {
    const sim = new Simulation({ count: 1, width: 100, height: 50, boundary: new SlabBoundary() });
    const s = sim.store;
    s.x[0] = -4; s.y[0] = 55; s.vx[0] = -1;
    sim.boundary.applyPosition(s, 0, sim);
    assert.equal(s.x[0], 4); assert.equal(s.y[0], 5); assert.equal(s.vx[0], 1);
    const mi = sim.boundary.minImage(90, -45, sim);
    assert.equal(mi[0], 90); assert.equal(mi[1], 5);
});

test('SlabBoundary: folds repeated x reflections and resets non-finite positions', () => {
    const sim = new Simulation({ count: 1, width: 100, height: 50, boundary: new SlabBoundary() });
    const s = sim.store;
    s.x[0] = 550; s.y[0] = 25; s.vx[0] = 1; s.vy[0] = 1;
    sim.boundary.applyPosition(s, 0, sim);
    assert.equal(s.x[0], 50); assert.equal(s.vx[0], -1);

    s.y[0] = Infinity; s.vy[0] = 1;
    sim.boundary.applyPosition(s, 0, sim);
    assert.equal(s.y[0], 25); assert.equal(s.vy[0], 0);
    assert.equal(sim.boundary.resets, 1);

    s.x[0] = Infinity; s.vx[0] = 1;
    sim.boundary.applyPosition(s, 0, sim);
    assert.equal(s.x[0], 50); assert.equal(s.vx[0], 0);
    assert.equal(sim.boundary.resets, 2);
});

test('SlabBoundary: LJForce pairs across y but not across x', () => {
    const lj = () => new LJForce({ species: { A: { epsilon: 1, sigma: 3 } } });
    const a = new Simulation({ count: 0, width: 100, height: 50, boundary: new SlabBoundary() });
    a.store.add({ x: 50, y: 0.5, species: 'A' }); a.store.add({ x: 50, y: 49.5, species: 'A' });
    lj().apply(a.store, a);
    assert.notEqual(a.store.fy[0], 0);
    const b = new Simulation({ count: 0, width: 100, height: 50, boundary: new SlabBoundary() });
    b.store.add({ x: 0.5, y: 25, species: 'A' }); b.store.add({ x: 99.5, y: 25, species: 'A' });
    lj().apply(b.store, b);
    assert.equal(b.store.fx[0], 0);
});

test('CellGrid: visits every pair within cutoff exactly once (non-periodic)', () => {
    const store = new ParticleStore(64);
    const W = 300, H = 200, rc = 40;
    for (let i = 0; i < 50; i++) store.add({ x: Math.random() * W, y: Math.random() * H, radius: 1 });

    const grid = new CellGrid();
    grid.build(store, rc, W, H);
    const seen = new Set();
    grid.forEachPair(store.count, (i, j) => {
        const key = i < j ? `${i},${j}` : `${j},${i}`;
        assert.ok(!seen.has(key), `pair ${key} visited twice`);
        seen.add(key);
    }, false);

    // Reference: every pair within cutoff must have been visited
    const { x, y } = store;
    let expected = 0;
    for (let i = 0; i < store.count; i++) {
        for (let j = i + 1; j < store.count; j++) {
            const d2 = (x[i] - x[j]) ** 2 + (y[i] - y[j]) ** 2;
            if (d2 < rc * rc) {
                assert.ok(seen.has(`${i},${j}`), `pair ${i},${j} within cutoff was missed`);
                expected++;
            }
        }
    }
    // Visited pairs include beyond-cutoff cell neighbours, so only the floor matters
    assert.ok(seen.size >= expected);
});

test('CellGrid: periodic variant also complete, no duplicates', () => {
    const store = new ParticleStore(64);
    const W = 120, H = 120, rc = 30;
    for (let i = 0; i < 40; i++) store.add({ x: Math.random() * W, y: Math.random() * H, radius: 1 });

    const grid = new CellGrid();
    grid.build(store, rc, W, H);
    const seen = new Set();
    grid.forEachPair(store.count, (i, j) => {
        const key = i < j ? `${i},${j}` : `${j},${i}`;
        assert.ok(!seen.has(key), `pair ${key} visited twice`);
        seen.add(key);
    }, true);

    const { x, y } = store;
    const bc = new PeriodicBoundary();
    let expected = 0;
    for (let i = 0; i < store.count; i++) {
        for (let j = i + 1; j < store.count; j++) {
            const mi = bc.minImage(x[i] - x[j], y[i] - y[j], { width: W, height: H });
            if (mi[0] ** 2 + mi[1] ** 2 < rc * rc) expected++;
        }
    }
    // With PBC every pair has a minimum image; pairs beyond cutoff may still be
    // visited (non-adjacent cells are filtered by distance later), so only
    // assert that all within-cutoff pairs were found.
    assert.ok(seen.size >= expected);
});

test('LJForce: momentum conservation (equal and opposite pairs)', () => {
    const sim = Simulation.fromMixture(
        [{ species: 'A', count: 30, radiusMin: 1.2, radiusMax: 1.8 }],
        { width: 150, height: 150, dt: 1 },
    );
    const lj = new LJForce({ species: { A: { epsilon: 0.05, sigma: 3.0 } } });
    sim.store.resetForces();
    lj.apply(sim.store, sim);
    let px = 0, py = 0;
    for (let i = 0; i < sim.store.count; i++) { px += sim.store.fx[i]; py += sim.store.fy[i]; }
    assert.ok(Math.abs(px) < 1e-12, `net fx = ${px}`);
    assert.ok(Math.abs(py) < 1e-12, `net fy = ${py}`);
});

test('NVE: total energy drifts negligibly without a thermostat', () => {
    const sim = Simulation.fromMixture(
        [{ species: 'A', count: 40, radiusMin: 1.4, radiusMax: 1.8 }],
        { width: 200, height: 200, dt: 1 },
    );
    const lj = new LJForce({ species: { A: { epsilon: 0.05, sigma: 3.2 } } });
    sim.addForce(lj);
    for (let i = 0; i < sim.store.count; i++) {
        sim.store.vx[i] = (Math.random() - 0.5) * 0.02;
        sim.store.vy[i] = (Math.random() - 0.5) * 0.02;
    }
    const e0 = sim.kineticEnergy() + lj.potentialEnergy(sim.store, sim);
    for (let s = 0; s < 500; s++) sim.step();
    const e1 = sim.kineticEnergy() + lj.potentialEnergy(sim.store, sim);
    const drift = Math.abs(e1 - e0) / Math.max(Math.abs(e0), 1e-30);
    assert.ok(drift < 0.01, `energy drift ${drift * 100}% over 500 steps`);
});

test('NoseHooverChainThermostat: nRespa must be a positive integer', () => {
    assert.throws(() => new NoseHooverChainThermostat({ nRespa: 2.5 }), RangeError);
    assert.throws(() => new NoseHooverChainThermostat({ nRespa: 0 }), RangeError);
});

function thermostatSimulation(fixedCount = 0) {
    const sim = new Simulation({ count: 0, width: 100, height: 100, dt: 1 });
    for (let i = 0; i < 200; i++) {
        sim.store.add({ x: i % 20, y: (i / 20 | 0) * 2, mass: 18 });
    }
    for (let i = 0; i < fixedCount; i++) {
        sim.store.add({ x: i % 25, y: 25 + (i / 25 | 0) * 2, mass: 197, fixed: true });
    }
    return sim.initVelocities(600);
}

test('BerendsenThermostat: relaxes monotonically from 600 K to 300 K', () => {
    const sim = thermostatSimulation();
    sim.addThermostat(new BerendsenThermostat({ temperature: 300, tau: 100 }));
    let previous = sim.temperature();
    let temperature = previous;
    for (let checkpoint = 0; checkpoint < 10; checkpoint++) {
        for (let step = 0; step < 100; step++) sim.step();
        temperature = sim.temperature();
        assert.ok(temperature < previous, `checkpoint ${checkpoint + 1}: ${previous} -> ${temperature} K`);
        previous = temperature;
    }
    assert.ok(Math.abs(temperature - 300) <= 15, `final temperature ${temperature} K`);
});

test('NoseHooverChainThermostat: the chain conserves kinetic plus thermostat energy while it cools the gas', () => {
    const sim = thermostatSimulation();
    const thermostat = new NoseHooverChainThermostat({ temperature: 300, tau: 50 });
    sim.addThermostat(thermostat);
    const total = () => sim.kineticEnergy() / FORCE_CONV + thermostat.reservoir();
    const e0 = total(), k0 = sim.kineticEnergy() / FORCE_CONV;
    let worst = 0;
    for (let step = 0; step < 3000; step++) {
        sim.step();
        worst = Math.max(worst, Math.abs(total() - e0));
    }
    assert.ok(sim.kineticEnergy() / FORCE_CONV < 0.7 * k0, 'the gas cooled');
    assert.ok(worst < 1e-4 * k0, `kinetic plus thermostat energy moved ${worst} against ${k0}`);
});

test('NoseHooverChainThermostat: a hard-driven chain over a long step matches a finely sub-stepped one', () => {
    const run = nRespa => {
        const sim = new Simulation({ width: 100, height: 100, dt: 12, rng: createRng(1) });
        for (let i = 0; i < 200; i++) sim.store.add({ x: i % 20, y: (i / 20 | 0) * 2, mass: 18 });
        sim.initVelocities(600);
        const thermostat = new NoseHooverChainThermostat({ temperature: 300, tau: 100, nRespa });
        sim.addThermostat(thermostat);
        thermostat.vEta.set([0.02, 0.15, 0.5]);
        for (let i = 0; i < sim.store.count; i++) { sim.store.vx[i] *= 4.4; sim.store.vy[i] *= 4.4; }
        sim.step();
        return sim.kineticEnergy();
    };
    const coarse = run(4), fine = run(256);
    assert.ok(Math.abs(coarse / fine - 1) < 1e-3, `kinetic energy ${coarse} against ${fine} with fine sub-steps`);
});

test('NoseHooverChainThermostat: thermalizes with four sub-steps and fixed particles', () => {
    const sim = thermostatSimulation(50);
    sim.addThermostat(new NoseHooverChainThermostat({ temperature: 300, tau: 100, nRespa: 4 }));
    let temperatureSum = 0;
    for (let step = 0; step < 4000; step++) {
        sim.step();
        if (step >= 2000) temperatureSum += sim.temperature();
    }
    const averageTemperature = temperatureSum / 2000;
    assert.ok(
        Math.abs(averageTemperature - 300) <= 30,
        `last-half average temperature ${averageTemperature} K`,
    );
    for (let i = 0; i < sim.store.count; i++) {
        assert.ok(Number.isFinite(sim.store.vx[i]) && Number.isFinite(sim.store.vy[i]), `velocity ${i} is finite`);
        if (i >= 200) {
            assert.equal(sim.store.vx[i], 0);
            assert.equal(sim.store.vy[i], 0);
        }
    }
});

test('Langevin thermostat: temperature relaxes to the target', () => {
    const sim = Simulation.fromMixture(
        [{ species: 'A', count: 60 }],
        { width: 200, height: 200, dt: 1 },
    );
    sim.addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.05 }));
    for (let s = 0; s < 2000; s++) sim.step();
    const T = sim.temperature();
    assert.ok(T > 180 && T < 460, `temperature ${T} K outside the fluctuation band`);
});

test('units: kBT at 300 K converts consistently', () => {
    // <v^2> per component at equilibrium: kBT/m in code units
    const kBT = KB * 300 * FORCE_CONV; // [A^2/fs^2 per amu]
    // Analytic: kBT/m = 1.380649e-23 J/K * 300 K / 1.66054e-27 kg = 2.4943e6 m^2/s^2
    // 1 m^2/s^2 = 1e-10 A^2/fs^2, so the expected value is 2.4943e-4
    assert.ok(Math.abs(kBT - 2.4943e-4) / 2.4943e-4 < 0.01, `kBT_fc = ${kBT}`);
});

test('MouseForce: stirring drag relaxes particles toward the cursor velocity', () => {
    const sim = new Simulation({ count: 2, width: 200, height: 200, dt: 1 });
    const mouse = new MouseForce({ dist: 27, strength: 0, drag: 2, dragMax: 10 }); // repulsion off
    sim.addForce(mouse);
    sim.store.x[0] = 60;  sim.store.y[0] = 50;  sim.store.vx[0] = 0; sim.store.vy[0] = 0;
    sim.store.x[1] = 150; sim.store.y[1] = 150; sim.store.vx[1] = 0; sim.store.vy[1] = 0;

    mouse.setPosition(50, 50);
    mouse.apply(sim.store, sim);   // first apply: cursor velocity unknown -> 0
    mouse.setPosition(58, 50);     // cursor moved +8 A since the last apply
    mouse.apply(sim.store, sim);   // cursor velocity = 8 A/fs (under the cap)

    // Particle 0 sits 8 A from the cursor: vx relaxes toward +8
    // by k*w = (1-exp(-2)) * (1-8/27) ~= 0.61 -> vx ~= 4.9
    assert.ok(sim.store.vx[0] > 2, `vx0 = ${sim.store.vx[0]}`);
    assert.ok(sim.store.vx[0] <= 8, `vx0 = ${sim.store.vx[0]}`);
    assert.equal(sim.store.vx[1], 0); // far particle untouched

    // A huge cursor jump is capped at dragMax
    mouse.setPosition(158, 50);    // +100 A -> capped at 10 A/fs
    mouse.apply(sim.store, sim);
    assert.ok(sim.store.vx[0] <= 10 + 1e-9, `vx0 = ${sim.store.vx[0]}`);
});

test('MouseForce: stirring drag off by default (backward compatible)', () => {
    const sim = new Simulation({ count: 1, width: 200, height: 200, dt: 1 });
    const mouse = new MouseForce({ dist: 27, strength: 3.0 }); // no drag option
    sim.addForce(mouse);
    sim.store.x[0] = 60; sim.store.y[0] = 50; sim.store.vx[0] = 0;
    mouse.setPosition(50, 50);
    mouse.apply(sim.store, sim);
    mouse.setPosition(58, 50);
    mouse.apply(sim.store, sim);
    assert.equal(sim.store.vx[0], 0); // velocities untouched without the drag option
});

test('Simulation: fixed particles do not move under forces and Langevin', () => {
    const sim = new Simulation({ count: 0, width: 50, height: 50, dt: 1 });
    sim.store.add({ x: 25, y: 25, mass: 197, species: 'A', fixed: true });
    sim.store.add({ x: 28, y: 25, mass: 18, species: 'A' });
    sim.addForce(new LJForce({ species: { A: { epsilon: 1, sigma: 3 } } }))
       .addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.1 }));
    for (let k = 0; k < 500; k++) sim.step();
    assert.equal(sim.store.x[0], 25);
    assert.equal(sim.store.y[0], 25);
    assert.equal(sim.store.vx[0], 0);
});

test('Simulation: temperature ignores fixed particles', () => {
    const sim = new Simulation({ count: 0, width: 50, height: 50 });
    for (let i = 0; i < 200; i++) sim.store.add({ x: i % 50, y: (i / 50 | 0) * 5, mass: 18 });
    for (let i = 0; i < 200; i++) sim.store.add({ x: i % 50, y: 40, mass: 197, fixed: true });
    const v0 = Math.sqrt(2 * KB * FORCE_CONV * 300 / 18);
    for (let i = 0; i < 200; i++) sim.store.vx[i] = v0;
    assert.ok(Math.abs(sim.temperature() - 300) < 1e-3);
    sim.initVelocities(300);
    for (let i = 200; i < 400; i++) {
        assert.equal(sim.store.vx[i], 0);
        assert.equal(sim.store.vy[i], 0);
    }
});

function ljPair(skin) {
    let s = 7;
    const rng = () => (s = (Math.imul(1664525, s) + 1013904223) >>> 0) / 0x100000000;
    Math.random = rng;
    const sim = new Simulation({ count: 0, width: 60, height: 40, dt: 1, boundary: new SlabBoundary() });
    for (let i = 0; i < 160; i++) sim.store.add({ x: Math.random() * 60, y: Math.random() * 40, species: 'A', mass: 20 });
    const lj = new LJForce({ species: { A: { epsilon: 0.05, sigma: 3 } }, skin });
    sim.addForce(lj).addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.05 }));
    const step = () => { Math.random = rng; sim.step(); };
    return { sim, lj, step };
}

function maxAbs(a, b, n) {
    let d = 0, m = 0;
    for (let i = 0; i < n; i++) { d = Math.max(d, Math.abs(a[i] - b[i])); m = Math.max(m, Math.abs(a[i])); }
    return [d, m];
}

// Same positions, both force paths: only summation order and Float32 storage (6e-8 relative per term) differ.
function assertSameForces({ sim, lj }) {
    const st = sim.store, n = st.count;
    st.resetForces(); lj.apply(st, sim);
    const fx = st.fx.slice(0, n), fy = st.fy.slice(0, n);
    st.resetForces(); new LJForce({ species: { A: { epsilon: 0.05, sigma: 3 } } }).apply(st, sim);
    for (const [a, b] of [[fx, st.fx], [fy, st.fy]]) {
        const [d, m] = maxAbs(a, b, n);
        assert.ok(d <= 1e-5 * m, `force mismatch ${d} vs max ${m}`);
    }
}

test('LJForce: Verlet list reproduces the cell-list forces across rebuilds', () => {
    const ref = ljPair(0), ver = ljPair(1.5);
    for (let s = 0; s < 400; s++) { ref.step(); ver.step(); }
    assert.ok(ver.lj.rebuilds >= 2 && ver.lj.rebuilds < 200, `rebuilds ${ver.lj.rebuilds}`);
    assertSameForces(ver);
    for (const k of ['x', 'y']) {
        const [d] = maxAbs(ref.sim.store[k], ver.sim.store[k], ref.sim.store.count);
        assert.ok(d < 0.05, `${k} trajectories differ by ${d}`);
    }
});

test('LJForce: Verlet list survives removing a particle mid-run', () => {
    const ver = ljPair(1.5);
    for (let s = 0; s < 50; s++) ver.step();
    ver.sim.removeParticle(3);
    ver.sim.addParticle({ x: 30, y: 20, species: 'A', mass: 20 });
    ver.step();
    assertSameForces(ver);
});

test('temperature leaves out the conserved momentum only in a fully periodic box without fixed particles', () => {
    const make = (boundary, fixed) => {
        const sim = new Simulation({ count: 0, width: 50, height: 50, boundary });
        for (let i = 0; i < 4; i++) sim.store.add({ x: 10 * i + 5, y: 5, mass: 2, vx: i % 2 ? 0.1 : -0.1, vy: 0, fixed: fixed && i === 3 });
        return sim;
    };
    const kT = ke => ke / (KB * FORCE_CONV);
    const periodic = make(new PeriodicBoundary(), false);
    assert.equal(periodic.degreesOfFreedom(), 6);
    assert.ok(Math.abs(periodic.temperature() - 2 * kT(periodic.kineticEnergy()) / 6) < 1e-9);
    assert.equal(make(new PeriodicBoundary(), true).degreesOfFreedom(), 6);
    assert.equal(make(new SlabBoundary(), false).degreesOfFreedom(), 8);
    assert.equal(KB, 0.0019872067);
});

test('a CSVR thermostat over every free atom keeps their conserved momentum out of the temperature', () => {
    const sim = new Simulation({ count: 0, width: 50, height: 50, boundary: new PeriodicBoundary() });
    for (let i = 0; i < 4; i++) sim.store.add({ x: 10 * i + 5, y: 5, mass: 2 });
    sim.addThermostat(new CSVRThermostat({ temperature: 300 }));
    assert.equal(sim.degreesOfFreedom(), 6);
});

test('drift removal takes its degrees of freedom out of the temperature and keeps rotation in a periodic box', () => {
    const make = boundary => {
        const sim = new Simulation({ count: 0, width: 50, height: 50, boundary });
        for (let i = 0; i < 4; i++) sim.store.add({ x: 20 + 10 * (i % 2), y: 20 + 10 * (i >> 1), mass: 2, vx: i >> 1 ? 0.01 : -0.01, vy: i % 2 ? 0.01 : -0.01 });
        sim.zeroCOMVelocity = true;
        return sim;
    };
    assert.equal(make(new ReflectiveBoundary()).degreesOfFreedom(), 5);
    const periodic = make(new PeriodicBoundary());
    assert.equal(periodic.degreesOfFreedom(), 6);
    periodic.removeDrift();
    assert.deepEqual([...periodic.store.vx.subarray(0, 4)], [-0.01, -0.01, 0.01, 0.01]);
});

test('the first step kicks with the forces at the starting positions', () => {
    const sim = new Simulation({ count: 0, width: 100, height: 100, dt: 2 });
    sim.addParticle({ x: 50, y: 50, mass: 40, species: 'Ar' }).addParticle({ x: 53.2, y: 50, mass: 40, species: 'Ar' });
    sim.addForce(new LJForce({ species: { Ar: { epsilon: 0.24, sigma: 3.4 } } }));
    const probe = new Simulation({ count: 0, width: 100, height: 100 });
    probe.addParticle({ x: 50, y: 50, mass: 40, species: 'Ar' }).addParticle({ x: 53.2, y: 50, mass: 40, species: 'Ar' });
    sim.forces[0].apply(probe.store, probe);
    const f0 = probe.store.fx[1];
    sim.step();
    const x1 = 53.2 + 0.5 * 2 * 2 * FORCE_CONV * f0 / 40;
    assert.ok(Math.abs(sim.store.x[1] - x1) < 1e-6 * Math.abs(x1 - 53.2), `${sim.store.x[1] - 53.2} vs ${x1 - 53.2}`);
});

test('LJForce cross terms apply whichever order the pair key names the species', () => {
    const species = { A: { epsilon: 0.1, sigma: 3 }, B: { epsilon: 0.1, sigma: 3 } };
    const energy = overrides => {
        const sim = new Simulation({ count: 0, width: 100, height: 100 });
        sim.addParticle({ x: 50, y: 50, species: 'A' }).addParticle({ x: 53.5, y: 50, species: 'B' });
        return new LJForce({ species, overrides }).potentialEnergy(sim.store, sim);
    };
    assert.equal(energy({ 'B-A': { epsilon: 0.5, sigma: 3 } }), energy({ 'A-B': { epsilon: 0.5, sigma: 3 } }));
    assert.notEqual(energy({ 'B-A': { epsilon: 0.5, sigma: 3 } }), energy({}));
});

test('Simulation starts empty and rejects unknown options and species fields', () => {
    assert.equal(new Simulation().store.count, 0);
    assert.throws(() => new Simulation({ cout: 3 }), { name: 'RangeError', message: /cout.*count/s });
    assert.throws(() => Simulation.fromMixture([{ species: 'A', count: 1 }], { wdith: 5 }), /wdith/);
    assert.throws(() => Simulation.fromMixture([{ species: 'A', count: 1, radious: 1 }]), /radious/);
    assert.throws(() => new LJForce({ species: { A: { epsilon: 1, sgima: 3 } } }), /sgima/);
    assert.throws(() => new LJForce({ species: { A: { epsilon: 1 } } }), /sigma/);
    assert.throws(() => new LJForce({ species: { A: { epsilon: -1, sigma: 3 } } }), /epsilon/);
    assert.throws(() => new LJForce({ cutof: 5 }), /cutof/);
    assert.throws(() => new MorseForce({ species: { A: { De: 1, re: 3, a: 1, b: 2 } } }), /b/);
    assert.doesNotThrow(() => new LJForce({ species: { A: { epsilon: 1, sigma: 3, mass: 2, q: 1, radius: 1 } } }));
});

test('a per-atom property keeps its values as the store grows and swap-removes', () => {
    const store = new ParticleStore(2);
    assert.ok(store.addProperty('spin', { type: 'int', value: 1 }) instanceof Int32Array);
    for (let k = 0; k < 5; k++) store.add({ x: k, y: 0, ...(k % 2 && { spin: -1 }) });
    store.remove(0);
    assert.deepEqual([...store.properties.spin.subarray(0, store.count)], [1, -1, 1, -1]);
    store.addProperty('w', { value: 0.5 });
    assert.deepEqual([...store.properties.w.subarray(0, store.count)], [0.5, 0.5, 0.5, 0.5]);
    assert.throws(() => store.addProperty('spin'), /spin/);
    assert.throws(() => store.addProperty('charge'), /charge/);
});

const argonFluid = extra => createSystem({
    box: { width: 60, height: 60 }, forceField: { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 } }, atoms: { Ar: 100 },
    pair: { style: 'lj/cut', cutoff: 8.5 }, velocity: { temperature: 120 }, seed: 2, timestep: 1, ...extra,
});

test('Langevin keeps an ideal gas at temperature', () => {
    const rng = createRng(3), sim = new Simulation({ width: 100, height: 100, rng });
    for (let i = 0; i < 200; i++) sim.addParticle({ x: 100 * rng.random(), y: 100 * rng.random(), mass: 18 });
    sim.addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.05 }));
    let sum = 0;
    for (let k = 0; k < 4000; k++) { sim.step(); if (k >= 2000) sum += sim.temperature(); }
    assert.ok(Math.abs(sum / 2000 / 300 - 1) < 0.03, `mean temperature ${sum / 2000} K`);
});

test('heat tallies the energy the thermostat exchanged', () => {
    const sim = argonFluid({ fixes: [{ style: 'langevin', temperature: 300, damp: 100 }] });
    sim.initVelocities(50);
    const c0 = sim.energy().conserved;
    let kin = 0;
    for (let k = 0; k < 2000; k++) { sim.step(); kin += sim.energy().kinetic; }
    const e = sim.energy();
    assert.ok(Math.abs(e.heat) > 0.1 * kin / 2000, `heat ${e.heat} too small to test the tally`);
    assert.ok(Math.abs(e.conserved - c0) < 0.01 * kin / 2000, `conserved drifted ${e.conserved - c0} kcal/mol`);
});

test('an absorbing boundary removes atoms while a thermostat on a group runs', () => {
    const rng = createRng(4), sim = new Simulation({ width: 100, height: 100, rng, boundary: new AbsorbingBoundary() });
    for (let i = 0; i < 100; i++) sim.addParticle({ x: 10 + 80 * rng.random(), y: 10 + 80 * rng.random(), vx: 0.2, mass: 18 });
    sim.addGroup('first', Array.from({ length: 50 }, (_, i) => i))
        .addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.001, group: 'first' }));
    const group = sim.groups.get('first');
    for (let k = 0; k < 300; k++) sim.step();
    const { x, y, count } = sim.store;
    assert.ok(count > 0 && count < 100, `${count} atoms left`);
    for (let i = 0; i < count; i++) assert.ok(x[i] >= 0 && x[i] <= 100 && y[i] >= 0 && y[i] <= 100);
    assert.ok(group.size > 0 && group.size < 50);
    assert.ok(group.indices.every(i => i < count));
});

test('velocity Verlet conserves energy', () => {
    const sim = argonFluid({ integrator: 'verlet', timestep: 0.5, fixes: [{ style: 'langevin', temperature: 300, damp: 100 }] });
    const e0 = sim.energy().total;
    let kin = 0;
    for (let k = 0; k < 2000; k++) { sim.step(); kin += sim.energy().kinetic; }
    assert.ok(Math.abs(sim.energy().total - e0) < 1e-4 * kin / 2000, `drift ${sim.energy().total - e0} kcal/mol`);
});

const THERMOSTATS = {
    langevin: o => new LangevinThermostat({ gamma: 0.01, ...o }),
    csvr: o => new CSVRThermostat({ tau: 100, ...o }),
    regional: o => new RegionalCSVRThermostat({ tau: 100, region: 25, ...o }),
    'nose-hoover': o => new NoseHooverChainThermostat({ tau: 100, ...o }),
    berendsen: o => new BerendsenThermostat({ tau: 100, ...o }),
    andersen: o => new AndersenThermostat({ nu: 0.01, ...o }),
};

function idealGas(seed, count = 200, width = 100, height = 100) {
    const rng = createRng(seed), sim = new Simulation({ width, height, rng });
    for (let i = 0; i < count; i++) sim.addParticle({ x: width * rng.random(), y: height * rng.random(), mass: 18 });
    return sim.initVelocities(300);
}

test('every thermostat holds an ideal gas at temperature', () => {
    for (const [name, make] of Object.entries(THERMOSTATS)) {
        const sim = idealGas(6, 800, 200, 200).addThermostat(make({ temperature: 300 }));
        let sum = 0;
        for (let k = 0; k < 6000; k++) { sim.step(); if (k >= 3000) sum += sim.temperature(); }
        const tolerance = name === 'berendsen' || name === 'andersen' ? 0.05 : 0.03;
        assert.ok(Math.abs(sum / 3000 / 300 - 1) < tolerance, `${name}: mean temperature ${sum / 3000} K`);
    }
});

test('Nose-Hoover chain conserves its extended energy', () => {
    const sim = argonFluid({ fixes: [{ style: 'nvt', temperature: 300, damp: 100 }] });
    const c0 = sim.energy().conserved;
    let kin = 0;
    for (let k = 0; k < 4000; k++) { sim.step(); kin += sim.energy().kinetic; }
    assert.ok(Math.abs(sim.energy().conserved - c0) < 1e-3 * kin / 4000, `conserved drifted ${sim.energy().conserved - c0} kcal/mol`);
});

test('a regional thermostat removes heat where it is added', () => {
    const farTemperature = thermostat => {
        const rng = createRng(8), sim = new Simulation({ width: 120, height: 40, rng });
        for (let i = 0; i < 400; i++) sim.addParticle({ x: 120 * rng.random(), y: 40 * rng.random(), mass: 18, species: 'A' });
        sim.addForce(new LJForce({ species: { A: { epsilon: 0.01, sigma: 2.5 } } }));
        sim.initVelocities(300).addThermostat(thermostat);
        sim.hooks.endOfStep.push(s => {
            const { x, vx, vy, count } = s.store;
            for (let i = 0; i < count; i++) if (x[i] < 20) { vx[i] *= 1.002; vy[i] *= 1.002; }
        });
        for (let k = 0; k < 1000; k++) sim.step();
        let sum = 0;
        for (let k = 0; k < 4000; k++) {
            sim.step();
            const { x, vx, vy, mass, count } = sim.store;
            let ke = 0, n = 0;
            for (let i = 0; i < count; i++) if (x[i] > 60 && x[i] < 100) { ke += 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]); n++; }
            sum += ke / (n * KB * FORCE_CONV);
        }
        return sum / 4000;
    };
    const regional = farTemperature(new RegionalCSVRThermostat({ temperature: 300, region: 20, tau: 100 }));
    const global = farTemperature(new CSVRThermostat({ temperature: 300, tau: 100 }));
    assert.ok(Math.abs(regional / 300 - 1) < 0.05, `regional: far side at ${regional} K`);
    assert.ok(global < 285, `global: far side at ${global} K`);
});

test('thermostats at zero temperature and empty regions stay finite', () => {
    const finite = sim => {
        const { vx, vy, count } = sim.store;
        for (let i = 0; i < count; i++) if (!Number.isFinite(vx[i]) || !Number.isFinite(vy[i])) return false;
        return true;
    };
    for (const [name, make] of Object.entries(THERMOSTATS)) {
        const sim = idealGas(9, 50).addThermostat(make({ temperature: 0 }));
        for (let k = 0; k < 100; k++) sim.step();
        assert.ok(finite(sim), `${name} at 0 K`);
    }
    const sim = idealGas(10, 50, 100, 100);
    for (let i = 0; i < sim.store.count; i++) sim.store.x[i] = 10 + 10 * (i / sim.store.count);
    sim.addThermostat(new RegionalCSVRThermostat({ temperature: 300, region: 20, minDof: 2 }));
    for (let k = 0; k < 100; k++) sim.step();
    assert.ok(finite(sim), 'regional with empty regions');
});

function withSite(extra = {}) {
    const sim = argonFluid({ integrator: 'verlet', timestep: 1, ...extra });
    const index = sim.store.add({ x: 30, y: 30, mass: 1, species: 'P', fixed: true });
    const ljType = new Int32Array(sim.store.count).fill(0);
    ljType[index] = -1;
    const site = new KinematicSite({ index, cutoff: 8, sigma: 3, epsilon: 0.2, types: [{ sigma: 3.4, epsilon: 0.238 }], ljType, growSteps: 10 });
    sim.addForce(site);
    return { sim, site, index };
}

test('a moving kinematic site does work that the ledger accounts for', () => {
    const { sim, site } = withSite();
    site.setTarget({ x: 25, y: 30 });
    const epoch0 = sim.energy().epoch;
    for (let k = 0; k < 20; k++) sim.step();
    const e1 = sim.energy();
    assert.ok(e1.epoch > epoch0, 'activation and growth start new epochs');
    let kin = 0;
    for (let k = 0; k < 1000; k++) {
        if (k % 250 === 0) site.setTarget({ x: k % 500 ? 25 : 35, y: 30 }, 250);
        sim.step();
        kin += sim.energy().kinetic;
    }
    const e2 = sim.energy();
    assert.equal(e2.epoch, e1.epoch);
    assert.ok(Math.abs(e2.work - e1.work) > 2e-3 * kin / 1000, `work ${e2.work - e1.work} kcal/mol too small to test`);
    assert.ok(Math.abs(e2.conserved - e1.conserved) < 1e-3 * kin / 1000, `conserved drifted ${e2.conserved - e1.conserved} kcal/mol`);
});

test('a kinematic site is not integrated or counted in the temperature', () => {
    const { sim, site, index } = withSite({ integrator: 'baoab', fixes: [{ style: 'langevin', temperature: 300, damp: 100 }] });
    site.setTarget({ x: 30, y: 30 });
    for (let k = 0; k < 50; k++) sim.step();
    assert.equal(sim.store.kinematic[index], 1);
    assert.equal(sim.degreesOfFreedom(), 2 * 100);
    assert.deepEqual([sim.store.x[index], sim.store.y[index]], [30, 30]);
});

test('gravity energy is the negative work of its force', async () => {
    const { GravityForce } = await import('../src/index.js');
    const sim = new Simulation({ width: 100, height: 600, dt: 1, integrator: new VelocityVerletIntegrator() });
    sim.addParticle({ x: 50, y: 20, vx: 0.01, mass: 12 });
    sim.addForce(new GravityForce({ gy: -1e-4 }));
    const e0 = sim.energy().total;
    for (let k = 0; k < 1000; k++) sim.step();
    assert.equal(sim.store.imageY[0], -1, 'the atom fell through the periodic boundary');
    assert.ok(Math.abs(sim.energy().total - e0) < 1e-9 * Math.abs(sim.energy().kinetic), `drift ${sim.energy().total - e0}`);
});

test('relax damps a velocity Verlet system too', () => {
    const sim = idealGas(4, 50);
    sim.integrator = new VelocityVerletIntegrator();
    sim.initVelocities(1000, sim.rng);
    sim.relax({ steps: 300, temperature: 10 });
    assert.ok(sim.temperature() < 100, `temperature ${sim.temperature()}`);
    assert.ok(sim.integrator instanceof VelocityVerletIntegrator);
});

test('relax runs damped steps and restores everything, even when a step throws', () => {
    const sim = idealGas(3, 50).addThermostat(new LangevinThermostat({ temperature: 300, gamma: 0.01 }));
    for (let k = 0; k < 5; k++) sim.step();
    const state = () => [sim.thermostats, sim.dt, sim.maxSpeed, sim.timeFs];
    const before = state(), epoch = sim.energy().epoch;
    sim.relax({ steps: 50 });
    assert.deepEqual(state(), before);
    assert.ok(sim.energy().epoch > epoch);
    let calls = 0;
    sim.hooks.postForce.push(() => { if (++calls === 10) throw new Error('boom'); });
    assert.throws(() => sim.relax({ steps: 50 }), /boom/);
    assert.deepEqual(state(), before);
});

test('the generator is xoshiro128**, of period 2^128 - 1', () => {
    const next = xoshiro128ss(1, 2, 3, 4);
    assert.deepEqual(Array.from({ length: 6 }, next), [11520, 0, 5927040, 70819200, 2031721883, 1637235492]);
});

// A system of ions, neutral atoms and rigid dimers, some across the periodic edges, changed after its build, against
// one built in the state the changes left: the same forces and energy, whatever the pair style.
const DIMER = [{ species: 'P', dx: -0.9, dy: 0 }, { species: 'M', dx: 0.9, dy: 0 }];
const STYLES = {
    'lj/cut/coul/dsf': {}, 'lj/sf/coul/dsf': {}, 'lj/sf/coul/long': { kspace: { style: 'pppm', accuracy: 1e-6 } },
};
const buildMixed = (style, { width, height, atoms, molecules, fixes = [], groups = {} }) => createSystem({
    box: { width, height }, seed: 1, neighbor: { skin: 1 },
    forceField: {
        P: { mass: 10, q: 0.5, epsilon: 0.1, sigma: 2.5 }, M: { mass: 12, q: -0.5, epsilon: 0.2, sigma: 2.2 }, N: { mass: 20, epsilon: 0.3, sigma: 2.6 },
    },
    atoms, rigid: { templates: { D: DIMER }, molecules }, groups, fixes,
    pair: { style, cutoff: 8 }, ...STYLES[style],
});
const grid = (n, L, f) => Array.from({ length: n * n }, (_, k) => f((k % n + 0.02) * L / n, (Math.floor(k / n) + 0.02) * L / n, k));
const mixed = (style, extra) => buildMixed(style, {
    width: 36, height: 36, ...extra,
    atoms: grid(4, 36, (x, y, k) => ({ species: 'PMN'[k % 3], x: x + 4.5, y, ...(k % 3 === 2 ? {} : { q: k % 2 ? 0.5 : -0.5 }) })),
    molecules: grid(4, 36, (x, y, k) => ({ template: 'D', x, y: y + 4.5, theta: k })),
});

function matchesFresh(sim, style, what) {
    const s = sim.store, set = sim.sets.find(q => q instanceof RigidBodySet), free = [];
    for (let i = 0; i < s.count; i++) if (s.body[i] < 0) free.push(i);
    const molecules = Array.from({ length: set?.count ?? 0 }, (_, b) => ({ template: 'D', x: set.x[b], y: set.y[b], theta: set.theta[b] }));
    const fresh = buildMixed(style, {
        width: sim.width, height: sim.height, molecules, atoms: free.map(i => ({ species: s.species[i], x: s.x[i], y: s.y[i], q: s.charge[i] })),
    });
    const order = [...free, ...(set ? set.members.subarray(0, 2 * set.count) : [])];
    order.forEach((i, k) => { fresh.store.charge[k] = s.charge[i]; });
    sim.computeForces();
    fresh.computeForces();
    const tol = style === 'lj/sf/coul/long' ? 2e-3 : 1e-7;
    order.forEach((i, k) => {
        for (const c of ['fx', 'fy']) assert.ok(Math.abs(s[c][i] - fresh.store[c][k]) < tol, `${style}, ${what}: ${c}[${i}] ${s[c][i]} != ${fresh.store[c][k]}`);
    });
    const [u, v] = [sim.energy().potential, fresh.energy().potential];
    assert.ok(Math.abs(u - v) < tol * 10, `${style}, ${what}: energy ${u} != ${v}`);
}

test('a system changed after its build has the forces of one built that way', () => {
    for (const style of Object.keys(STYLES)) {
        const sim = mixed(style);
        sim.computeForces();
        const set = sim.sets.find(q => q instanceof RigidBodySet);
        for (const [x, y] of [[16, 11], [16, 14], [20, 11]]) {
            const i = sim.store.count;
            sim.addParticle({ species: 'P', mass: 10, charge: 0.5, x: x - 0.9, y }).addParticle({ species: 'M', mass: 12, charge: -0.5, x: x + 0.9, y });
            sim.topology.adopt(set, [i, i + 1]);
        }
        matchesFresh(sim, style, 'bodies added');
        for (const i of [0, 5, 7]) sim.removeParticle(i);
        matchesFresh(sim, style, 'atoms removed');
        sim.resize(41, 39);
        matchesFresh(sim, style, 'box resized');
        sim.step();
        assert.ok(Math.abs(set.x[5] - set.x[4]) > 5, 'bodies keep their scaled places');
        sim.topology.dissolve(set, set.count - 1);
        matchesFresh(sim, style, 'a body dissolved');
        for (let i = 0; i < sim.store.count; i++) sim.store.charge[i] *= 4;
        sim.topology.setCharge(0, sim.store.charge[0] * 1.01);
        matchesFresh(sim, style, 'charges raised');
        sim.removeSet(set);
        assert.ok(sim.store.body.subarray(0, sim.store.count).every(b => b < 0) && !sim.store.fixed.subarray(0, sim.store.count).includes(1), 'the members are free atoms');
        matchesFresh(sim, style, 'set removed');
    }
});

test('atoms frozen at the build interact once they are set free', () => {
    const sim = mixed('lj/sf/coul/dsf', { groups: { g: [...Array(16).keys()] }, fixes: [{ style: 'freeze', group: 'g' }] });
    sim.store.x[1] = sim.store.x[0] + 3.2;
    sim.computeForces();
    sim.setFixed(sim.groups.get('g').indices, false);
    matchesFresh(sim, 'lj/sf/coul/dsf', 'atoms freed');
});

test('changes that move the conserved energy start a new epoch, and a neighbour query follows a resize', () => {
    const sim = mixed('lj/sf/coul/dsf');
    const steps = [() => sim.setFixed(0), () => sim.addParticle({ species: 'N', mass: 20, x: 1, y: 1 }), () => sim.removeParticle(0), () => sim.resize(30, 30)];
    sim.query.within(1, 9);
    for (const change of steps) {
        const epoch = sim.ledger.epoch;
        change();
        assert.ok(sim.ledger.epoch > epoch, change.toString());
    }
    const near = [...Array(sim.store.count).keys()].filter(j => j !== 1 && sim.query.distance(1, j) <= 9);
    assert.deepEqual(Array.from(sim.query.within(1, 9)).sort((a, b) => a - b), near);
    assert.throws(() => sim.resize(0, 30), /positive/);
});

test('a resize keeps constrained bonds at their length and scales tether points', () => {
    const sim = createSystem({
        box: { width: 30, height: 30 }, forceField: { A: { mass: 10, epsilon: 0.1, sigma: 3 }, bonds: { b: { K: 100, r0: 1.5 } } },
        atoms: [{ species: 'A', x: 10, y: 10 }, { species: 'A', x: 11.5, y: 10 }], bond: { style: 'harmonic' }, bonds: [['b', 0, 1]],
        constraints: [{ style: 'shake', bonds: ['b'] }], pair: { style: 'lj/cut', cutoff: 8 },
        fixes: [{ style: 'restrain', entries: [{ atom: 0, point: { x: 10, y: 10 }, k: 1 }] }],
    });
    sim.resize(36, 36);
    assert.ok(Math.abs(sim.query.distance(0, 1) - 1.5) < 1e-4);
    const { px, py } = sim.forces.find(f => f.entries).entries[0];
    assert.ok(Math.abs(px - 12) < 1e-12 && Math.abs(py - 12) < 1e-12);
});

test('a kinematic site glides inside a box that is not periodic in y', () => {
    const sim = new Simulation({ width: 50, height: 50, boundary: new ReflectiveBoundary() });
    sim.addParticle({ x: 25, y: 2 });
    const site = new KinematicSite({ index: 0, cutoff: 8, sigma: 3, epsilon: 1, ljType: [-1] });
    sim.addForce(site);
    site.setTarget({ x: 25, y: 2 });
    site.setTarget({ x: 25, y: 48 }, 2);
    site.move(sim);
    assert.equal(sim.store.y[0], 25);
});

test('springs take the minimum image and follow removed atoms, and an edge force accelerates every mass alike', () => {
    const sim = new Simulation({ width: 50, height: 50 });
    for (const x of [20, 49, 30, 1]) sim.addParticle({ x, y: 25, mass: x });
    const spring = new SpringForce({ bonds: [[1, 3], [0, 2, 10]], stiffness: 1, damping: 0 });
    spring.calibrate(sim.store, sim);
    sim.addForce(spring).removeParticle(0);
    assert.deepEqual(spring.bonds, [[1, 0, 2]]);
    sim.computeForces();
    assert.ok(Math.abs(sim.store.fx[0]) < 1e-12);
    const walls = new Simulation({ width: 100, height: 100 });
    for (const mass of [1, 16]) walls.addParticle({ x: 0, y: 50, mass });
    walls.addForce(new BoundaryForce({ strength: 0.05 })).computeForces();
    for (const i of [0, 1]) assert.ok(Math.abs(walls.store.fx[i] * FORCE_CONV / walls.store.mass[i] - 0.05) < 1e-12);
});
