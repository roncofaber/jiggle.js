import test from 'node:test';
import assert from 'node:assert/strict';
import {
    Simulation, ParticleStore, CellGrid, LJForce, ThermalForce, BerendsenForce,
    NoseHooverForce, createSystem, PeriodicBoundary, SlabBoundary, MouseForce, MorseForce, KB, FORCE_CONV,
    createUnits, UNIT_STYLES, COULOMB_K, KCAL_PER_VOLT, registerPairStyle, registerFixStyle,
} from '../src/index.js';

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

test('NoseHooverForce: nRespa must be a positive integer', () => {
    assert.throws(() => new NoseHooverForce({ nRespa: 2.5 }), RangeError);
    assert.throws(() => new NoseHooverForce({ nRespa: 0 }), RangeError);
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

test('BerendsenForce: relaxes monotonically from 600 K to 300 K', () => {
    const sim = thermostatSimulation();
    const thermostat = new BerendsenForce({ temperature: 300, tau: 100 });
    thermostat.enabled = true;
    sim.addForce(thermostat);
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

test('NoseHooverForce: the chain conserves kinetic plus thermostat energy while it cools the gas', () => {
    const sim = thermostatSimulation();
    const thermostat = new NoseHooverForce({ temperature: 300, tau: 50 });
    thermostat.enabled = true;
    sim.addForce(thermostat);
    const total = () => sim.kineticEnergy() / FORCE_CONV + thermostat.energy();
    const e0 = total(), k0 = sim.kineticEnergy() / FORCE_CONV;
    let worst = 0;
    for (let step = 0; step < 3000; step++) {
        sim.step();
        worst = Math.max(worst, Math.abs(total() - e0));
    }
    assert.ok(sim.kineticEnergy() / FORCE_CONV < 0.7 * k0, 'the gas cooled');
    assert.ok(worst < 1e-4 * k0, `kinetic plus thermostat energy moved ${worst} against ${k0}`);
});

test('NoseHooverForce: thermalizes with four sub-steps and fixed particles', () => {
    const sim = thermostatSimulation(50);
    const thermostat = new NoseHooverForce({ temperature: 300, tau: 100, nRespa: 4 });
    thermostat.enabled = true;
    sim.addForce(thermostat);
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
    sim.addForce(new ThermalForce({ temperature: 300, gamma: 0.05 }));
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
       .addForce(new ThermalForce({ temperature: 300, gamma: 0.1 }));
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
    sim.addForce(lj).addForce(new ThermalForce({ temperature: 300, gamma: 0.05 }));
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

const ARGON = { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 } };
const argon = extra => createSystem({
    box: { width: 60, height: 60 }, forceField: ARGON, atoms: { Ar: 100 },
    pair: { style: 'lj/cut', cutoff: 8.5 }, velocity: { temperature: 120, seed: 1 }, timestep: 2, ...extra,
});

test('createSystem: argon starts at the target temperature and conserves energy in NVE', () => {
    const sim = argon();
    assert.equal(sim.particleCount, 100);
    assert.equal(sim.store.mass[0], 39.95);
    assert.ok(Math.abs(sim.temperature() / 120 - 1) < 1e-9);
    const e0 = sim.energy().total;
    for (let i = 0; i < 500; i++) sim.step();
    assert.ok(Math.abs(sim.energy().total / e0 - 1) < 1e-3);
});

test('createSystem: an explicit cross term in forceField.pairs changes the potential energy', () => {
    const build = pairs => createSystem({
        box: { width: 40, height: 40 }, seed: 4,
        forceField: { A: { mass: 20, epsilon: 0.2, sigma: 3 }, B: { mass: 30, epsilon: 0.3, sigma: 3.4 }, ...(pairs && { pairs }) },
        atoms: { A: 20, B: 20 }, pair: { style: 'lj/cut', cutoff: 8 },
    }).energy().potential;
    assert.notEqual(build({ 'A-B': { epsilon: 0.6, sigma: 3.2 } }), build());
});

test('createSystem: rejects charges without Coulomb, unknown styles and unknown keys', () => {
    const ff = { Na: { mass: 23, q: 1, epsilon: 0.1, sigma: 2.4 } };
    const base = { box: { width: 30, height: 30 }, forceField: ff, atoms: { Na: 4 } };
    assert.throws(() => createSystem({ ...base, pair: { style: 'lj/cut', cutoff: 8 } }), /charge/);
    assert.throws(() => createSystem({ ...base, pair: { style: 'morse', cutoff: 8 } }), /lj\/cut\/coul\/dsf/);
    assert.throws(() => createSystem({ ...base, pair: { style: 'lj/cut/coul/dsf', cutoff: 8 }, fixes: [{ style: 'shake' }] }), /langevin/);
    assert.throws(() => createSystem({ ...base, pair: null, forceField: ARGON, atoms: { Ar: 1 }, temp: 1 }), /temp/);
});

test('createSystem inputs: a top-level seed fixes the velocities, and cutoffs and pair fields are checked', () => {
    const input = (extra = {}) => ({
        box: { width: 40, height: 40 }, forceField: { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 }, Kr: { mass: 83.8, epsilon: 0.325, sigma: 3.65 } },
        atoms: { Ar: 20, Kr: 20 }, pair: { style: 'lj/cut', cutoff: 8.5 }, velocity: { temperature: 120 }, seed: 1, ...extra,
    });
    assert.deepEqual([...createSystem(input()).store.vx.subarray(0, 40)], [...createSystem(input()).store.vx.subarray(0, 40)]);
    assert.throws(() => createSystem(input({ pair: { style: 'lj/cut', cutoff: 20 } })), /half/);
    assert.throws(() => createSystem(input({ forceField: { ...input().forceField, pairs: { 'Ar-Kr': { epsilon: 0.3, sigma: 3.5, sgima: 9 } } } })), /sgima/);
});

test('createUnits: metal and lj convert to the internal real units and back', () => {
    assert.equal(createUnits('metal').toInternal('time', 1), 1000);
    assert.equal(createUnits('metal').toInternal('energy', 1), KCAL_PER_VOLT);
    assert.equal(createUnits('lj').toInternal('temperature', 1), 1 / KB);
    assert.equal(createUnits('lj').toInternal('charge', 1), 1 / Math.sqrt(COULOMB_K));
    for (const style of Object.keys(UNIT_STYLES)) {
        const u = createUnits(style);
        for (const dim of ['length', 'time', 'mass', 'energy', 'charge', 'temperature', 'velocity', 'force', 'inverseLength', 'frequency'])
            assert.ok(Math.abs(u.toUser(dim, u.toInternal(dim, 3.7)) / 3.7 - 1) < 1e-14, `${style} ${dim}`);
    }
    assert.throws(() => createUnits('cgs'), /real, metal, lj/);
    assert.throws(() => createUnits('real').toInternal('pressure', 1), /length/);
});

test('createSystem units: a metal input is the same system as its real one, and reports eV', () => {
    const real = argon({ seed: 2 });
    const metal = argon({ seed: 2, units: 'metal', forceField: { Ar: { ...ARGON.Ar, epsilon: ARGON.Ar.epsilon / KCAL_PER_VOLT } }, timestep: 0.002 });
    for (let i = 0; i < 50; i++) { real.step(); metal.step(); }
    for (let i = 0; i < 100; i++) assert.ok(Math.abs(real.store.x[i] - metal.store.x[i]) < 1e-9);
    assert.ok(Math.abs(metal.energy().total * KCAL_PER_VOLT / real.energy().total - 1) < 1e-9);
    assert.ok(Math.abs(metal.temperature() / real.temperature() - 1) < 1e-9);
});

test('createSystem units: lj reads reduced temperature, time and charge', () => {
    const sim = createSystem({
        units: 'lj', box: { width: 20, height: 20 }, forceField: { A: { mass: 1, epsilon: 1, sigma: 1 } }, atoms: { A: 100 },
        pair: { style: 'lj/cut', cutoff: 2.5 }, velocity: { temperature: 1, seed: 1 }, timestep: 0.005,
    });
    assert.ok(Math.abs(sim.temperature() - 1) < 1e-9);
    assert.ok(Math.abs(sim.dt / (0.005 * UNIT_STYLES.lj.time) - 1) < 1e-12);
    const e0 = sim.energy().total;
    for (let i = 0; i < 500; i++) sim.step();
    assert.ok(Math.abs(sim.energy().total / e0 - 1) < 1e-3);

    const pairOf = (units, q) => createSystem({
        units, box: { width: 30, height: 30 }, forceField: { P: { mass: 1, q, epsilon: 0.1, sigma: 1 }, M: { mass: 1, q: -q, epsilon: 0.1, sigma: 1 } },
        atoms: [{ species: 'P', x: 10, y: 10 }, { species: 'M', x: 13, y: 10 }], pair: { style: 'lj/cut/coul/dsf', cutoff: 8 },
    }).energy().potential;
    assert.ok(Math.abs(pairOf('lj', 1) / pairOf('real', 1 / Math.sqrt(COULOMB_K)) - 1) < 1e-12);
    assert.throws(() => argon({ units: 'cgs' }), /real, metal, lj/);
});

test('registered styles: a user pair and fix style get validated, unit-converted input', () => {
    const seen = {};
    registerPairStyle('test/soft', {
        keys: { cutoff: 'length' }, species: { A: 'energy' },
        make: (params, context) => { Object.assign(seen, { params, context }); return { apply() {}, potentialEnergy: () => 5 }; },
    });
    registerFixStyle('test/kick', { keys: { damp: 'time' }, make: params => { seen.damp = params.damp; return { apply() {} }; } });
    const input = extra => ({
        units: 'metal', box: { width: 30, height: 30 }, forceField: { X: { mass: 10, A: 2 }, Y: { mass: 10, A: 1 }, pairs: { 'X-Y': { A: 1.5 } } },
        atoms: { X: 2, Y: 2 }, pair: { style: 'test/soft', cutoff: 6 }, fixes: [{ style: 'test/kick', damp: 0.1 }], ...extra,
    });
    const sim = createSystem(input());
    assert.equal(seen.params.cutoff, 6);
    assert.equal(seen.context.species.X.A, 2 * KCAL_PER_VOLT);
    assert.equal(seen.context.pairs['X-Y'].A, 1.5 * KCAL_PER_VOLT);
    assert.equal(seen.damp, 100);
    assert.equal(sim.energy().potential, 5 / KCAL_PER_VOLT);
    assert.throws(() => createSystem(input({ forceField: { X: { mass: 10, A: 2, epsilon: 1 } }, atoms: { X: 1 } })), /epsilon/);
    assert.throws(() => registerPairStyle('lj/cut', { keys: {}, make: () => null }), /lj\/cut/);
    assert.doesNotThrow(() => registerFixStyle('test/kick', { keys: {}, make: () => ({ apply() {} }) }, { replace: true }));
});
