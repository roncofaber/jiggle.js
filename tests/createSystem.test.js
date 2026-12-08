import test from 'node:test';
import assert from 'node:assert/strict';
import { createSystem, createUnits, UNIT_STYLES, COULOMB_K, KCAL_PER_VOLT, KB, registerPairStyle, registerFixStyle, PairForce } from '../src/index.js';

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

const ARGON = { Ar: { mass: 39.95, epsilon: 0.238, sigma: 3.4 } };
const argonInput = {
    box: { width: 60, height: 60 }, forceField: ARGON, atoms: { Ar: 100 },
    pair: { style: 'lj/cut', cutoff: 8.5 }, velocity: { temperature: 120, seed: 1 }, timestep: 2,
};
const argon = extra => createSystem({ ...argonInput, ...extra });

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
    assert.throws(() => createSystem({ ...base, pair: { style: 'tersoff', cutoff: 8 } }), /lj\/cut\/coul\/dsf/);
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
    assert.equal(createUnits('metal').toInternal('energy/length^2', 1), KCAL_PER_VOLT);
    assert.equal(createUnits('metal').toInternal('energy*length^6', 2), 2 * KCAL_PER_VOLT);
    assert.ok(Math.abs(createUnits('lj').toInternal('length/time', 1) - createUnits('lj').toInternal('velocity', 1)) < 1e-15);
    assert.throws(() => createUnits('real').toInternal('energy*volume', 1), /volume/);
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

test('createSystem errors name where the bad value is, and dimension powers apply', () => {
    const tau = UNIT_STYLES.lj.time, lj = createUnits('lj');
    assert.ok(Math.abs(lj.toInternal('length/time^2', 1) * tau * tau - 1) < 1e-12);
    assert.ok(Math.abs(lj.toInternal('mass*length^2*time^-2', 3) * tau * tau / 3 - 1) < 1e-12);
    const base = { box: { width: 30, height: 30 }, atoms: { X: 2 } };
    assert.throws(() => createSystem({ ...base, forceField: { X: { mass: 1, A: 5 } }, pair: { style: 'yukawa', cutoff: 5 } }), /createSystem: pair kappa/);
    assert.throws(() => createSystem({ ...base, forceField: { X: { mass: 1, A: 5, C: 1 } }, pair: { style: 'buck', cutoff: 5 } }), /'X-X' rho/);
    assert.throws(() => createSystem({ ...base, forceField: { X: { mass: 1 } }, pair: 'lj/cut' }), /pair must be/);
    assert.throws(() => createSystem({ ...base, forceField: { X: { mass: 1 } }, pair: null, bond: 'harmonic' }), /bond must be/);
});

test('a pair style reads per-atom properties by index, through createSystem', () => {
    class SpinSoft extends PairForce {
        constructor({ cutoff, ...o }) { super({ ...o, indexed: true, mix: (a, b) => ({ A: Math.sqrt(a.A * b.A) }), cutoff: () => cutoff, entry: raw => ({ A: raw.A, k: Math.PI / cutoff }) }); }
        apply(store, sim) { this._s = store.properties.spin; super.apply(store, sim); }
        potentialEnergy(store, sim) { this._s = store.properties.spin; return super.potentialEnergy(store, sim); }
        energy(p, r2, i, j) { return -p.A * this._s[i] * this._s[j] * (1 + Math.cos(p.k * Math.sqrt(r2))); }
        force(p, r2, i, j) { const r = Math.sqrt(r2); return -p.A * this._s[i] * this._s[j] * p.k * Math.sin(p.k * r) / r; }
    }
    registerPairStyle('test/spin', {
        keys: { cutoff: 'length' }, species: { A: 'energy' },
        make: ({ cutoff }, { species, pairs, neighbor }) => new SpinSoft({ species, overrides: pairs, cutoff, skin: neighbor.skin ?? 0 }),
    }, { replace: true });
    const e = (r, s) => -s * (1 + Math.cos(Math.PI * r / 3));
    for (const skin of [0, 0.5]) {
        const sim = createSystem({
            units: 'lj', box: { width: 20, height: 20 }, properties: { spin: { type: 'int', value: 1 } },
            forceField: { A: { mass: 1, A: 1 } }, pair: { style: 'test/spin', cutoff: 3 }, neighbor: { skin },
            atoms: [{ species: 'A', x: 5, y: 5 }, { species: 'A', x: 6.5, y: 5, spin: -1 }, { species: 'A', x: 5, y: 6.2 }],
        });
        assert.ok(Math.abs(sim.energy().potential - (e(1.5, -1) + e(1.2, 1) + e(Math.hypot(1.5, 1.2), -1))) < 1e-12);
        const { store } = sim, force = sim.forces[0], h = 1e-5, x0 = store.x[1];
        store.resetForces();
        force.apply(store, sim);
        const u = dx => { store.x[1] = x0 + dx; return force.potentialEnergy(store, sim); };
        const fd = -(u(h) - u(-h)) / (2 * h);
        assert.ok(Math.abs(store.fx[1] - fd) < 1e-6 * Math.abs(fd), `skin ${skin}: ${store.fx[1]} vs ${fd}`);
    }
});

test('createSystem: thermostat styles act on a named group every n steps', () => {
    const input = fix => ({ ...argonInput, groups: { left: [0, 1, 2, 3] }, fixes: [{ style: 'temp/csvr/regional', temperature: 300, damp: 100, region: 15, ...fix }] });
    const [t] = createSystem(input({ group: 'left', every: 5 })).thermostats;
    assert.deepEqual([t.constructor.name, t.group, t.every, t.region], ['RegionalCSVRThermostat', 'left', 5, 15]);
    assert.throws(() => createSystem(input({ group: 'right' })), /unknown group 'right'/);
});

test('shake constrains the named bond types', () => {
    const input = constraints => ({
        box: { width: 40, height: 40 }, timestep: 1, seed: 3, velocity: { temperature: 300 },
        forceField: { O: { mass: 16, epsilon: 0.1, sigma: 3 }, bonds: { OO: { K: 100, r0: 1.5 }, soft: { K: 1, r0: 4 } } },
        atoms: [{ species: 'O', x: 10, y: 10 }, { species: 'O', x: 11.5, y: 10 }, { species: 'O', x: 25, y: 20 }, { species: 'O', x: 29, y: 20 }],
        pair: { style: 'lj/cut', cutoff: 8 }, bond: { style: 'harmonic' }, bonds: [['OO', 0, 1], ['soft', 2, 3]], constraints,
    });
    const sim = createSystem(input([{ style: 'shake', bonds: ['OO'] }]));
    const bondForce = sim.forces.find(f => f.constructor.name === 'HarmonicBondForce'), x1 = sim.store.x[1];
    sim.store.x[1] += 0.5;
    assert.equal(bondForce.potentialEnergy(sim.store, sim), 0);
    sim.store.x[1] = x1;
    sim.store.x[3] += 0.5;
    assert.ok(bondForce.potentialEnergy(sim.store, sim) > 0, 'the soft bond stays in the bond force');
    sim.store.x[3] -= 0.5;
    assert.equal(sim.degreesOfFreedom(), 8 - 1 - 2);
    for (let k = 0; k < 500; k++) sim.step();
    const { x, y } = sim.store;
    assert.ok(Math.abs(Math.hypot(x[1] - x[0], y[1] - y[0]) / 1.5 - 1) < 1e-8);
    assert.throws(() => createSystem(input([{ style: 'shake', bonds: ['OH'] }])), /bond type 'OH'/);
    assert.throws(() => createSystem(input([{ style: 'rattle', bonds: ['OO'] }])), /shake/);
});

test('shake constraints that share atoms hold every length together, in steps and in an energy commit', () => {
    const sim = createSystem({
        box: { width: 30, height: 30 }, timestep: 1, seed: 4, velocity: { temperature: 300 }, integrator: 'verlet',
        forceField: { O: { mass: 16, epsilon: 0.15, sigma: 3.1 }, H: { mass: 1, epsilon: 0, sigma: 1 }, bonds: { OH: { K: 450, r0: 1 }, HH: { K: 10, r0: 1.633 } } },
        atoms: [[10, 10, 'O'], [10.8, 10.6, 'H'], [9.2, 10.6, 'H'], [20, 20, 'O'], [20.8, 20.6, 'H'], [19.2, 20.6, 'H']].map(([x, y, species]) => ({ species, x, y })),
        pair: { style: 'lj/cut', cutoff: 9 }, bond: { style: 'harmonic' }, bonds: [['OH', 0, 1], ['OH', 0, 2], ['HH', 1, 2]],
        constraints: [{ style: 'shake', bonds: ['OH'] }, { style: 'shake', bonds: ['HH'] }],
    });
    const { x, y } = sim.store;
    const held = o => [[o, o + 1, 1], [o, o + 2, 1], [o + 1, o + 2, 1.633]].forEach(([i, j, d]) => assert.ok(Math.abs(Math.hypot(x[i] - x[j], y[i] - y[j]) / d - 1) < 1e-9, `${i}-${j}`));
    for (let k = 0; k < 20; k++) sim.step();
    held(0);
    sim.topology.edit(tx => { tx.addBond('OH', 3, 4); tx.addBond('OH', 3, 5); tx.addBond('HH', 4, 5); }, { energy: true });
    held(3);
});

test('a species may leave out pair coefficients its explicit pairs cover', () => {
    const sim = createSystem({
        box: { width: 30, height: 30 }, atoms: [{ species: 'O', x: 5, y: 5 }, { species: 'L', x: 8, y: 5 }, { species: 'L', x: 5, y: 7.5 }], pair: { style: 'buck', cutoff: 8 },
        forceField: { O: { mass: 16, A: 1000, rho: 0.3, C: 10 }, L: { mass: 7, A: 100, rho: 0.2 }, pairs: { 'L-L': { A: 100, rho: 0.2, C: 0 }, 'O-L': { A: 500, rho: 0.25, C: 0 } } },
    });
    const U = (A, rho, r) => A * Math.exp(-r / rho) - A * Math.exp(-8 / rho);
    const want = U(500, 0.25, 3) + U(500, 0.25, 2.5) + U(100, 0.2, Math.hypot(3, 2.5));
    assert.ok(Math.abs(sim.energy().potential - want) <= 1e-12 * want, `${sim.energy().potential} vs ${want}`);
});

test('removing a shaken bond frees one degree of freedom', () => {
    const sim = createSystem({
        box: { width: 30, height: 30 }, timestep: 0.5, seed: 4, velocity: { temperature: 300 },
        forceField: { O: { mass: 16, q: -0.8, epsilon: 0.15, sigma: 3.1 }, H: { mass: 1, q: 0.4, epsilon: 0, sigma: 1 }, bonds: { OH: { K: 450, r0: 1 } }, angles: { HOH: { K: 55, theta0: 109.5 } } },
        atoms: [[10, 10, 'O'], [10.8, 10.6, 'H'], [9.2, 10.6, 'H'], [20, 20, 'O'], [20.8, 20.6, 'H'], [19.2, 20.6, 'H']].map(([x, y, species]) => ({ species, x, y })),
        pair: { style: 'lj/cut/coul/dsf', cutoff: 9 }, bond: { style: 'harmonic' }, angle: { style: 'harmonic' },
        bonds: [['OH', 0, 1], ['OH', 0, 2], ['OH', 3, 4], ['OH', 3, 5]], angles: [['HOH', 1, 0, 2], ['HOH', 4, 3, 5]],
        constraints: [{ style: 'shake', bonds: ['OH'] }],
    });
    const dof = sim.degreesOfFreedom();
    sim.topology.removeBond(0, 1);
    assert.equal(sim.degreesOfFreedom(), dof + 1);
    sim.step();
    const { x, y } = sim.store;
    assert.ok(Math.abs(Math.hypot(x[2] - x[0], y[2] - y[0]) - 1) < 1e-8);
});

test('rigid molecules come from templates and skip their own pairs', () => {
    const input = (molecules, extra) => ({
        box: { width: 40, height: 40 }, timestep: 1, seed: 2,
        forceField: { O: { mass: 16, epsilon: 0.15, sigma: 3.1 }, H: { mass: 1, epsilon: 0.05, sigma: 2 } },
        atoms: [], pair: { style: 'lj/cut', cutoff: 9 },
        rigid: { templates: { water: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: 0.8, dy: 0.6 }, { species: 'H', dx: -0.8, dy: 0.6 }] }, molecules },
        ...extra,
    });
    const one = createSystem(input([{ template: 'water', x: 10, y: 10 }]));
    assert.equal(one.store.count, 3);
    assert.ok(Math.abs(one.query.distance(0, 1) - 1) < 1e-12, `O-H ${one.query.distance(0, 1)} Å before any step`);
    assert.equal(one.energy().potential, 0);
    const two = createSystem(input([{ template: 'water', x: 10, y: 10 }, { template: 'water', x: 14, y: 10, theta: 1 }], { velocity: { temperature: 300 } }));
    assert.notEqual(two.energy().potential, 0);
    assert.ok(Math.abs(two.temperature() - 300) < 1e-9, `temperature ${two.temperature()} K`);
    const [set] = two.sets.filter(s => s.constructor.name === 'RigidBodySet');
    assert.equal(set.count, 2);
    assert.ok(Math.abs(set.template.reduce((m, t) => m + t.mass * t.dy, 0)) < 1e-12, 'offsets measured from the centre of mass');
    assert.throws(() => createSystem(input([{ template: 'ice', x: 1, y: 1 }])), /template 'ice'/);
});

test('freeze fixes a group: it stays put and leaves the degrees of freedom', () => {
    const sim = createSystem({
        box: { width: 40, height: 40 }, forceField: ARGON, atoms: { Ar: 16 }, pair: { style: 'lj/cut', cutoff: 8.5 },
        groups: { wall: [0, 1, 2, 3] }, fixes: [{ style: 'freeze', group: 'wall' }], velocity: { temperature: 300 }, seed: 3,
    });
    const x0 = Array.from(sim.store.x.subarray(0, 4));
    for (let k = 0; k < 200; k++) sim.step();
    assert.deepEqual(Array.from(sim.store.x.subarray(0, 4)), x0);
    assert.equal(sim.degreesOfFreedom(), 2 * 12);
});

test('recenter holds a group centre', () => {
    const sim = createSystem({
        box: { width: 40, height: 40 }, boundary: 'f p', forceField: ARGON, atoms: { Ar: 16 }, pair: { style: 'lj/cut', cutoff: 8.5 },
        groups: { g: [0, 1, 2, 3] }, constraints: [{ style: 'recenter', group: 'g' }], velocity: { temperature: 300 }, seed: 3,
    });
    const cx = () => [0, 1, 2, 3].reduce((s, i) => s + sim.store.x[i], 0) / 4;
    sim.step();
    const c0 = cx();
    for (let k = 0; k < 500; k++) sim.step();
    assert.ok(Math.abs(cx() - c0) < 1e-6, `centre moved ${cx() - c0} Å`);
});

test('atoms carry their own image flags and charge', () => {
    const ff = { Na: { mass: 23, q: 1, epsilon: 0.1, sigma: 2.5 } };
    const sim = createSystem({
        box: { width: 30, height: 30 }, forceField: ff, pair: { style: 'lj/cut/coul/dsf', cutoff: 8 },
        atoms: [{ species: 'Na', x: 5, y: 5, ix: 1, iy: -2, q: 0.5 }, { species: 'Na', x: 20, y: 20 }],
    });
    assert.deepEqual([sim.store.imageX[0], sim.store.imageY[0], sim.store.charge[0], sim.store.charge[1]], [1, -2, 0.5, 1]);
    assert.throws(() => createSystem({
        box: { width: 30, height: 30 }, forceField: ff, pair: { style: 'lj/cut/coul/dsf', cutoff: 8 }, atoms: [{ species: 'Na', x: 5, y: 5, ix: 0.5 }],
    }), /ix/);
});

test('limit caps atom speed and body spin', () => {
    const sim = createSystem({
        box: { width: 40, height: 40 }, forceField: { O: { mass: 16, epsilon: 0.15, sigma: 3.1 }, H: { mass: 1, epsilon: 0.05, sigma: 2 } },
        atoms: [], pair: { style: 'lj/cut', cutoff: 9 }, limit: { speed: 0.1, omega: 0.05 },
        rigid: { templates: { water: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: 0.8, dy: 0.6 }, { species: 'H', dx: -0.8, dy: 0.6 }] }, molecules: [{ template: 'water', x: 10, y: 10 }] },
    });
    assert.equal(sim.maxSpeed, 0.1);
    sim.refresh();
    const [set] = sim.sets.filter(s => s.constructor.name === 'RigidBodySet');
    assert.equal(set.maxOmega, 0.05);
});

test('lj/sf/coul/dsf in lj units keeps the well', () => {
    const sim = createSystem({
        units: 'lj', box: { width: 20, height: 20 }, forceField: { A: { mass: 1, epsilon: 1, sigma: 1 } },
        atoms: [{ species: 'A', x: 5, y: 5 }, { species: 'A', x: 6.12, y: 5 }], pair: { style: 'lj/sf/coul/dsf', cutoff: 2.5 },
    });
    sim.computeForces();
    assert.ok(sim.store.fx[0] < -0.1, `force ${sim.store.fx[0]} at 1.12 sigma should push the pair apart`);
});

test('lj/sf/coul/dsf refuses what it cannot do', () => {
    const base = { box: { width: 40, height: 40 }, forceField: { O: { mass: 16, epsilon: 0.1, sigma: 3 } }, pair: { style: 'lj/sf/coul/dsf', cutoff: 8 } };
    assert.throws(() => createSystem({ ...base, boundary: 'f f', atoms: { O: 4 } }), /periodic in y; use 'lj\/cut\/coul\/dsf'/);
    assert.throws(() => createSystem({
        ...base, forceField: { ...base.forceField, bonds: { OO: { K: 100, r0: 1.5 } } }, bond: { style: 'harmonic' },
        atoms: [{ species: 'O', x: 10, y: 10 }, { species: 'O', x: 11.5, y: 10 }], bonds: [['OO', 0, 1]], special: { lj: [0, 0, 0.5] },
    }), /special weights must be 0 or 1; use 'lj\/cut\/coul\/dsf'/);
});

const SALT = (extra = {}) => ({
    box: { width: 40, height: 40 }, seed: 4, forceField: { Na: { mass: 23, q: 1, epsilon: 0.1, sigma: 2.4 }, Cl: { mass: 35.5, q: -1, epsilon: 0.1, sigma: 4 } },
    atoms: { Na: 10, Cl: 10 }, pair: { style: 'lj/sf/coul/long', cutoff: 8 }, ...extra,
});

test('kspace pppm matches ewald on the same input', () => {
    const ewald = createSystem(SALT({ kspace: { style: 'ewald' } }));
    const pppm = createSystem(SALT({ kspace: { style: 'pppm' } }));
    const u = ewald.energy().potential;
    assert.ok(Math.abs(pppm.energy().potential - u) < 1e-4 * Math.abs(u), `pppm ${pppm.energy().potential}, ewald ${u}`);
    assert.ok(ewald.forces.some(f => f.constructor.name === 'EwaldForce') && pppm.forces.some(f => f.constructor.name === 'PPPMForce'));
});

test('dielectric divides every Coulomb term, real space and kspace', () => {
    const ions = { Na: { mass: 23, q: 1, epsilon: 0, sigma: 2.4 }, Cl: { mass: 35.5, q: -1, epsilon: 0, sigma: 4 } };
    const u = dielectric => createSystem(SALT({ forceField: ions, kspace: { style: 'ewald' }, ...(dielectric && { dielectric }) })).energy().potential;
    assert.ok(Math.abs(u(4) - u() / 4) < 1e-9 * Math.abs(u()), `${u(4)} against ${u() / 4}`);
    assert.throws(() => createSystem(SALT({ kspace: { style: 'ewald' }, dielectric: 0 })), /dielectric/);
});

test('kspace needs a periodic box and a coul/long pair style', () => {
    assert.throws(() => createSystem(SALT({ boundary: 'f p', kspace: { style: 'ewald' } })), /'p p'/);
    assert.throws(() => createSystem(SALT({ kspace: { style: 'ewald' }, pair: { style: 'lj/sf/coul/dsf', cutoff: 8 } })), /coul\/long/);
    assert.throws(() => createSystem(SALT()), /kspace/);
});

test('efield pushes charges and reports its energy', () => {
    const sim = createSystem({
        box: { width: 40, height: 40 }, forceField: { Na: { mass: 23, q: 1, epsilon: 0.1, sigma: 2.4 } },
        atoms: [{ species: 'Na', x: 20, y: 20 }], pair: { style: 'lj/sf/coul/dsf', cutoff: 8 }, fixes: [{ style: 'efield', field: 0.01 }],
    });
    for (let k = 0; k < 200; k++) sim.step();
    assert.ok(sim.store.vx[0] > 0);
    const { x, imageX } = sim.store;
    assert.ok(Math.abs(sim.energy().potential - -0.01 * (x[0] + imageX[0] * 40)) < 1e-9);
});

// Two 2-layer gold electrodes (left x = 2, 5; right x = 35, 38) and a Na+ 3 Å from the left surface, in a slab.
const CELL = (fixes = []) => {
    const atoms = [], left = [], right = [];
    for (const [x, side] of [[2, left], [5, left], [35, right], [38, right]]) {
        for (let r = 0; r < 8; r++) { side.push(atoms.length); atoms.push({ species: 'Au', x, y: 3 * r + (x === 5 || x === 35 ? 1.5 : 0) }); }
    }
    atoms.push({ species: 'Na', x: 8, y: 13.5 }, { species: 'Cl', x: 25, y: 6 }, { species: 'Na', x: 20, y: 18 }, { species: 'Cl', x: 14, y: 2 });
    return {
        box: { width: 40, height: 24 }, boundary: 'f p', seed: 1,
        forceField: { Au: { mass: 197, epsilon: 0.5, sigma: 2.6 }, Na: { mass: 23, q: 1, epsilon: 0.1, sigma: 2.4 }, Cl: { mass: 35.5, q: -1, epsilon: 0.1, sigma: 4 } },
        atoms, groups: { left, right }, pair: { style: 'lj/sf/coul/dsf', cutoff: 6 }, fixes,
    };
};
const CONP = { style: 'electrode/conp', left: 'left', right: 'right', potential: 2, planeLeft: 0, planeRight: 0 };

test('electrode/conp from an input matches the electrode solver built by hand', async () => {
    const { ConstantPotential } = await import('../src/index.js');
    const sim = createSystem(CELL([CONP]));
    assert.equal(sim.forces[0].constructor.name, 'ConstantPotential');
    sim.computeForces();
    const hand = createSystem(CELL());
    const kernel = hand.forces.find(f => f.constructor.name === 'PackedPairForce').k;
    const cpm = new ConstantPotential({ coulomb: kernel, left: hand.groups.get('left').indices, right: hand.groups.get('right').indices, potential: 2, planeLeft: 0, planeRight: 0 });
    cpm.update(hand.store, hand);
    let total = 0;
    for (let i = 0; i < 32; i++) {
        assert.ok(Math.abs(sim.store.charge[i] - hand.store.charge[i]) < 1e-10, `gold ${i}`);
        total += sim.store.charge[i];
    }
    assert.ok(Math.abs(total) < 1e-10);
    assert.ok(sim.store.charge.subarray(0, 32).some(q => q !== 0));
});

test('gold neutral at build feels Coulomb forces once charged', () => {
    const sim = createSystem(CELL([{ ...CONP, potential: 0 }]));
    const { store } = sim, pairs = sim.forces.find(f => f.constructor.name === 'PackedPairForce'), ion = 32, gold = 12;
    const ionForce = () => { store.resetForces(); pairs.apply(store, sim); return store.fx[ion]; };
    store.charge.fill(0, 0, 32);
    pairs.invalidate();
    const neutral = ionForce();
    store.charge[gold] = -0.3;
    const listed = ionForce();
    pairs.invalidate();
    const rebuilt = ionForce();
    assert.ok(Math.abs(rebuilt - neutral) > 1, 'the charged gold atom pulls the ion');
    assert.ok(Math.abs(listed - rebuilt) < 1e-9 * Math.abs(rebuilt), `listed ${listed}, rebuilt ${rebuilt}`);
});

test('freeze refuses rigid-body members and per-atom charges need a Coulomb style', () => {
    const base = { box: { width: 40, height: 40 }, forceField: { O: { mass: 16, q: -0.8, epsilon: 0.1, sigma: 3 }, H: { mass: 1, q: 0.4 } }, pair: { style: 'lj/sf/coul/dsf', cutoff: 8 } };
    const water = { templates: { w: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: 0.6, dy: 0.8 }, { species: 'H', dx: 0.6, dy: -0.8 }] }, molecules: [{ template: 'w', x: 10, y: 10 }, { template: 'w', x: 14, y: 10 }] };
    assert.throws(() => createSystem({ ...base, atoms: [], rigid: water, groups: { w: [0, 3] }, fixes: [{ style: 'freeze', group: 'w' }] }), /rigid/);
    assert.throws(() => createSystem({
        box: { width: 40, height: 40 }, forceField: { A: { mass: 1, epsilon: 0.1, sigma: 3 } },
        atoms: [{ species: 'A', x: 10, y: 10, q: 1 }, { species: 'A', x: 20, y: 10, q: -1 }], pair: { style: 'lj/cut', cutoff: 8 },
    }), /Coulomb/);
});

test('lj/sf/coul/dsf follows atoms added, removed and recharged after the build', () => {
    const forceField = {
        Na: { mass: 23, q: 1, epsilon: 0.1, sigma: 2.4 }, Cl: { mass: 35.5, q: -1, epsilon: 0.1, sigma: 4 }, P: { mass: 1 },
    };
    const atoms = [];
    for (let k = 0; k < 18; k++) atoms.push({ species: k % 2 ? 'Cl' : 'Na', x: 3 + 5 * (k % 6) + (k % 4) * 0.3, y: 4 + 9 * Math.floor(k / 6) + (k % 5) * 0.4 });
    atoms.push({ species: 'P', x: 14.5, y: 7.8 }, { species: 'P', x: 24.2, y: 18.1 });
    const base = { box: { width: 32, height: 30 }, forceField, pair: { style: 'lj/sf/coul/dsf', cutoff: 8 } };
    const sim = createSystem({ ...base, atoms });
    sim.computeForces();
    sim.addParticle({ x: 10.6, y: 26.8, species: 'Na', mass: 23, charge: 1 });
    sim.removeParticle(3);
    assert.equal(sim.forces.find(f => f.constructor.name === 'PackedPairForce').alwaysCharged[3], 0, 'the moved atom keeps its own flags, not the removed one\'s');
    const { store } = sim, ps = [];
    for (let i = 0; i < store.count; i++) if (store.species[i] === 'P') ps.push(i);
    sim.topology.setCharge(ps[0], 0.4);
    sim.topology.setSpecies(ps[1], 'Cl');
    const final = Array.from({ length: store.count }, (_, i) => ({ species: store.species[i], x: store.x[i], y: store.y[i], q: store.charge[i] }));
    const fresh = createSystem({ ...base, atoms: final });
    const near = (a, b, what) => assert.ok(Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(b)), `${what}: ${a} vs ${b}`);
    near(sim.energy().potential, fresh.energy().potential, 'potential');
    sim.computeForces(); fresh.computeForces();
    for (let i = 0; i < store.count; i++) { near(store.fx[i], fresh.store.fx[i], `fx[${i}]`); near(store.fy[i], fresh.store.fy[i], `fy[${i}]`); }
});

test('electrode/conp with kspace needs the efield fix, or the electrodes would also face each other across x', () => {
    const periodic = fixes => ({ ...CELL(fixes), boundary: 'p p', pair: { style: 'lj/sf/coul/long', cutoff: 6 }, kspace: { style: 'ewald' } });
    assert.throws(() => createSystem(periodic([CONP])), /efield/);
    assert.ok(createSystem(periodic([CONP, { style: 'efield', field: 0.05 }])));
});
