import test from 'node:test';
import assert from 'node:assert/strict';
import { createElectrodeSlab, KB, FORCE_CONV, KCAL_PER_VOLT } from '../src/index.js';
import { ELECTRODE_FF } from '../src/scenes/forcefields.js';

const BOX = { width: 90, height: 48 };
const stepsFor = ps => Math.round(ps * 1000 / 0.75);

// Fixed random input keeps finite-time physics thresholds reproducible.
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

function run(scene, ps, sampleEvery = 0) {
    const steps = stepsFor(ps);
    for (let k = 0; k < steps; k++) {
        scene.sim.step();
        if (sampleEvery && k % sampleEvery === 0) scene.sample();
    }
}

function positionsFinite(store) {
    for (let i = 0; i < store.count; i++) {
        if (!Number.isFinite(store.x[i]) || !Number.isFinite(store.y[i])) return false;
    }
    return true;
}

function assertFinite(store) {
    assert.ok(positionsFinite(store), 'non-finite particle position');
}

function fluidTemperature(store) {
    let ke = 0, n = 0;
    for (let i = 0; i < store.count; i++) {
        if (store.species[i] === 'Au' || store.fixed[i]) continue;
        ke += 0.5 * store.mass[i] * (store.vx[i] ** 2 + store.vy[i] ** 2);
        n++;
    }
    return ke / (n * KB * FORCE_CONV);
}

let neutralExperiment;
function neutralAnchored() {
    if (neutralExperiment) return neutralExperiment;
    const scene = createElectrodeSlab({ ...BOX, charge: 0 });
    scene.relax();
    const mobile = [...scene.electrodes.left, ...scene.electrodes.right].filter(i => !scene.store.fixed[i]);
    const initial = mobile.map(i => [scene.store.x[i], scene.store.y[i]]);
    let finiteAt10 = false, temperatureSum = 0, temperatureSamples = 0;
    for (let k = 0; k < stepsFor(20); k++) {
        scene.sim.step();
        if (k === stepsFor(10) - 1) finiteAt10 = positionsFinite(scene.store);
        if (k >= stepsFor(10) && k % 50 === 0) { temperatureSum += fluidTemperature(scene.store); temperatureSamples++; }
    }
    neutralExperiment = { scene, mobile, initial, finiteAt10, temperature: temperatureSum / temperatureSamples };
    return neutralExperiment;
}

let screeningExperiment;
function positiveScreening() {
    if (screeningExperiment) return screeningExperiment;
    randomState = 1;
    const scene = createElectrodeSlab({
        width: 60, height: 48, charge: 0.5, gamma: 0.001,
        electrodeMode: 'anchored', pairsPerWater: 1 / 6,
    });
    scene.relax();
    let finiteAt10 = false;
    let leftCharge = 0, rightCharge = 0, naCount = 0, clCount = 0, samples = 0;
    for (let k = 0; k < stepsFor(60); k++) {
        scene.sim.step();
        if (k === stepsFor(10) - 1) finiteAt10 = positionsFinite(scene.store);
        if (k < stepsFor(10) || k % 20 !== 0) continue;
        for (let i = 0; i < scene.store.count; i++) {
            const species = scene.store.species[i];
            if (species !== 'Na' && species !== 'Cl') continue;
            if (scene.store.x[i] - scene.surfXL < 10) leftCharge += scene.store.charge[i];
            if (scene.surfXR - scene.store.x[i] < 10) rightCharge += scene.store.charge[i];
            if (scene.store.x[i] - scene.surfXL < 5) {
                if (species === 'Na') naCount++;
                else clCount++;
            }
        }
        samples++;
    }
    const qL = scene.electrodes.left.reduce((sum, i) => sum + scene.store.charge[i], 0);
    screeningExperiment = { scene, finiteAt10, leftCharge, rightCharge, naCount, clCount, samples, qL };
    return screeningExperiment;
}

test('scene rejects impossible fluid geometry', () => {
    assert.throws(() => createElectrodeSlab({ width: 10, height: 30 }), RangeError);
});

test('scene rejects zero lattice spacing', () => {
    assert.throws(
        () => createElectrodeSlab({ width: 120, height: 45, latticeA: 0 }),
        RangeError,
    );
});

test('scene rejects a non-positive Lennard-Jones cutoff', () => {
    assert.throws(() => createElectrodeSlab({ ...BOX, ljCutoff: 0 }), RangeError);
    assert.throws(() => createElectrodeSlab({ ...BOX, ljSkin: -1 }), RangeError);
});

test('scene is electroneutral', () => {
    const scene = createElectrodeSlab({ ...BOX, charge: 0.5 });
    let charge = 0;
    for (let i = 0; i < scene.store.count; i++) charge += scene.store.charge[i];
    assert.ok(Math.abs(charge) < 1e-4, `net charge ${charge}`);

    scene.setCharge(-0.3);
    charge = 0;
    for (let i = 0; i < scene.store.count; i++) charge += scene.store.charge[i];
    assert.ok(Math.abs(charge) < 1e-4, `net charge ${charge}`);
});

test('zero ion concentration adds no ions', () => {
    const scene = createElectrodeSlab({ ...BOX, pairsPerWater: 0 });
    let waters = 0;
    for (let i = 0; i < scene.store.count; i++) {
        assert.ok(scene.store.species[i] !== 'Na' && scene.store.species[i] !== 'Cl');
        if (scene.store.species[i] === 'W') waters++;
    }
    assert.ok(waters > 0);
});

test('relax restores parameters after a failed step', () => {
    const scene = createElectrodeSlab({ ...BOX, dt: 0.9, gamma: 0.03 });
    scene.sim.hooks.postForce.push(() => { throw new Error('stop'); });
    assert.throws(() => scene.relax(1), /stop/);
    assert.deepEqual(
        [scene.sim.dt, scene.thermostat.gamma, scene.sim.maxSpeed],
        [0.9, 0.03, 0.25],
    );
});

test('stable at 300 K', () => {
    const { scene, temperature } = neutralAnchored();
    assertFinite(scene.store);
    assert.ok(temperature > 275 && temperature < 325, `fluid temperature ${temperature} K`);
});

test('positive electrode is screened by anions', () => {
    const { leftCharge, rightCharge, naCount, clCount, samples, qL } = positiveScreening();
    assert.ok(leftCharge / samples / qL < -0.1, `left ion charge / electrode charge ${leftCharge / samples / qL}`);
    assert.ok(rightCharge / samples / qL > 0.1, `right ion charge / electrode charge ${rightCharge / samples / qL}`);
    assert.ok(naCount < clCount, `near-surface counts Na ${naCount}, Cl ${clCount}`);
});

test('anchored gold vibrates like a solid', () => {
    const { scene, mobile, initial } = neutralAnchored();
    assertFinite(scene.store);
    let sum = 0;
    mobile.forEach((i, k) => {
        const dy = scene.sim.boundary.minImage(0, scene.store.y[i] - initial[k][1], scene.sim)[1];
        sum += (scene.store.x[i] - initial[k][0]) ** 2 + dy ** 2;
    });
    const rms = Math.sqrt(sum / mobile.length);
    assert.ok(rms > 0.03 && rms < 0.3, `mobile Au RMS displacement ${rms} Å`);
});

test("recenter holds each electrode's COM", () => {
    const scene = createElectrodeSlab({ ...BOX, charge: 0, electrodeMode: 'recenter' });
    const recenters = scene.sim.constraints.filter(c => c.indices === scene.electrodes.left || c.indices === scene.electrodes.right);
    assert.equal(recenters.length, 2);
    scene.relax();
    run(scene, 20);
    assertFinite(scene.store);
    for (const recenter of recenters) {
        const offset = recenter.offset(scene.store, scene.sim);
        assert.ok(offset < 1e-5, `COM offset ${offset} Å`);
    }
});

test('extreme charges stay finite', () => {
    const positive = positiveScreening();
    assert.ok(positive.finiteAt10, 'non-finite position at q = +0.5');
    assert.equal(positive.scene.sim.boundary.resets, 0);
    const neutral = neutralAnchored();
    assert.ok(neutral.finiteAt10, 'non-finite position at q = 0');
    assert.equal(neutral.scene.sim.boundary.resets, 0);
    const scene = createElectrodeSlab({ ...BOX, charge: -0.5 });
    scene.relax();
    run(scene, 10);
    assertFinite(scene.store);
    assert.equal(scene.sim.boundary.resets, 0);
});

function potentialScene(extra = {}) {
    const scene = createElectrodeSlab({
        ...BOX, chargeMode: 'potential', potential: 15, cpmEvery: 1, pairsPerWater: 1 / 6, ...extra,
    });
    scene.relax(200);
    scene.cpm.tolerance = 1e-12;
    scene.cpm.update(scene.store, scene.sim);
    return scene;
}

const naNearestGold = scene => {
    const { store } = scene;
    let best = -1;
    for (let i = 0; i < store.count; i++) {
        if (store.species[i] === 'Na' && (best < 0 || store.x[i] < store.x[best])) best = i;
    }
    return best;
};

function assertEquipotential(scene) {
    const { store, sim, coulomb, cpm } = scene;
    const gold = Array.from(cpm.active.slice(0, cpm.nActive));
    const charged = new Set(gold);
    const left = new Set(scene.electrodes.left);
    for (const i of [...scene.electrodes.left, ...scene.electrodes.right]) {
        if (!charged.has(i)) assert.equal(store.charge[i], 0);
    }
    let qL = 0, qR = 0;
    for (const i of gold) (left.has(i) ? (qL += store.charge[i]) : (qR += store.charge[i]));
    assert.ok(Math.abs(qL + qR) < 1e-5, `net electrode charge ${qL + qR}`);
    assert.ok(qL > 0 && qR < 0, `left ${qL}, right ${qR}`);

    const shifts = gold.map(i => {
        let v = cpm.diag * store.charge[i];
        for (let j = 0; j < store.count; j++) {
            if (j === i || store.charge[j] === 0) continue;
            const dx = store.x[i] - store.x[j];
            const dy = sim.boundary.minImage(0, store.y[i] - store.y[j], sim)[1];
            v += store.charge[j] * coulomb.energyR2(dx * dx + dy * dy);
        }
        const p = coulomb.probe;
        if (p) {
            const dx = store.x[i] - p.x;
            const dy = sim.boundary.minImage(0, store.y[i] - p.y, sim)[1];
            v += p.q * coulomb.energyR2(dx * dx + dy * dy);
        }
        return v - (left.has(i) ? 1 : -1) * cpm.potential / 2;
    });
    const spread = Math.max(...shifts) - Math.min(...shifts);
    assert.ok(spread < 1e-6, `potential spread ${spread} kcal/(mol e)`);
}

test('constant potential makes each electrode an equipotential and neutral', () => {
    const scene = potentialScene();
    assertEquipotential(scene);
    scene.setProbe({ x: scene.surfXL + 4, y: 18, q: 3, sigma: 8 });
    scene.cpm.update(scene.store, scene.sim);
    assertEquipotential(scene);
});

test('constant-potential sites follow the gold atoms across the surface plane', () => {
    const scene = potentialScene();
    const { store, cpm, sim } = scene;
    const L = scene.electrodes.left, nRows = L.length / 3;
    const middle = L[nRows], surface = L[2 * nRows], back = L[0];
    const active = () => new Set(cpm.active.slice(0, cpm.nActive));
    assert.deepEqual([...active()].filter(i => L.includes(i)).sort((a, b) => a - b), L.slice(2 * nRows));
    const changes = cpm.siteChanges;
    store.x[middle] = store.x[surface] + 0.1;
    store.x[surface] = store.x[back];
    cpm.update(store, sim);
    assert.ok(active().has(middle) && !active().has(surface));
    assert.equal(cpm.siteChanges, changes + 1);
    assert.equal(store.charge[surface], 0);
    assert.equal(store.charge[back], 0);
    assert.ok(Math.abs(store.charge[middle]) > 0.01);
    assertEquipotential(scene);
});

test('a failed solve still zeroes gold that left the charged set', () => {
    const scene = potentialScene({ cpmSites: 'all' });
    const { store } = scene;
    store.charge[naNearestGold(scene)] = NaN;
    scene.setCpmSites('surface');
    assert.equal(scene.cpm.failures, 1);
    assert.equal(store.charge[scene.electrodes.left[0]], 0);
});

test('cpmSites all charges every gold atom and neutrality holds', () => {
    assert.throws(() => createElectrodeSlab({ ...BOX, chargeMode: 'potential', cpmSites: 'some' }), RangeError);
    const scene = potentialScene({ cpmSites: 'all' });
    const gold = [...scene.electrodes.left, ...scene.electrodes.right];
    assert.equal(scene.cpm.nActive, gold.length);
    assertEquipotential(scene);
    scene.setCpmSites('surface');
    assert.equal(scene.cpm.nActive, gold.length / 3 * 1);
    assert.equal(scene.store.charge[scene.electrodes.left[0]], 0);
    assertEquipotential(scene);
});

test('constant potential keeps the previous charges when the solve fails', () => {
    const scene = potentialScene();
    const { store, cpm } = scene;
    const before = Array.from(cpm.gold, i => store.charge[i]);
    store.charge[naNearestGold(scene)] = NaN;
    cpm.update(store, scene.sim);
    assert.equal(cpm.failures, 1);
    assert.deepEqual(Array.from(cpm.gold, i => store.charge[i]), before);
});

test('constant-potential forces are derivatives of the constant-potential energy', () => {
    const scene = potentialScene();
    const { store, sim, coulomb, cpm } = scene;
    const lj = sim.forces.find(f => f.constructor.name === 'LJForce');
    const ion = [...Array(store.count).keys()].find(i => store.species[i] === 'Na');
    const energy = () => {
        cpm.update(store, sim);
        let e = lj.potentialEnergy(store, sim) + coulomb.potentialEnergy(store, sim);
        for (const [a, i] of cpm.gold.entries()) e += 0.5 * cpm.diag * store.charge[i] ** 2 - store.charge[i] * cpm.volt[a];
        return e;
    };
    const force = () => {
        store.resetForces();
        lj.apply(store, sim);
        coulomb.apply(store, sim);
        return store.fx[ion];
    };
    const x0 = store.x[ion], h = 1e-3;
    store.x[ion] = x0 + h; const ep = energy();
    store.x[ion] = x0 - h; const em = energy();
    store.x[ion] = x0; cpm.update(store, sim);
    const fd = -(ep - em) / (2 * h), f = force();
    assert.ok(Math.abs(f - fd) < 0.005 * Math.abs(fd) + 1e-3, `force ${f}, finite difference ${fd}`);
});

test('constant potential rejects bad options and the wrong setter', () => {
    assert.throws(() => createElectrodeSlab({ ...BOX, chargeMode: 'bogus' }), RangeError);
    assert.throws(() => createElectrodeSlab({ ...BOX, chargeMode: 'potential', cpmEvery: 0 }), RangeError);
    assert.throws(() => createElectrodeSlab({ ...BOX, potential: NaN }), RangeError);
    assert.throws(() => createElectrodeSlab({ ...BOX }).setPotential(5), /chargeMode/);
    assert.throws(() => createElectrodeSlab({ ...BOX, chargeMode: 'potential' }).setCharge(0.5), /chargeMode/);
});

test('setPotential re-solves the charges and relax still runs', () => {
    const scene = createElectrodeSlab({ ...BOX, chargeMode: 'potential', electrodeMode: 'recenter' });
    const surface = scene.electrodes.left.at(-1);
    const before = scene.store.charge[surface];
    scene.setPotential(10);
    assert.ok(scene.store.charge[surface] > before + 0.1, `charge ${before} -> ${scene.store.charge[surface]}`);
    scene.relax(50);
    assertFinite(scene.store);
});

test('probe repulsion skips gold but still pushes ions', () => {
    const scene = createElectrodeSlab({ ...BOX, pairsPerWater: 1 / 6 });
    const { store, coulomb, sim } = scene;
    const au = scene.electrodes.left.at(-1);
    const ion = [...Array(store.count).keys()].find(i => store.species[i] === 'Na');
    const force = i => {
        store.resetForces();
        coulomb.apply(store, sim);
        return [store.fx[i], store.fy[i]];
    };
    const push = i => {
        const [bx, by] = force(i);
        coulomb.probe = { x: store.x[i] + 1, y: store.y[i], q: 0, sigma: 5 };
        const [fx, fy] = force(i);
        coulomb.probe = null;
        return Math.hypot(fx - bx, fy - by);
    };
    assert.equal(push(au), 0);
    assert.ok(push(ion) > 1);
});

test('the force field sets the masses, charges and cross terms of the electrode slab', () => {
    const scene = createElectrodeSlab({ ...BOX, forceField: { Na: { ...ELECTRODE_FF.Na, mass: 30 }, pairs: { 'Cl-Au': { epsilon: 1, sigma: 3 } } } });
    const { store } = scene;
    let sites = 0;
    for (let i = 0; i < store.count; i++) if (store.species[i] === 'Na') { sites++; assert.ok(Math.abs(store.mass[i] - 30) < 1e-9); }
    assert.ok(sites > 0);
    assert.deepEqual(scene.forceField.pairs, { 'Au-Cl': { epsilon: 1, sigma: 3 } });
    assert.deepEqual(createElectrodeSlab(BOX).forceField.pairs, {});
    for (const bad of [{ K: ELECTRODE_FF.Na }, { Na: { ...ELECTRODE_FF.Na, extra: 1 } }, { Na: { ...ELECTRODE_FF.Na, mass: NaN } }, { pairs: { 'Na-K': 'mix' } }]) {
        assert.throws(() => createElectrodeSlab({ ...BOX, forceField: bad }), RangeError, JSON.stringify(bad));
    }
    assert.equal(KCAL_PER_VOLT, 23.0605);
});

test('the scene clock is the simulation clock, and relax leaves it where it was', () => {
    const scene = createElectrodeSlab({ ...BOX });
    scene.relax(5);
    for (let k = 0; k < 3; k++) scene.sim.step();
    assert.equal(scene.sim.timeFs, 3 * scene.sim.dt);
    assert.equal(scene.timeFs, scene.sim.timeFs);
});

test('relax starts a new energy epoch', () => {
    const scene = createElectrodeSlab({ ...BOX });
    const epoch = scene.sim.energy().epoch;
    scene.relax(5);
    assert.ok(scene.sim.energy().epoch > epoch);
});

test('removing atoms keeps the electrodes on their gold, and an electrode atom cannot be removed', () => {
    const { sim } = createElectrodeSlab({ ...BOX, chargeMode: 'potential', potential: 20, seed: 2 });
    const cp = sim.forces.find(f => f.gold), { store } = sim;
    const ids = Array.from(cp.gold, i => store.id[i]);
    assert.throws(() => sim.removeParticle(cp.gold[0]), /electrode/);
    // The last atom moves into each freed slot, so gold is made last first.
    const free = [...Array(store.count).keys()].filter(i => !cp.gold.includes(i));
    for (const i of free.slice(0, 2)) sim.removeParticle(i);
    assert.deepEqual(Array.from(cp.gold, i => store.id[i]), ids);
    cp.onRemove(free[0], cp.gold[3]);
    assert.equal(cp.gold[3], free[0]);
});
