import test from 'node:test';
import assert from 'node:assert/strict';
import { createWaterSlab, TIP3P } from '../src/index.js';

const BOX = { width: 70, height: 34 };

const originalRandom = Math.random;
let randomState = 0;
test.beforeEach(() => {
    randomState = 5;
    Math.random = () => {
        randomState = (Math.imul(1664525, randomState) + 1013904223) >>> 0;
        return randomState / 0x100000000;
    };
});
test.afterEach(() => { Math.random = originalRandom; });

const minImageY = (scene, dy) => dy - scene.sim.height * Math.round(dy / scene.sim.height);

function relaxed(extra = {}) {
    const scene = createWaterSlab({ ...BOX, ...extra });
    scene.relax(1500);
    return scene;
}

test('water stays rigid: O-H distance and H-O-H angle hold to 1e-9', () => {
    const scene = relaxed({ potential: 9.2 });
    for (let k = 0; k < 600; k++) scene.step();
    const { store, water } = scene;
    for (let b = 0; b < water.count; b++) {
        const o = water.o[b], v = [0, 1].map(k => {
            const h = water.h[2 * b + k];
            return [store.x[h] - store.x[o], minImageY(scene, store.y[h] - store.y[o])];
        });
        for (const [dx, dy] of v) assert.ok(Math.abs(Math.hypot(dx, dy) - TIP3P.rOH) < 1e-9);
        const angle = Math.acos((v[0][0] * v[1][0] + v[0][1] * v[1][1]) / TIP3P.rOH ** 2);
        assert.ok(Math.abs(angle - TIP3P.angle) < 1e-9);
    }
    assert.equal(scene.stats.bodyResets + scene.stats.speedCaps + scene.stats.omegaCaps, 0);
});

test('total energy is conserved at dt 3 fs without a thermostat', () => {
    const scene = relaxed({ chargeMode: 'uniform', charge: 0.3, gamma: 0, ionGamma: 0 });
    for (let k = 0; k < 300; k++) scene.step();
    const energy = () => scene.kinetic().total + scene.potentialEnergy();
    const e0 = energy();
    let ke = 0, worst = 0;
    for (let k = 0; k < 1000; k++) {
        scene.step();
        if (k % 50 === 0) { ke += scene.kinetic().total; worst = Math.max(worst, Math.abs(energy() - e0)); }
    }
    ke /= 20;
    // 3 ps; the far-pair every-other-step split drifts about 0.25% of the kinetic energy per ps, a dropped force 3% or more
    assert.ok(worst < 0.02 * ke, `energy moved ${worst} kcal/mol against kinetic energy ${ke}`);
});

test('pair force is the finite-difference derivative of the energy, intramolecular pairs excluded', () => {
    const scene = relaxed({ chargeMode: 'uniform', charge: 0.3, farEvery: 1 });
    const { store, sim, pairs } = scene;
    const energy = () => { const e = pairs.potentialEnergy(store, sim); return e.coulomb + e.lj; };
    const sites = [scene.water.h[10], scene.water.o[10], scene.nAu];
    for (const i of sites) for (const axis of ['x', 'y']) {
        const h = 1e-4, v0 = store[axis][i];
        store[axis][i] = v0 + h; const ep = energy();
        store[axis][i] = v0 - h; const em = energy();
        store[axis][i] = v0;
        store.resetForces();
        pairs.apply(store, sim);
        const fd = -(ep - em) / (2 * h), f = store[`f${axis}`][i];
        assert.ok(Math.abs(f - fd) < 2e-3 * Math.abs(fd) + 2e-3, `${store.species[i]} ${axis}: force ${f}, finite difference ${fd}`);
    }
});

function assertEquipotential(scene) {
    const { store, sim, coulomb, cpm } = scene;
    const active = new Set(Array.from(cpm.active.slice(0, cpm.nActive)));
    const left = new Set(scene.electrodes.left);
    let net = 0, qL = 0;
    for (const i of [...scene.electrodes.left, ...scene.electrodes.right]) {
        if (active.has(i)) { net += store.charge[i]; if (left.has(i)) qL += store.charge[i]; }
        else assert.equal(store.charge[i], 0);
    }
    assert.ok(Math.abs(net) < 1e-5, `net electrode charge ${net}`);
    assert.ok(qL > 0, `left electrode charge ${qL}`);
    const shifts = [...active].map(i => {
        let v = cpm.diag * store.charge[i];
        for (let j = 0; j < store.count; j++) {
            if (j === i || store.charge[j] === 0) continue;
            const dx = store.x[i] - store.x[j], dy = minImageY(scene, store.y[i] - store.y[j]);
            v += store.charge[j] * coulomb.energyR2(dx * dx + dy * dy);
        }
        const p = coulomb.probe;
        if (p) {
            const dx = store.x[i] - p.x, dy = minImageY(scene, store.y[i] - p.y);
            v += p.q * coulomb.energyR2(dx * dx + dy * dy);
        }
        return v - (left.has(i) ? 1 : -1) * cpm.potential / 2;
    });
    const spread = Math.max(...shifts) - Math.min(...shifts);
    assert.ok(spread < 1e-6, `potential spread ${spread} kcal/(mol e)`);
}

test('constant potential with water: equipotential, neutral, inactive gold exactly 0', () => {
    const scene = relaxed({ potential: 15, cpmEvery: 1 });
    scene.cpm.tolerance = 1e-12;
    for (let k = 0; k < 20; k++) scene.step();
    scene.cpm.update(scene.store, scene.sim);
    assertEquipotential(scene);
    scene.setProbe({ x: scene.surfXL + 4, y: 17, q: 3, sigma: 8 });
    assertEquipotential(scene);
    scene.setCpmSites('all');
    assertEquipotential(scene);
});

test('probe repulsion skips gold but pushes water and ions', () => {
    const scene = relaxed({ chargeMode: 'uniform' });
    const { store, coulomb, sim } = scene;
    const push = i => {
        coulomb.probe = { x: store.x[i] + 1, y: store.y[i], q: 0, sigma: 5 };
        store.resetForces();
        coulomb.applyProbe(store, sim);
        coulomb.probe = null;
        return Math.hypot(store.fx[i], store.fy[i]);
    };
    assert.equal(push(scene.electrodes.left.at(-1)), 0);
    assert.ok(push(scene.nAu) > 1);
    assert.ok(push(scene.water.o[0]) > 1);
});

test('options are validated', () => {
    for (const bad of [
        { chargeMode: 'bogus' }, { cpmSites: 'some' }, { electrodeMode: 'loose' },
        { coulombCutoff: 0 }, { coulombCutoff: -6 }, { ljCutoff: 0 }, { dt: 0 }, { dt: -3 }, { dt: NaN },
        { cpmEvery: 0 }, { ionMassScale: 0 }, { height: 20 },
    ]) assert.throws(() => createWaterSlab({ ...BOX, ...bad }), RangeError, JSON.stringify(bad));
    assert.throws(() => createWaterSlab({ ...BOX }).setCharge(0.5), /chargeMode/);
    assert.throws(() => createWaterSlab({ ...BOX, chargeMode: 'uniform' }).setPotential(5), /chargeMode/);
});
