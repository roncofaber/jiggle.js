import test from 'node:test';
import assert from 'node:assert/strict';
import { createWaterSlab, createElectrodeSlab, relaxGoldSlab, TIP3P, KB, WATER_SLAB_FF } from '../src/index.js';
import { erfc } from '../src/pair/DSFKernel.js';
import { ljMix } from '../src/utils/mixingRules.js';
import { ELECTRODE_FF } from '../src/scenes/forcefields.js';
import { readFileSync } from 'node:fs';
import { runStatistics, summarize, file as statisticsFile, THERMOSTATS as STAT_THERMOSTATS } from './fixtures/golden/statistics.mjs';
import { CSVRThermostat, LangevinThermostat, BerendsenThermostat } from '../src/index.js';
import { createSystem, waterSlabInput } from '../src/index.js';
import { slabAsInput } from './fixtures/slabAsInput.mjs';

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

test('velocity rescaling brings water, ions and gold to a new target temperature', () => {
    const scene = relaxed({ chargeMode: 'uniform', charge: 0.3 });
    scene.setTemperature(450);
    for (let k = 0; k < 1500; k++) scene.step();
    const sum = { waterTrans: 0, waterRot: 0, ions: 0, gold: 0 };
    for (let k = 0; k < 100; k++) {
        for (let j = 0; j < 20; j++) scene.step();
        const t = scene.temperatures();
        for (const key in sum) sum[key] += t[key] / 100;
    }
    for (const [key, tol] of [['waterTrans', 0.05], ['waterRot', 0.05], ['gold', 0.08], ['ions', 0.12]]) {
        assert.ok(Math.abs(sum[key] - 450) < tol * 450, `${key} ${sum[key]} K`);
    }
    assert.throws(() => createWaterSlab({ ...BOX, thermostat: 'berendsen' }), RangeError);
    assert.throws(() => createWaterSlab({ ...BOX, tau: 0 }), RangeError);
});

test('total energy is conserved at the default dt without a thermostat', () => {
    const scene = relaxed({ chargeMode: 'uniform', charge: 0.3, thermostat: 'langevin', gamma: 0, ionGamma: 0, shellEvery: 1 });
    for (let k = 0; k < 300; k++) scene.step();
    const energy = () => scene.kinetic().total + scene.potentialEnergy();
    const e0 = energy();
    let ke = 0, worst = 0;
    for (let k = 0; k < 1000; k++) {
        scene.step();
        if (k % 50 === 0) { ke += scene.kinetic().total; worst = Math.max(worst, Math.abs(energy() - e0)); }
    }
    ke /= 20;
    // 3 ps; exact forces move it about 0.015% of the kinetic energy, the shell impulse every second step 0.1-0.3%,
    // a dropped force 3% or more
    assert.ok(worst < 0.0005 * ke, `energy moved ${worst} kcal/mol against kinetic energy ${ke}`);
});

test('pair force is the finite-difference derivative of the energy', () => {
    const scene = relaxed({ chargeMode: 'uniform', charge: 0.3, shellEvery: 1 });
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
            v += p.q * coulomb.probeKernel.energyR2(dx * dx + dy * dy);
        }
        return v - (left.has(i) ? 1 : -1) * cpm.potential / 2;
    });
    const spread = Math.max(...shifts) - Math.min(...shifts);
    assert.ok(spread < 1e-6, `potential spread ${spread} kcal/(mol e)`);
}

test('the factorized constant-potential matrix is reused between factorizations and solves exactly', () => {
    const scene = relaxed({ potential: 15, cpmEvery: 1, cpmInvertEvery: 1000, electrodeMode: 'frozen' });
    scene.step();
    const f0 = scene.cpm.factorizations;
    for (let k = 0; k < 20; k++) scene.step();
    scene.cpm.update(scene.store, scene.sim);
    assertEquipotential(scene);
    assert.ok(f0 >= 1);
    assert.equal(scene.cpm.factorizations, f0);
});

test('constant potential with water: equipotential, neutral, inactive gold exactly 0', () => {
    const scene = relaxed({ potential: 15, cpmEvery: 1, cursorCharge: 3 });
    scene.cpm.tolerance = 1e-12;
    for (let k = 0; k < 20; k++) scene.step();
    scene.cpm.update(scene.store, scene.sim);
    assertEquipotential(scene);
    scene.setProbe({ x: scene.surfXL + 4, y: 17 });
    for (let k = 0; k < 8; k++) scene.step();
    assert.ok(scene.cursor.active);
    scene.cpm.update(scene.store, scene.sim);
    assertEquipotential(scene);
    scene.setCpmSites('all');
    assertEquipotential(scene);
});

test('the force field sets the charges and masses of each species', () => {
    const ff = { Na: { ...WATER_SLAB_FF.Na, q: 0.3, mass: 30 }, Cl: { ...WATER_SLAB_FF.Cl, q: -0.3 }, water: { ...WATER_SLAB_FF.water, qO: -0.7 } };
    for (const [forceField, q] of [[undefined, { Na: 0.48, Cl: -0.48, O: -0.498 }], [ff, { Na: 0.3, Cl: -0.3, O: -0.7 }]]) {
        const { store } = createWaterSlab({ ...BOX, forceField });
        const first = sp => { for (let i = 0; i < store.count; i++) if (store.species[i] === sp) return i; };
        for (const sp of ['Na', 'Cl', 'O']) assert.ok(Math.abs(store.charge[first(sp)] - q[sp]) < 1e-6, `${sp} ${store.charge[first(sp)]}`);
        assert.ok(Math.abs(store.charge[first('H')] + q.O / 2) < 1e-6);
        assert.ok(Math.abs(store.mass[first('Na')] - (forceField ? 30 : WATER_SLAB_FF.Na.mass)) < 1e-5);
    }
});

test('forceField pairs merge key by key, in either order, and mix removes a default', () => {
    const p = { epsilon: 0.5, sigma: 3 };
    const pairs = forceField => createWaterSlab({ ...BOX, forceField }).forceField.pairs;
    assert.deepEqual(pairs({ pairs: { 'Na-Cl': p } }), { ...WATER_SLAB_FF.pairs, 'Cl-Na': p });
    assert.deepEqual(pairs({ pairs: { 'Cl-Au': p } }), { 'Au-Na': WATER_SLAB_FF.pairs['Au-Na'], 'Au-Cl': p });
    assert.deepEqual(pairs({ pairs: { 'Au-Cl': 'mix' } }), { 'Au-Na': WATER_SLAB_FF.pairs['Au-Na'] });
    const weak = { ...WATER_SLAB_FF.pairs['Au-Cl'], epsilon: 0.3 * WATER_SLAB_FF.pairs['Au-Cl'].epsilon };
    assert.deepEqual(pairs({ pairs: { ...WATER_SLAB_FF.pairs, 'Au-Cl': weak } }), { 'Au-Na': WATER_SLAB_FF.pairs['Au-Na'], 'Au-Cl': weak });
});

test('options are validated', () => {
    for (const bad of [
        { cursorSigma: 0 }, { cursorSigma: 14 }, { cursorCutoff: 0 }, { cursorGrowSteps: -1 },
        { cursorEpsilon: -1 }, { cursorCharge: NaN },
        { chargeMode: 'bogus' }, { cpmSites: 'some' }, { electrodeMode: 'loose' },
        { coulombCutoff: 0 }, { coulombCutoff: -6 }, { ljCutoff: 0 }, { dt: 0 }, { dt: -3 }, { dt: NaN },
        { cpmEvery: 0 }, { height: 20 },
        { forceField: { Na: { ...WATER_SLAB_FF.Na, q: 0.5 } } }, { forceField: { Na: { ...WATER_SLAB_FF.Na, mass: 0 } } },
        { forceField: { K: WATER_SLAB_FF.Na } }, { forceField: { water: { qO: -0.5 } } }, { forceField: { pairs: { 'Au-K': { epsilon: 1, sigma: 3 } } } },
        { ionScale: 0.5 }, { waterScale: 0.6 }, { ionMassScale: 2 }, { auIon: null },
    ]) assert.throws(() => createWaterSlab({ ...BOX, ...bad }), RangeError, JSON.stringify(bad));
    assert.throws(() => createWaterSlab({ ...BOX }).setProbe({ x: NaN, y: 1 }), RangeError);
    assert.throws(() => createWaterSlab({ ...BOX }).setCharge(0.5), /chargeMode/);
    assert.throws(() => createWaterSlab({ ...BOX, chargeMode: 'uniform' }).setPotential(5), /chargeMode/);
});

const SIGMA = { Au: ELECTRODE_FF.Au.sigma, Na: 2.4393, Cl: 4.4777, O: TIP3P.O.sigma };

function closestContact(scene) {
    const { store } = scene;
    let worst = Infinity;
    for (let i = 0; i < scene.nAu + scene.nIon + scene.nWater; i++) {
        const a = store.species[i];
        if (!SIGMA[a]) continue;
        for (let j = i + 1; j < store.count; j++) {
            const b = store.species[j];
            if (!SIGMA[b] || (a === 'Au' && b === 'Au')) continue;
            const r = Math.hypot(store.x[i] - store.x[j], minImageY(scene, store.y[i] - store.y[j]));
            worst = Math.min(worst, r / (0.5 * (SIGMA[a] + SIGMA[b])));
        }
    }
    return worst;
}

const ionCharge = scene => {
    let q = 0;
    for (let i = scene.nAu; i < scene.nAu + scene.nIon; i++) q += scene.store.charge[i];
    return q;
};

test('a stored start reproduces the same box and survives a crop', () => {
    const source = relaxed({ width: 90, height: 40, potential: 15 });
    const start = JSON.parse(JSON.stringify(source.exportState()));

    const same = createWaterSlab({ width: 90, height: 40, potential: 15, start });
    assert.equal(same.nWater, source.nWater);
    assert.equal(same.nIon, source.nIon);
    const back = same.exportState();
    assert.equal(back.water.length, start.water.length);
    for (const k of ['water', 'ions']) back[k].forEach((v, n) => assert.ok(Math.abs(v - start[k][n]) < 1.5e-3));
    assert.deepEqual(back.ionSpecies, start.ionSpecies);

    const cropped = createWaterSlab({ width: 70, height: 34, potential: 15, start });
    assert.ok(cropped.nWater > 100 && cropped.nWater < source.nWater && cropped.nIon > 0);
    assert.ok(Math.abs(ionCharge(cropped)) < 1e-9);
    const raw = createWaterSlab({ width: 70, height: 34, potential: 15, start, healSteps: 0 });
    assert.ok(cropped.potentialEnergy() < raw.potentialEnergy() - 1, `healing moved the energy ${raw.potentialEnergy()} -> ${cropped.potentialEnergy()}`);
    assert.ok(closestContact(raw) >= 0.7 - 1e-9, `closest contact ${closestContact(raw)} sigma`);
    assert.ok(Math.abs(ionCharge(raw)) < 1e-9);
    const shifted = [];
    for (let n = 0; n < start.ionSpecies.length; n++) if (start.ions[2 * n] >= 90 - 35) shifted.push([start.ions[2 * n] - 20, start.ions[2 * n + 1]]);
    let right = 0;
    for (let i = raw.nAu; i < raw.nAu + raw.nIon; i++) {
        if (raw.store.x[i] < 35) continue;
        right++;
        assert.ok(shifted.some(([sx, sy]) => Math.abs(sx - raw.store.x[i]) < 1e-4 && Math.abs(sy - raw.store.y[i]) < 1e-4), 'right-half ion is not a shifted start ion');
    }
    assert.ok(right > 0);
    for (let k = 0; k < 300; k++) cropped.step();
    assert.ok(Array.from(cropped.store.x).every(Number.isFinite) && Array.from(cropped.store.y).every(Number.isFinite));
    assert.equal(cropped.stats.bodyResets + cropped.stats.speedCaps, 0);
});

test('a start is rejected for a larger box or a different model', () => {
    const start = createWaterSlab({ width: 70, height: 34 }).exportState();
    const { Na, Cl, water } = WATER_SLAB_FF;
    for (const bad of [{ width: 71 }, { height: 35 }, { latticeA: 3.0 }, { auLayers: 2 },
        { forceField: { Na: { ...Na, q: 0.4 }, Cl: { ...Cl, q: -0.4 } } }, { forceField: { water: { ...water, qO: -0.6 } } }]) {
        assert.throws(() => createWaterSlab({ ...BOX, ...bad, start }), RangeError, JSON.stringify(bad));
    }
    assert.throws(() => createWaterSlab({ ...BOX, start: { ...start, version: 1 } }), /version/);
});

test('a version 3 start stores the force field and is refused by a different one, naming the path', () => {
    const start = createWaterSlab({ ...BOX }).exportState();
    assert.equal(start.version, 3);
    assert.deepEqual(start.forceField, createWaterSlab({ ...BOX }).forceField);
    const heavy = { Na: { ...WATER_SLAB_FF.Na, mass: 30 } };
    assert.throws(() => createWaterSlab({ ...BOX, forceField: heavy, start }), /forceField\.Na\.mass/);
    assert.throws(() => createWaterSlab({ ...BOX, forceField: { pairs: { 'Au-Cl': 'mix' } }, start }), /forceField\.pairs\.Au-Cl/);
    assert.doesNotThrow(() => createWaterSlab({ ...BOX, healSteps: 0, start: JSON.parse(JSON.stringify(start)) }));
});

test('a version 2 start loads on the charge check alone', () => {
    const { forceField, ...rest } = createWaterSlab({ ...BOX }).exportState();
    const v2 = { ...rest, version: 2 };
    assert.doesNotThrow(() => createWaterSlab({ ...BOX, healSteps: 0, start: v2, forceField: { Na: { ...WATER_SLAB_FF.Na, mass: 30 } } }));
    assert.throws(() => createWaterSlab({ ...BOX, start: v2, forceField: { water: { ...WATER_SLAB_FF.water, qO: -0.6 } } }), /charge/);
});

test('packed pair forces match an O(N^2) DSF and Lennard-Jones sum after list rebuilds', () => {
    const auIon = { Na: { epsilon: 0.05, sigma: 3.5 }, Cl: { epsilon: 2.0, sigma: 2.9 } };
    const forceField = { pairs: { 'Na-Au': auIon.Na, 'Au-Cl': auIon.Cl } };
    const scene = relaxed({ chargeMode: 'uniform', charge: 0.3, shellEvery: 1, electrodeMode: 'frozen', forceField });
    const rebuilds = scene.pairs.rebuilds;
    for (let k = 0; k < 150; k++) scene.step();
    assert.ok(scene.pairs.rebuilds > rebuilds + 1);
    const { store, sim, pairs, coulomb, water } = scene;
    store.resetForces();
    pairs.apply(store, sim);
    const n = store.count, H = sim.height, rc = coulomb.rc, a = coulomb.alpha, rcL = 6;
    const mol = new Int32Array(n).fill(-1);
    for (let b = 0; b < water.count; b++) mol[water.o[b]] = mol[water.h[2 * b]] = mol[water.h[2 * b + 1]] = b;
    const ff = { Au: ELECTRODE_FF.Au, Na: ELECTRODE_FF.Na, Cl: ELECTRODE_FF.Cl, O: TIP3P.O };
    const Fc = erfc(a * rc) / rc ** 2 + 2 / Math.sqrt(Math.PI) * a * Math.exp(-a * a * rc * rc) / rc;
    const bx = new Float64Array(n), by = new Float64Array(n);
    for (let i = 0; i < n; i++) {
        for (let j = i + 1; j < n; j++) {
            const dx = store.x[i] - store.x[j], dy = minImageY(scene, store.y[i] - store.y[j]);
            const d2 = dx * dx + dy * dy, r = Math.sqrt(d2);
            let f = 0;
            if (r < rc && store.charge[i] && store.charge[j] && !(mol[i] >= 0 && mol[i] === mol[j])) {
                f += coulomb.C * store.charge[i] * store.charge[j] * (erfc(a * r) / d2 + 2 / Math.sqrt(Math.PI) * a * Math.exp(-a * a * d2) / r - Fc) / r;
            }
            const ti = ff[store.species[i]], tj = ff[store.species[j]];
            if (ti && tj && r < rcL && !(store.species[i] === 'Au' && store.species[j] === 'Au')) {
                const ion = store.species[i] === 'Au' ? store.species[j] : store.species[j] === 'Au' ? store.species[i] : null;
                const m = auIon[ion] ?? ljMix(ti, tj), s6 = m.sigma ** 6, r2 = Math.max(d2, 3), r6i = 1 / r2 ** 3;
                const fc = 48 * m.epsilon * s6 * s6 / rcL ** 14 - 24 * m.epsilon * s6 / rcL ** 8;
                f += (48 * m.epsilon * s6 * s6 * r6i * r6i - 24 * m.epsilon * s6 * r6i) / r2 - fc;
            }
            bx[i] += f * dx; by[i] += f * dy; bx[j] -= f * dx; by[j] -= f * dy;
        }
    }
    let worst = 0, big = 0;
    for (let i = 0; i < n; i++) {
        worst = Math.max(worst, Math.abs(bx[i] - store.fx[i]), Math.abs(by[i] - store.fy[i]));
        big = Math.max(big, Math.abs(bx[i]), Math.abs(by[i]));
    }
    assert.ok(worst < 1e-3 * big, `worst force error ${worst} against largest force ${big}`);
});

test('a forced list rebuild gives the same forces as a continuing one', () => {
    const scene = relaxed({ chargeMode: 'uniform', charge: 0.3, shellEvery: 1 });
    for (let k = 0; k < 20; k++) scene.step();
    const { store, sim, pairs } = scene;
    store.resetForces();
    pairs.apply(store, sim);
    const before = Float64Array.from(store.fx);
    pairs.invalidate();
    store.resetForces();
    pairs.apply(store, sim);
    for (let i = 0; i < store.count; i++) assert.ok(Math.abs(store.fx[i] - before[i]) < 1e-9, `site ${i}: ${store.fx[i]} against ${before[i]}`);
});

test('a pinned cursor sweeps the liquid without any site reaching its core, and repels the gold', () => {
    const scene = relaxed({ potential: 15, cursorCharge: 2, cursorGrowSteps: 40 });
    const { store, cursor } = scene;
    const sig = { Au: ELECTRODE_FF.Au.sigma, Na: 2.4393, Cl: 4.4777, O: TIP3P.O.sigma };
    let worst = Infinity;
    const check = () => {
        for (let i = 0; i < store.count; i++) {
            const sj = sig[store.species[i]];
            if (!sj) continue;
            const r = Math.hypot(store.x[i] - cursor.x, minImageY(scene, store.y[i] - cursor.y));
            worst = Math.min(worst, r / (0.5 * (sj + cursor.sigma)));
        }
    };
    scene.setProbe({ x: 35, y: 17 });
    for (let k = 0; k < 400; k++) { scene.step(); if (k > 100 && k % 4 === 0) check(); }
    const capsBeforeSweep = scene.stats.speedCaps;
    let x = 35;
    for (let k = 0; k < 600; k++) { x -= 0.03; scene.setProbe({ x, y: 17 }, 1); scene.step(); if (k % 4 === 0) check(); }
    assert.ok(worst > 0.7, `closest approach ${worst} of sigma_ij`);
    assert.equal(scene.stats.speedCaps - capsBeforeSweep, 0);
    const au = scene.electrodes.left.at(-1);
    const near = createWaterSlab({ ...BOX, potential: 15, cursorGrowSteps: 0 });
    const g = near.electrodes.left.at(-1);
    near.setProbe({ x: near.store.x[g] + 2.0, y: near.store.y[g] });
    near.step();
    assert.ok(near.store.fx[g] < -10, `force on the gold atom ${near.store.fx[g]}`);
});

test('setCursorCharge gives the dynamics of a cursor built with that charge', () => {
    const run = changed => {
        randomState = 5;
        const scene = createWaterSlab({ ...BOX, potential: 15, cursorCharge: changed ? 2 : -1 });
        scene.setProbe({ x: 30, y: 17 });
        if (changed) scene.setCursorCharge(-1);
        for (let k = 0; k < 30; k++) scene.step();
        return Float64Array.from(scene.store.x);
    };
    const a = run(true), b = run(false);
    for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) < 1e-9, `site ${i}`);
});

test('a non-finite velocity resets its molecule without spreading to its neighbours', () => {
    const scene = relaxed({ potential: 15 });
    scene.water.vx[0] = NaN;
    for (let k = 0; k < 2; k++) scene.step();
    const resets = scene.stats.bodyResets;
    for (let k = 0; k < 20; k++) scene.step();
    assert.equal(scene.stats.bodyResets, resets);
    assert.ok(Array.from(scene.store.x).every(Number.isFinite));
});

test('exportState rounds y inside the box, which loading requires', () => {
    const scene = createWaterSlab({ ...BOX });
    scene.water.y[0] = BOX.height - 1e-4;
    const y = scene.exportState().water[1];
    assert.ok(y >= 0 && y < BOX.height, `exported y ${y}`);
});

test('the cursor sees the species a committed transaction gives an ion, as after the bare command, and none after a rollback', () => {
    const run = mode => {
        randomState = 5;
        const scene = createWaterSlab({ ...BOX, potential: 15 }), { sim, store } = scene, ion = store.species.indexOf('Na');
        for (let k = 0; k < 5; k++) scene.step();
        scene.setProbe({ x: store.x[ion] + 4, y: store.y[ion] });
        if (mode === 'bare') sim.topology.setSpecies(ion, 'Cl', { keepCharge: true });
        else if (mode) {
            const tx = sim.topology.begin({ energy: true });
            tx.setSpecies(ion, 'Cl', { keepCharge: true });
            tx.dU();
            tx[mode]();
        }
        for (let k = 0; k < 20; k++) scene.step();
        return [...store.x, ...store.vx];
    };
    const a = run('commit'), b = run('bare');
    for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) < 1e-9, `site ${i}`);
    assert.deepEqual(run('rollback'), run(null));
});

test('deactivating the cursor leaves no trace in the dynamics', () => {
    const run = toggled => {
        randomState = 5;
        const scene = createWaterSlab({ ...BOX, potential: 15 });
        if (toggled) { scene.setProbe({ x: 30, y: 17 }); scene.setProbe(null); }
        for (let k = 0; k < 30; k++) scene.step();
        const x = Float64Array.from(scene.store.x);
        x[scene.cursor.index] = 0;
        return x;
    };
    const a = run(true), b = run(false);
    for (let i = 0; i < a.length; i++) assert.ok(Math.abs(a[i] - b[i]) < 1e-3, `site ${i}`);
});

test('the cursor force on a gold atom is minus the derivative of its pair energy, also beyond the liquid cutoff', () => {
    const scene = relaxed({ chargeMode: 'uniform', charge: 0.3, cursorEpsilon: 0, cursorGrowSteps: 0, thermostat: 'langevin', gamma: 0, ionGamma: 0, shellEvery: 1 });
    const { store, coulomb } = scene;
    const g = scene.electrodes.left.at(-1);
    scene.sim.dt = 1e-9;
    const force = () => { scene.step(); return store.fx[g]; };
    for (const d of [5, 7]) {
        scene.setProbe(null);
        const base = force();
        scene.setProbe({ x: store.x[g] + d, y: store.y[g] });
        const f = force() - base;
        const qq = coulomb.probe.q * store.charge[g], h = 1e-4;
        const energy = r => qq * coulomb.probeKernel.energyR2(r * r);
        const fd = -(energy(d - h) - energy(d + h)) / (2 * h);
        assert.ok(Math.abs(f) > 0.01 && Math.abs(f - fd) < 1e-3 * Math.abs(fd) + 1e-6, `d ${d}: force ${f}, finite difference ${fd}`);
    }
});

test('the gold is built as one relaxed slab stacked ABAB through the x boundary', () => {
    const { spacing, gaps, energy } = relaxGoldSlab({ auLayers: 6 });
    const e = a => relaxGoldSlab({ auLayers: 6, spacing: a }).energy;
    for (const d of [-0.01, 0.01]) assert.ok(e(spacing + d) > energy, `spacing ${spacing + d}`);
    const scene = createWaterSlab({ width: 70, height: 12 * spacing });
    const { store, electrodes } = scene;
    const layer = (side, k) => electrodes[side].slice(k * 12, (k + 1) * 12);
    const backL = layer('left', 0), backR = layer('right', 0);
    assert.ok(Math.abs(store.x[backL[0]] + 70 - store.x[backR[0]] - gaps[2]) < 1e-4);
    assert.ok(Math.abs(Math.abs(store.y[backR[0]] - store.y[backL[0]]) - spacing / 2) < 1e-4);
    for (const side of ['left', 'right']) for (let k = 0; k < 2; k++) {
        assert.ok(Math.abs(Math.abs(store.y[layer(side, k + 1)[0]] - store.y[layer(side, k)[0]]) - spacing / 2) < 1e-4);
    }
});

test('a seed makes a scene reproducible without Math.random', () => {
    Math.random = originalRandom;
    const run = seed => {
        const scene = createWaterSlab({ ...BOX, seed });
        for (let k = 0; k < 100; k++) scene.step();
        return Array.from(scene.store.x.subarray(0, scene.store.count));
    };
    const a = run(7);
    assert.deepEqual(run(7), a);
    assert.notDeepEqual(run(8), a);
});

const electrodeCharges = scene => {
    const { cpm, store } = scene;
    let left = 0, right = 0;
    for (let a = 0; a < cpm.n; a++) (a < cpm.nLeft ? (left += store.charge[cpm.gold[a]]) : (right += store.charge[cpm.gold[a]]));
    return { left, right };
};

test('constant charge holds each electrode at its charge and reverses constant potential', () => {
    const scene = relaxed({ potential: 15, electrodeMode: 'frozen' });
    for (let k = 0; k < 50; k++) scene.step();
    const { left } = electrodeCharges(scene);
    const before = Array.from(scene.store.charge);
    scene.cpm.setCharge(left);
    scene.cpm.update(scene.store, scene.sim);
    assert.ok(Math.abs(scene.cpm.potentialDifference - 15) < 1e-6, `potential difference ${scene.cpm.potentialDifference}`);
    scene.store.charge.forEach((q, i) => assert.ok(Math.abs(q - before[i]) < 1e-9));

    const fixed = relaxed({ chargeMode: 'charge', electrodeCharge: 0.4 });
    for (let k = 0; k < 20; k++) fixed.step();
    const q = electrodeCharges(fixed);
    assert.ok(Math.abs(q.left - 0.4) < 1e-9 && Math.abs(q.right + 0.4) < 1e-9, `${q.left} ${q.right}`);
});

test('the thermo-potentiostat samples electrode charge with mean C0 dV and variance kT C0', () => {
    const dV = 20, T = 300;
    const scene = createWaterSlab({ ...BOX, waterDensity: 0, electrodeMode: 'frozen', chargeMode: 'thermo', potential: dV, temperature: T, thermoTau: 50, seed: 11, window: 4000 });
    const C0 = scene.cpm.vacuumCapacitance, kT = 0.0019872067 * T;
    const qs = [];
    for (let k = 0; k < 40000; k++) { scene.step(); if (k > 1000 && k % 10 === 0) { qs.push(electrodeCharges(scene).left); scene.sample(); } }
    const mean = qs.reduce((a, b) => a + b) / qs.length, variance = qs.reduce((a, q) => a + (q - mean) ** 2, 0) / qs.length;
    assert.ok(Math.abs(mean - C0 * dV) < 0.1 * C0 * dV, `mean ${mean} against ${C0 * dV}`);
    assert.ok(Math.abs(variance / (kT * C0) - 1) < 0.2, `variance ${variance} against ${kT * C0}`);
    const window = qs.slice(-4000), wMean = window.reduce((a, b) => a + b) / window.length;
    const wVar = window.reduce((a, q) => a + (q - wMean) ** 2, 0) / window.length;
    assert.ok(Math.abs(scene.capacitance() * KB * T / wVar - 1) < 1e-9, `capacitance ${scene.capacitance()} against ${wVar / (KB * T)}`);
});

test('the conserved energy stays flat while the thermostat heats the scene', () => {
    const scene = relaxed({ potential: 15, seed: 4 });
    const e0 = scene.energy();
    scene.setTemperature(450);
    for (let k = 0; k < 1500; k++) scene.step();
    const e1 = scene.energy();
    const gained = e1.kinetic + e1.potential - e0.kinetic - e0.potential;
    assert.ok(e1.heat - e0.heat > 20, `heat ${e1.heat - e0.heat}`);
    assert.ok(Math.abs(gained - (e1.heat - e0.heat)) < 0.02 * (e1.heat - e0.heat), `gained ${gained}, heat ${e1.heat - e0.heat}`);
    assert.equal(e1.epoch, e0.epoch);
});

test('a gliding cursor does work that the conserved energy accounts for', () => {
    const scene = relaxed({ potential: 15, tau: 1e15, seed: 9 });
    scene.setProbe({ x: scene.surfXL + 12, y: 8 });
    for (let k = 0; k < 100; k++) scene.step();
    const e0 = scene.energy();
    scene.setProbe({ x: scene.surfXL + 40, y: 26 }, 600);
    for (let k = 0; k < 600; k++) scene.step();
    const e1 = scene.energy(), work = e1.work - e0.work;
    assert.ok(Math.abs(work) > 2, `work ${work}`);
    assert.ok(Math.abs(e1.conserved - e0.conserved) < 0.1 * Math.abs(work), `conserved moved ${e1.conserved - e0.conserved} for work ${work}`);
    assert.equal(e1.epoch, e0.epoch);
});

const LR_BOX = { width: 40, height: 26 };

test('under long range the cursor reaches gold across the x boundary as from inside the box', () => {
    const scene = createWaterSlab({ ...LR_BOX, coulomb: 'ewald', cursorCharge: 0, cursorGrowSteps: 0, thermostat: 'langevin', gamma: 0, ionGamma: 0, seed: 2 });
    const { store } = scene;
    const g = scene.electrodes.right.reduce((a, i) => (store.x[i] > store.x[a] ? i : a));
    scene.sim.dt = 1e-9;
    const force = p => { scene.setProbe(null); scene.step(); const base = store.fx[g]; scene.setProbe(p); scene.step(); return store.fx[g] - base; };
    const d = 4, y = store.y[g];
    const inside = force({ x: store.x[g] - d, y }), across = force({ x: store.x[g] + d - LR_BOX.width, y });
    assert.ok(Math.abs(inside) > 0.1 && Math.abs(across + inside) < 1e-6 * Math.abs(inside), `inside ${inside}, across ${across}`);
});

test('a gliding cursor under PPPM does work that the conserved energy accounts for', () => {
    const scene = createWaterSlab({ ...LR_BOX, potential: 15, tau: 1e15, seed: 9, coulomb: 'pppm' });
    scene.relax(1500);
    scene.setProbe({ x: scene.surfXL + 6, y: 8 });
    for (let k = 0; k < 100; k++) scene.step();
    const e0 = scene.energy();
    scene.setProbe({ x: scene.surfXL + 20, y: 20 }, 600);
    for (let k = 0; k < 600; k++) scene.step();
    const e1 = scene.energy(), work = e1.work - e0.work;
    assert.ok(Math.abs(work) > 2, `work ${work}`);
    assert.ok(Math.abs(e1.conserved - e0.conserved) < 0.01 * Math.abs(work), `conserved moved ${e1.conserved - e0.conserved} for work ${work}`);
});
const nveDrift = (extra, bound, check = () => {}) => {
    const scene = createWaterSlab({ ...LR_BOX, thermostat: 'langevin', gamma: 0, ionGamma: 0, shellEvery: 1, seed: 1, ...extra });
    scene.relax(1500);
    for (let k = 0; k < 300; k++) scene.step();
    const e0 = scene.energy().conserved;
    let ke = 0, worst = 0;
    for (let k = 0; k < 1000; k++) {
        scene.step();
        if (k % 50 === 0) { ke += scene.kinetic().total; worst = Math.max(worst, Math.abs(scene.energy().conserved - e0)); }
    }
    ke /= 20;
    assert.ok(worst < bound * ke, `energy moved ${worst} kcal/mol against kinetic energy ${ke}`);
    check(scene);
};

test('Ewald water slab conserves energy', () => nveDrift({ coulomb: 'ewald', potential: 9.2 }, 0.0005));

test('PPPM water slab conserves energy', () => nveDrift({ coulomb: 'pppm', potential: 9.2 }, 0.001));

test('PPPM water slab at constant charge, with vacuum behind Gaussian electrodes, holds the charge and conserves energy',
    () => nveDrift({ width: LR_BOX.width + 30, vacuum: 30, coulomb: 'pppm', eta: 1.979, chargeMode: 'charge', electrodeCharge: 0.4 }, 0.001, scene => {
        const q = electrodeCharges(scene);
        assert.ok(Math.abs(q.left - 0.4) < 1e-9 && Math.abs(q.right + 0.4) < 1e-9, `${q.left} ${q.right}`);
        const start = scene.exportState(), box = { width: LR_BOX.width + 30, height: LR_BOX.height, coulomb: 'pppm', healSteps: 0, start };
        assert.equal(createWaterSlab({ ...box, vacuum: 30 }).nWater, scene.nWater);
        assert.throws(() => createWaterSlab(box), /vacuum/);
    }));

test('Finite-field profile is flat in the gold', () => {
    const scene = createWaterSlab({ ...LR_BOX, coulomb: 'ewald', waterDensity: 0, cpmSites: 'all', electrodeMode: 'frozen', potential: 15, seed: 1 });
    for (let k = 0; k < 20; k++) { scene.step(); scene.sample(); }
    const phi = scene.potentialProfile(), bin = 0.5, W = LR_BOX.width;
    const layers = [...new Set(scene.electrodes.left.map(i => scene.store.x[i]))].sort((a, b) => a - b);
    const half = (lo, hi) => [...phi].filter((_, b) => b * bin >= lo && (b + 1) * bin <= hi);
    for (const [bins, target] of [[half(layers[0], layers[1]), 7.5], [half(W - layers[1], W - layers[0]), -7.5]]) {
        const mean = bins.reduce((a, b) => a + b) / bins.length;
        assert.ok(Math.abs(mean - target) < 0.01 * 7.5, `mean ${mean} against ${target}`);
        for (const v of bins) assert.ok(Math.abs(v - mean) < 0.02 * 7.5, `bin ${v} against ${mean}`);
    }
});

test('with vacuum the potential profile holds the voltage and does not depend on the gap', () => {
    const [a, b] = [20, 60].map(vacuum => {
        const scene = createWaterSlab({ ...LR_BOX, width: LR_BOX.width + vacuum, vacuum, coulomb: 'ewald', waterDensity: 0, cpmSites: 'all', electrodeMode: 'frozen', potential: 15, seed: 1 });
        scene.sample();
        return scene.potentialProfile().slice(vacuum, vacuum + 2 * LR_BOX.width);
    });
    a.forEach((v, i) => assert.ok(Math.abs(v - b[i]) < 0.02, `bin ${i}: ${v} ${b[i]}`));
    assert.ok(Math.abs(a[4] - a[a.length - 5] - 15) < 1.5, `${a[4]} ${a[a.length - 5]}`);
});

test('Long-range coulomb rejects uniform mode, charge mode without vacuum, recentered electrodes and unknown solvers', () => {
    assert.throws(() => createWaterSlab({ ...LR_BOX, coulomb: 'pppm', chargeMode: 'uniform' }), RangeError);
    assert.throws(() => createWaterSlab({ ...LR_BOX, coulomb: 'ewald', chargeMode: 'charge' }), RangeError);
    assert.throws(() => createWaterSlab({ ...LR_BOX, vacuum: 20 }), /long-range/);
    assert.throws(() => createWaterSlab({ ...LR_BOX, coulomb: 'pppm', vacuum: 2 }), /coulombCutoff/);
    assert.throws(() => createWaterSlab({ ...LR_BOX, coulomb: 'p3m' }), RangeError);
    assert.throws(() => createWaterSlab({ ...LR_BOX, coulomb: 'ewald', electrodeMode: 'recenter' }), RangeError);
    const scene = createWaterSlab({ ...LR_BOX, coulomb: 'ewald' });
    assert.throws(() => scene.setElectrodeMode('recenter'), RangeError);
});

test('createWaterSlab and createElectrodeSlab reject unknown options and accept the hero input', () => {
    assert.throws(() => createWaterSlab({ ...BOX, temprature: 350 }), { name: 'RangeError', message: /temprature.*temperature/s });
    assert.throws(() => createWaterSlab({ ...BOX, ionScale: 1 }), /was removed/);
    assert.throws(() => createElectrodeSlab({ ...BOX, temprature: 350 }), /temprature/);
    const slab = createWaterSlab({
        ...BOX, dt: 2, maxSpeed: 0.2, healSteps: 50, electrodeMode: 'anchored', chargeMode: 'potential', potential: 0,
        temperature: 300, cursorCharge: 0, cursorCutoff: 12, forceField: { pairs: { ...WATER_SLAB_FF.pairs } }, window: 10, start: null,
    });
    assert.ok(slab.store.count > 0);
});

test('the rebuilt slab matches the old one statistically', () => {
    const reference = JSON.parse(readFileSync(statisticsFile, 'utf8'));
    for (const thermostat of STAT_THERMOSTATS) {
        const want = summarize(reference[thermostat]), got = summarize(runStatistics(thermostat));
        for (const [key, [m, se]] of Object.entries(want.T)) {
            const [m2, se2] = got.T[key], sigma = Math.hypot(se, se2);
            assert.ok(Math.abs(m2 - m) <= 3 * sigma, `${thermostat} ${key}: ${m2} against ${m} (3 sigma ${3 * sigma})`);
        }
        // Coarse profile bins: within 3 combined standard errors plus 0.1, with at most 10% of bins outside
        for (const key of ['water', 'Na', 'Cl']) {
            const bad = want[key].filter(([m, se], k) => Math.abs(got[key][k][0] - m) > 3 * Math.hypot(se, got[key][k][1]) + 0.1);
            assert.ok(bad.length <= 0.1 * want[key].length, `${thermostat} ${key}: ${bad.length} of ${want[key].length} bins outside`);
        }
    }
});

test('relax restores thermostats, dt, caps and time', () => {
    const scene = createWaterSlab({ ...BOX });
    for (let k = 0; k < 10; k++) scene.step();
    const { sim } = scene, before = { thermostats: [...sim.thermostats], dt: sim.dt, maxSpeed: sim.maxSpeed, maxOmega: scene.state.maxOmega, timeFs: scene.timeFs };
    const check = () => {
        assert.deepEqual(sim.thermostats, before.thermostats);
        assert.deepEqual([sim.dt, sim.maxSpeed, scene.state.maxOmega, scene.timeFs], [before.dt, before.maxSpeed, before.maxOmega, before.timeFs]);
    };
    const epoch = scene.energy().epoch;
    scene.relax(20);
    check();
    assert.ok(scene.energy().epoch > epoch);
    let calls = 0;
    scene.setBias(() => { if (++calls > 5) throw new Error('stop'); });
    assert.throws(() => scene.relax(20), /stop/);
    check();
});

test('any thermostat can drive the slab', () => {
    const kinds = ['csvr', 'langevin', 'csvr/regional', 'nose-hoover', new CSVRThermostat({ temperature: 300, tau: 50 }),
        [new LangevinThermostat({ temperature: 300, gamma: 0.01 }), new BerendsenThermostat({ temperature: 300, tau: 200 })]];
    for (const thermostat of kinds) {
        const scene = createWaterSlab({ ...BOX, thermostat });
        for (let k = 0; k < 200; k++) scene.step();
        const { x, y, vx, vy, count } = scene.store;
        for (let i = 0; i < count; i++) assert.ok(Number.isFinite(x[i] + y[i] + vx[i] + vy[i]), `${thermostat}: atom ${i}`);
        assert.ok(Object.values(scene.temperatures()).every(Number.isFinite));
    }
    assert.throws(() => createWaterSlab({ ...BOX, thermostat: 'andersen' }), /thermostat/);
});

test('lj/sf/coul/dsf on the water slab\'s atoms gives the scene\'s forces and energy', () => {
    const scene = createWaterSlab({ width: 70, height: 34, seed: 3, chargeMode: 'uniform' });
    const { input, toInput } = slabAsInput(scene);
    const sim = createSystem(input);
    sim.refresh();
    const pairs = sim.forces.find(f => f.constructor.name === 'PackedPairForce');
    for (const [s, f] of [[scene.sim, scene.pairs], [sim, pairs]]) { s.store.resetForces(); f.apply(s.store, s); }
    let scale = 0, worst = 0;
    for (let i = 0; i < scene.store.count; i++) scale = Math.max(scale, Math.abs(scene.store.fx[i]), Math.abs(scene.store.fy[i]));
    for (let i = 0; i < scene.store.count; i++) {
        const j = toInput[i];
        worst = Math.max(worst, Math.abs(scene.store.fx[i] - sim.store.fx[j]), Math.abs(scene.store.fy[i] - sim.store.fy[j]));
    }
    assert.ok(worst < 1e-9 * scale, `force differs by ${worst} (scale ${scale})`);
    const e = f => { const u = f.potentialEnergy(f === pairs ? sim.store : scene.store, f === pairs ? sim : scene.sim); return u.coulomb + u.lj; };
    const e0 = e(scene.pairs);
    assert.ok(Math.abs(e(pairs) - e0) < 1e-9 * Math.abs(e0), `energy ${e(pairs)} vs ${e0}`);
});

test('the water slab is built from its createSystem input', () => {
    const options = { width: 70, height: 34, seed: 3 };
    const { input } = waterSlabInput(options);
    const sim = createSystem(input), scene = createWaterSlab(options);
    const counts = s => { const c = {}; for (let i = 0; i < s.count; i++) c[s.species[i]] = (c[s.species[i]] ?? 0) + 1; return c; };
    assert.equal(scene.store.count, sim.store.count);
    assert.deepEqual(counts(scene.store), counts(sim.store));
    assert.deepEqual(scene.sim.forces.map(f => f.constructor.name), [...sim.forces.map(f => f.constructor.name), 'KinematicSite']);
    assert.ok(createWaterSlab({ ...options, temperature: 0 }).sim.thermostats.every(t => t.temperature === 0));
});

test('setThermostat swaps the thermostats of the running scene and starts a new energy epoch', () => {
    const scene = createWaterSlab(BOX);
    for (let k = 0; k < 20; k++) scene.step();
    scene.setTemperature(350);
    const x = Float64Array.from(scene.store.x), vx = Float64Array.from(scene.store.vx), epoch = scene.energy().epoch;
    scene.setThermostat('langevin');
    assert.ok(scene.sim.thermostats.length > 0);
    for (const t of scene.sim.thermostats) assert.ok(t instanceof LangevinThermostat && t.temperature === 350);
    assert.equal(scene.state.thermostat, 'langevin');
    assert.equal(scene.thermostat, scene.sim.thermostats[0]);
    assert.deepEqual(Float64Array.from(scene.store.x), x);
    assert.deepEqual(Float64Array.from(scene.store.vx), vx);
    assert.equal(scene.energy().epoch, epoch + 1);
    assert.throws(() => scene.setThermostat('berendsen'), RangeError);
});

test('setThermostat takes and keeps tau, gamma and ionGamma', () => {
    const scene = createWaterSlab(BOX);
    scene.setThermostat('nose-hoover', { tau: 250 });
    assert.equal(scene.thermostat.tau, 250);
    scene.setThermostat('langevin', { gamma: 0.02, ionGamma: 0.04 });
    assert.deepEqual(scene.sim.thermostats.map(t => t.gamma), [0.02, 0.04]);
    scene.setThermostat('csvr');
    assert.ok(scene.sim.thermostats.every(t => t.tau === 250));
    assert.deepEqual([scene.state.tau, scene.state.gamma, scene.state.ionGamma], [250, 0.02, 0.04]);
    assert.throws(() => scene.setThermostat('csvr', { tau: 0 }), RangeError);
    assert.throws(() => scene.setThermostat('csvr', { damp: 50 }), /unknown option/);
    assert.equal(scene.state.tau, 250);
});

test('setChargeMode uncharges the gold and turns constant potential back on', () => {
    const scene = createWaterSlab({ ...BOX, potential: 9.2 }), gold = () => Float64Array.from(scene.store.charge.subarray(0, scene.nAu));
    for (let k = 0; k < 20; k++) scene.step();
    scene.setChargeMode('uniform');
    const zero = new Float64Array(scene.nAu);
    scene.setPotential(20);
    for (let k = 0; k < 20; k++) scene.step();
    assert.deepEqual(gold(), zero);
    assert.equal(scene.capacitance(), null);
    scene.setChargeMode('potential');
    scene.step();
    assert.notDeepEqual(gold(), zero);
    assert.equal(scene.cpm.potential, 20);
    assert.throws(() => createWaterSlab({ ...BOX, chargeMode: 'uniform' }).setChargeMode('potential'), /constant potential/);
});

test('setChargeScale scales the water charges, and the ions when asked, from their values at build', () => {
    const scene = createWaterSlab(BOX), { charge } = scene.store, [o] = scene.water.o, [h] = scene.water.h, ion = scene.nAu;
    const [qO, qH, qIon] = [charge[o], charge[h], charge[ion]], u = scene.potentialEnergy(), epoch = scene.energy().epoch;
    scene.setChargeScale(1.2);
    assert.deepEqual([charge[o], charge[h], charge[ion]], [1.2 * qO, 1.2 * qH, qIon]);
    assert.notEqual(scene.potentialEnergy(), u);
    assert.equal(scene.energy().epoch, epoch + 1);
    scene.setChargeScale(0.8, { ions: true });
    assert.deepEqual([charge[o], charge[h], charge[ion]], [0.8 * qO, 0.8 * qH, 0.8 * qIon]);
    assert.throws(() => scene.setChargeScale(-1), RangeError);
});
