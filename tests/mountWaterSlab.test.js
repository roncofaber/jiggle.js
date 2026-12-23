import test from 'node:test';
import assert from 'node:assert/strict';
import { createWaterSlab, relaxGoldSlab, WATER_SLAB_FF } from '../src/index.js';
import { layout, createScene } from '../src/mount/scenes/waterSlab.js';

const originalRandom = Math.random;
test.beforeEach(() => {
    let s = 11;
    Math.random = () => { s = (Math.imul(1664525, s) + 1013904223) >>> 0; return s / 0x100000000; };
});
test.afterEach(() => { Math.random = originalRandom; });

const SMALL = { boxWidth: 70, boxHeight: 34, minHeightPx: 0, maxHeightPx: 200 };
const view = { cssWidth: 280, cssHeight: 0, dpr: 1 };

test('layout follows the hero rule: whole gold rows, at least 4 px per Å, height within limits', () => {
    const close = (a, b) => Math.abs(a - b) < 1e-9;
    const cases = [
        [375, { scale: 4, width: 93.75, height: 108.79193521821949, heightPx: 435.16774087287797 }],
        [820, { scale: 4, width: 205, height: 108.79193521821949, heightPx: 435.16774087287797 }],
        [1440, { scale: 7.024390243902439, width: 205, height: 73.50806433663479, heightPx: 516.3493299744102 }],
    ];
    for (const [cssWidth, want] of cases) {
        const got = layout({ cssWidth, cssHeight: 0, dpr: 1 });
        for (const k of Object.keys(want)) assert.ok(close(got[k], want[k]), `${cssWidth} px ${k}: ${got[k]} vs ${want[k]}`);
    }
});

test('past maxScale the box keeps its zoom and width and sits in the middle, with the rest as side bands', () => {
    const got = layout({ cssWidth: 2560 }, { maxScale: 7 });
    assert.deepEqual([got.scale, got.width, got.offsetPx], [7, 205, (2560 - 205 * 7) / 2]);
    assert.equal(layout({ cssWidth: 1440 }).offsetPx, 0);
});

test('layout stacks whole rows of the gold the scene will use', () => {
    const whole = (h, row) => Math.abs(h / row - Math.round(h / row)) < 1e-9;
    const gold = { ...WATER_SLAB_FF.Au, sigma: 2.8 };
    const row = relaxGoldSlab({ auLayers: 6, ljCutoff: 6, gold }).spacing;
    assert.ok(whole(layout({ cssWidth: 820 }, {}, { forceField: { Au: gold } }).height, row), 'custom gold');
    assert.ok(whole(layout({ cssWidth: 820 }, {}, { latticeA: 2.9 }).height, 2.9), 'given latticeA');
});

test('profiles are sampled every sampleEveryFs of simulated time', async () => {
    const scene = await createScene({ layout: SMALL, sampleEveryFs: 10 }, view);
    for (let k = 0; k < 400; k++) { scene.step(); scene.afterStep(); }
    assert.equal(scene.slab.profiles.water._filled, 400 * scene.dt / 10);
});

test('setTemperature ramps the target at rampKPerPs', async () => {
    const scene = await createScene({ layout: SMALL, temperature: 300, rampKPerPs: 50 }, view);
    scene.calls.setTemperature(400);
    for (let k = 0; k < 1000 / scene.dt; k++) { scene.step(); scene.afterStep(); }
    assert.ok(Math.abs(scene.observables().target - 350) < 1e-9);
});

test('a start given as an object is cropped to the laid-out box', async () => {
    const big = createWaterSlab({ width: 90, height: 60 });
    const scene = await createScene({ layout: SMALL, start: big.exportState() }, view);
    assert.equal(scene.fresh, false);
    assert.equal(scene.slab.sim.width, scene.layout.width);
    assert.ok(scene.slab.sim.height < 60);
});

test('the thermostat, charge mode and charge scale calls reach the running slab', async () => {
    const scene = await createScene({ layout: SMALL }, view);
    scene.calls.setThermostat('nose-hoover');
    scene.calls.setChargeScale(1.1);
    scene.calls.setChargeMode('uniform');
    assert.equal(scene.slab.state.thermostat, 'nose-hoover');
    assert.equal(scene.slab.state.chargeScale, 1.1);
    assert.equal(scene.slab.state.chargeMode, 'uniform');
});

test('a start URL that cannot be loaded starts fresh with a warning', async () => {
    const scene = await createScene({ layout: SMALL, start: 'data:application/json,nonsense' }, view);
    assert.equal(scene.fresh, true);
    assert.match(scene.warning, /could not be loaded/);
});
