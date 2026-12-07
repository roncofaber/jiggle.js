import test from 'node:test';
import assert from 'node:assert/strict';
import { waterSlabLook, WATER_SLAB_PALETTE, WATER_SLAB_SIZES } from '../src/scenes/waterSlabLook.js';
import { WATER_SLAB_FF } from '../src/scenes/forcefields.js';
import { createWaterSlabScene } from '../src/mount/scenes/waterSlab.js';
import { makeCanvas, fakeContext } from './helpers/canvas.js';

// The scene's renderer draws its sprites on OffscreenCanvas; in Node the fake stands in.
globalThis.OffscreenCanvas ??= class { constructor(w, h) { return makeCanvas(w, h); } };

const SMALL = { layout: { boxWidth: 70, boxHeight: 34, minHeightPx: 0, maxHeightPx: 1e9 }, seed: 7 };
const slabScene = (hooks) => createWaterSlabScene(SMALL, { cssWidth: 280, dpr: 1 }, hooks);

function canvas2d() {
    const c = { width: 280, height: 140 };
    const ctx = fakeContext(c);
    c.getContext = type => (type === '2d' ? ctx : null);
    c.ctx = ctx;
    return c;
}
const blits = c => c.ctx.calls.filter(k => k.name === 'drawImage');

test('every site but the hidden cursor is drawn, and a site at the y edge also across it', async () => {
    const scene = await slabScene();
    const { store, sim } = scene.slab;
    store.y[scene.slab.water.o[0]] = 0.1;
    const c = canvas2d();
    scene.renderer(c, {}, {}).draw({ elapsedMs: 16 });
    assert.ok(blits(c).length >= store.count - 1, `${blits(c).length} blits for ${store.count} sites`);
    const ys = blits(c).map(b => b.args[2]);
    const shift = sim.height * scene.layout.scale;
    assert.ok(ys.some(a => ys.some(b => Math.abs(b - a - shift) < 1.01)), 'no copy one box height away');
});

// The glyph strokes of the sprite drawn centred at (x, y) px: 2 moveTo for '+', 1 for '-', 0 for none.
function glyphAt(c, x, y) {
    const b = blits(c).findLast(k => Math.abs(k.args[1] + k.args[0].width / 2 - x) <= 1 && Math.abs(k.args[2] + k.args[0].height / 2 - y) <= 1);
    return b ? b.args[0].contexts[0].calls.filter(k => k.name === 'moveTo').length : null;
}

test('the cursor appears with the sign of its charge', async () => {
    const scene = await slabScene();
    const c = canvas2d(), r = scene.renderer(c, {}, {}), at = [30 * scene.layout.scale, 16 * scene.layout.scale];
    r.draw({ elapsedMs: 16 });
    assert.equal(glyphAt(c, ...at), null);
    scene.setProbe({ x: 30, y: 16 }, 1);
    scene.step();
    c.ctx.calls.length = 0;
    r.draw({ elapsedMs: 16 });
    assert.equal(glyphAt(c, ...at), 2);
    scene.calls.setCursorCharge(-1);
    c.ctx.calls.length = 0;
    r.draw({ elapsedMs: 16 });
    assert.equal(glyphAt(c, ...at), 1);
});

test("a wrapper's extendLook marks survive setLook, and drawExtras gets the extra canvases", async () => {
    const seen = [];
    const scene = await slabScene({
        extendLook: look => ({ ...look, marks: [...look.marks, { mark: 'square', points: [[1, 1], [2, 2], [3, 3]] }] }),
        drawExtras: (extras, slab, layout, { ready, dpr }) => seen.push([extras, slab === scene.slab, layout.scale, ready, dpr]),
    });
    const c = canvas2d(), strip = { name: 'strip' };
    const r = scene.renderer(c, { profiles: strip }, {});
    r.draw({ elapsedMs: 16 });
    const before = blits(c).length;
    c.ctx.calls.length = 0;
    r.setLook({ palette: { background: '#ffffff' } });
    r.draw({ elapsedMs: 16 });
    assert.equal(blits(c).length, before);
    assert.equal(c.ctx.calls.find(k => k.name === 'fillRect').fill, '#ffffff');
    r.drawExtras({ ready: true });
    r.resize({ dpr: 2 });
    r.drawExtras({ ready: false });
    assert.deepEqual(seen, [[{ profiles: strip }, true, scene.layout.scale, true, 1], [{ profiles: strip }, true, scene.layout.scale, false, 2]]);
});

test('palette and sizes override the defaults, and unknown keys are refused', () => {
    const look = waterSlabLook({ palette: { background: '#ffffff', Na: '#000000' }, sizes: { line: 3 }, forceField: WATER_SLAB_FF, cursorSigma: 4 });
    assert.equal(look.background, '#ffffff');
    const na = look.marks.find(m => m.select?.species === 'Na');
    assert.equal(na.fill, '#000000');
    assert.equal(na.strokeWidth, 3);
    assert.equal(look.marks.find(m => m.select?.species === 'Cl').fill, WATER_SLAB_PALETTE.Cl);
    assert.equal(WATER_SLAB_SIZES.line, 1.5);
    assert.throws(() => waterSlabLook({ palette: { bg: '#fff' }, forceField: WATER_SLAB_FF, cursorSigma: 4 }), /unknown option 'bg'/);
    assert.throws(() => waterSlabLook({ sizes: { profWater: 1 }, forceField: WATER_SLAB_FF, cursorSigma: 4 }), /unknown option 'profWater'/);
});
