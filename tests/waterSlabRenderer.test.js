import test from 'node:test';
import assert from 'node:assert/strict';
import { createWaterSlab, createWaterSlabRenderer, WATER_SLAB_THEME } from '../src/index.js';

const SCALE = 4;

function fakeContext() {
    const calls = [];
    const state = { globalAlpha: 1, fillStyle: null };
    const ctx = new Proxy(state, {
        get(target, key) {
            if (key in target) return target[key];
            if (key === 'calls') return calls;
            if (key === 'createRadialGradient' || key === 'createLinearGradient') return () => ({ addColorStop() {} });
            return (...args) => calls.push({ name: key, args, alpha: target.globalAlpha, fill: target.fillStyle, lineWidth: target.lineWidth });
        },
        set(target, key, value) { target[key] = value; return true; },
    });
    return ctx;
}

const makeCanvas = size => ({ width: size, height: size, getContext: () => fakeContext() });

function scene() {
    let s = 7;
    const random = Math.random;
    Math.random = () => { s = (Math.imul(1664525, s) + 1013904223) >>> 0; return s / 0x100000000; };
    try { return createWaterSlab({ width: 70, height: 34 }); } finally { Math.random = random; }
}

const spriteBlits = ctx => ctx.calls.filter(c => c.name === 'drawImage' && c.args.length === 3);
const haloBlits = ctx => ctx.calls.filter(c => c.name === 'drawImage' && c.args.length === 5);

test('every site is drawn, and a site at the y edge is also drawn across the boundary', () => {
    const sc = scene();
    const o = sc.water.o[0];
    sc.store.y[o] = 0.1;
    const ctx = fakeContext();
    createWaterSlabRenderer(ctx, sc, { scale: SCALE, makeCanvas }).draw();
    const blits = spriteBlits(ctx);
    assert.ok(blits.length >= sc.store.count, `${blits.length} blits for ${sc.store.count} sites`);
    const ys = blits.map(c => c.args[2]);
    const shift = sc.sim.height * SCALE;
    assert.ok(ys.some(a => ys.some(b => Math.abs(b - a - shift) < 1e-9)), 'no copy one box height away');
});

test('halos fainter than the minimum are not drawn', () => {
    const sc = scene();
    const q = sc.store.charge;
    for (let i = 0; i < sc.nAu; i++) q[i] = 0;
    let mid = 0;
    for (let i = 0; i < sc.nAu; i++) if (Math.abs(sc.store.y[i] - sc.sim.height / 2) < Math.abs(sc.store.y[mid] - sc.sim.height / 2)) mid = i;
    q[mid] = 0.1;
    const ctx = fakeContext();
    createWaterSlabRenderer(ctx, sc, { scale: SCALE, makeCanvas }).draw();
    assert.equal(haloBlits(ctx).length, 1);
});

test('with no theme the background is the default theme colour', () => {
    const ctx = fakeContext();
    createWaterSlabRenderer(ctx, scene(), { scale: SCALE, makeCanvas }).draw();
    const fill = ctx.calls.find(c => c.name === 'fillRect');
    assert.equal(fill.fill, WATER_SLAB_THEME.bg);
});

test('setTheme restyles the next draw, and a wobble gives each species several outline variants', () => {
    const ctx = fakeContext();
    const r = createWaterSlabRenderer(ctx, scene(), { scale: SCALE, makeCanvas });
    const sprites = () => new Set(spriteBlits(ctx).map(c => c.args[0])).size;
    r.draw();
    const plain = sprites();
    ctx.calls.length = 0;
    r.setTheme({ theme: { bg: '#FFFFFF' }, sizes: { wobble: 0.6 } });
    r.draw();
    assert.equal(ctx.calls.find(c => c.name === 'fillRect').fill, '#FFFFFF');
    assert.ok(sprites() >= 3 * plain, `${sprites()} sprites with wobble, ${plain} without`);
});

test('each species is drawn from the scene index lists', () => {
    const sc = scene();
    const blitsPerSprite = () => {
        const canvases = [];
        const ctx = fakeContext();
        createWaterSlabRenderer(ctx, sc, { scale: SCALE, makeCanvas: size => { const c = makeCanvas(size); canvases.push(c); return c; } }).draw();
        const count = c => spriteBlits(ctx).filter(b => b.args[0] === canvases[c]).length;
        return { Na: count(0), Cl: count(1) };
    };
    const before = blitsPerSprite();
    const moved = sc.indices.Cl[0];
    sc.indices = { ...sc.indices, Na: Int32Array.from([...sc.indices.Na, moved]), Cl: sc.indices.Cl.slice(1) };
    const after = blitsPerSprite();
    assert.ok(after.Na > before.Na && after.Cl < before.Cl, `Na ${before.Na} -> ${after.Na}, Cl ${before.Cl} -> ${after.Cl}`);
});

test('with a reference scale, stroke widths follow the zoom down to a 1 px floor', () => {
    const strokes = (scale, sizes) => {
        const contexts = [];
        const make = size => ({ width: size, height: size, getContext: () => { const g = fakeContext(); contexts.push(g); return g; } });
        createWaterSlabRenderer(fakeContext(), scene(), { scale, makeCanvas: make, sizes });
        return new Set(contexts.flatMap(g => g.calls.filter(c => c.name === 'stroke').map(c => c.lineWidth)));
    };
    assert.deepEqual(strokes(8, { line: 1.5, lineGlyph: 2, referenceScale: 4 }), new Set([3, 4]));
    assert.deepEqual(strokes(2, { line: 1.5, lineGlyph: 2, referenceScale: 4 }), new Set([1]));
    assert.deepEqual(strokes(2, { line: 1.5, lineGlyph: 2 }), new Set([1.5, 2]));
});

test('at a fractional zoom and pixel ratio every sprite and halo lands on whole device pixels', () => {
    const ctx = fakeContext();
    createWaterSlabRenderer(ctx, scene(), { scale: 4.37, dpr: 1.5, makeCanvas }).draw();
    const blits = ctx.calls.filter(c => c.name === 'drawImage');
    assert.ok(blits.length > 0);
    for (const { args: [, x, y] } of blits) assert.ok(Number.isInteger(x) && Number.isInteger(y), `blit at ${x}, ${y}`);
});

test('with side bands the box shifts right by offsetPx and drawn gold fills each band out past the canvas edge', () => {
    const sc = scene(), offsetPx = 60;
    const plain = fakeContext(), banded = fakeContext();
    createWaterSlabRenderer(plain, sc, { scale: SCALE, makeCanvas }).draw();
    createWaterSlabRenderer(banded, sc, { scale: SCALE, offsetPx, makeCanvas }).draw();
    const xs = ctx => spriteBlits(ctx).map(c => c.args[1]);
    const right = offsetPx + sc.sim.width * SCALE;
    assert.deepEqual(xs(plain).map(x => x + offsetPx), xs(banded).slice(0, xs(plain).length));
    const extra = xs(banded).slice(xs(plain).length);
    assert.ok(extra.some(x => x < 0) && extra.some(x => x > right - 10), 'backing gold reaches past both edges');
    assert.ok(extra.every(x => x < offsetPx || x > right - 20), 'backing gold stays in the bands');
});

