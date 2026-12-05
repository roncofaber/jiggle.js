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
            return (...args) => calls.push({ name: key, args, alpha: target.globalAlpha, fill: target.fillStyle });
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
