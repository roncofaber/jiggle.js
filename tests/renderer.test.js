import test from 'node:test';
import assert from 'node:assert/strict';
import { normalizeLook } from '../src/renderers/look.js';
import { spriteFor, packAtlas, SpriteSet } from '../src/renderers/sprites.js';
import { compileMarks, buildFrame, createFrame } from '../src/renderers/frame.js';
import { ParticleStore } from '../src/core/ParticleStore.js';
import { createSystem } from '../src/index.js';
import { makeCanvas, fakeContext } from './helpers/canvas.js';

test('rejects unknown keys, marks, channels and encodings', () => {
    assert.throws(() => normalizeLook({ marks: [], colour: 1 }), /unknown key 'colour'; accepted: background, referenceScale, marks/);
    assert.throws(() => normalizeLook({ marks: [{ mark: 'blob' }] }), /unknown mark 'blob'; accepted: disc, square, triangle, glow, links, box/);
    assert.throws(() => normalizeLook({ marks: [{ mark: 'disc', colour: 'red' }] }), /marks\[0\] \(disc\): unknown key 'colour'/);
    assert.throws(() => normalizeLook({ marks: [{ mark: 'disc', fill: { by: 'mass' } }] }), /fill: unknown by 'mass'; accepted: species, property, charge/);
    assert.throws(() => normalizeLook({ marks: [{ mark: 'disc', strokeWidth: { by: 'species', values: {} } }] }), /strokeWidth takes a constant/);
    assert.throws(() => normalizeLook({ marks: [{ mark: 'disc', select: { type: 'O' } }] }), /select: unknown key 'type'/);
    assert.throws(() => normalizeLook({ marks: [{ mark: 'links' }] }), /within \(Å\) is required/);
    assert.throws(() => normalizeLook({ marks: [{ mark: 'disc', points: [[0, 0]], fill: { by: 'charge', values: {} } }] }), /points mark takes constants only/);
});

test('normalizes constants and encodings', () => {
    const look = normalizeLook({
        background: '#123456',
        marks: [
            { mark: 'disc', select: { species: 'O' }, wobble: { amplitude: 0.8 } },
            { mark: 'glow', opacity: { by: 'charge', normalize: { fraction: 0.5 } } },
        ],
    });
    assert.equal(look.referenceScale, 0);
    const [disc, glow] = look.marks;
    assert.deepEqual(disc.select, { species: ['O'] });
    assert.equal(disc.channels.fill, '#ffffff');
    assert.equal(disc.channels.stroke, null);
    assert.deepEqual(disc.channels.wobble, { amplitude: 0.8, variants: 4, seed: 0 });
    assert.deepEqual(glow.channels.opacity, { by: 'charge', abs: true, normalize: { fraction: 0.5, smoothMs: 325, min: 0.005 }, cutoff: 0 });
});

test("sprite sizes and halves match today's makeSprite", () => {
    const s = spriteFor({ shape: 'disc', fill: '#f00', stroke: '#000', strokeWidth: 1.5, radius: 5, wobble: 0.8, shadow: 1.5 }, { dpr: 1.5, makeCanvas });
    const size = Math.ceil((2 * (5 + 0.8 + 1.5) + 4) * 1.5);
    assert.equal(s.canvas.width, size);
    assert.equal(s.half, size / 1.5 / 2);
    assert.equal(s.dw, size);
    const inset = spriteFor({ shape: 'disc', radius: 5, inset: 0.5 }, { dpr: 1, makeCanvas });
    assert.equal(inset.canvas.width, Math.ceil(2 * 4.5 + 4));
});

test('glow sprites are rasterised at half resolution and drawn at full size', () => {
    const s = spriteFor({ shape: 'glow', color: '#f00', radius: 10 }, { dpr: 2, makeCanvas });
    assert.equal(s.canvas.width, 20);
    assert.equal(s.dw, 40);
    assert.equal(s.half, 10);
});

test('atlas rects do not overlap and keep a gap', () => {
    const sprites = [30, 12, 12, 7, 40, 3, 22].map(w => ({ canvas: makeCanvas(w, w + 1) }));
    const { canvas, rects } = packAtlas(sprites, makeCanvas);
    assert.equal(rects.length, sprites.length);
    rects.forEach((a, i) => {
        assert.equal(a.w, sprites[i].canvas.width);
        assert.ok(a.x >= 2 && a.y >= 2 && a.x + a.w <= canvas.width - 2 && a.y + a.h <= canvas.height - 2, 'inside with padding');
        rects.forEach((b, j) => {
            if (j <= i) return;
            const apart = a.x + a.w + 2 <= b.x || b.x + b.w + 2 <= a.x || a.y + a.h + 2 <= b.y || b.y + b.h + 2 <= a.y;
            assert.ok(apart, `rects ${i} and ${j} overlap`);
        });
    });
});

function storeOf(atoms) {
    const s = new ParticleStore(4);
    for (const a of atoms) s.add({ radius: 1, mass: 1, species: 'A', ...a });
    return s;
}

// Compiles a look for a store and builds frames from it; inst(k) is sprite instance k as
// [dx, dy, dw, dh, sx, sy, sw, sh, alpha, angle, sprite id].
function framer(look, atoms, { width = 20, height = 10, periodicX = false, periodicY = false, scale = 10, dpr = 1, origin = { x: 0, y: 0 }, store } = {}) {
    const src = { store: store ?? storeOf(atoms), width, height, periodicX, periodicY };
    const view = { scale, dpr, origin };
    const sprites = new SpriteSet({ dpr, makeCanvas });
    const compiled = compileMarks(normalizeLook(look), src, view, sprites);
    sprites.pack();
    const out = createFrame();
    const f = {
        src, sprites, out,
        build(elapsedMs = 16) { buildFrame(compiled, src, view, elapsedMs, out, sprites); return f; },
        inst: k => Array.from(out.sprites.subarray(11 * k, 11 * k + 11)),
        line: k => Array.from(out.lines.subarray(5 * k, 5 * k + 5)),
        rectOf: k => f.inst(k).slice(4, 8).join(','),
    };
    return f.build();
}

const disc = (extra = {}) => ({ marks: [{ mark: 'disc', ...extra }] });

test('selects by species, kinematic, fixed and indices', () => {
    const store = storeOf([{ species: 'O' }, { species: 'H' }, { species: 'Na', fixed: 1 }, { species: 'P' }]);
    store.kinematic[3] = 1;
    const count = select => framer(disc({ select }), null, { store }).out.nSprites;
    assert.equal(count(undefined), 4);
    assert.equal(count({ species: 'O' }), 1);
    assert.equal(count({ fixed: true }), 1);
    assert.equal(count({ kinematic: false }), 3);
    assert.equal(count({ indices: [0, 1] }), 2);
    assert.equal(count({ species: ['O', 'H'], indices: [1, 2] }), 1);
});

test('copies across periodic edges only where periodic', () => {
    const edge = [{ x: 0.1, y: 5 }];
    assert.equal(framer(disc(), edge, { periodicY: true }).out.nSprites, 1);
    const f = framer(disc(), edge, { periodicX: true });
    assert.equal(f.out.nSprites, 2);
    assert.equal(f.inst(1)[0] - f.inst(0)[0], 200);
    assert.equal(framer(disc(), [{ x: 0.1, y: 9.95 }], { periodicX: true, periodicY: true }).out.nSprites, 4);
});

test('snaps to whole device pixels', () => {
    const atoms = Array.from({ length: 20 }, (_, k) => ({ x: 0.37 + k * 0.91, y: 1.13 + k * 0.41 }));
    const f = framer(disc({ radius: 0.7 }), atoms, { scale: 4.37, dpr: 1.5, origin: { x: 3.3, y: 0 } });
    const half = f.sprites.list[0].half;
    for (let k = 0; k < atoms.length; k++) {
        const [dx, dy] = f.inst(k);
        assert.equal(dx, Math.round((atoms[k].x * 4.37 - half + 3.3) * 1.5));
        assert.equal(dy, Math.round((atoms[k].y * 4.37 - half) * 1.5));
    }
});

test('glow follows the sign of the charge each frame', () => {
    const look = { marks: [{ mark: 'glow', color: { by: 'charge', values: { positive: '#f00', negative: '#00f' } } }] };
    const f = framer(look, [{ x: 5, y: 5, charge: 0.5 }]);
    const positive = f.rectOf(0);
    f.src.store.charge[0] = -0.5;
    f.build();
    assert.notEqual(f.rectOf(0), positive);
    f.src.store.charge[0] = 0;
    assert.equal(f.build().out.nSprites, 0);
});

test('glow opacity uses the smoothed running maximum', () => {
    const look = { marks: [{ mark: 'glow', opacity: { by: 'charge', normalize: { fraction: 0.35, smoothMs: 325, min: 0.005 }, cutoff: 0.02 } }] };
    const f = framer(look, [{ x: 5, y: 5, charge: 0.1 }, { x: 15, y: 5, charge: -0.01 }]);
    assert.ok(Math.abs(f.inst(0)[8] - 1) < 1e-6);
    assert.ok(Math.abs(f.inst(1)[8] - 0.01 / 0.035) < 1e-6);
    f.src.store.charge[0] = 0.2;
    f.build(325);
    const full = 0.35 * (0.1 + (1 - Math.exp(-1)) * 0.1);
    assert.ok(Math.abs(f.inst(1)[8] - 0.01 / full) < 1e-6);
    f.src.store.charge[1] = 0.0005;
    assert.equal(f.build().out.nSprites, 1);
});

test('lattice state picks the sprite each frame', () => {
    const store = storeOf([{ x: 5, y: 5 }]);
    store.addProperty('state', { type: 'int', value: 1 });
    const look = { marks: [{ mark: 'square', fill: { by: 'property', name: 'state', values: { 1: '#f00', '-1': '#00f' } } }] };
    const f = framer(look, null, { store });
    const up = f.rectOf(0);
    store.properties.state[0] = -1;
    assert.notEqual(f.build().rectOf(0), up);
    store.properties.state[0] = 1;
    assert.equal(f.build().rectOf(0), up);
});

test('radius by store scales the instance about its centre', () => {
    const f = framer(disc({ radius: { by: 'radius' } }), [{ x: 5, y: 5, radius: 1 }, { x: 10, y: 5, radius: 2 }]);
    const s = f.sprites.list[0];
    assert.equal(f.sprites.list.length, 1);
    assert.equal(f.inst(1)[2], s.dw);
    assert.equal(f.inst(0)[2], s.dw / 2);
    assert.equal(f.inst(0)[0], Math.round(5 * 10 - s.half / 2));
});

test('angle by velocity', () => {
    const f = framer({ marks: [{ mark: 'triangle', angle: { by: 'velocity' } }] }, [{ x: 5, y: 5, vx: 0, vy: 2 }]);
    assert.ok(Math.abs(f.inst(0)[9] - Math.PI / 2) < 1e-6);
});

test('points marks draw fixed positions', () => {
    const f = framer({ marks: [{ mark: 'disc', points: [[1, 2], [3, 4]] }] }, [{ x: 5, y: 5 }]);
    assert.equal(f.out.nSprites, 2);
    const half = f.sprites.list[0].half;
    assert.deepEqual(f.inst(1).slice(0, 2), [Math.round(30 - half), Math.round(40 - half)]);
});

test('links within distance with minimum image, fading', () => {
    const look = { marks: [{ mark: 'links', within: 2, opacity: 0.5, color: '#0f0', width: 1.5 }] };
    const atoms = [{ x: 0.5, y: 5 }, { x: 19.5, y: 5 }, { x: 10, y: 5 }, { x: 13, y: 5 }];
    assert.equal(framer(look, atoms).out.nLines, 0);
    const f = framer(look, atoms, { periodicX: true });
    assert.equal(f.out.nLines, 2);
    assert.ok(Math.abs(f.line(0)[4] - 0.25) < 1e-9);
    const [x0, , x1] = f.line(0);
    assert.equal(Math.abs(x1 - x0), 10);
    assert.deepEqual(f.out.batches.map(b => [b.kind, b.count, b.color, b.width]), [['lines', 2, '#0f0', 1.5]]);
});

test('box draws four lines between sprite batches in mark order', () => {
    const look = { marks: [{ mark: 'disc', select: { species: 'A' } }, { mark: 'box', color: '#fff', width: 2 }, { mark: 'disc', select: { species: 'B' } }] };
    const f = framer(look, [{ x: 5, y: 5 }, { x: 6, y: 5, species: 'B' }]);
    assert.deepEqual(f.out.batches.map(b => [b.kind, b.start, b.count]), [['sprites', 0, 1], ['lines', 0, 4], ['sprites', 1, 1]]);
});

test('invisible marks draw nothing', () => {
    assert.equal(framer(disc({ visible: false }), [{ x: 5, y: 5 }]).out.nSprites, 0);
});

const { CanvasRenderer } = await import('../src/renderers/CanvasRenderer.js');

function fakeGl() {
    const calls = [];
    let n = 0, lost = false;
    return new Proxy({}, {
        get(target, key) {
            if (typeof key !== 'string') return undefined;
            if (key === 'calls') return calls;
            if (key === 'lose') return v => { lost = v; };
            if (key === 'isContextLost') return () => lost;
            if (/^[A-Z][A-Z_0-9]*$/.test(key)) return key.length;
            if (key === 'getShaderParameter' || key === 'getProgramParameter') return () => true;
            if (key === 'getUniformLocation') return () => ({ id: ++n });
            return (...args) => { calls.push({ name: key, args }); return { id: ++n }; };
        },
    });
}

function glCanvas(gl) {
    const handlers = {};
    return {
        width: 200, height: 100, handlers,
        getContext: type => (type === 'webgl2' ? gl : null),
        addEventListener: (type, fn) => { handlers[type] = fn; },
        removeEventListener: (type) => { delete handlers[type]; },
    };
}

function canvas2d() {
    const c = { width: 200, height: 100 };
    const ctx = fakeContext(c);
    c.getContext = type => (type === '2d' ? ctx : null);
    c.ctx = ctx;
    return c;
}

const sourceOf = atoms => ({ store: storeOf(atoms), width: 20, height: 10 });
const twoAtoms = () => sourceOf([{ x: 5, y: 5 }, { x: 10, y: 5, species: 'B' }]);
const draws = ctx => ctx.calls.filter(c => c.name === 'drawImage');

test('auto falls back when webgl2 is null', () => {
    const c = canvas2d();
    const r = new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas });
    assert.equal(r.backend, 'canvas2d');
    r.render(twoAtoms());
    assert.equal(draws(c.ctx).length, 2);
    assert.throws(() => new CanvasRenderer(canvas2d(), { look: disc(), scale: 10, backend: 'webgl2', makeCanvas }), /WebGL2 is not available/);
});

test('auto takes the 2D canvas when WebGL2 is software-rendered', () => {
    const probe = renderer => (w, h) => {
        const c = makeCanvas(w, h);
        if (w === 1 && h === 1) c.getContext = type => (type === 'webgl2' ? { RENDERER: 1, getExtension: () => null, getParameter: () => renderer } : null);
        return c;
    };
    const gl = fakeGl(), c = Object.assign(glCanvas(gl), { width: 200, height: 100 });
    const ctx = fakeContext(c);
    c.getContext = type => (type === 'webgl2' ? gl : ctx);
    assert.equal(new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas: probe('ANGLE (Google, Vulkan 1.3.0 (SwiftShader Device (Subzero)))') }).backend, 'canvas2d');
    assert.equal(new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas: probe('llvmpipe (LLVM 15.0.7, 256 bits)') }).backend, 'canvas2d');
    assert.equal(new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas: probe('ANGLE (NVIDIA GeForce RTX 4090)') }).backend, 'webgl2');
    assert.equal(new CanvasRenderer(c, { look: disc(), scale: 10, backend: 'webgl2', makeCanvas: probe('llvmpipe') }).backend, 'webgl2');
});

test('the probe asks for the debug renderer extension only where RENDERER is masked, and leaves its context alone', () => {
    const asked = [];
    const probe = (masked, unmasked) => (w, h) => {
        const c = makeCanvas(w, h);
        if (w === 1 && h === 1) c.getContext = type => (type === 'webgl2' ? {
            RENDERER: 1,
            getExtension: name => { asked.push(name); return name === 'WEBGL_debug_renderer_info' ? { UNMASKED_RENDERER_WEBGL: 2 } : { loseContext() {} }; },
            getParameter: p => (p === 1 ? masked : unmasked),
        } : null);
        return c;
    };
    const gl = fakeGl(), c = Object.assign(glCanvas(gl), { width: 200, height: 100 });
    const ctx = fakeContext(c);
    c.getContext = type => (type === 'webgl2' ? gl : ctx);
    assert.equal(new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas: probe('llvmpipe', null) }).backend, 'canvas2d');
    assert.deepEqual(asked, []);
    assert.equal(new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas: probe('WebKit WebGL', 'SwiftShader') }).backend, 'canvas2d');
    assert.deepEqual(asked, ['WEBGL_debug_renderer_info']);
});

test('canvas2d draws one drawImage per instance, each from its own sprite, on whole pixels', () => {
    const c = canvas2d();
    const look = { background: '#123', marks: [{ mark: 'disc', fill: { by: 'species', values: { A: '#f00', B: '#00f' } } }] };
    const r = new CanvasRenderer(c, { look, scale: 10, makeCanvas });
    r.render(twoAtoms());
    const blits = draws(c.ctx);
    assert.equal(blits.length, 2);
    assert.equal(new Set(blits.map(b => b.args[0])).size, 2);
    assert.deepEqual(blits.map(b => b.args.length), [3, 3]);
    assert.deepEqual(blits[0].args.slice(1), [Math.round(50 - r._sprites.list[0].half), Math.round(50 - r._sprites.list[0].half)]);
    assert.equal(c.ctx.calls.find(k => k.name === 'fillRect').fill, '#123');
});

test('webgl2 uploads instances and draws one instanced call per batch', () => {
    const gl = fakeGl();
    const look = { background: '#123', marks: [{ mark: 'disc', select: { species: 'A' } }, { mark: 'box' }, { mark: 'disc', select: { species: 'B' } }] };
    const r = new CanvasRenderer(glCanvas(gl), { look, scale: 10, makeCanvas });
    assert.equal(r.backend, 'webgl2');
    r.render(twoAtoms());
    const named = name => gl.calls.filter(c => c.name === name);
    assert.deepEqual(named('drawArraysInstanced').map(c => c.args[3]), [1, 4, 1]);
    assert.equal(named('texImage2D').length, 1);
    assert.ok(named('bufferData').length >= 2);
});

test('survives context loss', () => {
    const gl = fakeGl(), c = glCanvas(gl);
    const r = new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas });
    const count = name => gl.calls.filter(k => k.name === name).length;
    r.render(twoAtoms());
    const programs = count('createProgram');
    gl.lose(true);
    c.handlers.webglcontextlost({ preventDefault() {} });
    const before = count('drawArraysInstanced');
    r.render(twoAtoms());
    assert.equal(count('drawArraysInstanced'), before);
    gl.lose(false);
    c.handlers.webglcontextrestored({});
    r.render(twoAtoms());
    assert.equal(count('createProgram'), 2 * programs);
    assert.equal(count('drawArraysInstanced'), before + 1);
    assert.equal(count('texImage2D'), 2);
});

test('setMark patches a mark', () => {
    const c = canvas2d();
    const look = { marks: [{ id: 'cursor', mark: 'disc', select: { species: 'B' }, visible: false }] };
    const r = new CanvasRenderer(c, { look, scale: 10, makeCanvas });
    r.render(twoAtoms());
    assert.equal(draws(c.ctx).length, 0);
    r.setMark('cursor', { visible: true, glyph: '+' });
    r.render(twoAtoms());
    assert.equal(draws(c.ctx).length, 1);
    assert.throws(() => r.setMark('nope', { visible: true }), /no mark with id 'nope'/);
    assert.throws(() => r.setMark('cursor', { colour: 'red' }), /unknown key 'colour'/);
});

test('setLook validates and keeps the old look on error', () => {
    const c = canvas2d();
    const r = new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas });
    assert.throws(() => r.setLook({ marks: [{ mark: 'blob' }] }), /unknown mark 'blob'/);
    r.render(twoAtoms());
    assert.equal(draws(c.ctx).length, 2);
});

test('recompiles when the count changes', () => {
    const c = canvas2d();
    const r = new CanvasRenderer(c, { look: disc(), scale: 10, makeCanvas });
    const src = twoAtoms();
    r.render(src);
    src.store.add({ x: 15, y: 5, radius: 1, mass: 1 });
    r.render(src);
    assert.equal(draws(c.ctx).length, 5);
    src.store.remove(0); src.store.remove(0);
    r.render(src);
    assert.equal(draws(c.ctx).length, 6);
});

test('stroke widths follow referenceScale down to a 1 px floor', () => {
    const strokes = (scale, referenceScale) => {
        const canvases = [];
        const make = (w, h) => { const c = makeCanvas(w, h); canvases.push(c); return c; };
        const look = normalizeLook({ referenceScale, marks: [{ mark: 'disc', stroke: '#000', strokeWidth: 1.5, glyph: '+', glyphWidth: 2 }] });
        compileMarks(look, { store: storeOf([{ x: 1, y: 1 }]) }, { scale, dpr: 1, origin: { x: 0, y: 0 } }, new SpriteSet({ makeCanvas: make }));
        return new Set(canvases.flatMap(c => c.contexts.flatMap(g => g.calls.filter(k => k.name === 'stroke').map(k => k.lineWidth))));
    };
    assert.deepEqual(strokes(8, 4), new Set([3, 4]));
    assert.deepEqual(strokes(2, 4), new Set([1]));
    assert.deepEqual(strokes(2, 0), new Set([1.5, 2]));
});

test('a glow takes a constant opacity', () => {
    const f = framer({ marks: [{ mark: 'glow', color: '#f00', opacity: 0.5 }] }, [{ x: 5, y: 5 }]);
    const g = f.sprites.list[0].canvas.contexts[0];
    assert.equal(g.calls.find(k => k.name === 'fillRect').alpha, 0.5);
});

test('a different store with the same count and topology version recompiles', () => {
    const c = canvas2d();
    const look = { marks: [{ mark: 'disc', fill: { by: 'species', values: { A: '#f00', B: '#00f' } } }] };
    const r = new CanvasRenderer(c, { look, scale: 10, makeCanvas });
    const fills = () => draws(c.ctx).map(d => d.args[0].contexts[0].calls.find(k => k.name === 'fill').fill);
    r.render(sourceOf([{ x: 5, y: 5 }, { x: 10, y: 5 }]));
    c.ctx.calls.length = 0;
    r.render(sourceOf([{ x: 5, y: 5, species: 'B' }, { x: 10, y: 5, species: 'B' }]));
    assert.deepEqual(fills(), ['#00f', '#00f']);
});

test('a species changed by the topology redraws at once, without a step, and again after a rollback', () => {
    const c = canvas2d();
    const look = { marks: [{ mark: 'disc', fill: { by: 'species', values: { A: '#f00', B: '#00f' } } }] };
    const r = new CanvasRenderer(c, { look, scale: 10, makeCanvas });
    const fills = () => draws(c.ctx).map(d => d.args[0].contexts[0].calls.find(k => k.name === 'fill').fill);
    const sim = createSystem({
        box: { width: 20, height: 10 }, pair: { style: 'lj/cut', cutoff: 4 },
        forceField: { A: { mass: 12, epsilon: 0.1, sigma: 3 }, B: { mass: 14, epsilon: 0.1, sigma: 2 } }, atoms: [{ species: 'A', x: 5, y: 5 }, { species: 'A', x: 12, y: 5 }],
    });
    r.render(sim);
    const draw = () => { c.ctx.calls.length = 0; r.render(sim); return fills(); };
    const radius = () => [...sim.store.radius.subarray(0, 2)];
    sim.topology.setSpecies(0, 'B');
    assert.deepEqual(draw(), ['#00f', '#f00']);
    assert.deepEqual(radius(), [1, 1.5]);
    const tx = sim.topology.begin();
    tx.setSpecies(1, 'B');
    assert.deepEqual(draw(), ['#00f', '#00f']);
    tx.rollback();
    assert.deepEqual(draw(), ['#00f', '#f00']);
    assert.deepEqual(radius(), [1, 1.5]);
});

test('a property the store does not have is refused', () => {
    const r = new CanvasRenderer(canvas2d(), { look: { marks: [{ mark: 'disc', fill: { by: 'property', name: 'stat', values: { 1: '#f00' } } }] }, scale: 10, makeCanvas });
    assert.throws(() => r.render(twoAtoms()), /property 'stat'/);
});
