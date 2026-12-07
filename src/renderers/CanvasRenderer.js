import { normalizeLook, normalizeMark } from './look.js';
import { SpriteSet, defaultMakeCanvas } from './sprites.js';
import { compileMarks, compileMark, buildFrame, createFrame } from './frame.js';
import { createCanvas2d } from './backends/canvas2d.js';
import { createWebgl2 } from './backends/webgl2.js';
import { rejectUnknown } from '../utils/validate.js';

const BACKENDS = ['auto', 'webgl2', 'canvas2d'];

function checkView(where, { scale, dpr, origin }) {
    if (!(Number.isFinite(scale) && scale > 0)) throw new RangeError(`${where}: scale (px/Å) needs a number > 0, got ${scale}`);
    if (!(Number.isFinite(dpr) && dpr > 0)) throw new RangeError(`${where}: dpr needs a number > 0, got ${dpr}`);
    if (!(origin && Number.isFinite(origin.x) && Number.isFinite(origin.y))) throw new RangeError(`${where}: origin needs { x, y } in CSS px`);
}

const SOFTWARE_GL = /swiftshader|llvmpipe|softpipe|software|basic render/i;

// WebGL2 drawn on the CPU is fill-bound and several times slower than the 2D canvas, so 'auto' asks a throwaway 1 px
// context for its renderer first: a canvas that has handed out a WebGL context cannot give a 2D one. The answer is
// kept per makeCanvas, so a page asks once.
const probed = new WeakMap();
function softwareGl(makeCanvas) {
    if (!probed.has(makeCanvas)) probed.set(makeCanvas, probeGl(makeCanvas));
    return probed.get(makeCanvas);
}

function probeGl(makeCanvas) {
    try {
        const gl = makeCanvas(1, 1).getContext('webgl2');
        if (!gl) return false;
        let name = String(gl.getParameter(gl.RENDERER) ?? '');
        // Chrome masks RENDERER and names the GPU only through the debug extension, which Firefox deprecates
        if (name === 'WebKit WebGL') {
            const info = gl.getExtension('WEBGL_debug_renderer_info');
            if (info) name = String(gl.getParameter(info.UNMASKED_RENDERER_WEBGL) ?? '');
        }
        return SOFTWARE_GL.test(name);
    } catch {
        return false;
    }
}

function openBackend(canvas, backend, opaque, makeCanvas) {
    if (backend === 'webgl2' || (backend === 'auto' && !softwareGl(makeCanvas))) {
        const gl = canvas.getContext('webgl2', { alpha: !opaque, antialias: false, premultipliedAlpha: true, depth: false, stencil: false });
        if (gl) return createWebgl2(canvas, gl, { makeCanvas });
        if (backend === 'webgl2') throw new Error('CanvasRenderer: WebGL2 is not available');
    }
    return createCanvas2d(canvas, { opaque });
}

// Draws a look description (see docs/reference.md#renderers) of a Simulation, or of any { store, width, height,
// boundary }, on WebGL2 or the 2D canvas.
export class CanvasRenderer {
    constructor(canvas, options = {}) {
        rejectUnknown('CanvasRenderer', options, ['look', 'scale', 'dpr', 'origin', 'backend', 'makeCanvas']);
        const { look, scale, dpr = 1, origin = { x: 0, y: 0 }, backend = 'auto', makeCanvas = defaultMakeCanvas } = options;
        if (!BACKENDS.includes(backend)) throw new RangeError(`CanvasRenderer: unknown backend '${backend}'; accepted: ${BACKENDS.join(', ')}`);
        checkView('CanvasRenderer', { scale, dpr, origin });
        this.canvas = canvas;
        this._look = normalizeLook(look);
        this._raw = { ...look, marks: [...(look.marks ?? [])] };
        this._view = { scale, dpr, origin: { x: origin.x, y: origin.y } };
        this._makeCanvas = makeCanvas;
        this._sprites = new SpriteSet({ dpr, makeCanvas });
        this._compiled = null;
        this._stale = new Set();
        this._topology = -1;
        this._frame = createFrame();
        this._src = { store: null, width: 0, height: 0, periodicX: false, periodicY: false };
        this._gfx = openBackend(canvas, backend, this._look.background !== null, makeCanvas);
    }

    get backend() { return this._gfx.name; }

    render(source, { elapsedMs = 1000 / 60 } = {}) {
        if (this._gfx.lost) return;
        const src = this._src;
        src.store = source.store;
        src.width = source.width;
        src.height = source.height;
        src.periodicX = !!source.boundary?.periodicX;
        src.periodicY = !!source.boundary?.periodicY;
        const topology = source.topologyVersion ?? 0;
        // A new store or a new species list is a new topology even at the same count and version (a reset simulation).
        if (!this._compiled || this._compiled.count !== src.store.count || this._topology !== topology
            || this._store !== src.store || this._species !== src.store.species) {
            this._store = src.store;
            this._species = src.store.species;
            this._compiled = compileMarks(this._look, src, this._view, this._sprites);
            this._topology = topology;
            this._stale.clear();
        } else if (this._stale.size) {
            for (const k of this._stale) this._compiled.marks[k] = compileMark(this._look.marks[k], k, this._look, src, this._view, this._sprites);
            this._stale.clear();
        }
        if (this._sprites.dirty) this._gfx.setAtlas(this._sprites.pack(), this._sprites.list);
        buildFrame(this._compiled, src, this._view, elapsedMs, this._frame, this._sprites);
        this._gfx.draw(this._frame, this._look.background);
    }

    resize(next = {}) {
        rejectUnknown('CanvasRenderer resize', next, ['scale', 'dpr', 'origin']);
        const view = { ...this._view, ...next };
        checkView('CanvasRenderer resize', view);
        const restyle = view.scale !== this._view.scale || view.dpr !== this._view.dpr;
        this._view = { scale: view.scale, dpr: view.dpr, origin: { x: view.origin.x, y: view.origin.y } };
        if (restyle) this._restyle();
    }

    setLook(look) {
        const normalized = normalizeLook(look);
        this._look = normalized;
        this._raw = { ...look, marks: [...(look.marks ?? [])] };
        this._restyle();
    }

    // Changes channels of the mark with that id, such as { visible, glyph, fill }; sprites already drawn are kept.
    setMark(id, patch) {
        const k = this._raw.marks.findIndex(m => m.id === id);
        if (k < 0) throw new RangeError(`CanvasRenderer setMark: no mark with id '${id}'`);
        const raw = { ...this._raw.marks[k], ...patch, id };
        const mark = normalizeMark(raw, k);
        this._raw.marks[k] = raw;
        this._look.marks[k] = mark;
        this._stale.add(k);
    }

    destroy() {
        this._gfx.destroy();
        this._compiled = null;
    }

    _restyle() {
        this._sprites = new SpriteSet({ dpr: this._view.dpr, makeCanvas: this._makeCanvas });
        this._compiled = null;
    }
}
