// Turns a normalized look and a source into instance buffers. compileMarks resolves selections and sprite tables when
// the look, the scale or the topology changes; buildFrame runs every frame and only reads positions and the data of
// per-frame encodings (charge sign and opacity, property values, radius, velocity) into the buffers.
import { CellGrid } from '../utils/CellGrid.js';

export const SPRITE_FLOATS = 11; // dx, dy, dw, dh, sx, sy, sw, sh (device px), alpha, angle, sprite id
export const LINE_FLOATS = 5;    // x0, y0, x1, y1, alpha; device px

const isEncoding = v => v !== null && typeof v === 'object' && 'by' in v;
const SHAPE_CHANNELS = ['fill', 'stroke', 'radius', 'glyph', 'opacity', 'color'];
const FALLBACK = { fill: '#ffffff', stroke: null, radius: 1, glyph: null, opacity: 1, color: null };

export function createFrame() {
    return { sprites: new Float32Array(1024), nSprites: 0, lines: new Float32Array(256), nLines: 0, batches: [], _pool: [] };
}

const widthsAt = (referenceScale, scale) => {
    const k = referenceScale > 0 ? scale / referenceScale : 1;
    return { k, floor: (v, f) => Math.max(Math.min(v, f), v * k) };
};

function selectAtoms(select, store) {
    const n = store.count;
    if (!select) return Int32Array.from({ length: n }, (_, i) => i);
    const species = select.species ? new Set(select.species) : null;
    const candidates = select.indices ? [...new Set(select.indices)].filter(i => i < n).sort((a, b) => a - b) : null;
    const out = [];
    const test = i => (!species || species.has(store.species[i]))
        && (select.kinematic === undefined || !!store.kinematic[i] === select.kinematic)
        && (select.fixed === undefined || !!store.fixed[i] === select.fixed);
    if (candidates) { for (const i of candidates) if (test(i)) out.push(i); }
    else for (let i = 0; i < n; i++) if (test(i)) out.push(i);
    return Int32Array.from(out);
}

// The one per-frame discrete key a sprite mark may have: the sign of the charge, or a property's value.
function dynamicOf(mark, where) {
    let sign = false, property = null;
    for (const name of SHAPE_CHANNELS) {
        const c = mark.channels[name];
        if (!isEncoding(c)) continue;
        if (c.by === 'charge' && name !== 'opacity') sign = true;
        if (c.by === 'property') {
            if (property && property.name !== c.name) throw new RangeError(`${where}: encodes two properties, ${property.name} and ${c.name}; give one`);
            property ??= { name: c.name, keys: new Set() };
            for (const key of Object.keys(c.values)) property.keys.add(key);
        }
    }
    if (sign && property) throw new RangeError(`${where}: encodes by charge and by property; give one`);
    if (sign) return { kind: 'sign', n: 3 };
    if (!property) return { kind: 'none', n: 1 };
    const keys = [...property.keys];
    const map = new Map(keys.map((key, d) => [Number.isNaN(Number(key)) ? key : Number(key), d]));
    return { kind: 'property', name: property.name, keys, map, n: keys.length + 1 };
}

function compileSprites(mark, look, src, view, sprites, where) {
    const { store } = src, ch = mark.channels, { scale } = view;
    const indices = mark.points ? null : selectAtoms(mark.select, store);
    const n = mark.points ? mark.points.length : indices.length;
    const dyn = dynamicOf(mark, where);
    if (dyn.kind === 'property' && !store.properties?.[dyn.name]) throw new RangeError(`${where}: the store has no property '${dyn.name}'`);
    const { k, floor } = widthsAt(look.referenceScale, scale);
    let rmax = 0;
    if (isEncoding(ch.radius) && ch.radius.by === 'radius') {
        for (let j = 0; j < n; j++) rmax = Math.max(rmax, store.radius[indices[j]]);
        rmax ||= 1;
    }
    const wobble = mark.mark === 'disc' && ch.wobble && ch.wobble.amplitude * k > 0 ? ch.wobble : null;
    const variants = wobble ? wobble.variants : 1;
    const bySpecies = SHAPE_CHANNELS.some(name => isEncoding(ch[name]) && ch[name].by === 'species');

    const value = (name, species, d) => {
        const c = ch[name];
        if (!isEncoding(c)) return c;
        switch (c.by) {
            case 'species': return c.values[species] ?? c.default ?? FALLBACK[name];
            case 'property': {
                const key = dyn.keys[d];
                return (key !== undefined ? c.values[key] : undefined) ?? c.default ?? FALLBACK[name];
            }
            case 'charge':
                if (name === 'opacity') return 1;
                if (name === 'glyph') return ['-', null, '+'][d];
                return [c.values.negative, c.values.zero, c.values.positive][d] ?? (name === 'color' ? null : FALLBACK[name]);
            case 'radius': return rmax;
        }
        return FALLBACK[name];
    };
    const specOf = (species, variant, d) => {
        const radius = value('radius', species, d) * scale;
        if (mark.mark === 'glow') {
            const color = value('color', species, d);
            return color === null ? null : { shape: 'glow', color, radius, opacity: value('opacity', species, d) };
        }
        return {
            shape: mark.mark, fill: value('fill', species, d), stroke: value('stroke', species, d),
            strokeWidth: floor(ch.strokeWidth, 1), radius, inset: ch.inset, opacity: value('opacity', species, d),
            glyph: value('glyph', species, d), glyphWidth: ch.glyphWidth === null ? null : floor(ch.glyphWidth, 1),
            hatch: floor(ch.hatch, 2), wobble: wobble ? wobble.amplitude * k : 0,
            seed: wobble ? wobble.seed * wobble.variants + variant : 0, shadow: ch.shadow * k,
        };
    };

    const table = new Int32Array(n * dyn.n), bySig = new Map();
    for (let j = 0; j < n; j++) {
        const i = indices ? indices[j] : j;
        const species = bySpecies ? store.species[i] : '';
        const variant = i % variants, sig = species + '#' + variant;
        let ids = bySig.get(sig);
        if (!ids) {
            ids = Int32Array.from({ length: dyn.n }, (_, d) => { const spec = specOf(species, variant, d); return spec ? sprites.id(spec) : -1; });
            bySig.set(sig, ids);
        }
        table.set(ids, j * dyn.n);
    }
    const alpha = isEncoding(ch.opacity) && ch.opacity.by === 'charge' ? ch.opacity : null;
    const angle = ch.angle === undefined ? 0 : ch.angle;
    return {
        kind: 'sprites', visible: mark.visible, indices, n, table, dyn, alpha, rmax,
        points: mark.points ? Float64Array.from(mark.points.flat()) : null,
        angleByVelocity: isEncoding(angle), angle: isEncoding(angle) ? 0 : angle, M: 0,
    };
}

function compileLinks(mark, look, src, view) {
    const { store } = src, ch = mark.channels;
    const { floor } = widthsAt(look.referenceScale, view.scale);
    let mask = null;
    if (mark.select) {
        mask = new Uint8Array(store.count);
        for (const i of selectAtoms(mark.select, store)) mask[i] = 1;
    }
    const c = {
        kind: 'lines', visible: mark.visible, color: ch.color, width: floor(ch.width, 1) * view.dpr,
        within: ch.within, opacity: ch.opacity, mask, grid: new CellGrid(), frame: null,
    };
    const within2 = ch.within * ch.within;
    // Set before each pass over the pairs; one closure per mark, so a frame allocates nothing.
    c.pair = (i, j) => {
        if (c.mask && !(c.mask[i] && c.mask[j])) return;
        const { s, W, H, px, py, sx, sy, ox, oy, out } = c.frame;
        const dxr = s.x[i] - s.x[j], dyr = s.y[i] - s.y[j];
        const dx = px ? dxr - W * Math.round(dxr / W) : dxr, dy = py ? dyr - H * Math.round(dyr / H) : dyr;
        const d2 = dx * dx + dy * dy;
        if (d2 >= within2) return;
        const a = c.opacity * (1 - Math.sqrt(d2) / c.within);
        pushLine(out, s.x[i] * sx + ox, s.y[i] * sy + oy, (s.x[i] - dx) * sx + ox, (s.y[i] - dy) * sy + oy, a);
        if (dx !== dxr || dy !== dyr) pushLine(out, (s.x[j] + dx) * sx + ox, (s.y[j] + dy) * sy + oy, s.x[j] * sx + ox, s.y[j] * sy + oy, a);
    };
    return c;
}

function compileBox(mark, look, view) {
    const { floor } = widthsAt(look.referenceScale, view.scale);
    return { kind: 'box', visible: mark.visible, color: mark.channels.color, width: floor(mark.channels.width, 1) * view.dpr };
}

export function compileMark(mark, k, look, src, view, sprites) {
    const where = `look marks[${k}] (${mark.mark})`;
    if (mark.mark === 'links') return compileLinks(mark, look, src, view);
    if (mark.mark === 'box') return compileBox(mark, look, view);
    return compileSprites(mark, look, src, view, sprites, where);
}

// view: { scale (px/Å), dpr, origin: { x, y } in CSS px }; sprites: a SpriteSet the sprite tables index into.
export function compileMarks(look, src, view, sprites) {
    return { count: src.store.count, marks: look.marks.map((m, k) => compileMark(m, k, look, src, view, sprites)) };
}

function pushSprite(out, dx, dy, dw, dh, r, alpha, angle, id) {
    if ((out.nSprites + 1) * SPRITE_FLOATS > out.sprites.length) {
        const next = new Float32Array(out.sprites.length * 2);
        next.set(out.sprites);
        out.sprites = next;
    }
    const b = out.sprites, o = out.nSprites++ * SPRITE_FLOATS;
    b[o] = dx; b[o + 1] = dy; b[o + 2] = dw; b[o + 3] = dh;
    b[o + 4] = r.x; b[o + 5] = r.y; b[o + 6] = r.w; b[o + 7] = r.h;
    b[o + 8] = alpha; b[o + 9] = angle; b[o + 10] = id;
}

function pushLine(out, x0, y0, x1, y1, alpha) {
    if ((out.nLines + 1) * LINE_FLOATS > out.lines.length) {
        const next = new Float32Array(out.lines.length * 2);
        next.set(out.lines);
        out.lines = next;
    }
    const b = out.lines, o = out.nLines++ * LINE_FLOATS;
    b[o] = x0; b[o + 1] = y0; b[o + 2] = x1; b[o + 3] = y1; b[o + 4] = alpha;
}

function batch(out, kind, color = null, width = 0) {
    const last = out.batches[out.batches.length - 1];
    if (kind === 'sprites' && last?.kind === 'sprites') return last;
    const b = out._pool[out.batches.length] ??= {};
    b.kind = kind; b.start = kind === 'sprites' ? out.nSprites : out.nLines; b.count = 0; b.color = color; b.width = width;
    out.batches.push(b);
    return b;
}

function frameSprites(c, src, view, elapsedMs, out, sprites) {
    const { store: s, width: W, height: H, periodicX, periodicY } = src;
    const { scale, dpr, origin } = view, ox = origin.x, oy = origin.y;
    const { indices, table, dyn, alpha: enc, n } = c;
    const q = s.charge, prop = dyn.kind === 'property' ? s.properties[dyn.name] : null;
    let full = 1;
    if (enc) {
        let frameMax = 0;
        for (let j = 0; j < n; j++) frameMax = Math.max(frameMax, Math.abs(q[indices[j]]));
        if (enc.normalize) {
            c.M = c.M ? c.M + (1 - Math.exp(-elapsedMs / enc.normalize.smoothMs)) * (frameMax - c.M) : frameMax;
            full = Math.max(enc.normalize.min, enc.normalize.fraction * c.M);
        }
    }
    const b = batch(out, 'sprites'), before = out.nSprites;
    const emit = (x, y, spr, ks, a, ang, id) => {
        const half = spr.half * ks, dw = spr.dw * ks, dh = spr.dh * ks, r = spr.rect;
        pushSprite(out, Math.round((x * scale - half + ox) * dpr), Math.round((y * scale - half + oy) * dpr), dw, dh, r, a, ang, id);
    };
    for (let j = 0; j < n; j++) {
        const i = indices ? indices[j] : -1;
        const x = indices ? s.x[i] : c.points[2 * j], y = indices ? s.y[i] : c.points[2 * j + 1];
        let d = 0;
        if (dyn.kind === 'sign') d = q[i] > 0 ? 2 : q[i] < 0 ? 0 : 1;
        else if (prop) d = dyn.map.get(prop[i]) ?? dyn.n - 1;
        const id = table[j * dyn.n + d];
        if (id < 0) continue;
        let a = 1;
        if (enc) {
            a = Math.min(1, (enc.abs ? Math.abs(q[i]) : Math.max(0, q[i])) / full);
            if (a < enc.cutoff || a <= 0) continue;
        }
        const spr = sprites.list[id];
        const ks = c.rmax ? s.radius[i] / c.rmax : 1;
        const ang = c.angleByVelocity ? Math.atan2(s.vy[i], s.vx[i]) : c.angle;
        emit(x, y, spr, ks, a, ang, id);
        // Copies across a periodic edge for sprites that reach over it
        const rr = spr.half * ks / scale;
        const sx = periodicX ? (x < rr ? W : x > W - rr ? -W : 0) : 0;
        const sy = periodicY ? (y < rr ? H : y > H - rr ? -H : 0) : 0;
        if (sx) emit(x + sx, y, spr, ks, a, ang, id);
        if (sy) emit(x, y + sy, spr, ks, a, ang, id);
        if (sx && sy) emit(x + sx, y + sy, spr, ks, a, ang, id);
    }
    b.count += out.nSprites - before;
}

export function buildFrame(compiled, src, view, elapsedMs, out, sprites) {
    out.nSprites = 0;
    out.nLines = 0;
    out.batches.length = 0;
    const { scale, dpr, origin } = view, sx = scale * dpr, ox = origin.x * dpr, oy = origin.y * dpr;
    for (const c of compiled.marks) {
        if (!c.visible) continue;
        if (c.kind === 'sprites') { frameSprites(c, src, view, elapsedMs, out, sprites); continue; }
        const b = batch(out, 'lines', c.color, c.width), before = out.nLines;
        if (c.kind === 'box') {
            const x0 = ox, y0 = oy, x1 = src.width * sx + ox, y1 = src.height * sx + oy;
            pushLine(out, x0, y0, x1, y0, 1); pushLine(out, x1, y0, x1, y1, 1);
            pushLine(out, x1, y1, x0, y1, 1); pushLine(out, x0, y1, x0, y0, 1);
        } else if (src.store.count > 1) {
            c.frame = { s: src.store, W: src.width, H: src.height, px: src.periodicX, py: src.periodicY, sx, sy: sx, ox, oy, out };
            c.grid.build(src.store, c.within, src.width, src.height, src);
            c.grid.forEachPair(src.store.count, c.pair, src.periodicX || src.periodicY);
            c.frame.out = null;
        }
        b.count = out.nLines - before;
    }
    return out;
}
