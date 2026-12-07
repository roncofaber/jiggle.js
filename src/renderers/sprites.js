// Sprites drawn once with the 2D canvas API, and the atlas they are packed into for both backends.
const WOBBLE_POINTS = 24;
const GLOW_RES = 0.5; // glows are rasterised at this fraction of the device resolution: a radial fade loses nothing
const PAD = 2;

export const defaultMakeCanvas = (w, h = w) => {
    if (typeof OffscreenCanvas === 'function') return new OffscreenCanvas(w, h);
    const c = document.createElement('canvas');
    c.width = w;
    c.height = h;
    return c;
};

// A smooth closed jitter: three low harmonics with seeded phases, scaled so the largest excursion is `amp`.
function wobbleRadii(amp, seed) {
    let s = seed * 2654435761 >>> 0;
    const rand = () => { s = (Math.imul(1664525, s) + 1013904223) >>> 0; return s / 0x100000000; };
    const waves = [2, 3, 5].map(k => [k, rand() * 2 * Math.PI, 0.5 + rand()]);
    const raw = Array.from({ length: WOBBLE_POINTS }, (_, j) => {
        const t = 2 * Math.PI * j / WOBBLE_POINTS;
        return waves.reduce((a, [k, phase, w]) => a + w * Math.sin(k * t + phase), 0);
    });
    const peak = Math.max(...raw.map(Math.abs)) || 1;
    return raw.map(v => amp * v / peak);
}

function glowSprite({ color, radius, opacity = 1 }, dpr, makeCanvas) {
    const size = Math.max(1, Math.ceil(2 * radius * dpr * GLOW_RES));
    const c = makeCanvas(size);
    const g = c.getContext('2d');
    const mid = size / 2;
    g.globalAlpha = opacity;
    g.fillStyle = color;
    g.fillRect(0, 0, size, size);
    g.globalAlpha = 1;
    const fade = g.createRadialGradient(mid, mid, 0, mid, mid, mid);
    fade.addColorStop(0, 'black');
    fade.addColorStop(1, 'transparent');
    g.globalCompositeOperation = 'destination-in';
    g.fillStyle = fade;
    g.fillRect(0, 0, size, size);
    return { canvas: c, half: radius, dw: 2 * radius * dpr, dh: 2 * radius * dpr };
}

// spec: { shape: 'disc' | 'square' | 'triangle' | 'glow', fill, stroke, strokeWidth, radius, inset, opacity, glyph,
// glyphWidth, hatch, wobble, seed, shadow, color }, lengths in CSS px. Returns the canvas, its half-size in CSS px and
// the device size to draw it at. Triangles point along +x. Opacity is the fill's; outlines and glyphs stay opaque.
export function spriteFor(spec, { dpr = 1, makeCanvas = defaultMakeCanvas } = {}) {
    if (spec.shape === 'glow') return glowSprite(spec, dpr, makeCanvas);
    const {
        shape, fill = null, stroke = null, strokeWidth = 0, radius, inset = 0, opacity = 1, glyph = null,
        glyphWidth = null, hatch = 0, wobble = 0, seed = 0, shadow = 0,
    } = spec;
    const r = Math.max(0, radius - inset), ink = stroke ?? '#000000';
    const size = Math.ceil((2 * (r + wobble + shadow) + 4) * dpr);
    const c = makeCanvas(size);
    const g = c.getContext('2d');
    g.scale(dpr, dpr);
    const mid = size / dpr / 2;
    const radii = shape === 'disc' && wobble > 0 ? wobbleRadii(wobble, seed) : null;
    // Squares have whole device pixel sides, so cells one spacing apart meet without a seam.
    const side = Math.ceil(2 * r * dpr) / dpr;
    const outline = (d = 0) => {
        g.beginPath();
        const cx = mid + d, cy = mid + d;
        if (shape === 'square') { g.rect(cx - side / 2, cy - side / 2, side, side); return; }
        if (shape === 'triangle') {
            g.moveTo(cx + r, cy); g.lineTo(cx - 0.7 * r, cy + 0.6 * r); g.lineTo(cx - 0.7 * r, cy - 0.6 * r); g.closePath();
            return;
        }
        if (!radii) { g.arc(cx, cy, r, 0, Math.PI * 2); return; }
        radii.forEach((dr, j) => {
            const t = 2 * Math.PI * j / WOBBLE_POINTS, x = cx + (r + dr) * Math.cos(t), y = cy + (r + dr) * Math.sin(t);
            j ? g.lineTo(x, y) : g.moveTo(x, y);
        });
        g.closePath();
    };
    // The shadow is cut out under the shape so a translucent fill does not show it through.
    if (shadow > 0) {
        outline(shadow); g.fillStyle = ink; g.fill();
        g.globalCompositeOperation = 'destination-out';
        outline(); g.fill();
        g.globalCompositeOperation = 'source-over';
    }
    outline();
    if (fill !== null) { g.globalAlpha = opacity; g.fillStyle = fill; g.fill(); g.globalAlpha = 1; }
    if (hatch > 0) {
        g.save(); g.clip();
        g.lineWidth = 1; g.strokeStyle = ink; g.beginPath();
        for (let k = -2 * r; k <= 2 * r; k += hatch * Math.SQRT2) { g.moveTo(mid + k - r, mid + r); g.lineTo(mid + k + r, mid - r); }
        g.stroke(); g.restore();
        outline();
    }
    if (stroke !== null && strokeWidth > 0) { g.lineWidth = strokeWidth; g.strokeStyle = stroke; g.lineJoin = 'round'; g.stroke(); }
    if (glyph) {
        const a = r * 0.45;
        g.lineWidth = glyphWidth ?? strokeWidth; g.strokeStyle = ink; g.lineCap = 'round';
        g.beginPath(); g.moveTo(mid - a, mid); g.lineTo(mid + a, mid);
        if (glyph === '+') { g.moveTo(mid, mid - a); g.lineTo(mid, mid + a); }
        g.stroke();
    }
    return { canvas: c, half: size / dpr / 2, dw: size, dh: size };
}

// Shelf packing, tallest first, with PAD px of empty space around every sprite so linear filtering never bleeds in a
// neighbour. Returns the atlas canvas and one rect per sprite, in device px, in the order given.
export function packAtlas(sprites, makeCanvas = defaultMakeCanvas) {
    const order = sprites.map((s, i) => i).sort((a, b) => sprites[b].canvas.height - sprites[a].canvas.height);
    let area = 0, widest = 0;
    for (const s of sprites) { area += (s.canvas.width + PAD) * (s.canvas.height + PAD); widest = Math.max(widest, s.canvas.width); }
    const width = Math.max(widest + 2 * PAD, 2 ** Math.ceil(Math.log2(Math.max(64, Math.sqrt(area)))));
    const rects = new Array(sprites.length);
    let x = PAD, y = PAD, shelf = 0;
    for (const i of order) {
        const { width: w, height: h } = sprites[i].canvas;
        if (x + w + PAD > width) { x = PAD; y += shelf + PAD; shelf = 0; }
        rects[i] = { x, y, w, h };
        x += w + PAD;
        shelf = Math.max(shelf, h);
    }
    const height = Math.max(1, y + shelf + PAD);
    const canvas = makeCanvas(width, height);
    const g = canvas.getContext('2d');
    sprites.forEach((s, i) => g.drawImage(s.canvas, rects[i].x, rects[i].y));
    return { canvas, rects };
}

// The distinct sprites of a renderer, each drawn once and keyed by its spec; pack() lays them out in one atlas.
export class SpriteSet {
    constructor({ dpr = 1, makeCanvas = defaultMakeCanvas } = {}) {
        this.dpr = dpr;
        this.makeCanvas = makeCanvas;
        this.list = [];
        this.atlas = null;
        this.dirty = false;
        this._keys = new Map();
    }

    id(spec) {
        const key = JSON.stringify(spec);
        let id = this._keys.get(key);
        if (id === undefined) {
            id = this.list.length;
            this.list.push(spriteFor(spec, this));
            this._keys.set(key, id);
            this.dirty = true;
        }
        return id;
    }

    pack() {
        const { canvas, rects } = packAtlas(this.list, this.makeCanvas);
        this.list.forEach((s, i) => { s.rect = rects[i]; });
        this.atlas = canvas;
        this.dirty = false;
        return canvas;
    }
}
