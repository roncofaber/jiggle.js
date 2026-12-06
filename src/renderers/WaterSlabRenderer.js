export const WATER_SLAB_THEME = {
    bg: '#1E2A44', line: '#111111', water: '#EE5D50', h: '#FFFFFF', Na: '#9B5DE0', Cl: '#3DBE5A', Au: '#F2C230',
    probe: '#FF7A45', chargePos: '#E5303C', chargeNeg: '#2F80ED', guide: '#7A808E', waterLine: '#D9483D',
};

export const WATER_SLAB_SIZES = {
    line: 1.5, lineGlyph: 2, oScale: 0.6, clScale: 0.8, hRadius: 0.5, waterAlpha: 0.6, cursorScale: 0.6, haloScale: 2.8,
    profileAlpha: 0.3, pad: 8, dash: 4, guideLine: 1, profWater: 1.5, profIon: 2.5, shadow: 0, wobble: 0, hatch: 0, referenceScale: 0,
};

const HALO_FRACTION = 0.35;
const HALO_TAU_MS = 325; // smoothing of the largest |q|: 5% per frame at 60 Hz
const HALO_MIN_Q = 0.005; // e, keeps noise near 0 V from saturating
const HALO_MIN_ALPHA = 0.02;
const HALO_RES = 0.5; // halo sprites are rasterized at this fraction of the canvas resolution: a radial fade loses nothing
const PROFILE_YMAX = 4; // relative to the bulk
const WOBBLE_POINTS = 24;
const WOBBLE_VARIANTS = 4;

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

const defaultMakeCanvas = size => {
    if (typeof OffscreenCanvas === 'function') return new OffscreenCanvas(size, size);
    const c = document.createElement('canvas');
    c.width = c.height = size;
    return c;
};

// Draws a createWaterSlab scene: sprites per species, gold charge halos, periodic copies across y, the cursor probe,
// and, on an optional second context, the concentration profiles relative to the middle of the cell.
export function createWaterSlabRenderer(ctx, scene, { theme = {}, sizes = {}, dpr = 1, scale, offsetPx = 0, profiles = null, makeCanvas = defaultMakeCanvas } = {}) {
    let COL, N;
    const setLook = look => { COL = { ...WATER_SLAB_THEME, ...look.theme }; N = { ...WATER_SLAB_SIZES, ...look.sizes }; };
    setLook({ theme, sizes });
    const H = scene.sim.height;
    let sprites = null, haloMax = 0, S = null;

    function makeSprite(fill, rPx, { glyph = null, alpha = 1, hatch = false, seed = 0 } = {}) {
        const sh = S.shadow, size = Math.ceil((2 * (rPx + S.wobble + sh) + 4) * dpr);
        const c = makeCanvas(size);
        const g = c.getContext('2d');
        g.scale(dpr, dpr);
        const mid = size / dpr / 2;
        const radii = S.wobble > 0 ? wobbleRadii(S.wobble, seed) : null;
        const outline = (dx = 0) => {
            g.beginPath();
            if (!radii) { g.arc(mid + dx, mid + dx, rPx, 0, Math.PI * 2); return; }
            radii.forEach((d, j) => {
                const t = 2 * Math.PI * j / WOBBLE_POINTS, x = mid + dx + (rPx + d) * Math.cos(t), y = mid + dx + (rPx + d) * Math.sin(t);
                j ? g.lineTo(x, y) : g.moveTo(x, y);
            });
            g.closePath();
        };
        // The shadow is cut out under the disc so a translucent fill does not show it through.
        if (sh > 0) {
            outline(sh); g.fillStyle = COL.line; g.fill();
            g.globalCompositeOperation = 'destination-out';
            outline(); g.fill();
            g.globalCompositeOperation = 'source-over';
        }
        outline();
        g.globalAlpha = alpha; g.fillStyle = fill; g.fill();
        g.globalAlpha = 1;
        if (hatch && S.hatch > 0) {
            g.save(); g.clip();
            g.lineWidth = 1; g.strokeStyle = COL.line; g.beginPath();
            for (let k = -2 * rPx; k <= 2 * rPx; k += S.hatch * Math.SQRT2) { g.moveTo(mid + k - rPx, mid + rPx); g.lineTo(mid + k + rPx, mid - rPx); }
            g.stroke(); g.restore();
            outline();
        }
        g.lineWidth = S.line; g.strokeStyle = COL.line; g.lineJoin = 'round'; g.stroke();
        if (glyph) {
            const a = rPx * 0.45;
            g.lineWidth = S.lineGlyph; g.lineCap = 'round';
            g.beginPath(); g.moveTo(mid - a, mid); g.lineTo(mid + a, mid);
            if (glyph === '+') { g.moveTo(mid, mid - a); g.lineTo(mid, mid + a); }
            g.stroke();
        }
        return { c, half: size / dpr / 2 };
    }

    // Wobbly outlines come in a few variants, picked by particle index so neighbours do not wobble alike.
    function variants(seed, fill, rPx, opts) {
        const n = S.wobble > 0 ? WOBBLE_VARIANTS : 1;
        return Array.from({ length: n }, (_, k) => makeSprite(fill, rPx, { ...opts, seed: seed * WOBBLE_VARIANTS + k }));
    }

    function makeHalo(fill, rPx) {
        const size = Math.max(1, Math.ceil(2 * rPx * dpr * HALO_RES));
        const c = makeCanvas(size);
        const g = c.getContext('2d');
        const mid = size / 2;
        g.fillStyle = fill;
        g.fillRect(0, 0, size, size);
        const fade = g.createRadialGradient(mid, mid, 0, mid, mid, mid);
        fade.addColorStop(0, 'black');
        fade.addColorStop(1, 'transparent');
        g.globalCompositeOperation = 'destination-in';
        g.fillStyle = fade;
        g.fillRect(0, 0, size, size);
        return { c, half: rPx, px: 2 * rPx * dpr };
    }

    function makeSprites() {
        // With a reference scale the stroke sizes hold at that zoom and follow the drawing scale, never thinner than a
        // 1 px line or a 2 px hatch spacing unless given thinner.
        const k = N.referenceScale > 0 ? scale / N.referenceScale : 1, floor = (v, f) => Math.max(Math.min(v, f), v * k);
        S = { line: floor(N.line, 1), lineGlyph: floor(N.lineGlyph, 1), shadow: N.shadow * k, wobble: N.wobble * k, hatch: floor(N.hatch, 2) };
        const ff = scene.forceField, r = sp => ff[sp].sigma / 2 * scale;
        const probeR = scene.cursor.sigma / 2 * scale * N.cursorScale;
        sprites = {
            Na: variants(1, COL.Na, r('Na'), { glyph: '+' }),
            Cl: variants(2, COL.Cl, r('Cl') * N.clScale, { glyph: '-' }),
            O: variants(3, COL.water, ff.water.sigma / 2 * scale * N.oScale, { alpha: N.waterAlpha }),
            H: variants(4, COL.h, N.hRadius * scale),
            Au: variants(5, COL.Au, r('Au') - 0.5, { hatch: true }),
            probe: { '+': makeSprite(COL.probe, probeR, { glyph: '+' }), '-': makeSprite(COL.probe, probeR, { glyph: '-' }), 0: makeSprite(COL.probe, probeR) },
            haloP: makeHalo(COL.chargePos, r('Au') * N.haloScale),
            haloM: makeHalo(COL.chargeNeg, r('Au') * N.haloScale),
        };
    }

    // Sprites land on whole device pixels; at a fractional position the browser resamples them and the outlines go soft
    const px = (a, half, shift = 0) => Math.round((a * scale - half + shift) * dpr);
    const blit = (s, xA, yA) => ctx.drawImage(s.c, px(xA, s.half, offsetPx), px(yA, s.half));
    const blitHalo = (s, xA, yA) => ctx.drawImage(s.c, px(xA, s.half, offsetPx), px(yA, s.half), s.px, s.px);

    // Gold beyond each electrode, drawn but not simulated, fills the bands beside a box narrower than the canvas: each
    // electrode's two outer layers repeat outward at their spacing, alternating as the lattice does, until past the edge.
    const backing = [];
    if (offsetPx > 0) {
        const s = scene.store, mid = scene.sim.width / 2;
        for (const side of [-1, 1]) {
            const atoms = scene.indices.Au.filter(i => (s.x[i] < mid) === (side < 0)).sort((a, b) => side * (s.x[b] - s.x[a]));
            const layers = [];
            for (const i of atoms) {
                const last = layers[layers.length - 1];
                if (last && Math.abs(s.x[i] - last.x) < 1) { last.ys.push(s.y[i]); last.x += (s.x[i] - last.x) / last.ys.length; }
                else layers.push({ x: s.x[i], ys: [s.y[i]] });
            }
            if (layers.length < 2) continue;
            const step = Math.abs(layers[0].x - layers[1].x), count = Math.ceil(offsetPx / (step * scale)) + 1;
            for (let k = 1; k <= count; k++) {
                for (const y of layers[k % 2].ys) backing.push({ x: layers[0].x + side * k * step, y });
            }
        }
    }

    function drawSpecies(sp) {
        const s = scene.store, set = sprites[sp], n = set.length, idx = scene.indices[sp], rr = set[0].half / scale;
        for (let k = 0; k < idx.length; k++) {
            const i = idx[k], spr = set[i % n];
            blit(spr, s.x[i], s.y[i]);
            if (s.y[i] < rr) blit(spr, s.x[i], s.y[i] + H);
            if (s.y[i] > H - rr) blit(spr, s.x[i], s.y[i] - H);
        }
    }

    function drawBacking() {
        const set = sprites.Au, n = set.length, rr = set[0].half / scale;
        backing.forEach(({ x, y }, k) => {
            const spr = set[k % n];
            blit(spr, x, y);
            if (y < rr) blit(spr, x, y + H);
            if (y > H - rr) blit(spr, x, y - H);
        });
    }

    function drawHalos(elapsedMs) {
        const s = scene.store, q = s.charge, gold = scene.indices.Au;
        let frameMax = 0;
        for (const i of gold) frameMax = Math.max(frameMax, Math.abs(q[i]));
        haloMax = haloMax ? haloMax + (1 - Math.exp(-elapsedMs / HALO_TAU_MS)) * (frameMax - haloMax) : frameMax;
        const full = Math.max(HALO_MIN_Q, HALO_FRACTION * haloMax);
        for (const i of gold) {
            const alpha = Math.min(1, Math.abs(q[i]) / full);
            if (alpha < HALO_MIN_ALPHA) continue;
            const spr = q[i] > 0 ? sprites.haloP : sprites.haloM, rr = spr.half / scale;
            ctx.globalAlpha = alpha;
            blitHalo(spr, s.x[i], s.y[i]);
            if (s.y[i] < rr) blitHalo(spr, s.x[i], s.y[i] + H);
            if (s.y[i] > H - rr) blitHalo(spr, s.x[i], s.y[i] - H);
        }
        ctx.globalAlpha = 1;
    }

    function draw({ elapsedMs = 1000 / 60 } = {}) {
        ctx.setTransform(1, 0, 0, 1, 0, 0);
        ctx.fillStyle = COL.bg;
        ctx.fillRect(0, 0, ctx.canvas.width, ctx.canvas.height);
        drawSpecies('O'); drawSpecies('H'); drawSpecies('Na'); drawSpecies('Cl');
        drawHalos(elapsedMs);
        drawSpecies('Au');
        drawBacking();
        if (scene.cursor.active) {
            const q = scene.cursor.charge;
            blit(sprites.probe[q > 0 ? '+' : q < 0 ? '-' : 0], scene.cursor.x, scene.cursor.y);
        }
    }

    function drawProfiles({ ready = true } = {}) {
        if (!profiles) return;
        const h = profiles.canvas.height, xPx = xA => (xA * scale + offsetPx) * dpr;
        profiles.setTransform(1, 0, 0, 1, 0, 0);
        profiles.clearRect(0, 0, profiles.canvas.width, h);
        if (!ready) return;
        profiles.globalAlpha = N.profileAlpha;
        const pad = N.pad * dpr, base = h - pad, span = h - 2 * pad;
        const yOf = v => base - Math.min(v, PROFILE_YMAX) / PROFILE_YMAX * span;
        const rel = scene.relativeProfiles(), xl = rel.from, xr = rel.to;
        profiles.setLineDash([N.dash * dpr, N.dash * dpr]); profiles.strokeStyle = COL.guide; profiles.lineWidth = N.guideLine * dpr;
        profiles.beginPath(); profiles.moveTo(xPx(xl), yOf(1)); profiles.lineTo(xPx(xr), yOf(1)); profiles.stroke();
        profiles.setLineDash([]);
        const series = [
            [rel.water, COL.waterLine, N.profWater],
            [rel.Na, COL.NaLine ?? COL.Na, N.profIon],
            [rel.Cl, COL.ClLine ?? COL.Cl, N.profIon],
        ];
        for (const [{ x, value }, col, lw] of series) {
            profiles.strokeStyle = col; profiles.lineWidth = lw * dpr; profiles.lineJoin = 'round';
            profiles.beginPath();
            value.forEach((v, k) => { k ? profiles.lineTo(xPx(x[k]), yOf(v)) : profiles.moveTo(xPx(x[k]), yOf(v)); });
            profiles.stroke();
        }
        profiles.globalAlpha = 1;
    }

    makeSprites();

    return {
        draw,
        drawProfiles,
        resize(next) {
            ({ dpr = dpr, scale = scale } = next);
            makeSprites();
        },
        setTheme(look = {}) {
            setLook(look);
            makeSprites();
        },
    };
}
