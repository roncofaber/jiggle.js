import { ELECTRODE_FF } from '../scenes/electrodeSlab.js';
import { TIP3P } from '../scenes/waterSlab.js';

export const WATER_SLAB_THEME = {
    bg: '#1E2A44', line: '#111111', water: '#EE5D50', h: '#FFFFFF', Na: '#9B5DE0', Cl: '#3DBE5A', Au: '#F2C230',
    probe: '#FF7A45', chargePos: '#E5303C', chargeNeg: '#2F80ED', guide: '#7A808E', waterLine: '#D9483D',
};

export const WATER_SLAB_SIZES = {
    line: 1.5, lineGlyph: 2, oScale: 0.6, clScale: 0.8, hRadius: 0.5, waterAlpha: 0.6, cursorScale: 0.6, haloScale: 2.8,
    profileAlpha: 0.3, pad: 8, dash: 4, guideLine: 1, profWater: 1.5, profIon: 2.5,
};

const HALO_FRACTION = 0.35;
const HALO_TAU_MS = 325; // smoothing of the largest |q|: 5% per frame at 60 Hz
const HALO_MIN_Q = 0.005; // e, keeps noise near 0 V from saturating
const HALO_MIN_ALPHA = 0.02;
const HALO_RES = 0.5; // halo sprites are rasterized at this fraction of the canvas resolution: a radial fade loses nothing
const PROFILE_YMAX = 4; // relative to the bulk
const PROFILE_INSET = 1.5; // Å from each electrode surface

const defaultMakeCanvas = size => {
    if (typeof OffscreenCanvas === 'function') return new OffscreenCanvas(size, size);
    const c = document.createElement('canvas');
    c.width = c.height = size;
    return c;
};

// Draws a createWaterSlab scene: sprites per species, gold charge halos, periodic copies across y, the cursor probe,
// and, on an optional second context, the concentration profiles relative to the middle of the cell.
export function createWaterSlabRenderer(ctx, scene, { theme = {}, sizes = {}, dpr = 1, scale, profiles = null, makeCanvas = defaultMakeCanvas } = {}) {
    const COL = { ...WATER_SLAB_THEME, ...theme };
    const N = { ...WATER_SLAB_SIZES, ...sizes };
    const H = scene.sim.height, W = scene.sim.width;
    let sprites = null, haloMax = 0;

    const ions = sp => Int32Array.from({ length: scene.nIon }, (_, k) => scene.nAu + k).filter(i => scene.store.species[i] === sp);
    const slots = { Au: Int32Array.from({ length: scene.nAu }, (_, k) => k), Na: ions('Na'), Cl: ions('Cl'), O: scene.water.o, H: scene.water.h };

    function makeSprite(fill, rPx, { glyph = null, alpha = 1 } = {}) {
        const size = Math.ceil((2 * rPx + 4) * dpr);
        const c = makeCanvas(size);
        const g = c.getContext('2d');
        g.scale(dpr, dpr);
        const mid = size / dpr / 2;
        g.beginPath(); g.arc(mid, mid, rPx, 0, Math.PI * 2);
        g.globalAlpha = alpha; g.fillStyle = fill; g.fill();
        g.globalAlpha = 1;
        g.lineWidth = N.line; g.strokeStyle = COL.line; g.stroke();
        if (glyph) {
            const a = rPx * 0.45;
            g.lineWidth = N.lineGlyph; g.lineCap = 'round';
            g.beginPath(); g.moveTo(mid - a, mid); g.lineTo(mid + a, mid);
            if (glyph === '+') { g.moveTo(mid, mid - a); g.lineTo(mid, mid + a); }
            g.stroke();
        }
        return { c, half: size / dpr / 2 };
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
        const r = sp => ELECTRODE_FF[sp].sigma / 2 * scale;
        const probeR = scene.cursor.sigma / 2 * scale * N.cursorScale;
        sprites = {
            Na: makeSprite(COL.Na, r('Na'), { glyph: '+' }),
            Cl: makeSprite(COL.Cl, r('Cl') * N.clScale, { glyph: '-' }),
            O: makeSprite(COL.water, TIP3P.O.sigma / 2 * scale * N.oScale, { alpha: N.waterAlpha }),
            H: makeSprite(COL.h, N.hRadius * scale),
            Au: makeSprite(COL.Au, r('Au') - 0.5),
            probe: { '+': makeSprite(COL.probe, probeR, { glyph: '+' }), '-': makeSprite(COL.probe, probeR, { glyph: '-' }), 0: makeSprite(COL.probe, probeR) },
            haloP: makeHalo(COL.chargePos, r('Au') * N.haloScale),
            haloM: makeHalo(COL.chargeNeg, r('Au') * N.haloScale),
        };
    }

    const blit = (s, xA, yA) => ctx.drawImage(s.c, (xA * scale - s.half) * dpr, (yA * scale - s.half) * dpr);
    const blitHalo = (s, xA, yA) => ctx.drawImage(s.c, (xA * scale - s.half) * dpr, (yA * scale - s.half) * dpr, s.px, s.px);

    function drawSpecies(sp) {
        const s = scene.store, spr = sprites[sp], idx = slots[sp], rr = spr.half / scale;
        for (let k = 0; k < idx.length; k++) {
            const i = idx[k];
            blit(spr, s.x[i], s.y[i]);
            if (s.y[i] < rr) blit(spr, s.x[i], s.y[i] + H);
            if (s.y[i] > H - rr) blit(spr, s.x[i], s.y[i] - H);
        }
    }

    function drawHalos(elapsedMs) {
        const s = scene.store, q = s.charge;
        let frameMax = 0;
        for (let i = 0; i < scene.nAu; i++) frameMax = Math.max(frameMax, Math.abs(q[i]));
        haloMax = haloMax ? haloMax + (1 - Math.exp(-elapsedMs / HALO_TAU_MS)) * (frameMax - haloMax) : frameMax;
        const full = Math.max(HALO_MIN_Q, HALO_FRACTION * haloMax);
        for (let i = 0; i < scene.nAu; i++) {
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
        if (scene.cursor.active) {
            const q = scene.cursor.charge;
            blit(sprites.probe[q > 0 ? '+' : q < 0 ? '-' : 0], scene.cursor.x, scene.cursor.y);
        }
    }

    function bulkMean(arr, bin) {
        const lo = Math.floor(W * 0.35 / bin), hi = Math.floor(W * 0.65 / bin);
        let a = 0;
        for (let b = lo; b < hi; b++) a += arr[b];
        return a / (hi - lo) || 1;
    }

    function drawProfiles({ ready = true } = {}) {
        if (!profiles) return;
        const h = profiles.canvas.height, xPx = xA => xA * scale * dpr;
        profiles.setTransform(1, 0, 0, 1, 0, 0);
        profiles.clearRect(0, 0, profiles.canvas.width, h);
        if (!ready) return;
        profiles.globalAlpha = N.profileAlpha;
        const pad = N.pad * dpr, base = h - pad, span = h - 2 * pad;
        const yOf = v => base - Math.min(v, PROFILE_YMAX) / PROFILE_YMAX * span;
        const xl = scene.surfXL + PROFILE_INSET, xr = scene.surfXR - PROFILE_INSET;
        profiles.setLineDash([N.dash * dpr, N.dash * dpr]); profiles.strokeStyle = COL.guide; profiles.lineWidth = N.guideLine * dpr;
        profiles.beginPath(); profiles.moveTo(xPx(xl), yOf(1)); profiles.lineTo(xPx(xr), yOf(1)); profiles.stroke();
        profiles.setLineDash([]);
        const series = [
            [scene.profiles.water, 'W', COL.waterLine, N.profWater],
            [scene.profiles.ions, 'Na', COL.Na, N.profIon],
            [scene.profiles.ions, 'Cl', COL.Cl, N.profIon],
        ];
        for (const [prof, group, col, lw] of series) {
            const raw = prof.mean(group), bin = prof.bin, bulk = bulkMean(raw, bin);
            const lo = Math.ceil(xl / bin), hi = Math.floor(xr / bin) - 1;
            profiles.strokeStyle = col; profiles.lineWidth = lw * dpr; profiles.lineJoin = 'round';
            profiles.beginPath();
            for (let b = lo; b <= hi; b++) {
                const px = xPx((b + 0.5) * bin), py = yOf(raw[b] / bulk);
                b === lo ? profiles.moveTo(px, py) : profiles.lineTo(px, py);
            }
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
    };
}
