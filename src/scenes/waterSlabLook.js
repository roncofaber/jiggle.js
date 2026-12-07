import { rejectUnknown } from '../utils/validate.js';

export const WATER_SLAB_PALETTE = {
    background: '#1E2A44', line: '#111111', water: '#EE5D50', h: '#FFFFFF', Na: '#9B5DE0', Cl: '#3DBE5A', Au: '#F2C230',
    probe: '#FF7A45', chargePos: '#E5303C', chargeNeg: '#2F80ED',
};

export const WATER_SLAB_SIZES = {
    line: 1.5, lineGlyph: 2, oScale: 0.6, clScale: 0.8, hRadius: 0.5, waterAlpha: 0.6, cursorScale: 0.6, haloScale: 2.8,
    shadow: 0, wobble: 0, hatch: 0, referenceScale: 0,
};

// The water slab's look: water O then H, Na and Cl with their charge glyphs, the gold's charge glow, the gold, and the
// cursor (id 'cursor', hidden until the scene shows it). Radii are each species' sigma / 2, scaled as the sizes say;
// line, lineGlyph, shadow, wobble and hatch are px at referenceScale px/Å (0: fixed px).
export function waterSlabLook({ palette = {}, sizes = {}, forceField, cursorSigma }) {
    rejectUnknown('waterSlabLook palette', palette, Object.keys(WATER_SLAB_PALETTE));
    rejectUnknown('waterSlabLook sizes', sizes, Object.keys(WATER_SLAB_SIZES));
    const P = { ...WATER_SLAB_PALETTE, ...palette }, S = { ...WATER_SLAB_SIZES, ...sizes };
    const r = sp => forceField[sp].sigma / 2;
    // The wobble seeds are the ones the hero was tuned with, so each species keeps its outlines.
    const ink = (seed, variants = 4) => ({
        stroke: P.line, strokeWidth: S.line, glyphWidth: S.lineGlyph, shadow: S.shadow,
        wobble: { amplitude: S.wobble, variants, seed },
    });
    return {
        background: P.background,
        referenceScale: S.referenceScale,
        marks: [
            { mark: 'disc', select: { species: 'O' }, fill: P.water, opacity: S.waterAlpha, radius: forceField.water.sigma / 2 * S.oScale, ...ink(3) },
            { mark: 'disc', select: { species: 'H' }, fill: P.h, radius: S.hRadius, ...ink(4) },
            { mark: 'disc', select: { species: 'Na' }, fill: P.Na, radius: r('Na'), glyph: '+', ...ink(1) },
            { mark: 'disc', select: { species: 'Cl' }, fill: P.Cl, radius: r('Cl') * S.clScale, glyph: '-', ...ink(2) },
            {
                mark: 'glow', select: { species: 'Au' }, radius: r('Au') * S.haloScale,
                color: { by: 'charge', values: { positive: P.chargePos, negative: P.chargeNeg } },
                opacity: { by: 'charge', abs: true, normalize: { fraction: 0.35, smoothMs: 325, min: 0.005 }, cutoff: 0.02 },
            },
            { mark: 'disc', select: { species: 'Au' }, fill: P.Au, radius: r('Au'), inset: 0.5, hatch: S.hatch, ...ink(5) },
            { id: 'cursor', mark: 'disc', select: { species: 'P' }, fill: P.probe, radius: cursorSigma / 2 * S.cursorScale, visible: false, ...ink(0, 1) },
        ],
    };
}
