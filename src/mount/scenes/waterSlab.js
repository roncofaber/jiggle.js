import { createWaterSlab } from '../../scenes/waterSlab.js';
import { relaxGoldSlab }   from '../../scenes/gold.js';
import { WATER_SLAB_FF } from '../../scenes/forcefields.js';
import { createWaterSlabRenderer } from '../../renderers/WaterSlabRenderer.js';

export const LAYOUT = { boxWidth: 205, boxHeight: 74, minScale: 4, maxScale: Infinity, minHeightPx: 440, maxHeightPx: 640 };
const RELAX_STEPS = 500;

const rowCache = new Map();
function goldRow(auLayers, ljCutoff, gold) {
    const key = `${auLayers}/${ljCutoff}/${gold.epsilon}/${gold.sigma}`;
    if (!rowCache.has(key)) rowCache.set(key, relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, gold }).spacing);
    return rowCache.get(key);
}

// The box is at most boxWidth wide and drawn at no less than minScale px/Å; its height is a whole number of relaxed
// gold rows, so the gold starts unstrained. Width and height are computed in Å directly: cssWidth / (cssWidth / boxWidth)
// can round to just above boxWidth, larger than a stored start. Past maxScale the box stops growing and sits in the
// middle of the canvas, offsetPx in from each side; the renderer fills those bands with more gold, drawn but not simulated.
export function layout({ cssWidth }, limits = {}, { auLayers = 3, ljCutoff = 6, latticeA = null, forceField = {} } = {}) {
    const { boxWidth, boxHeight, minScale, maxScale, minHeightPx, maxHeightPx } = { ...LAYOUT, ...limits };
    const scale = Math.max(minScale, Math.min(maxScale, cssWidth / boxWidth));
    const width = cssWidth >= boxWidth * minScale ? boxWidth : cssWidth / minScale;
    const target = Math.min(maxHeightPx, Math.max(minHeightPx, boxHeight * scale));
    const row = latticeA ?? goldRow(auLayers, ljCutoff, forceField.Au ?? WATER_SLAB_FF.Au);
    const height = Math.round(target / scale / row) * row;
    const offsetPx = Math.max(0, (cssWidth - width * scale) / 2);
    return { width, height, scale, heightPx: height * scale, offsetPx };
}

async function loadStart(start) {
    if (typeof start !== 'string') return start;
    try {
        const r = await fetch(start);
        return r.ok ? await r.json() : null;
    } catch {
        return null;
    }
}

export async function createScene(options = {}, view) {
    const { start, layout: limits, sampleEveryFs = 10, profileWindowFs = 10000, rampKPerPs = 50, ...slabOptions } = options;
    const box = layout(view, limits, slabOptions);
    const opts = { ...slabOptions, width: box.width, height: box.height, window: Math.round(profileWindowFs / sampleEveryFs) };
    const state = await loadStart(start ?? null);
    let slab = null, warning = null;
    if (state) {
        try { slab = createWaterSlab({ ...opts, start: state }); } catch (err) { warning = 'Stored start unusable: ' + err.message; }
    }
    const fresh = !slab;
    if (!slab) slab = createWaterSlab(opts);

    const dt = slab.sim.dt;
    let goal = slabOptions.temperature ?? 300, target = goal, nextSample = slab.timeFs + sampleEveryFs;
    const rampPerStep = rampKPerPs * dt / 1000;
    const temperature = () => slab.temperatures().waterTrans;

    return {
        slab, dt, layout: box, fresh, warning,
        get timeFs() { return slab.timeFs; },
        step() { slab.step(); },
        afterStep() {
            if (slab.timeFs >= nextSample - 1e-9) {
                slab.sample();
                nextSample += sampleEveryFs;
            }
            if (target !== goal) {
                target = Math.abs(goal - target) <= rampPerStep ? goal : target + Math.sign(goal - target) * rampPerStep;
                slab.setTemperature(target);
            }
        },
        setProbe(point, steps) {
            if (point) slab.setProbe(point, steps);
            else if (slab.cursor.active) slab.setProbe(null);
        },
        relax(steps = RELAX_STEPS) { slab.relax(steps); },
        finite() {
            const s = slab.store;
            for (let i = 0; i < s.count; i++) {
                if (!Number.isFinite(s.x[i]) || !Number.isFinite(s.y[i]) || !Number.isFinite(s.vx[i]) || !Number.isFinite(s.vy[i])) return false;
            }
            return true;
        },
        readout: () => ({ temperature: temperature(), timeFs: slab.timeFs }),
        observables() {
            const n = slab.nAu + slab.nWater + slab.nIon;
            const e = slab.energy(), ke = e.kinetic / n, pe = e.potential / n;
            return { t: slab.timeFs, T: temperature(), target, ke, pe, total: ke + pe, conserved: e.conserved / n, epoch: e.epoch };
        },
        calls: {
            setPotential: v => slab.setPotential(v),
            setTemperature: T => { goal = T; },
            setCursorCharge: q => slab.setCursorCharge(q),
        },
        renderer: (ctx, extras = {}, data = {}) => createWaterSlabRenderer(ctx, slab, { ...data, dpr: view.dpr, scale: box.scale, offsetPx: box.offsetPx, profiles: extras.profiles ?? null }),
    };
}
