import { createLattice } from '../../input/createLattice.js';
import { CanvasRenderer } from '../../renderers/CanvasRenderer.js';
import { latticeLook } from '../../lattice/latticeLook.js';
import { rejectUnknown, positiveInt } from '../../utils/validate.js';

// A lattice Monte Carlo scene for mount. Options are createLattice's (sweep defaults to metropolis) plus
// cursor: { field, heat, radius } (field and radius in the units style), staticSweeps (run before the single frame
// under reduced motion, default 100) and stepsPerSweep (default 1); the lattice fills the canvas width. One step is
// 1/stepsPerSweep of a sweep and dt the same, so the engine's clock and speed count sweeps; more steps per sweep spread
// a single-site sweep over frames, so a slow lattice changes a little every frame instead of all at once. The cursor
// adds a Gaussian local field of that height and width to the Hamiltonian, so it acts through the model, and with heat
// a Gaussian hot spot: the temperature under it rises to (1 + heat) times the lattice's, which melts the order there.
// Field defaults to 1, or to 0 when heat is given.
export async function createScene(options = {}, view) {
    const { cursor = {}, sweep = { style: 'metropolis' }, staticSweeps = 100, stepsPerSweep = 1, ...input } = options;
    rejectUnknown('lattice scene cursor', cursor, ['field', 'heat', 'radius']);
    positiveInt('lattice scene stepsPerSweep', stepsPerSweep);
    const mc = createLattice({ ...input, sweep });
    if (stepsPerSweep > 1 && !mc._sweep.partial) throw new RangeError(`lattice scene stepsPerSweep: sweep '${sweep.style}' moves clusters and cannot be split; use metropolis, glauber or kawasaki`);
    const { lattice, units } = mc;
    const heat = cursor.heat ?? 0;
    if (!(heat >= 0) || !Number.isFinite(heat)) throw new RangeError(`lattice scene cursor heat: need a finite number >= 0, got ${cursor.heat}`);
    if (heat > 0 && !mc._sweep.partial) throw new RangeError(`lattice scene cursor heat: sweep '${sweep.style}' moves clusters, which have no local temperature; use metropolis, glauber or kawasaki`);
    const field = cursor.field ?? (heat > 0 ? 0 : 1);
    const radius = units.toInternal('length', cursor.radius ?? 3 * units.toUser('length', lattice.spacing));
    const scale = view.cssWidth / lattice.width;
    const box = { width: lattice.width, height: lattice.height, scale, heightPx: lattice.height * scale };
    const n = lattice.count;
    let probe = null, steps = 0;

    const applyProbe = point => {
        if (!point) { if (field) mc.setBias(null); if (heat) mc.setHeat(null); return; }
        const { x, y, width, height } = lattice;
        const bump = i => {
            let dx = Math.abs(x[i] - point.x), dy = Math.abs(y[i] - point.y);
            dx = Math.min(dx, width - dx); dy = Math.min(dy, height - dy);
            const r2 = (dx * dx + dy * dy) / (radius * radius);
            return r2 < 9 ? Math.exp(-r2 / 2) : 0;
        };
        if (field) mc.setBias(i => field * bump(i));
        if (heat) mc.setHeat(i => 1 + heat * bump(i));
    };

    return {
        mc, dt: 1 / stepsPerSweep, staticFs: staticSweeps, layout: box, fresh: false, warning: null,
        get timeFs() { return steps / stepsPerSweep; },
        step() {
            if (stepsPerSweep === 1) mc.run(1);
            else {
                const k = steps % stepsPerSweep;
                mc.runMoves(Math.floor((k + 1) * n / stepsPerSweep) - Math.floor(k * n / stepsPerSweep));
            }
            steps++;
        },
        afterStep() {},
        setProbe(point) {
            if (point ? probe && point.x === probe.x && point.y === probe.y : !probe) return;
            probe = point && { x: point.x, y: point.y };
            applyProbe(probe);
        },
        readout: () => ({ temperature: mc.temperature, timeFs: steps / stepsPerSweep }),
        observables: () => ({ t: steps / stepsPerSweep, T: mc.temperature, energy: mc.energy() / lattice.count, order: mc.order() }),
        calls: {
            setTemperature: T => { mc.temperature = T; },
        },
        renderer: (canvas, extras = {}, data = {}) => latticeRenderer(mc, canvas, data, view.dpr, scale),
    };
}

// The renderer option: { palette } for latticeLook, or { look } for a whole look; backend as CanvasRenderer's. The
// lattice is drawn through a store of its sites, whose state property is the model's current state.
function latticeRenderer(mc, canvas, data, dpr, scale) {
    const { lattice, model } = mc;
    const lookOf = d => {
        rejectUnknown('lattice renderer', d, ['palette', 'look', 'backend']);
        if (d.look && d.palette) throw new RangeError('lattice renderer: give a look or a palette, not both');
        return d.look ?? latticeLook({ palette: d.palette, lattice, model });
    };
    const source = {
        store: { count: lattice.count, x: lattice.x, y: lattice.y, properties: { get state() { return mc.state; } } },
        width: lattice.width, height: lattice.height, boundary: { periodicX: true, periodicY: true },
    };
    const r = new CanvasRenderer(canvas, { look: lookOf(data), scale, dpr, backend: data.backend ?? 'auto' });
    return {
        draw({ elapsedMs = 0 } = {}) { r.render(source, { elapsedMs }); },
        resize({ dpr: next }) { r.resize({ dpr: next }); },
        setLook(d = {}) { r.setLook(lookOf(d)); },
        destroy() { r.destroy(); },
    };
}
