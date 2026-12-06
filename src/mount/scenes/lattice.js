import { createLattice } from '../../input/createLattice.js';
import { createLatticeRenderer } from '../../renderers/LatticeRenderer.js';
import { rejectUnknown, positiveInt } from '../../utils/validate.js';

// A lattice Monte Carlo scene for mount. Options are createLattice's (sweep defaults to metropolis) plus
// cursor: { field, radius } in the units style and staticSweeps (run before the single frame under reduced motion,
// default 100) and stepsPerSweep (default 1); the lattice fills the canvas width. One step is 1/stepsPerSweep of a sweep
// and dt the same, so the engine's clock and speed count sweeps; more steps per sweep spread a single-site sweep over
// frames, so a slow lattice changes a little every frame instead of all at once. The cursor adds a Gaussian local
// field of that height and width to the Hamiltonian, so it acts through the model.
export async function createScene(options = {}, view) {
    const { cursor = {}, sweep = { style: 'metropolis' }, staticSweeps = 100, stepsPerSweep = 1, ...input } = options;
    rejectUnknown('lattice scene cursor', cursor, ['field', 'radius']);
    positiveInt('lattice scene stepsPerSweep', stepsPerSweep);
    const mc = createLattice({ ...input, sweep });
    if (stepsPerSweep > 1 && !mc._sweep.partial) throw new RangeError(`lattice scene stepsPerSweep: sweep '${sweep.style}' moves clusters and cannot be split; use metropolis, glauber or kawasaki`);
    const { lattice, units } = mc;
    const field = cursor.field ?? 1;
    const radius = units.toInternal('length', cursor.radius ?? 3 * units.toUser('length', lattice.spacing));
    const scale = view.cssWidth / lattice.width;
    const box = { width: lattice.width, height: lattice.height, scale, heightPx: lattice.height * scale };
    const n = lattice.count;
    let probe = null, steps = 0;

    const applyProbe = point => {
        if (!point) { mc.setBias(null); return; }
        const { x, y, width, height } = lattice;
        mc.setBias(i => {
            let dx = Math.abs(x[i] - point.x), dy = Math.abs(y[i] - point.y);
            dx = Math.min(dx, width - dx); dy = Math.min(dy, height - dy);
            const r2 = (dx * dx + dy * dy) / (radius * radius);
            return r2 < 9 ? field * Math.exp(-r2 / 2) : 0;
        });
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
        renderer: (ctx, extras = {}, data = {}) => createLatticeRenderer(ctx, mc, { ...data, dpr: view.dpr, scale }),
    };
}
