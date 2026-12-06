import { createLattice } from '../../input/createLattice.js';
import { createLatticeRenderer } from '../../renderers/LatticeRenderer.js';
import { rejectUnknown } from '../../utils/validate.js';

// A lattice Monte Carlo scene for mount. Options are createLattice's (sweep defaults to metropolis) plus
// cursor: { field, radius } in the units style and staticSweeps (run before the single frame under reduced motion,
// default 100); the lattice fills the canvas width. One step is one sweep and dt is 1, so the engine's clock and speed
// count sweeps. The cursor adds a Gaussian local field of that height and width
// to the Hamiltonian, so it acts through the model.
export async function createScene(options = {}, view) {
    const { cursor = {}, sweep = { style: 'metropolis' }, staticSweeps = 100, ...input } = options;
    rejectUnknown('lattice scene cursor', cursor, ['field', 'radius']);
    const mc = createLattice({ ...input, sweep });
    const { lattice, units } = mc;
    const field = cursor.field ?? 1;
    const radius = units.toInternal('length', cursor.radius ?? 3 * units.toUser('length', lattice.spacing));
    const scale = view.cssWidth / lattice.width;
    const box = { width: lattice.width, height: lattice.height, scale, heightPx: lattice.height * scale };
    let probe = null;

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
        mc, dt: 1, staticFs: staticSweeps, layout: box, fresh: false, warning: null,
        get timeFs() { return mc.sweeps; },
        step() { mc.run(1); },
        afterStep() {},
        setProbe(point) {
            if (point ? probe && point.x === probe.x && point.y === probe.y : !probe) return;
            probe = point && { x: point.x, y: point.y };
            applyProbe(probe);
        },
        readout: () => ({ temperature: mc.temperature, timeFs: mc.sweeps }),
        observables: () => ({ t: mc.sweeps, T: mc.temperature, energy: mc.energy() / lattice.count, order: mc.order() }),
        calls: {
            setTemperature: T => { mc.temperature = T; },
        },
        renderer: (ctx, extras = {}, data = {}) => createLatticeRenderer(ctx, mc, { ...data, dpr: view.dpr, scale }),
    };
}
