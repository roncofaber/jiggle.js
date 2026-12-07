export class AbsorbingBoundary {
    isPeriodic = false;
    periodicX = false;
    periodicY = false;

    constructor({ onRemove = null } = {}) {
        this.onRemove = onRemove;
    }

    // Whether (x, y) is a position applyPosition leaves alone.
    contains(x, y, sim) { return true; }

    applyPosition() {}

    // Bodies are not removed; their members are, which a rigid set refuses.
    wrapPoint() { return null; }

    minImage(dx, dy) { return [dx, dy]; }

    // Removes through sim.removeParticle (O(1) swap-remove), so forces and constraints renumber or refuse.
    // Iterates backwards so swap-removal never skips an unprocessed index.
    filterParticles(store, sim) {
        const { width, height } = sim;
        for (let i = store.count - 1; i >= 0; i--) {
            if (store.x[i] < 0 || store.x[i] > width || store.y[i] < 0 || store.y[i] > height) {
                if (this.onRemove) this.onRemove(store, i);
                sim.removeParticle(i);
            }
        }
    }
}
