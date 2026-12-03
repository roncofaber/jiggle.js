export class SlabBoundary {
    isPeriodic = true;

    constructor() {
        this._mi = new Float64Array(2);
    }

    applyPosition(store, i, sim) {
        while (store.x[i] < 0)         { store.x[i] = -store.x[i];                 store.vx[i] =  Math.abs(store.vx[i]); }
        while (store.x[i] > sim.width) { store.x[i] = 2 * sim.width - store.x[i]; store.vx[i] = -Math.abs(store.vx[i]); }
        store.y[i] = ((store.y[i] % sim.height) + sim.height) % sim.height;
    }

    // Returns a reused Float64Array - read immediately, do not store the reference.
    minImage(dx, dy, sim) {
        this._mi[0] = dx;
        this._mi[1] = dy - sim.height * Math.round(dy / sim.height);
        return this._mi;
    }
}
