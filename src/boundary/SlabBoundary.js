export class SlabBoundary {
    isPeriodic = true;
    periodicX = false;
    periodicY = true;

    constructor() {
        this._mi = new Float64Array(2);
        this.resets = 0;
    }

    applyPosition(store, i, sim) {
        const x = store.x[i];
        if (Number.isFinite(x)) {
            const period = 2 * sim.width;
            const fold = ((x % period) + period) % period;
            store.x[i] = fold > sim.width ? period - fold : fold;
            if (fold > sim.width) store.vx[i] = -store.vx[i];
        } else {
            this.resets++;
            store.x[i] = sim.width / 2;
            store.vx[i] = 0;
        }
        if (Number.isFinite(store.y[i])) {
            const y = store.y[i];
            store.y[i] = ((y % sim.height) + sim.height) % sim.height;
            if (store.y[i] !== y) store.imageY[i] += Math.round((y - store.y[i]) / sim.height);
        } else {
            this.resets++;
            store.y[i] = sim.height / 2;
            store.vy[i] = 0;
        }
    }

    // Returns a reused Float64Array - read immediately, do not store the reference.
    minImage(dx, dy, sim) {
        this._mi[0] = dx;
        this._mi[1] = dy - sim.height * Math.round(dy / sim.height);
        return this._mi;
    }
}
