export class SlabBoundary {
    isPeriodic = true;
    periodicX = false;
    periodicY = true;

    constructor() {
        this._mi = new Float64Array(2);
        this.resets = 0;
    }

    // Whether (x, y) is a position applyPosition leaves alone.
    contains(x, y, sim) { return x >= 0 && x <= sim.width && y >= 0 && y < sim.height; }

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

    // A body centre: null when inside, else x reflected off the walls (flipping vx) and y wrapped.
    wrapPoint(x, y, vx, vy, sim) {
        const W = sim.width, H = sim.height, period = 2 * W;
        if (x >= 0 && x <= W && y >= 0 && y < H) return null;
        const fold = ((x % period) + period) % period;
        if (!Number.isFinite(fold)) return null;
        const y1 = ((y % H) + H) % H;
        return fold > W ? { x: period - fold, y: y1, vx: -vx, vy, jumpX: 0, jumpY: Math.round((y - y1) / H) }
            : { x: fold, y: y1, vx, vy, jumpX: 0, jumpY: Math.round((y - y1) / H) };
    }

    // Returns a reused Float64Array - read immediately, do not store the reference.
    minImage(dx, dy, sim) {
        this._mi[0] = dx;
        this._mi[1] = dy - sim.height * Math.round(dy / sim.height);
        return this._mi;
    }
}
