export class PeriodicBoundary {
    isPeriodic = true;
    periodicX = true;
    periodicY = true;

    constructor() {
        this._mi = new Float64Array(2);
    }

    // Whether (x, y) is a position applyPosition leaves alone.
    contains(x, y, sim) { return x >= 0 && x < sim.width && y >= 0 && y < sim.height; }

    applyPosition(store, i, sim) {
        const x = store.x[i], y = store.y[i];
        store.x[i] = ((x % sim.width)  + sim.width)  % sim.width;
        store.y[i] = ((y % sim.height) + sim.height) % sim.height;
        if (store.x[i] !== x) store.imageX[i] += Math.round((x - store.x[i]) / sim.width);
        if (store.y[i] !== y) store.imageY[i] += Math.round((y - store.y[i]) / sim.height);
    }

    // A body centre: null when inside, else the folded point and the box lengths crossed.
    wrapPoint(x, y, vx, vy, sim) {
        const W = sim.width, H = sim.height;
        if ((x >= 0 && x < W && y >= 0 && y < H) || !Number.isFinite(x + y)) return null;
        const jumpX = Math.floor(x / W), y1 = ((y % H) + H) % H;
        return { x: x - W * jumpX, y: y1, vx, vy, jumpX, jumpY: Math.round((y - y1) / H) };
    }

    // Returns a reused Float64Array - read immediately, do not store the reference.
    minImage(dx, dy, sim) {
        this._mi[0] = dx - sim.width  * Math.round(dx / sim.width);
        this._mi[1] = dy - sim.height * Math.round(dy / sim.height);
        return this._mi;
    }
}
