export class ReflectiveBoundary {
    isPeriodic = false;
    periodicX = false;
    periodicY = false;

    // Whether (x, y) is a position applyPosition leaves alone.
    contains(x, y, sim) { return x >= 0 && x <= sim.width && y >= 0 && y <= sim.height; }

    applyPosition(store, i, sim) {
        while (store.x[i] < 0)           { store.x[i] = -store.x[i];                  store.vx[i] =  Math.abs(store.vx[i]); }
        while (store.x[i] > sim.width)   { store.x[i] = 2 * sim.width  - store.x[i]; store.vx[i] = -Math.abs(store.vx[i]); }
        while (store.y[i] < 0)           { store.y[i] = -store.y[i];                  store.vy[i] =  Math.abs(store.vy[i]); }
        while (store.y[i] > sim.height)  { store.y[i] = 2 * sim.height - store.y[i]; store.vy[i] = -Math.abs(store.vy[i]); }
    }

    wrapPoint(x, y, vx, vy, sim) {
        if (x >= 0 && x <= sim.width && y >= 0 && y <= sim.height) return null;
        const p = { x, y, vx, vy, jumpX: 0, jumpY: 0 };
        while (p.x < 0)          { p.x = -p.x;                  p.vx =  Math.abs(p.vx); }
        while (p.x > sim.width)  { p.x = 2 * sim.width - p.x;  p.vx = -Math.abs(p.vx); }
        while (p.y < 0)          { p.y = -p.y;                  p.vy =  Math.abs(p.vy); }
        while (p.y > sim.height) { p.y = 2 * sim.height - p.y; p.vy = -Math.abs(p.vy); }
        return p;
    }

    minImage(dx, dy) { return [dx, dy]; }
}
