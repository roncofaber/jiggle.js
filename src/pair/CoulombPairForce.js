// Real-space Coulomb pairs within kernel.rc for any Simulation, through a cell list and the boundary's minimum
// image (needs rc below half of each periodic box length). exclude(i, j) marks pairs left out of the real-space
// sum; with a kernel that has exclusion tables (EwaldKernel) they get its correction instead, which assumes
// excluded pairs lie within rc of each other, as atoms of one molecule do.
export class CoulombPairForce {
    constructor({ kernel, exclude = null }) {
        this.kernel = kernel;
        this.exclude = exclude;
        this._head = null;
        this._next = null;
    }

    _pairs(store, sim, visit) {
        const { x, y, charge, count } = store, { rc2 } = this.kernel, bc = sim.boundary;
        const rc = this.kernel.rc, W = sim.width, H = sim.height;
        const nx = Math.max(1, Math.floor(W / rc)), ny = Math.max(1, Math.floor(H / rc));
        const exclude = this.exclude, corrected = !!this.kernel.exclusionFOverR;
        const check = (i, j) => {
            const mi = bc.minImage(x[i] - x[j], y[i] - y[j], sim), dx = mi[0], dy = mi[1], r2 = dx * dx + dy * dy;
            if (exclude && exclude(i, j)) { if (corrected) visit(i, j, dx, dy, r2, true); return; }
            if (r2 < rc2) visit(i, j, dx, dy, r2, false);
        };
        if (nx < 3 || ny < 3) {
            for (let i = 0; i < count; i++) {
                if (charge[i] === 0) continue;
                for (let j = i + 1; j < count; j++) if (charge[j] !== 0) check(i, j);
            }
            return;
        }
        const cw = W / nx, ch = H / ny;
        if (!this._head || this._head.length !== nx * ny) this._head = new Int32Array(nx * ny);
        if (!this._next || this._next.length < count) this._next = new Int32Array(count);
        const head = this._head.fill(-1), next = this._next, cell = new Int32Array(count);
        for (let i = 0; i < count; i++) {
            if (charge[i] === 0) { cell[i] = -1; continue; }
            const c = Math.min(nx - 1, Math.max(0, (x[i] / cw) | 0)) * ny + Math.min(ny - 1, Math.max(0, (y[i] / ch) | 0));
            cell[i] = c; next[i] = head[c]; head[c] = i;
        }
        const px = bc.periodicX, py = bc.periodicY;
        for (let i = 0; i < count; i++) {
            if (cell[i] < 0) continue;
            const ci = (cell[i] / ny) | 0, cj = cell[i] % ny;
            for (let ox = -1; ox <= 1; ox++) {
                let ax = ci + ox;
                if (px) ax = (ax + nx) % nx; else if (ax < 0 || ax >= nx) continue;
                for (let oy = -1; oy <= 1; oy++) {
                    let ay = cj + oy;
                    if (py) ay = (ay + ny) % ny; else if (ay < 0 || ay >= ny) continue;
                    for (let j = head[ax * ny + ay]; j !== -1; j = next[j]) if (j > i) check(i, j);
                }
            }
        }
    }

    apply(store, sim) {
        const { charge, fx, fy } = store, k = this.kernel;
        this._pairs(store, sim, (i, j, dx, dy, r2, excluded) => {
            const f = charge[i] * charge[j] * (excluded ? k.exclusionFOverR(r2) : k.fOverR(r2));
            fx[i] += f * dx; fy[i] += f * dy; fx[j] -= f * dx; fy[j] -= f * dy;
        });
    }

    potentialEnergy(store, sim) {
        const { charge } = store, k = this.kernel;
        let e = 0;
        this._pairs(store, sim, (i, j, dx, dy, r2, excluded) => {
            e += charge[i] * charge[j] * (excluded ? k.exclusionEnergyR2(r2) : k.energyR2(r2));
        });
        return e;
    }
}
