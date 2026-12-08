// Neighbour queries for choosing reaction candidates. Lengths are in the units style's length, angles in degrees.
// within() and pairs() return views of buffers reused by the next call of either: copy what you keep.
export class NeighborQuery {
    constructor(sim) {
        this._sim = sim;
        this._stamp = null;
        this._cell = 0;
        this._nx = 1;
        this._ny = 1;
        this._head = new Int32Array(1);
        this._next = new Int32Array(0);
        this._cx = new Int32Array(0);
        this._cy = new Int32Array(0);
        this._out = new Int32Array(64);
        this.builds = 0;
    }

    _periodic() {
        const bc = this._sim.boundary;
        return !!(bc?.periodicX || bc?.periodicY);
    }

    _delta(i, j) {
        const sim = this._sim, { x, y } = sim.store;
        let dx = x[j] - x[i], dy = y[j] - y[i];
        if (this._periodic()) { const mi = sim.boundary.minImage(dx, dy, sim); dx = mi[0]; dy = mi[1]; }
        this._dx = dx; this._dy = dy;
        return dx * dx + dy * dy;
    }

    _ensure(cell) {
        const sim = this._sim, store = sim.store, n = store.count;
        const stamp = `${sim.timeFs}|${sim._forceEvaluations}|${n}|${sim.topology.positionKey}|${sim.topologyVersion}`;
        if (stamp === this._stamp && cell <= this._cell) return;
        const bc = sim.boundary, W = sim.width, H = sim.height;
        const c = Math.max(cell, this._stamp === stamp ? this._cell : 0, 1e-9);
        const fold = (v, L, per) => per ? v - L * Math.floor(v / L) : v;
        const nx = bc?.periodicX ? Math.max(1, Math.min(Math.floor(W / c), 1 << 12)) : Math.max(1, Math.min(Math.floor(W / c), 1 << 12));
        const ny = bc?.periodicY ? Math.max(1, Math.min(Math.floor(H / c), 1 << 12)) : Math.max(1, Math.min(Math.floor(H / c), 1 << 12));
        this._nx = (bc?.periodicX && nx < 3) ? 1 : nx;
        this._ny = (bc?.periodicY && ny < 3) ? 1 : ny;
        const NX = this._nx, NY = this._ny;
        const cw = W / NX, ch = H / NY;
        if (this._head.length < NX * NY) this._head = new Int32Array(NX * NY);
        this._head.fill(-1, 0, NX * NY);
        if (this._next.length < n) { this._next = new Int32Array(n * 2); this._cx = new Int32Array(n * 2); this._cy = new Int32Array(n * 2); }
        const { x, y } = store;
        for (let k = 0; k < n; k++) {
            const cx = Math.max(0, Math.min(NX - 1, Math.floor(fold(x[k], W, bc?.periodicX) / cw) | 0));
            const cy = Math.max(0, Math.min(NY - 1, Math.floor(fold(y[k], H, bc?.periodicY) / ch) | 0));
            this._cx[k] = cx; this._cy[k] = cy;
            this._next[k] = this._head[cy * NX + cx];
            this._head[cy * NX + cx] = k;
        }
        this._stamp = stamp;
        this._cell = c;
        this.builds++;
    }

    _push(len, a, b) {
        if (len + 2 > this._out.length) { const o = new Int32Array(this._out.length * 2); o.set(this._out); this._out = o; }
        this._out[len] = a; this._out[len + 1] = b;
    }

    // Visits atoms j in the 3x3 cell block around atom i; cb(j) returns nothing.
    _around(i, cb) {
        const NX = this._nx, NY = this._ny, bc = this._sim.boundary;
        const cx0 = this._cx[i], cy0 = this._cy[i];
        const xl = NX === 1 ? 0 : -1, xh = NX === 1 ? 0 : 1, yl = NY === 1 ? 0 : -1, yh = NY === 1 ? 0 : 1;
        for (let dy = yl; dy <= yh; dy++) {
            let cy = cy0 + dy;
            if (cy < 0 || cy >= NY) { if (!bc?.periodicY) continue; cy = (cy + NY) % NY; }
            for (let dx = xl; dx <= xh; dx++) {
                let cx = cx0 + dx;
                if (cx < 0 || cx >= NX) { if (!bc?.periodicX) continue; cx = (cx + NX) % NX; }
                for (let j = this._head[cy * NX + cx]; j >= 0; j = this._next[j]) cb(j);
            }
        }
    }

    // Atoms j != i within r of atom i (minimum image). Returns a reused Int32Array view.
    within(i, r) {
        const sim = this._sim, n = sim.store.count;
        if (!Number.isInteger(i) || i < 0 || i >= n) throw new RangeError(`query.within: atom ${i} is not in 0..${n - 1}`);
        if (!(r >= 0)) throw new RangeError(`query.within: r must be a number >= 0, got ${r}`);
        const R = sim.units.toInternal('length', r), R2 = R * R;
        this._ensure(R);
        let len = 0;
        this._around(i, j => {
            if (j !== i && this._delta(i, j) <= R2) this._out[len++] = j;
        });
        return this._out.subarray(0, len);
    }

    // Flat [i0, j0, i1, j1, ...] with species a at i and species b at j, rmin <= distance <= rmax; i < j when a === b.
    // Returns a reused Int32Array view.
    pairs(a, b, rmin, rmax) {
        const sim = this._sim, store = sim.store, n = store.count;
        if (!(rmin >= 0) || !(rmax >= rmin)) throw new RangeError(`query.pairs: need 0 <= rmin <= rmax, got ${rmin}, ${rmax}`);
        const lo = sim.units.toInternal('length', rmin), hi = sim.units.toInternal('length', rmax);
        const lo2 = lo * lo, hi2 = hi * hi, sp = store.species, same = a === b;
        this._ensure(hi);
        let len = 0;
        for (let i = 0; i < n; i++) {
            if (sp[i] !== a) continue;
            this._around(i, j => {
                if (sp[j] !== b || j === i || (same && j < i)) return;
                const d2 = this._delta(i, j);
                if (d2 >= lo2 && d2 <= hi2) { this._push(len, i, j); len += 2; }
            });
        }
        return this._out.subarray(0, len);
    }

    distance(i, j) {
        this._check('distance', i, j);
        return this._sim.units.toUser('length', Math.sqrt(this._delta(i, j)));
    }

    // Angle at vertex j between the bonds to i and k, in degrees.
    angle(i, j, k) {
        this._check('angle', i, j, k);
        this._delta(j, i); const ax = this._dx, ay = this._dy;
        this._delta(j, k);
        const c = (ax * this._dx + ay * this._dy) / (Math.hypot(ax, ay) * Math.hypot(this._dx, this._dy));
        return Math.acos(Math.max(-1, Math.min(1, c))) * 180 / Math.PI;
    }

    _check(name, ...atoms) {
        const n = this._sim.store.count;
        for (const a of atoms) if (!Number.isInteger(a) || a < 0 || a >= n) throw new RangeError(`query.${name}: atom ${a} is not in 0..${n - 1}`);
    }
}
