// Neighbour queries for choosing reaction candidates. Lengths are in the units style's length, angles in degrees.
// within() and pairs() return views of buffers reused by the next call of either: copy what you keep.
// Cells are never finer than the longer box side over this many, so neither axis has more cells than this and the head
// array holds at most 1024^2 entries (4 MB) whatever the radius or the aspect ratio.
const MAX_CELLS_PER_SIDE = 1024;

export class NeighborQuery {
    constructor(sim) {
        this._sim = sim;
        this._key = new Float64Array(6);
        this._built = false;
        this._len = 0;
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
        const sim = this._sim, store = sim.store, n = store.count, key = this._key;
        const t = sim.timeFs, e = sim._forceEvaluations, m = sim.staleMarks, p = sim.topology.positionKey, v = sim.topologyVersion;
        const same = key[0] === t && key[1] === e && key[2] === n && key[3] === m && key[4] === p && key[5] === v && this._built;
        if (same && cell <= this._cell) return;
        const bc = sim.boundary, W = sim.width, H = sim.height, px = !!bc?.periodicX, py = !!bc?.periodicY;
        const c = Math.max(cell, same ? this._cell : 0, Math.max(W, H) / MAX_CELLS_PER_SIDE);
        const nx = Math.max(1, Math.floor(W / c)), ny = Math.max(1, Math.floor(H / c));
        const NX = this._nx = px && nx < 3 ? 1 : nx, NY = this._ny = py && ny < 3 ? 1 : ny;
        const cw = W / NX, ch = H / NY;
        if (this._head.length < NX * NY) this._head = new Int32Array(NX * NY);
        this._head.fill(-1, 0, NX * NY);
        if (this._next.length < n) { this._next = new Int32Array(n * 2); this._cx = new Int32Array(n * 2); this._cy = new Int32Array(n * 2); }
        if (this._out.length < n) this._out = new Int32Array(n * 2);
        const { x, y } = store;
        for (let k = 0; k < n; k++) {
            const xk = px ? x[k] - W * Math.floor(x[k] / W) : x[k], yk = py ? y[k] - H * Math.floor(y[k] / H) : y[k];
            const cx = Math.max(0, Math.min(NX - 1, Math.floor(xk / cw))), cy = Math.max(0, Math.min(NY - 1, Math.floor(yk / ch)));
            this._cx[k] = cx; this._cy[k] = cy;
            this._next[k] = this._head[cy * NX + cx];
            this._head[cy * NX + cx] = k;
        }
        key[0] = t; key[1] = e; key[2] = n; key[3] = m; key[4] = p; key[5] = v;
        this._built = true;
        this._cell = c;
        this.builds++;
    }

    _grow(need) {
        if (need <= this._out.length) return;
        const o = new Int32Array(Math.max(need, this._out.length * 2));
        o.set(this._out);
        this._out = o;
    }

    // Appends to _out from this._len: j for each hit (pairMode false), or i, j (pairMode true). spB null matches any species.
    _scan(i, lo2, hi2, spB, skipBelow, pairMode) {
        const NX = this._nx, NY = this._ny, bc = this._sim.boundary, sp = this._sim.store.species;
        const cx0 = this._cx[i], cy0 = this._cy[i];
        const xl = NX === 1 ? 0 : -1, xh = NX === 1 ? 0 : 1, yl = NY === 1 ? 0 : -1, yh = NY === 1 ? 0 : 1;
        for (let dy = yl; dy <= yh; dy++) {
            let cy = cy0 + dy;
            if (cy < 0 || cy >= NY) { if (!bc?.periodicY) continue; cy = (cy + NY) % NY; }
            for (let dx = xl; dx <= xh; dx++) {
                let cx = cx0 + dx;
                if (cx < 0 || cx >= NX) { if (!bc?.periodicX) continue; cx = (cx + NX) % NX; }
                for (let j = this._head[cy * NX + cx]; j >= 0; j = this._next[j]) {
                    if (j === i || j < skipBelow || (spB !== null && sp[j] !== spB)) continue;
                    const d2 = this._delta(i, j);
                    if (d2 < lo2 || d2 > hi2) continue;
                    this._grow(this._len + 2);
                    if (pairMode) this._out[this._len++] = i;
                    this._out[this._len++] = j;
                }
            }
        }
    }

    // Atoms j != i within r of atom i (minimum image). Returns a view of a buffer reused by the next within() or pairs().
    within(i, r) {
        const sim = this._sim, n = sim.store.count;
        this._check('within', i);
        if (!(r >= 0)) throw new RangeError(`query.within: r must be a number >= 0, got ${r}`);
        const R = sim.units.toInternal('length', r);
        this._ensure(R);
        this._len = 0;
        this._scan(i, 0, R * R, null, 0, false);
        return this._out.subarray(0, this._len);
    }

    // Flat [i0, j0, i1, j1, ...] with species a at i and b at j, rmin <= distance <= rmax; i < j when a === b.
    // Returns a view of a buffer reused by the next within() or pairs(); for a !== b the pairs are not ordered by i < j.
    pairs(a, b, rmin, rmax) {
        const sim = this._sim, n = sim.store.count, sp = sim.store.species;
        if (!(rmin >= 0) || !(rmax >= rmin)) throw new RangeError(`query.pairs: need 0 <= rmin <= rmax, got ${rmin}, ${rmax}`);
        const lo = sim.units.toInternal('length', rmin), hi = sim.units.toInternal('length', rmax);
        this._ensure(hi);
        this._len = 0;
        for (let i = 0; i < n; i++) if (sp[i] === a) this._scan(i, lo * lo, hi * hi, b, a === b ? i + 1 : 0, true);
        return this._out.subarray(0, this._len);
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
