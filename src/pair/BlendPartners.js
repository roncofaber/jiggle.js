// The pair forces' blend correction (topology.setBlend). A blended atom i of species A, blend species B and weight w
// interacts with a partner j as (1 - w) U(A, j) + w U(B, j), and with a blended partner bilinearly; the main kernel has
// added U(A, j), so this adds the rest. Charges are not blended. The force supplies, on its own type tables,
// _blendType(name) (-1 for a species it has no type for), _blendScale(i, j) (the pair's special weight, 0 to leave it
// out as the main kernel does) and _blendPair(ta, tb, d2, i, j, energy) (for a pair of types, both >= 0, at d2 > 0: with
// energy its energy, else the force over r).
export class BlendPartners {
    constructor() {
        this.start = new Int32Array(9);
        this.list = new Int32Array(256);
        this.slot = new Int32Array(0);
        this.tB = new Int32Array(8);
        this._ref = new Float64Array(16);
        this._stamp = new Float64Array(6).fill(NaN);
        this._sum = 0;
    }

    // Whether the stamp differs from the one at the last build, which keeps it.
    stale(a, b, c, d, e, f) {
        const s = this._stamp;
        if (s[0] === a && s[1] === b && s[2] === c && s[3] === d && s[4] === e && s[5] === f) return false;
        s[0] = a; s[1] = b; s[2] = c; s[3] = d; s[4] = e; s[5] = f;
        return true;
    }

    // Whether a blended atom has moved more than sqrt(lim2) since the build.
    moved(store, sim, top, lim2) {
        const { x, y } = store, ref = this._ref, atoms = top._blendAtoms, W = sim.width, H = sim.height;
        const px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
        for (let k = 0, m = top._blendCount; k < m; k++) {
            let dx = x[atoms[k]] - ref[2 * k], dy = y[atoms[k]] - ref[2 * k + 1];
            if (px) dx -= W * Math.round(dx / W);
            if (py) dy -= H * Math.round(dy / H);
            if (dx * dx + dy * dy > lim2) return true;
        }
        return false;
    }

    // For each blended atom, the atoms within r of it in index order: the blended ones and those keep(j) passes (all
    // without keep).
    build(store, sim, top, r, keep = null) {
        const { x, y, count } = store, m = top._blendCount, atoms = top._blendAtoms, r2 = r * r;
        const W = sim.width, H = sim.height, hW = 0.5 * W, hH = 0.5 * H, px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
        if (this.slot.length < count) this.slot = new Int32Array(Math.max(count, 2 * this.slot.length));
        if (this.start.length < m + 1) this.start = new Int32Array(2 * m + 1);
        if (this._ref.length < 2 * m) this._ref = new Float64Array(4 * m);
        const slot = this.slot.fill(-1, 0, count), start = this.start, ref = this._ref;
        for (let k = 0; k < m; k++) slot[atoms[k]] = k;
        let n = 0;
        for (let k = 0; k < m; k++) {
            const i = atoms[k], xi = x[i], yi = y[i];
            start[k] = n; ref[2 * k] = xi; ref[2 * k + 1] = yi;
            for (let j = 0; j < count; j++) {
                if (j === i || (keep && slot[j] < 0 && !keep(j))) continue;
                let dx = xi - x[j];
                if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                if (dx * dx >= r2) continue;
                let dy = yi - y[j];
                if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                if (dx * dx + dy * dy >= r2) continue;
                if (n >= this.list.length) { const l = new Int32Array(2 * this.list.length); l.set(this.list); this.list = l; }
                this.list[n++] = j;
            }
        }
        start[m] = n;
    }

    // Adds the correction's forces to fx and fy when given, else returns its energy. typeOf: the atoms' present types;
    // r2max: the square of the largest cutoff.
    correct(store, sim, top, force, typeOf, r2max, fx, fy) {
        const { x, y } = store, W = sim.width, H = sim.height, hW = 0.5 * W, hH = 0.5 * H;
        const px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
        const m = top._blendCount, atoms = top._blendAtoms, w = top._blendW, names = top._blendSpecies;
        if (this.tB.length < m) this.tB = new Int32Array(2 * m);
        const tB = this.tB, { start, list, slot } = this, energy = !fx;
        for (let k = 0; k < m; k++) tB[k] = force._blendType(names[k]);
        let e = 0;
        for (let k = 0; k < m; k++) {
            const wi = w[k];
            if (wi === 0) continue;
            const i = atoms[k], ai = typeOf[i], bi = tB[k];
            for (let p = start[k], end = start[k + 1]; p < end; p++) {
                const j = list[p], l = slot[j], wj = l >= 0 ? w[l] : 0;
                if (wj > 0 && l < k) continue;
                let dx = x[i] - x[j], dy = y[i] - y[j];
                if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 === 0 || d2 >= r2max) continue;
                const s = force._blendScale(i, j);
                if (s === 0) continue;
                const aj = typeOf[j];
                this._sum = 0;
                if (wj === 0) {
                    this._term(force, -wi, ai, aj, d2, i, j, energy);
                    this._term(force, wi, bi, aj, d2, i, j, energy);
                } else {
                    const bj = tB[l];
                    this._term(force, wi * wj - wi - wj, ai, aj, d2, i, j, energy);
                    this._term(force, wi * (1 - wj), bi, aj, d2, i, j, energy);
                    this._term(force, wj * (1 - wi), ai, bj, d2, i, j, energy);
                    this._term(force, wi * wj, bi, bj, d2, i, j, energy);
                }
                const g = s * this._sum;
                if (energy) e += g;
                else { fx[i] += g * dx; fy[i] += g * dy; fx[j] -= g * dx; fy[j] -= g * dy; }
            }
        }
        return e;
    }

    _term(force, c, ta, tb, d2, i, j, energy) {
        if (c !== 0 && ta >= 0 && tb >= 0) this._sum += c * force._blendPair(ta, tb, d2, i, j, energy);
    }
}
