import { cellIndex } from '../boundary/wrap.js';

const CX = 2, CY = 3;   // cells per reach along x and y

const grown = (a, n, Type) => (a && a.length >= n ? a : new Type(Math.max(n, 2 * (a?.length ?? 0))));

// Half pair rows: the partners of atom order[a] are partner[start[a]] to partner[start[a + 1] - 1], each pair once.
// Atoms are taken in cell order and only those with a non-zero mask.
class PairRows {
    n = 0;
    stale = true;
    order = null; start = null; partner = new Int32Array(4096);
    _mask = null; _ref = null; _cell = null; _lx = null; _ly = null; _first = null;
    _count = -1; _W = 0; _H = 0; _reach = 0; _skin = 0; _px = false; _py = false;

    // Whether the rows still hold every pair within reach: same atoms, box and range, no atom newly in the mask, and
    // none further than half a skin from where the rows saw it.
    valid(store, sim, reach, skin, mask) {
        const { x, y, count } = store, W = sim.width, H = sim.height, bc = sim.boundary, px = !!bc?.periodicX, py = !!bc?.periodicY;
        if (this.stale || count !== this._count || W !== this._W || H !== this._H || reach !== this._reach || skin !== this._skin || px !== this._px || py !== this._py) return false;
        const ref = this._ref, had = this._mask, lim = 0.25 * skin * skin, hW = W / 2, hH = H / 2;
        for (let i = 0; i < count; i++) {
            if (!mask[i]) continue;
            if (!had[i]) return false;
            let dx = x[i] - ref[2 * i], dy = y[i] - ref[2 * i + 1];
            if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
            if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
            if (dx * dx + dy * dy > lim) return false;
        }
        return true;
    }

    build(store, sim, reach, skin, mask) {
        const { x, y, count } = store, W = sim.width, H = sim.height, bc = sim.boundary, px = !!bc?.periodicX, py = !!bc?.periodicY;
        const rl = reach + skin, rl2 = rl * rl, hW = W / 2, hH = H / 2;
        this.stale = false;
        this._count = count; this._W = W; this._H = H; this._reach = reach; this._skin = skin; this._px = px; this._py = py;
        const order = this.order = grown(this.order, count, Int32Array), start = this.start = grown(this.start, count + 1, Int32Array);
        const lx = this._lx = grown(this._lx, count, Float64Array), ly = this._ly = grown(this._ly, count, Float64Array);
        const cell = this._cell = grown(this._cell, count, Int32Array);
        if (skin > 0) {
            const ref = this._ref = grown(this._ref, 2 * count, Float64Array), had = this._mask = grown(this._mask, count, Uint8Array);
            for (let i = 0; i < count; i++) { ref[2 * i] = x[i]; ref[2 * i + 1] = y[i]; had[i] = mask[i]; }
        }

        // A periodic box too small for its cells to hold each neighbour once is one cell, whose atoms all pair. The cells of a
        // large box are at most a few per atom, so a few atoms in a wide box do not pay for its area.
        const most = Math.max(64, Math.ceil(Math.sqrt(4 * count)));
        let nx = Math.max(1, Math.min(most, Math.floor(W * CX / rl))), ny = Math.max(1, Math.min(most, Math.floor(H * CY / rl)));
        const single = (px && nx < 2 * CX + 1) || (py && ny < 2 * CY + 1);
        if (single) nx = ny = 1;
        const first = this._first = grown(this._first, nx * ny + 1, Int32Array).fill(0, 0, nx * ny + 1);
        for (let i = 0; i < count; i++) {
            if (!mask[i]) continue;
            const c = cell[i] = cellIndex(x[i], W, nx, px) * ny + cellIndex(y[i], H, ny, py);
            first[c]++;
        }
        let n = 0;
        for (let c = 0; c <= nx * ny; c++) { const m = first[c]; first[c] = n; n += m; }
        for (let i = 0; i < count; i++) if (mask[i]) order[first[cell[i]]++] = i;
        for (let c = nx * ny; c > 0; c--) first[c] = first[c - 1];
        first[0] = 0;
        for (let a = 0; a < n; a++) { lx[a] = x[order[a]]; ly[a] = y[order[a]]; }
        this.n = n;

        const foldX = px, foldY = py, cw = W / nx, ch = H / ny;
        let partner = this.partner, m = 0;
        start[0] = 0;
        for (let a = 0; a < n; a++) {
            const xa = lx[a], ya = ly[a], c = cell[order[a]], ci = (c / ny) | 0, cj = c - ci * ny;
            if (m + n > partner.length) {
                partner = new Int32Array(Math.max(2 * partner.length, m + n));
                partner.set(this.partner);
                this.partner = partner;
            }
            for (let ox = 0; ox <= CX; ox++) {
                let ax = ci + ox;
                if (ax >= nx) { if (!foldX || single) break; ax -= nx; }
                // Cells within the reach in y, given the x distance to the column: a span, and a second one across the edge.
                const gx = Math.max(0, ox - 1) * cw, ry = single ? 0 : Math.ceil(Math.sqrt(Math.max(0, rl2 - gx * gx)) / ch);
                let lo = cj - ry, hi = cj + ry, lo2 = 0, hi2 = -1;
                if (lo < 0) { if (foldY) { lo2 = ny + lo; hi2 = ny - 1; } lo = 0; }
                if (hi >= ny) { if (foldY) { lo2 = 0; hi2 = hi - ny; } hi = ny - 1; }
                for (let span = 0; span < 2; span++) {
                    const l = span ? lo2 : lo, h = span ? hi2 : hi;
                    if (h < l) continue;
                    const base = ax * ny, end = first[base + h + 1];
                    for (let b = ox === 0 ? Math.max(a + 1, first[base + l]) : first[base + l]; b < end; b++) {
                        let dx = xa - lx[b], dy = ya - ly[b];
                        if (foldX && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                        if (foldY && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                        if (dx * dx + dy * dy < rl2) partner[m++] = order[b];
                    }
                }
            }
            start[a + 1] = m;
        }
    }
}

// The neighbour pairs of a pair force: rows within the cutoff plus a skin, kept until an atom has moved half the skin.
// mask says which atoms take part, in both calls; an atom that joins it later makes the list rebuild.
export class VerletList {
    constructor() {
        this.rebuilds = 0;
        this._rows = new PairRows();
        this._scan = null;
        this._aside = null;
    }

    invalidate() { this._rows.stale = true; }

    // The rows for a force evaluation, brought up to date. Without a skin they are built on every call.
    update(store, sim, reach, skin, mask) {
        if (!(skin > 0)) return this._fresh(store, sim, reach, mask);
        if (!this._rows.valid(store, sim, reach, skin, mask)) {
            this._keepAside(sim.topology);
            this._rows.build(store, sim, reach, skin, mask);
            this.rebuilds++;
        }
        return this._rows;
    }

    // Rows to read energies from: the list where it is valid, else a scan that leaves it alone, so that reading an
    // energy never changes the steps after it.
    read(store, sim, reach, skin, mask) {
        return skin > 0 && this._rows.valid(store, sim, reach, skin, mask) ? this._rows : this._fresh(store, sim, reach, mask);
    }

    _fresh(store, sim, reach, mask) {
        const rows = this._scan ??= new PairRows();
        rows.build(store, sim, reach, 0, mask);
        return rows;
    }

    // Rows rebuilt inside a topology transaction leave those of the state before it aside, and a rollback takes them up
    // again, so the steps after it are those of a simulation that never began the transaction.
    _keepAside(top) {
        const a = this._aside ??= { rows: new PairRows(), tx: -1, kept: false };
        if (!top?._tx || a.kept) return;
        this._trade();
        a.tx = top._txCount;
        a.kept = true;
    }

    closed(id, rolledBack) {
        const a = this._aside;
        if (!a?.kept || a.tx !== id) return;
        if (rolledBack) {
            const stale = this._rows.stale;
            this._trade();
            this._rows.stale ||= stale;
        }
        a.kept = false;
    }

    _trade() { const a = this._aside, rows = this._rows; this._rows = a.rows; a.rows = rows; }
}
