// Uniform cell list for O(n) spatial neighbour queries.
// build() assigns particle indices to grid cells; forEachPair() visits each
// unique pair exactly once using the half-space neighbour stencil.
const STENCIL_X = [1, -1, 0, 1], STENCIL_Y = [0, 1, 1, 1];

export class CellGrid {
    constructor() {
        this._cells = null;
        this._nx    = 0;
        this._ny    = 0;
        this._cellW = 0;
        this._cellH = 0;
        this._occupied = [];
        this._sparse = true;
    }

    // store: ParticleStore. A boundary periodic in x or y folds that coordinate into the box, so an atom outside it
    // (a rigid-body member, which does not wrap on its own) lands in its image's cell.
    build(store, cutoff, width, height, boundary = null) {
        const nx = Math.max(1, Math.floor(width  / cutoff));
        const ny = Math.max(1, Math.floor(height / cutoff));
        this._nx    = nx;
        this._ny    = ny;
        this._cellW = width  / nx;
        this._cellH = height / ny;

        const total = nx * ny;
        if (!this._cells || this._cells.length !== total) {
            this._cells = new Array(total);
            this._occupied = [];
        } else {
            for (const c of this._occupied) this._cells[c].length = 0;
            this._occupied.length = 0;
        }

        const { x, y, count } = store, foldX = !!boundary?.periodicX, foldY = !!boundary?.periodicY;
        const cells = this._cells, occupied = this._occupied;
        for (let k = 0; k < count; k++) {
            const xk = foldX ? x[k] - width * Math.floor(x[k] / width) : x[k];
            const yk = foldY ? y[k] - height * Math.floor(y[k] / height) : y[k];
            const ci = Math.max(0, Math.min(nx - 1, (xk / this._cellW) | 0));
            const cj = Math.max(0, Math.min(ny - 1, (yk / this._cellH) | 0));
            const c = cj * nx + ci, cell = cells[c] ??= [];
            if (!cell.length) occupied.push(c);
            cell.push(k);
        }
        // Pairs are visited in ascending cell order: a sparse grid sorts its occupied cells, a dense one scans them all.
        this._sparse = occupied.length * 8 < total;
        if (this._sparse) occupied.sort((a, b) => a - b);
    }

    // Calls cb(i, j) for each unique unordered pair of particle indices whose
    // cells are within one cell of each other.  Requires nx >= 3 && ny >= 3
    // when periodic to guarantee no pair is visited twice.
    forEachPair(count, cb, periodic = false) {
        const { _nx: nx, _ny: ny, _cells: cells } = this;

        // Tiny periodic box: half-space stencil would double-count pairs - fall back.
        if (periodic && (nx < 3 || ny < 3)) {
            for (let a = 0; a < count; a++)
                for (let b = a + 1; b < count; b++) cb(a, b);
            return;
        }

        // Half-space stencil: each unordered cell pair visited exactly once.
        const sparse = this._sparse, occupied = this._occupied, m = sparse ? occupied.length : nx * ny;
        for (let k = 0; k < m; k++) {
            const c = sparse ? occupied[k] : k, cellA = cells[c];
            if (!cellA?.length) continue;
            const cy = (c / nx) | 0, cx = c - cy * nx;

            // (0,0) - same cell, upper triangle only
            for (let a = 0; a < cellA.length; a++)
                for (let b = a + 1; b < cellA.length; b++)
                    cb(cellA[a], cellA[b]);

            // Cross-cell neighbours (+1,0), (-1,+1), (0,+1), (+1,+1)
            for (let d = 0; d < 4; d++) {
                let ncx = cx + STENCIL_X[d];
                let ncy = cy + STENCIL_Y[d];

                if (periodic) {
                    ncx = ((ncx % nx) + nx) % nx;
                    ncy = ((ncy % ny) + ny) % ny;
                } else if (ncx < 0 || ncx >= nx || ncy < 0 || ncy >= ny) {
                    continue;
                }

                const cellB = cells[ncy * nx + ncx];
                if (!cellB?.length) continue;

                for (let a = 0; a < cellA.length; a++)
                    for (let b = 0; b < cellB.length; b++)
                        cb(cellA[a], cellB[b]);
            }
        }
    }
}
