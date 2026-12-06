// Sites of a periodic 2D lattice: positions (internal length), the periodic box, and neighbours in compressed rows
// (the neighbours of site i are neighbors[offsets[i]] to neighbors[offsets[i + 1] - 1]).
export class Lattice {
    constructor({ style, x, y, width, height, spacing, neighbors }) {
        const count = x.length;
        if (y.length !== count || neighbors.length !== count) throw new RangeError('Lattice: x, y and neighbors need one entry per site');
        this.style   = style;
        this.count   = count;
        this.x       = Float64Array.from(x);
        this.y       = Float64Array.from(y);
        this.width   = width;
        this.height  = height;
        this.spacing = spacing;
        this.offsets = new Int32Array(count + 1);
        for (let i = 0; i < count; i++) this.offsets[i + 1] = this.offsets[i] + neighbors[i].length;
        this.neighbors = Int32Array.from(neighbors.flat());
    }
}
