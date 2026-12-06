import { Lattice } from './Lattice.js';
import { positive, positiveInt } from '../utils/validate.js';

function checkSize(style, nx, ny, { min = [3, 3], even = [false, false] } = {}) {
    for (const [name, n, lo, ev] of [['nx', nx, min[0], even[0]], ['ny', ny, min[1], even[1]]]) {
        positiveInt(`${style} lattice ${name}`, n);
        if (n < lo || (ev && n % 2)) throw new RangeError(`${style} lattice ${name} must be ${ev ? 'an even number ' : ''}at least ${lo}, got ${n}`);
    }
}

const wrap = (k, n) => ((k % n) + n) % n;

// Every lattice places its sites symmetrically inside the box [0, width] x [0, height].

// Square lattice, 4 neighbours.
export function squareLattice({ nx, ny, spacing = 1 }) {
    checkSize('sq', nx, ny);
    positive('sq lattice spacing', spacing);
    const id = (ix, iy) => wrap(iy, ny) * nx + wrap(ix, nx);
    const x = [], y = [], neighbors = [];
    for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
        x.push((ix + 0.5) * spacing); y.push((iy + 0.5) * spacing);
        neighbors.push([id(ix + 1, iy), id(ix - 1, iy), id(ix, iy + 1), id(ix, iy - 1)]);
    }
    return new Lattice({ style: 'sq', x, y, width: nx * spacing, height: ny * spacing, spacing, neighbors });
}

// Triangular lattice, 6 neighbours: rows of nx sites, odd rows shifted by half a spacing, so ny must be even.
export function triangularLattice({ nx, ny, spacing = 1 }) {
    checkSize('tri', nx, ny, { min: [3, 4], even: [false, true] });
    positive('tri lattice spacing', spacing);
    const id = (ix, iy) => wrap(iy, ny) * nx + wrap(ix, nx);
    const h = spacing * Math.sqrt(3) / 2;
    const x = [], y = [], neighbors = [];
    for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
        const s = iy % 2;
        x.push((ix + 0.25 + s / 2) * spacing); y.push((iy + 0.5) * h);
        neighbors.push([id(ix + 1, iy), id(ix - 1, iy), id(ix - 1 + s, iy + 1), id(ix + s, iy + 1), id(ix - 1 + s, iy - 1), id(ix + s, iy - 1)]);
    }
    return new Lattice({ style: 'tri', x, y, width: nx * spacing, height: ny * h, spacing, neighbors });
}

// Honeycomb lattice, 3 neighbours, as ny zigzag rows of nx sites (a brick wall): each site bonds left and right,
// and up when ix + iy is even, down otherwise.
export function honeycombLattice({ nx, ny, spacing = 1 }) {
    checkSize('hex', nx, ny, { min: [4, 2], even: [true, true] });
    positive('hex lattice spacing', spacing);
    const id = (ix, iy) => wrap(iy, ny) * nx + wrap(ix, nx);
    const x = [], y = [], neighbors = [];
    for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
        const up = (ix + iy) % 2 === 0;
        x.push((ix + 0.5) * spacing * Math.sqrt(3) / 2); y.push((1.5 * iy + (up ? 0.75 : 0.25)) * spacing);
        neighbors.push([id(ix + 1, iy), id(ix - 1, iy), id(ix, up ? iy + 1 : iy - 1)]);
    }
    return new Lattice({ style: 'hex', x, y, width: nx * spacing * Math.sqrt(3) / 2, height: 1.5 * ny * spacing, spacing, neighbors });
}
