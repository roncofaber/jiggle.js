import { Constraint } from './Constraint.js';

// Fixed distances between atom pairs, [[i, j, length], ...] in Å. Positions by SHAKE (Ryckaert, Ciccotti and
// Berendsen 1977) against the bond vectors before the drift, which also corrects the velocities by the displacement
// over h; velocities by RATTLE (Andersen 1983), removing each pair's relative velocity along its bond. Iterates until
// every length is within tolerance (relative) and every stretching rate below tolerance (1/fs), and throws past
// maxIter. Fixed atoms do not move.
export class RattleConstraint extends Constraint {
    constructor({ pairs, tolerance = 1e-10, maxIter = 500 }) {
        super();
        if (!Array.isArray(pairs)) throw new RangeError('RattleConstraint: pairs must be [[i, j, length], ...]');
        for (const p of pairs) {
            if (!Array.isArray(p) || p.length !== 3 || !Number.isInteger(p[0]) || !Number.isInteger(p[1]) || p[0] === p[1] || !(p[2] > 0)) {
                throw new RangeError(`RattleConstraint: each pair must be [i, j, length] with i != j and length > 0, got ${JSON.stringify(p)}`);
            }
        }
        if (!(tolerance > 0)) throw new RangeError('RattleConstraint: tolerance must be positive');
        if (!Number.isInteger(maxIter) || maxIter <= 0) throw new RangeError('RattleConstraint: maxIter must be a positive integer');
        this._pairs = pairs.map(p => [...p]);
        this._view = null;
        this.tolerance = tolerance;
        this.maxIter = maxIter;
    }

    // A view of the topology's bonds of the given types, each held at its type's r0, followed on every call: adding or
    // removing such a bond adds or removes a constraint, and atom removal needs no renumbering here.
    static fromTopology(topology, types, { tolerance, maxIter } = {}) {
        if (!(types instanceof Set)) throw new RangeError('RattleConstraint.fromTopology: types must be a Set of bond type names');
        const c = new RattleConstraint({ pairs: [], ...(tolerance !== undefined && { tolerance }), ...(maxIter !== undefined && { maxIter }) });
        c._view = { topology, types, version: -1, typesSeen: -1 };
        return c;
    }

    get pairs() {
        const view = this._view;
        if (!view) return this._pairs;
        const top = view.topology, table = top.tables.bond, rows = top.coefficients('bond');
        if (view.version !== table.version || view.typesSeen !== rows.length) {
            const columns = top.coefficientNames('bond'), r0 = columns.indexOf('r0'), names = top.typeNames('bond'), pairs = [];
            for (let b = 0; b < table.count; b++) {
                const t = table.type[b];
                if (!view.types.has(names[t])) continue;
                if (r0 < 0) throw new RangeError(`RattleConstraint: bond type '${names[t]}' has ${columns.join(', ')}, without the r0 a bond is held at`);
                const d = rows[t][r0];
                if (!(d > 0)) throw new RangeError(`RattleConstraint: bond type '${names[t]}' needs a positive r0 to be constrained`);
                pairs.push([table.atoms[2 * b], table.atoms[2 * b + 1], d]);
            }
            this._pairs = pairs;
            view.version = table.version;
            view.typesSeen = rows.length;
        }
        return this._pairs;
    }

    dof(group = null) {
        const pairs = this.pairs;
        if (!group) return pairs.length;
        let n = 0;
        for (const [i, j] of pairs) if (group.has(i) && group.has(j)) n++;
        return n;
    }

    positions(sim, reference, h) {
        const { x, y, vx, vy, mass, fixed } = sim.store, bc = sim.boundary, tol2 = 2 * this.tolerance, pairs = this.pairs;
        for (let iter = 0; iter < this.maxIter; iter++) {
            let done = true;
            for (const [i, j, d] of pairs) {
                const wi = fixed[i] ? 0 : 1 / mass[i], wj = fixed[j] ? 0 : 1 / mass[j];
                if (wi + wj === 0) continue;
                const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
                const d2 = d * d, diff = d2 - (dx * dx + dy * dy);
                if (Math.abs(diff) <= tol2 * d2) continue;
                done = false;
                const [rx, ry] = bc.minImage(reference.x[i] - reference.x[j], reference.y[i] - reference.y[j], sim);
                const dot = rx * dx + ry * dy;
                if (!(Math.abs(dot) > 1e-12 * d2)) throw new Error(`RattleConstraint: bond ${i}-${j} turned perpendicular to itself in one step; reduce the time step`);
                const g = diff / (2 * dot * (wi + wj));
                x[i] += g * wi * rx; y[i] += g * wi * ry;
                x[j] -= g * wj * rx; y[j] -= g * wj * ry;
                vx[i] += g * wi * rx / h; vy[i] += g * wi * ry / h;
                vx[j] -= g * wj * rx / h; vy[j] -= g * wj * ry / h;
            }
            if (done) return iter > 0;
        }
        throw new Error(`RattleConstraint did not converge in ${this.maxIter} iterations; reduce the time step or loosen the tolerance`);
    }

    // SHAKE along the present bond vectors, then RATTLE. An infinite h makes the position move instantaneous, so it
    // leaves the velocities to RATTLE.
    project(sim) {
        const { x, y, count } = sim.store;
        const moved = this.positions(sim, { x: x.slice(0, count), y: y.slice(0, count) }, Infinity);
        return this.velocities(sim) || moved;
    }

    velocities(sim) {
        const { x, y, vx, vy, mass, fixed } = sim.store, bc = sim.boundary, pairs = this.pairs;
        for (let iter = 0; iter < this.maxIter; iter++) {
            let done = true;
            for (const [i, j, d] of pairs) {
                const wi = fixed[i] ? 0 : 1 / mass[i], wj = fixed[j] ? 0 : 1 / mass[j];
                if (wi + wj === 0) continue;
                const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
                const dvx = vx[i] - vx[j], dvy = vy[i] - vy[j];
                const dot = dx * dvx + dy * dvy, d2 = dx * dx + dy * dy;
                if (Math.abs(dot) <= this.tolerance * d2) continue;
                done = false;
                const k = dot / (d2 * (wi + wj));
                vx[i] -= k * wi * dx; vy[i] -= k * wi * dy;
                vx[j] += k * wj * dx; vy[j] += k * wj * dy;
            }
            if (done) return iter > 0;
        }
        throw new Error(`RattleConstraint did not converge in ${this.maxIter} iterations; reduce the time step or loosen the tolerance`);
    }

    assertRemovable(index) {
        if (this._view) return;
        if (this._pairs.some(([i, j]) => i === index || j === index)) {
            throw new RangeError(`RattleConstraint: cannot remove atom ${index}, which is constrained`);
        }
    }

    onRemove(index, last) {
        if (this._view) return;
        for (const p of this._pairs) {
            if (p[0] === last) p[0] = index;
            if (p[1] === last) p[1] = index;
        }
    }
}
