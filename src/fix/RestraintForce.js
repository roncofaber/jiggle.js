import { Force } from '../force/Force.js';
import { rejectUnknown } from '../utils/validate.js';

const finite = (where, name, v) => {
    if (!Number.isFinite(v)) throw new RangeError(`${where}: ${name} must be a finite number, got ${v}`);
    return v;
};

// Restraints, E = w (k/2) (r - r0)^2 with the boundary's minimum image. A tether { atom, point: { x, y }, k, r0 = 0, w = 1 }
// holds an atom near a point of the box (LAMMPS fix spring tether); a distance restraint { atoms: [i, j], k, r0, w = 1 }
// holds two atoms at r0 (LAMMPS fix restrain bond). Internal units: k in kcal/(mol A^2), r0 and the point in A.
// set(index, { point, k, r0, w }) edits an entry and puts the energy change at fixed positions in the ledger's topology
// term, unless a topology transaction is open: its energy commit takes it in, and its rollback undoes the edit.
export class RestraintForce extends Force {
    constructor({ entries = [] } = {}) {
        super();
        if (!Array.isArray(entries)) throw new TypeError('RestraintForce: entries must be an array');
        this.sim = null;
        this.entries = entries.map((e, n) => RestraintForce._read(`RestraintForce entry ${n}`, e));
    }

    static _read(where, e) {
        if (!e || typeof e !== 'object') throw new TypeError(`${where}: must be { atom, point, k, r0, w } or { atoms: [i, j], k, r0, w }`);
        const { k, r0 = 0, w = 1 } = e;
        const base = { k: finite(where, 'k', k), r0: finite(where, 'r0', r0), w: finite(where, 'w', w) };
        if (base.k < 0) throw new RangeError(`${where}: k must be non-negative, got ${k}`);
        if (base.w < 0) throw new RangeError(`${where}: w must be non-negative, got ${w}`);
        const index = (name, v) => {
            if (!Number.isInteger(v) || v < 0) throw new RangeError(`${where}: ${name} must be an atom index, got ${v}`);
            return v;
        };
        if (e.atoms !== undefined) {
            rejectUnknown(where, e, ['atoms', 'k', 'r0', 'w']);
            if (!Array.isArray(e.atoms) || e.atoms.length !== 2) throw new TypeError(`${where}: atoms must be [i, j]`);
            const [i, j] = e.atoms.map((v, n) => index(`atoms[${n}]`, v));
            if (i === j) throw new RangeError(`${where}: atoms must be two different atoms`);
            return { ...base, i, j };
        }
        rejectUnknown(where, e, ['atom', 'point', 'k', 'r0', 'w']);
        if (!e.point || typeof e.point !== 'object') throw new TypeError(`${where}: a tether needs point: { x, y }`);
        if (base.r0 < 0) throw new RangeError(`${where}: r0 must be non-negative, got ${r0}`);
        return { ...base, i: index('atom', e.atom), j: -1, px: finite(where, 'point.x', e.point.x), py: finite(where, 'point.y', e.point.y) };
    }

    attach(sim) {
        if (this.sim && this.sim !== sim) throw new RangeError('RestraintForce: already added to another simulation');
        this.sim = sim;
    }

    _each(store, sim, visit) {
        const { x, y } = store, bc = sim.boundary;
        for (const e of this.entries) {
            const [dx, dy] = e.j < 0 ? bc.minImage(x[e.i] - e.px, y[e.i] - e.py, sim) : bc.minImage(x[e.i] - x[e.j], y[e.i] - y[e.j], sim);
            visit(e, dx, dy, Math.sqrt(dx * dx + dy * dy));
        }
    }

    apply(store, sim) {
        const { fx, fy } = store;
        this._each(store, sim, (e, dx, dy, r) => {
            // At r = 0 the force has no direction: zero for r0 = 0, and for r0 > 0 the unstable top of the energy.
            if (r === 0 || e.w === 0) return;
            const f = -e.w * e.k * (r - e.r0) / r;
            fx[e.i] += f * dx; fy[e.i] += f * dy;
            if (e.j >= 0) { fx[e.j] -= f * dx; fy[e.j] -= f * dy; }
        });
    }

    potentialEnergy(store, sim) {
        let u = 0;
        this._each(store, sim, (e, dx, dy, r) => { u += 0.5 * e.w * e.k * (r - e.r0) ** 2; });
        return u;
    }

    set(index, changes) {
        const where = `RestraintForce.set(${index})`, e = this.entries[index];
        if (!e) throw new RangeError(`${where}: no such entry; there are ${this.entries.length}`);
        if (!changes || typeof changes !== 'object') throw new TypeError(`${where}: changes must be { point, k, r0, w }`);
        rejectUnknown(where, changes, ['point', 'k', 'r0', 'w']);
        const sim = this.sim;
        if (!sim) throw new RangeError(`${where}: add the force to a simulation first, so that the change can be accounted`);
        const next = {};
        for (const key of ['k', 'r0', 'w']) if (changes[key] !== undefined) next[key] = finite(where, key, changes[key]);
        if (next.k < 0) throw new RangeError(`${where}: k must be non-negative, got ${next.k}`);
        if (next.w < 0) throw new RangeError(`${where}: w must be non-negative, got ${next.w}`);
        if (next.r0 < 0 && e.j < 0) throw new RangeError(`${where}: r0 must be non-negative, got ${next.r0}`);
        if (changes.point !== undefined) {
            if (e.j >= 0) throw new RangeError(`${where}: a distance restraint has no point`);
            const p = changes.point;
            if (!p || typeof p !== 'object') throw new TypeError(`${where}: point must be { x, y }`);
            next.px = finite(where, 'point.x', p.x);
            next.py = finite(where, 'point.y', p.y);
        }
        const tx = sim.topology.inTransaction ? sim.topology._tx : null, was = { ...e };
        const account = !tx && this.enabled !== false;
        const before = account ? this.potentialEnergy(sim.store, sim) : 0;
        Object.assign(e, next);
        if (tx) {
            tx.onRollback(() => Object.assign(e, was));
            sim._forcesStale = true;
            return;
        }
        if (account) sim.ledger.topology += this.potentialEnergy(sim.store, sim) - before;
        sim._markForcesStale();
    }

    onResize(sx, sy) {
        for (const e of this.entries) if (e.j < 0) { e.px *= sx; e.py *= sy; }
    }

    assertRemovable(index) {
        if (this.entries.some(e => e.i === index || e.j === index)) throw new RangeError(`RestraintForce: cannot remove atom ${index}, which has a restraint`);
    }

    onRemove(index, last) {
        for (const e of this.entries) {
            if (e.i === last) e.i = index;
            if (e.j === last) e.j = index;
        }
    }
}
