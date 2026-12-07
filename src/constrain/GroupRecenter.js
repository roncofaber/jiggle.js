import { Constraint } from './Constraint.js';

// Holds the centre of mass of a group of atoms where it was at its first application, and its momentum at zero: once
// a step, after the drifts and before the forces, the group is shifted back and its mean velocity removed. Non-holonomic, so it acts
// once rather than in every drift; it removes the group's two centre-of-mass degrees of freedom.
export class GroupRecenter extends Constraint {
    holonomic = false;

    constructor({ indices }) {
        super();
        this.indices = indices;
        this.x0      = null;
        this.y0      = null;
        this.xu      = null;
        this.yu      = null;
        this.M       = 0;
    }

    _init(store) {
        const n = this.indices.length;
        this.x0 = new Float64Array(n);
        this.y0 = new Float64Array(n);
        this.xu = new Float64Array(n);
        this.yu = new Float64Array(n);
        this.M  = 0;
        for (let k = 0; k < n; k++) {
            const i = this.indices[k];
            this.x0[k] = store.x[i];
            this.y0[k] = store.y[i];
            this.xu[k] = store.x[i];
            this.yu[k] = store.y[i];
            if (!store.fixed[i]) this.M += store.mass[i];
        }
    }

    _measure(store, sim) {
        let dx = 0, dy = 0, px = 0, py = 0;
        this.M = 0;
        for (let k = 0; k < this.indices.length; k++) {
            const i = this.indices[k];
            if (store.fixed[i]) continue;
            const m = store.mass[i];
            let ddx = store.x[i] - this.xu[k], ddy = store.y[i] - this.yu[k];
            if (sim.boundary.isPeriodic) [ddx, ddy] = sim.boundary.minImage(ddx, ddy, sim);
            this.xu[k] += ddx;
            this.yu[k] += ddy;
            this.M += m;
            dx += m * (this.xu[k] - this.x0[k]);
            dy += m * (this.yu[k] - this.y0[k]);
            px += m * store.vx[i];
            py += m * store.vy[i];
        }
        if (this.M === 0) return [0, 0, 0, 0];
        return [dx / this.M, dy / this.M, px / this.M, py / this.M];
    }

    dof(group = null) {
        return !group || this.indices.every(i => group.has(i)) ? 2 : 0;
    }

    adjust(sim) {
        this.apply(sim.store, sim);
    }

    apply(store, sim) {
        if (!this.x0) this._init(store);
        const [dx, dy, vcx, vcy] = this._measure(store, sim);
        for (let k = 0; k < this.indices.length; k++) {
            const i = this.indices[k];
            if (store.fixed[i]) continue;
            store.x[i] -= dx;
            store.y[i] -= dy;
            if (sim.boundary.isPeriodic) sim.boundary.applyPosition(store, i, sim);
            this.xu[k] -= dx;
            this.yu[k] -= dy;
            store.vx[i] -= vcx;
            store.vy[i] -= vcy;
        }
    }

    onRemove(i, last, store) {
        const kept = [];
        for (let k = 0; k < this.indices.length; k++) {
            if (this.indices[k] !== i) kept.push(k);
        }
        this.indices = kept.map(k => this.indices[k] === last ? i : this.indices[k]);
        if (this.x0) {
            this.x0 = Float64Array.from(kept, k => this.x0[k]);
            this.y0 = Float64Array.from(kept, k => this.y0[k]);
            this.xu = Float64Array.from(kept, k => this.xu[k]);
            this.yu = Float64Array.from(kept, k => this.yu[k]);
        }
    }

    onResize(sx, sy) {
        if (!this.x0) return;
        for (let k = 0; k < this.indices.length; k++) {
            this.x0[k] *= sx;
            this.y0[k] *= sy;
            this.xu[k] *= sx;
            this.yu[k] *= sy;
        }
    }

    offset(store, sim) {
        if (!this.x0) this._init(store);
        const [dx, dy] = this._measure(store, sim);
        return Math.hypot(dx, dy);
    }
}
