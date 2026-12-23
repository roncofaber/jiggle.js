import { Force } from '../force/Force.js';
import { ljMix } from '../utils/mixingRules.js';
import { wrapCoordinate } from '../boundary/wrap.js';

// A site moved by code rather than by the dynamics, as LAMMPS fix move: a stored atom (index) that is never integrated,
// pushing every atom within cutoff with a shifted-force Lennard-Jones term (its sigma and epsilon mixed with each atom's
// type: types[ljType[i]], -1 for none) and, with a kernel and a charge, a tabulated Coulomb term. setTarget(point,
// steps) places it (the first time) or glides it there over steps; it grows from nothing over growSteps on placement.
// The work it does while moving (the trapezoid of its force before and after each move times the displacement) goes to
// sim.ledger.work; placing, growing and removing it are discrete changes, which bump the ledger's epoch. fx, fy is
// the total force it exerts on the atoms, less extraForce (another solver's push on it, such as k-space, accumulated
// since the last apply, which the site takes and clears). onActivate
// and onDeactivate run when it is placed and removed. Below minR2 (Å²) the Lennard-Jones term is held at its value
// there, so a site dropped onto an atom does not blow it away.
export class KinematicSite extends Force {
    constructor({ index, cutoff, sigma, epsilon, types = [], ljType, mix = ljMix, kernel = null, charge = 0, growSteps = 0,
                  minR2 = 3, extraForce = null, onActivate = null, onDeactivate = null }) {
        super();
        if (!Number.isInteger(index) || index < 0) throw new RangeError('KinematicSite: index must be an atom index');
        if (!(cutoff > 0)) throw new RangeError('KinematicSite: cutoff must be positive');
        if (!Number.isInteger(growSteps) || growSteps < 0) throw new RangeError('KinematicSite: growSteps must be a non-negative integer');
        if (!Number.isFinite(charge)) throw new RangeError('KinematicSite: charge must be finite');
        for (const t of types) {
            if (0.5 * (t.sigma + sigma) * 2 ** (1 / 6) >= cutoff) throw new RangeError('KinematicSite: sigma puts the repulsive core beyond the cutoff');
        }
        Object.assign(this, { index, cutoff, sigma, epsilon, types, ljType, mix, kernel, growSteps, minR2, extraForce, onActivate, onDeactivate });
        this.rc2 = cutoff * cutoff;
        this.a12 = new Float64Array(types.length);
        this.a6 = new Float64Array(types.length);
        this.fc = new Float64Array(types.length);
        this.active = false;
        this.fx = 0;
        this.fy = 0;
        this.probe = { x: 0, y: 0, q: 0, fx: 0, fy: 0 };
        this._charge = charge;
        this._scale = 1;
        this._grow = 1;
        this._target = { x: 0, y: 0, left: 0, dx: 0, dy: 0 };
        this._pending = null;
        this._sim = null;
        this._setScale(1);
    }

    attach(sim) {
        this._sim = sim;
        sim.store.kinematic[this.index] = 1;
        sim.store.fixed[this.index] = 1;
        sim.markTopologyStale();
    }

    get scale() { return this._scale; }

    get charge() { return this._charge; }

    setCharge(q) {
        if (!Number.isFinite(q)) throw new RangeError('KinematicSite: charge must be finite');
        this._bump();
        this._charge = q;
        this.probe.q = q * this._scale;
    }

    _bump() { this._sim?.ledger.bump(); }

    _setScale(s) {
        this._scale = s;
        const sig = this.sigma * s, rc2 = this.rc2;
        for (let t = 0; t < this.types.length; t++) {
            const m = this.mix(this.types[t], { sigma: sig, epsilon: this.epsilon });
            const s6 = m.sigma ** 6;
            this.a12[t] = 48 * m.epsilon * s6 * s6;
            this.a6[t] = 24 * m.epsilon * s6;
            this.fc[t] = this.a12[t] / rc2 ** 7 - this.a6[t] / rc2 ** 4;
        }
        this.probe.q = this._charge * s;
    }

    // Places the site at point, or glides it there over steps if it is already placed; null removes it.
    setTarget(point, steps = 1) {
        const sim = this._sim, store = sim.store, i = this.index, c = this._target;
        if (point === null || point === undefined) {
            if (!this.active) return;
            this.active = false;
            this.fx = this.fy = 0;
            this.onDeactivate?.(this);
            this._bump();
            return;
        }
        for (const k of ['x', 'y']) if (!Number.isFinite(point[k])) throw new RangeError(`KinematicSite: target ${k} must be finite`);
        if (!Number.isInteger(steps) || steps <= 0) throw new RangeError('KinematicSite: steps must be a positive integer');
        const W = sim.width, H = sim.height;
        c.x = Math.min(W, Math.max(0, point.x));
        const wrapY = sim.boundary.periodicY;
        c.y = wrapY ? ((point.y % H) + H) % H : Math.min(H, Math.max(0, point.y));
        if (this.active) {
            let dy = c.y - store.y[i];
            if (wrapY) dy -= H * Math.round(dy / H);
            c.left = steps; c.dx = (c.x - store.x[i]) / steps; c.dy = dy / steps;
            return;
        }
        this.active = true;
        c.left = 0;
        store.x[i] = c.x; store.y[i] = c.y;
        this._grow = 0;
        this._setScale(this.growSteps > 0 ? 0 : 1);
        if (this.growSteps === 0) this._grow = 1;
        this.probe.x = c.x; this.probe.y = c.y;
        this.onActivate?.(this);
        this.fx = this.fy = 0;
        this._bump();
    }

    // Called by the integrator after the drifts, before the forces
    move(sim) {
        if (!this.active) return;
        const c = this._target, store = sim.store, i = this.index, H = sim.height, wrapY = sim.boundary.periodicY;
        if (c.left > 0) {
            c.left--;
            const x0 = store.x[i], y0 = store.y[i];
            store.x[i] = c.left === 0 ? c.x : store.x[i] + c.dx;
            store.y[i] = c.left === 0 ? c.y : wrapY ? wrapCoordinate(store.y[i] + c.dy, H) : store.y[i] + c.dy;
            let dy = store.y[i] - y0;
            if (wrapY) dy -= H * Math.round(dy / H);
            this._pending = { dx: store.x[i] - x0, dy, fx: this.fx, fy: this.fy };
        }
        if (this._grow < this.growSteps) { this._setScale(++this._grow / this.growSteps); this._bump(); }
        this.probe.x = store.x[i]; this.probe.y = store.y[i];
    }

    apply(store, sim) {
        if (!this.active) return;
        const { x, y, fx, fy, charge } = store, me = this.index, px = x[me], py = y[me], q = this.probe.q;
        const { a12, a6, fc, ljType, rc2, minR2 } = this, W = sim.width, H = sim.height;
        const wrapX = sim.boundary.periodicX, wrapY = sim.boundary.periodicY;
        const tab = this.kernel?.table, tn = this.kernel?.n, tscale = tn / rc2;
        let sx = 0, sy = 0;
        for (let i = 0; i < store.count; i++) {
            if (i === me) continue;
            let dx = x[i] - px;
            if (wrapX) dx -= W * Math.round(dx / W);
            if (dx * dx >= rc2) continue;
            let dy = y[i] - py;
            if (wrapY) dy -= H * Math.round(dy / H);
            const d2 = dx * dx + dy * dy;
            if (d2 >= rc2) continue;
            let f = 0;
            const t = ljType[i];
            if (t >= 0) {
                const r2 = d2 < minR2 ? minR2 : d2, r2i = 1 / r2, r6i = r2i * r2i * r2i;
                f += r2i * (a12[t] * r6i * r6i - a6[t] * r6i) - fc[t];
            }
            if (tab && charge[i] !== 0) {
                const u = d2 * tscale, k = u | 0;
                f += q * charge[i] * (tab[k] + (tab[k + 1] - tab[k]) * (u - k));
            }
            fx[i] += f * dx; fy[i] += f * dy;
            sx += f * dx; sy += f * dy;
        }
        this.fx = sx; this.fy = sy;
        const extra = this.extraForce;
        if (extra) { this.fx -= extra.fx; this.fy -= extra.fy; extra.fx = 0; extra.fy = 0; }
        const p = this._pending;
        if (p) {
            sim.ledger.work += 0.5 * ((p.fx + this.fx) * p.dx + (p.fy + this.fy) * p.dy);
            this._pending = null;
        }
    }

    potentialEnergy(store, sim) {
        if (!this.active) return 0;
        const { x, y, charge } = store, me = this.index, px = x[me], py = y[me], q = this.probe.q;
        const { a12, a6, fc, ljType, rc2, minR2 } = this, rc6 = rc2 ** 3, W = sim.width, H = sim.height;
        const wrapX = sim.boundary.periodicX, wrapY = sim.boundary.periodicY;
        let e = 0;
        for (let i = 0; i < store.count; i++) {
            if (i === me) continue;
            let dx = x[i] - px;
            if (wrapX) dx -= W * Math.round(dx / W);
            if (dx * dx >= rc2) continue;
            let dy = y[i] - py;
            if (wrapY) dy -= H * Math.round(dy / H);
            const d2 = dx * dx + dy * dy;
            if (d2 >= rc2) continue;
            const t = ljType[i];
            if (t >= 0) {
                const r2 = d2 < minR2 ? minR2 : d2, i6 = 1 / (r2 * r2 * r2);
                e += a12[t] / 12 * (i6 * i6 - 1 / (rc6 * rc6)) - a6[t] / 6 * (i6 - 1 / rc6) + fc[t] * (r2 - rc2) / 2;
                if (d2 < minR2) e += (i6 / r2 * (a12[t] * i6 - a6[t]) - fc[t]) * (minR2 - d2) / 2;
            }
            if (this.kernel && charge[i] !== 0) e += q * charge[i] * this.kernel.energyR2(d2);
        }
        return e;
    }

    onResize(sx, sy) {
        const c = this._target;
        c.x *= sx; c.dx *= sx; c.y *= sy; c.dy *= sy;
        this.probe.x *= sx; this.probe.y *= sy;
    }

    assertRemovable(index) {
        if (index === this.index) throw new RangeError('KinematicSite: cannot remove the site atom');
    }

    onRemove(index, last) {
        if (this.index === last) this.index = index;
    }
}
