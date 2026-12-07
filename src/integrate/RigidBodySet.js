import { IntegrableSet } from './IntegrableSet.js';
import { Channel }       from './Channel.js';
import { wrapCoordinate } from '../boundary/wrap.js';

const grow = (a, n) => { const b = new a.constructor(n); b.set(a); return b; };

// Planar rigid bodies, as HOOMD's central-particle bodies: each body is a centre (x, y), an angle theta and their
// velocities, with members stored as fixed atoms (store.body = the body index) at body-frame offsets (dx, dy) from the
// centre of mass. Members feel the forces; the set sums them into a force and torque on each body, integrates the
// body (a free rotor drifts exactly in 2D), and writes the members' positions and velocities back. Every body shares
// one template; mass and inertia default to the template's sums. Channels: 'translation' (2 per body) and 'rotation'
// (1 per body), each tagged with the body's first member for groups.
export class RigidBodySet extends IntegrableSet {
    constructor({ template, mass = null, inertia = null, maxOmega = Infinity }) {
        super();
        if (!Array.isArray(template) || !template.length) throw new RangeError('RigidBodySet: template must list the members');
        for (const m of template) {
            if (!(m.mass > 0) || !Number.isFinite(m.dx) || !Number.isFinite(m.dy)) throw new RangeError('RigidBodySet: each member needs a positive mass and finite dx, dy');
        }
        let M = 0, mx = 0, my = 0, I = 0, reach = 0;
        for (const m of template) { M += m.mass; mx += m.mass * m.dx; my += m.mass * m.dy; I += m.mass * (m.dx * m.dx + m.dy * m.dy); reach = Math.max(reach, Math.hypot(m.dx, m.dy)); }
        if (Math.hypot(mx, my) > 1e-9 * M * Math.max(reach, 1)) throw new RangeError('RigidBodySet: template offsets must be measured from the centre of mass');
        this.template = template.map(m => ({ ...m }));
        this.bodyMass = mass ?? M;
        this.bodyInertia = inertia ?? I;
        if (!(this.bodyInertia > 0)) throw new RangeError('RigidBodySet: inertia must be positive; give it for a body whose members sit on its centre');
        this.maxOmega = maxOmega;
        this.dx = Float64Array.from(template, m => m.dx);
        this.dy = Float64Array.from(template, m => m.dy);
        this.count = 0;
        this._alloc(16);
        this._owned = new Set();
        this._channels = null;
    }

    _alloc(n) {
        const t = this.template.length;
        if (!this.x) {
            for (const k of ['x', 'y', 'theta', 'vx', 'vy', 'omega', 'fx', 'fy', 'torque', 'cos', 'sin', 'mass', 'inertia']) this[k] = new Float64Array(n);
            this.imageX = new Int32Array(n); this.imageY = new Int32Array(n);
            this.members = new Int32Array(n * t);
            return;
        }
        for (const k of ['x', 'y', 'theta', 'vx', 'vy', 'omega', 'fx', 'fy', 'torque', 'cos', 'sin', 'mass', 'inertia', 'imageX', 'imageY']) this[k] = grow(this[k], n);
        this.members = grow(this.members, n * t);
    }

    // Adds a body at pose { x, y, theta, vx, vy, omega }, creating its members in the store in template order, or, with
    // members, adopting those store atoms (in template order). Returns the body index.
    add(store, { x, y, theta = 0, vx = 0, vy = 0, omega = 0 }, members = null) {
        const t = this.template.length, b = this.count;
        if (members && members.length !== t) throw new RangeError(`RigidBodySet: a body needs ${t} members`);
        if (b >= this.x.length) this._alloc(2 * this.x.length);
        this.count = b + 1;
        this.x[b] = x; this.y[b] = y; this.theta[b] = theta;
        this.vx[b] = vx; this.vy[b] = vy; this.omega[b] = omega;
        this.mass[b] = this.bodyMass; this.inertia[b] = this.bodyInertia;
        this.imageX[b] = 0; this.imageY[b] = 0;
        for (let p = 0; p < t; p++) {
            const m = this.template[p];
            const i = members ? members[p] : store.add({ x, y, species: m.species, mass: m.mass, charge: m.charge ?? 0, radius: m.radius ?? 1, fixed: true });
            store.fixed[i] = 1;
            store.body[i] = b;
            this.members[b * t + p] = i;
            this._owned.add(i);
        }
        this._channels = null;
        this._store = store;
        this.version++;
        return b;
    }

    owns(i) { return this._owned.has(i); }

    assertRemovable(index) {
        if (this._owned.has(index)) throw new RangeError(`RigidBodySet: cannot remove atom ${index}, which belongs to a rigid body`);
    }

    onRemove(index, last) {
        if (!this._owned.has(last)) return;
        const n = this.count * this.template.length;
        for (let k = 0; k < n; k++) if (this.members[k] === last) this.members[k] = index;
        this._owned.delete(last);
        this._owned.add(index);
        this._channels = null;
    }

    kick(h, sim) {
        const k = h * sim._fconv, { vx, vy, omega, fx, fy, torque, mass, inertia } = this;
        for (let b = 0; b < this.count; b++) {
            vx[b] += k * fx[b] / mass[b]; vy[b] += k * fy[b] / mass[b]; omega[b] += k * torque[b] / inertia[b];
        }
    }

    drift(h) {
        const { x, y, theta, vx, vy, omega } = this;
        for (let b = 0; b < this.count; b++) { x[b] += h * vx[b]; y[b] += h * vy[b]; theta[b] += h * omega[b]; }
    }

    wrap(sim) {
        const { x, y, vx, vy, imageX, imageY, members } = this, t = this.template.length, store = sim.store, bc = sim.boundary;
        for (let b = 0; b < this.count; b++) {
            const w = bc.wrapPoint(x[b], y[b], vx[b], vy[b], sim);
            if (!w) continue;
            x[b] = w.x; y[b] = w.y; vx[b] = w.vx; vy[b] = w.vy;
            if (!w.jumpX && !w.jumpY) continue;
            imageX[b] += w.jumpX; imageY[b] += w.jumpY;
            for (let p = 0; p < t; p++) { const i = members[b * t + p]; store.imageX[i] += w.jumpX; store.imageY[i] += w.jumpY; }
        }
    }

    // Member positions: x = X + c dx - s dy and y = Y + s dx + c dy, left to right; y is wrapped when the boundary is
    // periodic in y, and a member wrapped apart from its body counts that wrap in its imageY; x never wraps (it stays
    // continuous with the body, whose imageX the members share).
    afterDrift(sim) {
        const { x: bx, y: by, theta, cos, sin, dx, dy, members, imageY: bodyImageY } = this, t = this.template.length;
        const { x, y, imageY } = sim.store, H = sim.height, wrapY = sim.boundary.periodicY;
        for (let b = 0; b < this.count; b++) {
            const c = Math.cos(theta[b]), s = Math.sin(theta[b]);
            cos[b] = c; sin[b] = s;
            const X = bx[b], Y = by[b], iy = bodyImageY[b], base = b * t;
            for (let p = 0; p < t; p++) {
                const i = members[base + p];
                x[i] = X + c * dx[p] - s * dy[p];
                const v = Y + s * dx[p] + c * dy[p];
                if (!wrapY || (v >= 0 && v < H)) { y[i] = v; imageY[i] = iy; continue; }
                y[i] = wrapCoordinate(v, H);
                imageY[i] = iy + Math.round((v - y[i]) / H);
            }
        }
    }

    gatherForces(sim) {
        const { fx: Fx, fy: Fy, torque, cos, sin, dx, dy, members } = this, t = this.template.length, { fx, fy } = sim.store;
        for (let b = 0; b < this.count; b++) {
            const c = cos[b], s = sin[b], base = b * t;
            let i = members[base];
            let sx = fx[i], sy = fy[i];
            for (let p = 1; p < t; p++) { i = members[base + p]; sx += fx[i]; sy += fy[i]; }
            Fx[b] = sx; Fy[b] = sy;
            let tq = 0;
            for (let p = 0; p < t; p++) {
                i = members[base + p];
                const rx = c * dx[p] - s * dy[p], ry = s * dx[p] + c * dy[p];
                tq += rx * fy[i];
                tq -= ry * fx[i];
            }
            torque[b] = tq;
        }
    }

    guard(sim) {
        const { x, y, theta, vx, vy, omega, fx, fy, torque } = this, max = sim.maxSpeed, mv2 = max * max, stats = sim.stats;
        for (let b = 0; b < this.count; b++) {
            if (!Number.isFinite(vx[b] + vy[b] + omega[b] + x[b] + y[b] + theta[b])) {
                stats.bodyResets++;
                vx[b] = vy[b] = omega[b] = 0;
                fx[b] = fy[b] = torque[b] = 0;
                if (!Number.isFinite(x[b] + y[b] + theta[b])) { x[b] = sim.width / 2; y[b] = sim.height / 2; theta[b] = 0; }
            }
            const s2 = vx[b] * vx[b] + vy[b] * vy[b];
            if (s2 > mv2) { const f = max / Math.sqrt(s2); vx[b] *= f; vy[b] *= f; stats.speedCaps++; }
            if (Math.abs(omega[b]) > this.maxOmega) { omega[b] = Math.sign(omega[b]) * this.maxOmega; stats.omegaCaps++; }
        }
    }

    // Member velocities v = V + omega x r
    afterKick(sim) {
        const { vx: bvx, vy: bvy, omega, cos, sin, dx, dy, members } = this, t = this.template.length, { vx, vy } = sim.store;
        for (let b = 0; b < this.count; b++) {
            const c = cos[b], s = sin[b], w = omega[b], vX = bvx[b], vY = bvy[b];
            for (let p = 0; p < t; p++) {
                const i = members[b * t + p];
                const rx = c * dx[p] - s * dy[p], ry = s * dx[p] + c * dy[p];
                vx[i] = vX - w * ry;
                vy[i] = vY + w * rx;
            }
        }
    }

    channels() {
        if (this._channels && this._channels[0].v[0] === this.vx && this._channels[0].count === this.count) return this._channels;
        const n = this.count, t = this.template.length;
        const slot = Int32Array.from({ length: n }, (_, b) => b), atom = Int32Array.from({ length: n }, (_, b) => this.members[b * t]);
        this._channels = [
            new Channel({ name: 'translation', slot, atom, v: [this.vx, this.vy], mass: this.mass, x: this.x, y: this.y }),
            new Channel({ name: 'rotation', slot, atom, v: [this.omega], mass: this.inertia, x: this.x, y: this.y }),
        ];
        return this._channels;
    }

    kinetic() {
        const { vx, vy, omega, mass, inertia } = this;
        let k = 0;
        for (let b = 0; b < this.count; b++) k += 0.5 * mass[b] * (vx[b] * vx[b] + vy[b] * vy[b]) + 0.5 * inertia[b] * omega[b] * omega[b];
        return k;
    }

    initVelocities(kBT, rng) {
        const { vx, vy, omega, mass, inertia } = this;
        for (let b = 0; b < this.count; b++) {
            const sv = Math.sqrt(kBT / mass[b]);
            vx[b] = sv * rng.gaussian();
            vy[b] = sv * rng.gaussian();
            omega[b] = Math.sqrt(kBT / inertia[b]) * rng.gaussian();
        }
    }
}
