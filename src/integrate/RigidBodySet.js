import { IntegrableSet } from './IntegrableSet.js';
import { Channel }       from './Channel.js';
import { wrapCoordinate } from '../boundary/wrap.js';

const grow = (a, n) => { const b = new a.constructor(n); b.set(a); return b; };
const BODY_FIELDS = ['x', 'y', 'theta', 'vx', 'vy', 'omega', 'fx', 'fy', 'torque', 'cos', 'sin', 'mass', 'inertia', 'imageX', 'imageY'];

// afterDrift's loop: compiled as a method, V8 kept boxing one double per body (18 KB per hero step).
function placeMembers(set, store, H, wrapY) {
    const { x: bx, y: by, theta, cos, sin, dx, dy, members, imageY: bodyImageY } = set, t = set.template.length, n = set.count;
    const { x, y, imageY } = store;
    for (let b = 0; b < n; b++) {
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

// Planar rigid bodies, as HOOMD's central-particle bodies: each body is a centre (x, y), an angle theta and their
// velocities, with members stored as fixed atoms (store.body = the body index) at body-frame offsets (dx, dy) from the
// centre of mass. Members feel the forces; the set sums them into a force and torque on each body, integrates the
// body (a free rotor drifts exactly in 2D), and writes the members' positions and velocities back. Every body shares
// one template; mass and inertia default to the template's sums. Channels: 'translation' (2 per body) and 'rotation'
// (1 per body), each tagged with the body's first member for groups. name (createSystem: the template's) names the set
// in error messages.
export class RigidBodySet extends IntegrableSet {
    constructor({ template, mass = null, inertia = null, maxOmega = Infinity, name = null }) {
        super();
        this.name = name;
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

    // Swap-removes body b (the last body takes its index) and frees its members: no longer fixed, store.body -1.
    // Returns the removed body for _restore.
    remove(b) {
        const t = this.template.length, last = this.count - 1, store = this._store;
        if (!Number.isInteger(b) || b < 0 || b > last) throw new RangeError(`RigidBodySet.remove: body ${b} is out of range 0 to ${last}`);
        const removed = { fields: BODY_FIELDS.map(k => this[k][b]), members: Array.from(this.members.subarray(b * t, b * t + t)) };
        for (const i of removed.members) { store.fixed[i] = 0; store.body[i] = -1; this._owned.delete(i); }
        if (b !== last) {
            for (const k of BODY_FIELDS) this[k][b] = this[k][last];
            this.members.copyWithin(b * t, last * t, last * t + t);
            for (let p = 0; p < t; p++) store.body[this.members[b * t + p]] = b;
        }
        this.count = last;
        this._channels = null;
        this.version++;
        return removed;
    }

    // Undoes remove(b): the body now at b goes back to the end and the removed one to b.
    _restore(b, removed) {
        const t = this.template.length, n = this.count, store = this._store;
        if (n >= this.x.length) this._alloc(2 * this.x.length);
        if (b !== n) {
            for (const k of BODY_FIELDS) this[k][n] = this[k][b];
            this.members.copyWithin(n * t, b * t, b * t + t);
            for (let p = 0; p < t; p++) store.body[this.members[n * t + p]] = n;
        }
        BODY_FIELDS.forEach((k, f) => { this[k][b] = removed.fields[f]; });
        removed.members.forEach((i, p) => { this.members[b * t + p] = i; store.fixed[i] = 1; store.body[i] = b; this._owned.add(i); });
        this.count = n + 1;
        this._channels = null;
        this.version++;
    }

    // The pose that fits free atoms (in template order) best: their centre of mass and its velocity, the angle that
    // overlays the template on their offsets in the mass-weighted least-squares sense, and omega from their angular
    // momentum about the centre. The centre is in the image of the first atom.
    fit(sim, atoms) {
        const { x, y, vx, vy, mass } = sim.store, { dx, dy } = this, i0 = atoms[0], t = atoms.length;
        const rx = new Float64Array(t), ry = new Float64Array(t);
        let M = 0, cx = 0, cy = 0, px = 0, py = 0;
        for (let p = 0; p < t; p++) {
            const i = atoms[p], m = mass[i];
            [rx[p], ry[p]] = sim.boundary.minImage(x[i] - x[i0], y[i] - y[i0], sim);
            M += m; cx += m * rx[p]; cy += m * ry[p]; px += m * vx[i]; py += m * vy[i];
        }
        cx /= M; cy /= M;
        const VX = px / M, VY = py / M;
        let cs = 0, sn = 0, L = 0;
        for (let p = 0; p < t; p++) {
            const i = atoms[p], m = mass[i], qx = rx[p] - cx, qy = ry[p] - cy;
            cs += m * (dx[p] * qx + dy[p] * qy);
            sn += m * (dx[p] * qy - dy[p] * qx);
            L += m * (qx * (vy[i] - VY) - qy * (vx[i] - VX));
        }
        return { x: x[i0] + cx, y: y[i0] + cy, theta: Math.atan2(sn, cs), vx: VX, vy: VY, omega: L / this.bodyInertia };
    }

    // Snaps the members of a body just adopted onto the template about its pose, whole in unwrapped coordinates: the
    // body's images keep its first member's unwrapped position, and the members take theirs from the body's, as
    // afterDrift and wrap keep them.
    _snap(b, sim) {
        const t = this.template.length, base = b * t, store = sim.store, i0 = this.members[base], bc = sim.boundary;
        const c = Math.cos(this.theta[b]), s = Math.sin(this.theta[b]);
        this.cos[b] = c; this.sin[b] = s;
        const u0 = this.x[b] + c * this.dx[0] - s * this.dy[0], v0 = this.y[b] + s * this.dx[0] + c * this.dy[0];
        this.imageX[b] = store.imageX[i0] + (bc.periodicX ? Math.round((store.x[i0] - u0) / sim.width) : 0);
        this.imageY[b] = store.imageY[i0] + (bc.periodicY ? Math.round((store.y[i0] - v0) / sim.height) : 0);
        this._place(b, sim);
        for (let p = 0; p < t; p++) store.imageX[this.members[base + p]] = this.imageX[b];
    }

    // Body b's member positions and velocities from its pose, as afterDrift and afterKick write them.
    _place(b, sim) {
        const { dx, dy, members } = this, t = this.template.length, base = b * t, { x, y, vx, vy, imageY } = sim.store;
        const c = Math.cos(this.theta[b]), s = Math.sin(this.theta[b]), X = this.x[b], Y = this.y[b], iy = this.imageY[b];
        const w = this.omega[b], vX = this.vx[b], vY = this.vy[b], H = sim.height, wrapY = sim.boundary.periodicY;
        for (let p = 0; p < t; p++) {
            const i = members[base + p];
            x[i] = X + c * dx[p] - s * dy[p];
            const v = Y + s * dx[p] + c * dy[p];
            if (!wrapY || (v >= 0 && v < H)) { y[i] = v; imageY[i] = iy; }
            else { y[i] = wrapCoordinate(v, H); imageY[i] = iy + Math.round((v - y[i]) / H); }
            const rx = c * dx[p] - s * dy[p], ry = s * dx[p] + c * dy[p];
            vx[i] = vX - w * ry;
            vy[i] = vY + w * rx;
        }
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

    onResize(sx, sy) {
        for (let b = 0; b < this.count; b++) { this.x[b] *= sx; this.y[b] *= sy; }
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
        placeMembers(this, sim.store, sim.height, sim.boundary.periodicY);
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
