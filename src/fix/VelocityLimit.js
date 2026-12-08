import { Group } from '../core/Group.js';
import { FORCE_CONV } from '../utils/units.js';
import { rejectUnknown } from '../utils/validate.js';

// Caps the speed of the group's atoms at maxDisplacement / dt, so that none moves more than maxDisplacement (Å) in a
// step, as LAMMPS fix nve/limit xmax. The integrator caps after each kick's constraint projection and before each
// drift, so a thermostat acting between the drifts is capped too. An atom held by holonomic constraints is slowed with
// every atom they join it to, by one factor, which keeps their velocities on the constraints; its displacement then
// exceeds the bound only by the position projection's correction, of order maxDisplacement^2 over the bond length.
// The kinetic energy removed is tallied as heat (kcal/mol), as a thermostat's. The group is a Group, a name of
// sim.groups or atom indices, copied at sim.addVelocityLimit; rigid members, fixed and kinematic atoms are left alone.
export class VelocityLimit {
    constructor(options = {}) {
        rejectUnknown('VelocityLimit', options, ['group', 'maxDisplacement']);
        const { group, maxDisplacement } = options;
        if (!Number.isFinite(maxDisplacement) || maxDisplacement <= 0) throw new RangeError(`VelocityLimit: maxDisplacement must be a positive number, got ${maxDisplacement}`);
        if (!(group instanceof Group) && typeof group !== 'string' && !(group && typeof group.length === 'number')) {
            throw new TypeError('VelocityLimit: group must be a Group, a group name or an array of atom indices');
        }
        this.maxDisplacement = maxDisplacement;
        this.heat = 0;
        this.group = null;
        this._given = group;
        this._cache = null;
    }

    _attach(sim) {
        if (this.group) throw new RangeError('addVelocityLimit: the VelocityLimit has been added to a simulation already');
        const given = this._given, g = typeof given === 'string' ? sim.groups.get(given) : given;
        if (!g) throw new RangeError(`addVelocityLimit: unknown group '${given}'`);
        const indices = g instanceof Group ? g.indices : Array.from(g), n = sim.store.count;
        for (const i of indices) if (!Number.isInteger(i) || i < 0 || i >= n) throw new RangeError(`addVelocityLimit: atom index ${i} is out of range 0 to ${n - 1}`);
        this.group = new Group(g instanceof Group ? g.name : typeof given === 'string' ? given : 'limit', indices);
        try { this._check(sim, sim._holonomic(), 'addVelocityLimit'); } catch (e) { this.group = null; throw e; }
    }

    // The atoms a holonomic constraint joins are read from its pairs; one without pairs must hold none of the group's
    // atoms (dof(group) 0). The integrator checks at the start of each step, before it changes anything.
    _check(sim, holonomic, where) {
        for (const c of holonomic) {
            if (!Array.isArray(c.pairs) && c.dof(this.group) > 0) throw new RangeError(`${where}: the holonomic ${c.constructor.name} holds atoms of the limit's group but lists no atom pairs (pairs), so the atoms it joins cannot be slowed together`);
        }
    }

    cap(sim) {
        const { vx, vy, mass, body, fixed, kinematic } = sim.store, idx = this.group.indices;
        const vmax = this.maxDisplacement / sim.dt, v2max = vmax * vmax, clusters = this._clusters(sim);
        let dk = 0, scale = null;
        for (let n = 0; n < idx.length; n++) {
            const i = idx[n];
            if (body[i] >= 0 || fixed[i] || kinematic[i]) continue;
            const s2 = vx[i] * vx[i] + vy[i] * vy[i];
            if (!(s2 > v2max)) continue;
            const f = vmax / Math.sqrt(s2), root = clusters ? clusters.root[i] : -1;
            if (root >= 0) {
                scale ??= new Map();
                scale.set(root, Math.min(scale.get(root) ?? 1, f));
                continue;
            }
            vx[i] *= f;
            vy[i] *= f;
            dk += 0.5 * mass[i] * (f * f - 1) * s2;
        }
        if (scale) for (const [root, f] of scale) for (const j of clusters.members.get(root)) {
            if (body[j] >= 0 || kinematic[j]) continue;
            const s2 = vx[j] * vx[j] + vy[j] * vy[j];
            vx[j] *= f;
            vy[j] *= f;
            dk += 0.5 * mass[j] * (f * f - 1) * s2;
        }
        if (dk) this.heat += dk / FORCE_CONV;
    }

    // The atoms the holonomic constraints join (root[i], -1 for an unconstrained atom, and members by root), rebuilt
    // when the constraints, their pairs or the topology change.
    _clusters(sim) {
        const holonomic = sim._holonomic();
        if (!holonomic.length) return null;
        const pairs = [];
        for (const c of holonomic) if (Array.isArray(c.pairs)) pairs.push(c.pairs);
        const n = sim.store.count, key = sim.topologyVersion, c = this._cache;
        if (c && c.key === key && c.n === n && c.pairs.length === pairs.length && c.pairs.every((p, k) => p === pairs[k] && p.length === c.lengths[k])) return c;
        const parent = Int32Array.from({ length: n }, (_, k) => k), joined = new Uint8Array(n);
        const find = i => { while (parent[i] !== i) i = parent[i] = parent[parent[i]]; return i; };
        for (const list of pairs) for (const [i, j] of list) { parent[find(i)] = find(j); joined[i] = joined[j] = 1; }
        const root = new Int32Array(n).fill(-1), members = new Map();
        for (let i = 0; i < n; i++) {
            if (!joined[i]) continue;
            const r = root[i] = find(i);
            if (!members.has(r)) members.set(r, []);
            members.get(r).push(i);
        }
        return (this._cache = { key, n, pairs, lengths: pairs.map(p => p.length), root, members });
    }

    onRemove(index, last) { this.group.onRemove(index, last); }
}
