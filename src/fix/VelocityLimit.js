import { Group } from '../core/Group.js';
import { FORCE_CONV } from '../utils/units.js';
import { rejectUnknown } from '../utils/validate.js';

// Caps the speed of the group's atoms at maxDisplacement / dt, so that none moves more than maxDisplacement (Å) in a
// step, as LAMMPS fix nve/limit xmax. The integrator caps after each kick and before each drift, so a thermostat acting
// between the drifts is capped too. The kinetic energy it removes is tallied as heat (kcal/mol), as a thermostat's.
// The group is a Group, a name of sim.groups or atom indices, copied at sim.addVelocityLimit; rigid members, fixed and
// kinematic atoms in it are left alone.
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
    }

    _attach(sim) {
        if (this.group) throw new RangeError('addVelocityLimit: the VelocityLimit has been added to a simulation already');
        const given = this._given, g = typeof given === 'string' ? sim.groups.get(given) : given;
        if (!g) throw new RangeError(`addVelocityLimit: unknown group '${given}'`);
        const indices = g instanceof Group ? g.indices : Array.from(g), n = sim.store.count;
        for (const i of indices) if (!Number.isInteger(i) || i < 0 || i >= n) throw new RangeError(`addVelocityLimit: atom index ${i} is out of range 0 to ${n - 1}`);
        this.group = new Group(g instanceof Group ? g.name : typeof given === 'string' ? given : 'limit', indices);
    }

    cap(sim) {
        const { vx, vy, mass, body, fixed, kinematic } = sim.store, idx = this.group.indices;
        const vmax = this.maxDisplacement / sim.dt, v2max = vmax * vmax;
        let dk = 0;
        for (let n = 0; n < idx.length; n++) {
            const i = idx[n];
            if (body[i] >= 0 || fixed[i] || kinematic[i]) continue;
            const s2 = vx[i] * vx[i] + vy[i] * vy[i];
            if (!(s2 > v2max)) continue;
            const f = vmax / Math.sqrt(s2);
            vx[i] *= f;
            vy[i] *= f;
            dk += 0.5 * mass[i] * (v2max - s2);
        }
        if (dk) this.heat += dk / FORCE_CONV;
    }

    onRemove(index, last) { this.group.onRemove(index, last); }
}
