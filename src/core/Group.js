// A named, ordered set of atom indices, as a LAMMPS group or a GROMACS index group. Thermostats, constraints and
// computes are scoped by group; removing an atom drops it and renames the last atom, which the store moved into its slot.
export class Group {
    constructor(name, indices) {
        if (typeof name !== 'string' || !name) throw new RangeError('Group: name must be a non-empty string');
        this.name = name;
        this.indices = Int32Array.from(indices);
        this._set = new Set(this.indices);
    }

    has(i) { return this._set.has(i); }

    get size() { return this.indices.length; }

    onRemove(index, last) {
        const kept = [];
        for (const i of this.indices) {
            if (i === index) continue;
            kept.push(i === last ? index : i);
        }
        this.indices = Int32Array.from(kept);
        this._set = new Set(this.indices);
    }
}
