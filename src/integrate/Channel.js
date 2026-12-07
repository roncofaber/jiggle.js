// One kind of velocity a thermostat can act on: entry k has its velocity components v[c][slot[k]], inertia
// mass[slot[k]], position x[slot[k]], y[slot[k]], and belongs to atom atom[k] (for groups). Atom translation, body
// translation and body rotation are channels; thermostats see channels, never sets, so every thermostat drives every set.
export class Channel {
    constructor({ name, slot, atom = slot, v, mass, x, y }) {
        this.name = name;
        this.slot = slot;
        this.atom = atom;
        this.v = v;
        this.mass = mass;
        this.x = x;
        this.y = y;
    }

    get count() { return this.slot.length; }

    get dof() { return this.slot.length * this.v.length; }

    // In amu Å²/fs², the integrator's internal units.
    kinetic() {
        const { slot, v, mass } = this;
        let k = 0;
        for (let e = 0; e < slot.length; e++) {
            const j = slot[e];
            let s = 0;
            for (let c = 0; c < v.length; c++) s += v[c][j] * v[c][j];
            k += 0.5 * mass[j] * s;
        }
        return k;
    }

    // The entries whose atom passes keep(atom), as a new channel over the same arrays.
    subset(keep) {
        const slot = [], atom = [];
        for (let e = 0; e < this.slot.length; e++) if (keep(this.atom[e])) { slot.push(this.slot[e]); atom.push(this.atom[e]); }
        return new Channel({ name: this.name, slot: Int32Array.from(slot), atom: Int32Array.from(atom), v: this.v, mass: this.mass, x: this.x, y: this.y });
    }
}
