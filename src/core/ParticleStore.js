// Structure-of-Arrays particle container.
// Numeric fields are typed arrays; string species is a plain Array.
// Removal is O(1) swap-with-last; addition doubles capacity when full.
export class ParticleStore {
    constructor(capacity = 256) {
        this._cap    = capacity;
        this.count   = 0;
        this.x       = new Float64Array(capacity);
        this.y       = new Float64Array(capacity);
        this.vx      = new Float64Array(capacity);
        this.vy      = new Float64Array(capacity);
        this.fx      = new Float64Array(capacity);
        this.fy      = new Float64Array(capacity);
        this.radius  = new Float64Array(capacity);
        this.mass    = new Float64Array(capacity);
        this.charge  = new Float64Array(capacity);
        this.fixed   = new Uint8Array(capacity);
        this.imageX  = new Int32Array(capacity);   // box lengths each atom has wrapped through, as LAMMPS image flags
        this.imageY  = new Int32Array(capacity);
        this.body    = new Int32Array(capacity).fill(-1);   // the rigid body an atom belongs to, -1 for none
        this.kinematic = new Uint8Array(capacity);          // moved by code (KinematicSite), never integrated
        this.id      = new Int32Array(capacity);            // stable atom id, kept through swap-removal
        this.nextId  = 0;
        this.species = new Array(capacity).fill('');
        this.properties = {};
        this._props     = [];
    }

    // A per-atom typed array at properties[name], as LAMMPS fix property/atom: 'float' (Float64Array) or 'int'
    // (Int32Array), set to value for atoms already stored and for added atoms whose descriptor does not give one.
    addProperty(name, { type = 'float', value = 0 } = {}) {
        if (typeof name !== 'string' || !/^[A-Za-z_]\w*$/.test(name)) throw new RangeError(`addProperty: name must be an identifier, got ${JSON.stringify(name)}`);
        if (name in this) throw new RangeError(`addProperty: '${name}' is taken by the store`);
        if (Object.hasOwn(this.properties, name)) throw new RangeError(`addProperty: property '${name}' already exists`);
        const Array_ = { float: Float64Array, int: Int32Array }[type];
        if (!Array_) throw new RangeError(`addProperty '${name}': type must be 'float' or 'int', got ${JSON.stringify(type)}`);
        if (!Number.isFinite(value) || (type === 'int' && !Number.isInteger(value))) throw new RangeError(`addProperty '${name}': value must be a finite ${type === 'int' ? 'integer' : 'number'}`);
        this._props.push({ name, value });
        return (this.properties[name] = new Array_(this._cap).fill(value));
    }

    _grow() {
        const cap2 = this._cap * 2;
        const grow = arr => { const n = new arr.constructor(cap2); n.set(arr); return n; };
        this.x       = grow(this.x);
        this.y       = grow(this.y);
        this.vx      = grow(this.vx);
        this.vy      = grow(this.vy);
        this.fx      = grow(this.fx);
        this.fy      = grow(this.fy);
        this.radius  = grow(this.radius);
        this.mass    = grow(this.mass);
        this.charge  = grow(this.charge);
        this.fixed   = grow(this.fixed);
        this.imageX  = grow(this.imageX);
        this.imageY  = grow(this.imageY);
        this.body    = grow(this.body);
        this.kinematic = grow(this.kinematic);
        this.id      = grow(this.id);
        for (const { name } of this._props) this.properties[name] = grow(this.properties[name]);
        this.species.length = cap2;
        this.species.fill('', this._cap);
        this._cap = cap2;
    }

    add(descriptor) {
        const { x, y, vx = 0, vy = 0, radius = 2, mass = 1.0, charge = 0, fixed = false, species = 'default' } = descriptor;
        if (this.count >= this._cap) this._grow();
        const i         = this.count++;
        this.x[i]       = x;
        this.y[i]       = y;
        this.vx[i]      = vx;
        this.vy[i]      = vy;
        this.fx[i]      = 0;
        this.fy[i]      = 0;
        this.radius[i]  = radius;
        this.mass[i]    = mass;
        this.charge[i]  = charge;
        this.fixed[i]   = fixed;
        this.imageX[i]  = 0;
        this.imageY[i]  = 0;
        this.body[i]    = -1;
        this.kinematic[i] = 0;
        this.id[i]      = this.nextId++;
        this.species[i] = species;
        for (const { name, value } of this._props) this.properties[name][i] = descriptor[name] ?? value;
        return i;
    }

    // O(1) removal: fills slot i with the last particle, then shrinks count.
    remove(i) {
        const last = --this.count;
        if (i === last) return;
        this.x[i]       = this.x[last];
        this.y[i]       = this.y[last];
        this.vx[i]      = this.vx[last];
        this.vy[i]      = this.vy[last];
        this.fx[i]      = this.fx[last];
        this.fy[i]      = this.fy[last];
        this.radius[i]  = this.radius[last];
        this.mass[i]    = this.mass[last];
        this.charge[i]  = this.charge[last];
        this.fixed[i]   = this.fixed[last];
        this.imageX[i]  = this.imageX[last];
        this.imageY[i]  = this.imageY[last];
        this.body[i]    = this.body[last];
        this.kinematic[i] = this.kinematic[last];
        this.id[i]      = this.id[last];
        this.species[i] = this.species[last];
        for (const { name } of this._props) this.properties[name][i] = this.properties[name][last];
    }

    resetForces() {
        this.fx.fill(0, 0, this.count);
        this.fy.fill(0, 0, this.count);
    }
}
