(function (global, factory) {
    typeof exports === 'object' && typeof module !== 'undefined' ? factory(exports) :
    typeof define === 'function' && define.amd ? define(['exports'], factory) :
    (global = typeof globalThis !== 'undefined' ? globalThis : global || self, factory(global.Jiggle = {}));
})(this, (function (exports) { 'use strict';

    var JIGGLE_UMD = true;

    var _documentCurrentScript = typeof document !== 'undefined' ? document.currentScript : null;
    // Structure-of-Arrays particle container.
    // Numeric fields are typed arrays; string species is a plain Array.
    // Removal is O(1) swap-with-last; addition doubles capacity when full.
    class ParticleStore {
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

    class PeriodicBoundary {
        isPeriodic = true;
        periodicX = true;
        periodicY = true;

        constructor() {
            this._mi = new Float64Array(2);
        }

        // Whether (x, y) is a position applyPosition leaves alone.
        contains(x, y, sim) { return x >= 0 && x < sim.width && y >= 0 && y < sim.height; }

        applyPosition(store, i, sim) {
            const x = store.x[i], y = store.y[i];
            store.x[i] = ((x % sim.width)  + sim.width)  % sim.width;
            store.y[i] = ((y % sim.height) + sim.height) % sim.height;
            if (store.x[i] !== x) store.imageX[i] += Math.round((x - store.x[i]) / sim.width);
            if (store.y[i] !== y) store.imageY[i] += Math.round((y - store.y[i]) / sim.height);
        }

        // A body centre: null when inside, else the folded point and the box lengths crossed.
        wrapPoint(x, y, vx, vy, sim) {
            const W = sim.width, H = sim.height;
            if ((x >= 0 && x < W && y >= 0 && y < H) || !Number.isFinite(x + y)) return null;
            const jumpX = Math.floor(x / W), y1 = ((y % H) + H) % H;
            return { x: x - W * jumpX, y: y1, vx, vy, jumpX, jumpY: Math.round((y - y1) / H) };
        }

        // Returns a reused Float64Array - read immediately, do not store the reference.
        minImage(dx, dy, sim) {
            this._mi[0] = dx - sim.width  * Math.round(dx / sim.width);
            this._mi[1] = dy - sim.height * Math.round(dy / sim.height);
            return this._mi;
        }
    }

    // Physical constants for LAMMPS "real" unit system, the engine's only internal units.
    // Distance: Å  |  Time: fs  |  Energy: kcal/mol  |  Mass: amu  |  Charge: e  |  Force: kcal/(mol·Å)
    const KB         = 0.0019872067; // kcal / (mol·K) - Boltzmann constant, as LAMMPS real units
    const FORCE_CONV = 4.184e-4;   // (Å/fs)² per (kcal/mol) per amu  (= 1/mvv2e, LAMMPS real)
    const KCAL_PER_VOLT = 23.0605; // kcal/(mol e) per volt, as the constant-potential scenes' potential
    const COULOMB_K  = 332.0637;   // kcal Å / (mol e²)

    // Internal value of one user unit, per base dimension. lj takes sigma = 1 Å, epsilon = 1 kcal/mol and m = 1 amu,
    // so its lengths, masses and energies are the internal numbers and only time, temperature and charge scale.
    const UNIT_STYLES = {
        real:  { length: 1, time: 1,                         mass: 1, energy: 1,             charge: 1,                       temperature: 1,      labels: { length: 'Å', time: 'fs', mass: 'amu', energy: 'kcal/mol', charge: 'e', temperature: 'K' } },
        metal: { length: 1, time: 1000,                      mass: 1, energy: KCAL_PER_VOLT, charge: 1,                       temperature: 1,      labels: { length: 'Å', time: 'ps', mass: 'amu', energy: 'eV', charge: 'e', temperature: 'K' } },
        lj:    { length: 1, time: 1 / Math.sqrt(FORCE_CONV), mass: 1, energy: 1,             charge: 1 / Math.sqrt(COULOMB_K), temperature: 1 / KB, labels: { length: 'σ', time: 'τ', mass: 'm', energy: 'ε', charge: 'q*', temperature: 'T*' } },
    };

    const DERIVED = {
        velocity:      [['length', 1], ['time', -1]],
        force:         [['energy', 1], ['length', -1]],
        inverseLength: [['length', -1]],
        frequency:     [['time', -1]],
    };

    function createUnits(style = 'real') {
        const base = UNIT_STYLES[style];
        if (!base) throw new RangeError(`units: unknown style '${style}'; known: ${Object.keys(UNIT_STYLES).join(', ')}`);
        const factors = { length: base.length, time: base.time, mass: base.mass, energy: base.energy, charge: base.charge, temperature: base.temperature };
        const labels = { ...base.labels };
        for (const [dim, parts] of Object.entries(DERIVED)) {
            factors[dim] = parts.reduce((f, [d, p]) => f * base[d] ** p, 1);
            labels[dim] = parts.map(([d, p]) => p === 1 ? base.labels[d] : `${base.labels[d]}${p === -1 ? '⁻¹' : `^${p}`}`).join(' ');
        }
        const known = name => {
            if (!Object.hasOwn(factors, name)) throw new RangeError(`units: unknown dimension '${name}'; known: ${Object.keys(factors).join(', ')}, combined with * and / and integer powers such as 'energy/length^2'`);
            return factors[name];
        };
        // A dimension is a name or a product of names with integer powers, such as 'energy*length^6' or 'energy/length^2'.
        const parse = dim => {
            if (typeof dim !== 'string') return known(dim);
            let f = 1, label = '';
            for (const [, op, name, pow] of dim.matchAll(/(^|[*/])\s*([A-Za-z]+)\s*(?:\^\s*(-?\d+))?\s*/g)) {
                const p = (op === '/' ? -1 : 1) * (pow === undefined ? 1 : Number(pow));
                f *= known(name) ** p;
                label += `${label ? ' ' : ''}${labels[name]}${p === 1 ? '' : `^${p}`}`;
            }
            if (!/^\s*[A-Za-z]+\s*(\^\s*-?\d+\s*)?(\s*[*/]\s*[A-Za-z]+\s*(\^\s*-?\d+\s*)?)*$/.test(dim)) throw new RangeError(`units: cannot read dimension '${dim}'`);
            factors[dim] = f; labels[dim] = label;
            return f;
        };
        const factor = dim => (Object.hasOwn(factors, dim) ? factors[dim] : parse(dim));
        return {
            style,
            toInternal: (dim, v) => v * factor(dim),
            toUser: (dim, v) => v / factor(dim),
            label: dim => (factor(dim), labels[dim]),
        };
    }

    const rotl = (x, k) => (x << k) | (x >>> (32 - k));

    // xoshiro128** (Blackman and Vigna), period 2^128 - 1: returns the generator of 32-bit outputs from state a, b, c, d.
    function xoshiro128ss(a, b, c, d) {
        return () => {
            const r = Math.imul(rotl(Math.imul(b, 5), 7), 9) >>> 0, t = b << 9;
            c ^= a; d ^= b; b ^= c; a ^= d; c ^= t; d = rotl(d, 11);
            return r;
        };
    }

    // Seedable uniform and Gaussian deviates. The 32-bit seed is spread over the 128-bit state by the MurmurHash3
    // finalizer of a Weyl sequence; without a seed, it comes from Math.random. Gaussians come in Box-Muller pairs.
    function createRng(seed = Math.floor(Math.random() * 0x100000000)) {
        let w = seed >>> 0;
        const mix = () => {
            w = (w + 0x9E3779B9) >>> 0;
            let z = w;
            z = Math.imul(z ^ (z >>> 16), 0x85EBCA6B);
            z = Math.imul(z ^ (z >>> 13), 0xC2B2AE35);
            return (z ^ (z >>> 16)) >>> 0;
        };
        const next = xoshiro128ss(mix(), mix(), mix(), mix());
        const random = () => next() / 0x100000000;
        let spare = null;
        const gaussian = () => {
            if (spare !== null) { const g = spare; spare = null; return g; }
            let u;
            do { u = random(); } while (u === 0);
            const r = Math.sqrt(-2 * Math.log(u)), phi = 2 * Math.PI * random();
            spare = r * Math.sin(phi);
            return r * Math.cos(phi);
        };
        return { random, gaussian, get seed() { return seed >>> 0; } };
    }

    function rejectUnknown(where, given, allowed) {
        for (const key of Object.keys(given)) {
            if (!allowed.includes(key)) throw new RangeError(`${where}: unknown option '${key}'; accepted: ${allowed.join(', ')}`);
        }
    }

    const positive$2 = (name, v) => {
        if (!Number.isFinite(v) || v <= 0) throw new RangeError(`${name} must be finite and positive`);
    };
    const nonNegative$1 = (name, v) => {
        if (!Number.isFinite(v) || v < 0) throw new RangeError(`${name} must be finite and non-negative`);
    };
    const positiveInt0 = (name, v) => {
        if (!Number.isInteger(v) || v < 0) throw new RangeError(`${name} must be a non-negative integer`);
    };
    const positiveInt = (name, v) => {
        if (!Number.isInteger(v) || v <= 0) throw new RangeError(`${name} must be a positive integer`);
    };
    const finite$2 = (name, v) => {
        if (!Number.isFinite(v)) throw new RangeError(`${name} must be finite`);
    };
    const oneOf = (what, v, allowed) => {
        if (!allowed.includes(v)) throw new RangeError(`Unknown ${what}: ${v}`);
    };

    // Jittered grid: one cell per particle, centres offset by up to 30% of a cell, then shuffled. Avoids the
    // overlaps that make a random start blow up a Lennard-Jones system.
    function jitteredGrid(total, width, height, random) {
        const cols  = Math.ceil(Math.sqrt(total * width / height));
        const rows  = Math.ceil(total / cols);
        const cellW = width  / cols;
        const cellH = height / rows;
        const positions = [];
        for (let r = 0; r < rows; r++) {
            for (let c = 0; c < cols; c++) {
                if (positions.length >= total) break;
                positions.push([
                    (c + 0.5 + (random() - 0.5) * 0.6) * cellW,
                    (r + 0.5 + (random() - 0.5) * 0.6) * cellH,
                ]);
            }
        }
        for (let i = positions.length - 1; i > 0; i--) {
            const j = Math.floor(random() * (i + 1));
            [positions[i], positions[j]] = [positions[j], positions[i]];
        }
        return positions;
    }

    // A named, ordered set of atom indices, as a LAMMPS group or a GROMACS index group. Thermostats, constraints and
    // computes are scoped by group; removing an atom drops it and renames the last atom, which the store moved into its slot.
    class Group {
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

    // What every constraint shares. A holonomic constraint fixes a function of positions: the integrator calls
    // positions(sim, reference, h) after each drift of length h, with the positions before the drift, and velocities(sim)
    // after each kick and each thermostat. A non-holonomic one (holonomic = false) is applied once a step by adjust(sim),
    // after the drifts and before the forces. dof(group) is the number of degrees of freedom it removes among the atoms
    // of group (all atoms when group is null). project(sim) puts the positions and then the velocities on the constraint at
    // once, as at setup, for constraints that appeared between steps. positions, velocities and project return whether they
    // moved anything, which jointly() needs.
    class Constraint {
        holonomic = true;

        positions(sim, reference, h) {}

        velocities(sim) {}

        project(sim) {}

        adjust(sim) {}

        dof(group = null) { return 0; }

        assertRemovable(index) {}

        onRemove(index, last, store) {}
    }

    // Holonomic constraints that share atoms disturb each other, so with more than one the passes over all of them repeat
    // until a pass moves nothing.
    function jointly(constraints, apply, maxPasses = 1000) {
        if (constraints.length === 1) { apply(constraints[0]); return; }
        for (let pass = 0; pass < maxPasses; pass++) {
            let moved = false;
            for (const c of constraints) if (apply(c)) moved = true;
            if (!moved) return;
        }
        throw new Error(`the holonomic constraints did not converge together in ${maxPasses} passes; reduce the time step or loosen the tolerance`);
    }

    // The energy that crosses the system's boundary, so that kinetic + potential - heat - work + reservoir - topology stays
    // constant up to integration error: heat the thermostats exchanged, work done by sites moved by code, the energy stored
    // in deterministic thermostat reservoirs (Nose-Hoover chains), and the energy topology edits committed with
    // { energy: true } added. epoch counts discrete external changes (settings, a site appearing or growing, topology edits
    // committed without energy), across which the conserved energy jumps. All in kcal/mol.
    class EnergyLedger {
        constructor() {
            this.work = 0;
            this.topology = 0;
            this.epoch = 0;
            this._retiredHeat = 0;
            this._keptReservoir = 0;
        }

        bump() { this.epoch++; }

        retire(thermostat) { this._retiredHeat += thermostat.heat; }

        // Reservoir energy that left the thermostats (a removed chain's, or a jump of the degrees of freedom), kept in the
        // conserved quantity.
        keepReservoir(e) { this._keptReservoir += e; }

        heat(thermostats) {
            let h = this._retiredHeat;
            for (const t of thermostats) h += t.heat;
            return h;
        }

        reservoir(thermostats) {
            let r = this._keptReservoir;
            for (const t of thermostats) r += t.reservoir();
            return r;
        }
    }

    const MATCHES = ['reversed', 'centre'];

    // Bonded terms of one kind (bonds: arity 2, angles: arity 3 with the vertex in the middle, dihedrals: 4, trigonals: 4
    // with the centre first) as flat typed arrays, with per-atom incidence in term order, so that a layout restored
    // (insertAt after removeAt) restores the order termsOf and partners list too. Holds type indices and per-term weights
    // (1 unless set; the bonded forces multiply each term's energy and force by it); coefficients live with the force
    // field. match is the rule find() names the same term by.
    class TermTable {
        constructor({ kind, arity, match = 'reversed' }) {
            if (!Number.isInteger(arity) || arity < 2) throw new RangeError(`TermTable: arity must be an integer of at least 2, got ${arity}`);
            if (!MATCHES.includes(match)) throw new RangeError(`TermTable: match must be ${MATCHES.map(m => `'${m}'`).join(' or ')}, got ${JSON.stringify(match)}`);
            this.kind    = kind;
            this.arity   = arity;
            this.match   = match;
            this.count   = 0;
            this.version = 0;
            this.atoms   = new Int32Array(64 * arity);
            this.type    = new Int32Array(64);
            this.weight  = new Float64Array(64);
            this._inc    = [];
        }

        add(type, atoms, weight = 1) {
            const n = this.arity;
            if (atoms.length !== n) throw new RangeError(`TermTable '${this.kind}': expected ${n} atoms, got ${atoms.length}`);
            if (this.count * n >= this.atoms.length) {
                const a = new Int32Array(this.atoms.length * 2); a.set(this.atoms); this.atoms = a;
                const t = new Int32Array(this.type.length * 2);  t.set(this.type);  this.type  = t;
                const w = new Float64Array(this.weight.length * 2); w.set(this.weight); this.weight = w;
            }
            const t = this.count++;
            this.type[t] = type;
            this.weight[t] = weight;
            for (let k = 0; k < n; k++) { this.atoms[t * n + k] = atoms[k]; this._link(atoms[k], t); }
            this.version++;
            return t;
        }

        _link(i, t) {
            const l = this._inc[i] ??= [];
            let at = l.length;
            while (at > 0 && l[at - 1] > t) at--;
            l.splice(at, 0, t);
        }

        _unlink(i, t) {
            const l = this._inc[i];
            l.splice(l.indexOf(t), 1);
        }

        removeAt(t) {
            const n = this.arity, last = --this.count;
            for (let k = 0; k < n; k++) this._unlink(this.atoms[t * n + k], t);
            if (t !== last) {
                for (let k = 0; k < n; k++) {
                    const a = this.atoms[last * n + k];
                    this.atoms[t * n + k] = a;
                    this._unlink(a, last);
                    this._link(a, t);
                }
                this.type[t] = this.type[last];
                this.weight[t] = this.weight[last];
            }
            this.version++;
        }

        // Puts a term at index t and moves the term there to the end: the inverse of removeAt(t), restoring the layout.
        insertAt(t, type, atoms, weight = 1) {
            const n = this.arity;
            if (t === this.count) return this.add(type, atoms, weight);
            this.add(this.type[t], Array.from(this.atoms.subarray(t * n, t * n + n)), this.weight[t]);
            for (let k = 0; k < n; k++) this._unlink(this.atoms[t * n + k], t);
            this.type[t] = type;
            this.weight[t] = weight;
            for (let k = 0; k < n; k++) { this.atoms[t * n + k] = atoms[k]; this._link(atoms[k], t); }
            return t;
        }

        // With match 'reversed', a term matches its atoms in order or reversed (a bond either way, an angle with its ends
        // swapped); with 'centre', its first atom and the others in any order.
        find(atoms) {
            const n = this.arity, A = this.atoms, l = this._inc[atoms[0]];
            if (!l) return -1;
            const centre = this.match === 'centre';
            for (const t of l) {
                const o = t * n;
                if (centre ? this._matchesCentre(o, atoms)
                    : n === 2 ? (A[o] === atoms[0] && A[o + 1] === atoms[1]) || (A[o] === atoms[1] && A[o + 1] === atoms[0])
                    : n === 3 ? A[o + 1] === atoms[1] && ((A[o] === atoms[0] && A[o + 2] === atoms[2]) || (A[o] === atoms[2] && A[o + 2] === atoms[0]))
                    : this._matches(o, atoms)) return t;
            }
            return -1;
        }

        _matches(o, atoms) {
            const n = this.arity, A = this.atoms;
            let forward = true, reversed = true;
            for (let k = 0; k < n; k++) {
                if (A[o + k] !== atoms[k]) forward = false;
                if (A[o + k] !== atoms[n - 1 - k]) reversed = false;
            }
            return forward || reversed;
        }

        _matchesCentre(o, atoms) {
            const n = this.arity, A = this.atoms;
            if (A[o] !== atoms[0]) return false;
            for (let k = 1; k < n; k++) {
                let m = 1;
                while (m < n && A[o + m] !== atoms[k]) m++;
                if (m === n) return false;
                for (m = 1; m < k; m++) if (atoms[m] === atoms[k]) return false;
            }
            return true;
        }

        termsOf(i) { return (this._inc[i] ?? []).slice(); }

        countOf(i) { return this._inc[i]?.length ?? 0; }

        // Atom index `from` becomes `to`; atom `to` must have no terms left.
        renumber(from, to) {
            if (from === to) return;
            if (this._inc[to]?.length) throw new RangeError(`TermTable '${this.kind}': renumber target atom ${to} still has terms`);
            const l = this._inc[from];
            if (!l) return;
            for (const t of l) for (let k = 0; k < this.arity; k++) if (this.atoms[t * this.arity + k] === from) this.atoms[t * this.arity + k] = to;
            this._inc[to] = l;
            this._inc[from] = [];
            this.version++;
        }

        removeAtom(i) {
            const out = [], n = this.arity;
            for (const t of this.termsOf(i)) out.push({ type: this.type[t], atoms: Array.from(this.atoms.subarray(t * n, t * n + n)) });
            // indices shift under swap-removal, so re-query until the atom is clear
            let l;
            while ((l = this._inc[i]) && l.length) this.removeAt(l[0]);
            return out;
        }
    }

    // Partner to level for atom a, as LAMMPS builds its special list from the bond graph alone: 1, 2 or 3 for the
    // shortest path of bonds (through any atom, rigid or not), then 4 for the other members of a's rigid body (body),
    // whatever their bond level. neighbours(b) gives the atoms bonded to b.
    function specialRow(a, neighbours, body) {
        const row = new Map([[a, 0]]);
        let front = [a];
        for (let level = 1; level <= 3 && front.length; level++) {
            const next = [];
            for (const b of front) for (const c of neighbours(b)) if (!row.has(c)) { row.set(c, level); next.push(c); }
            front = next;
        }
        row.delete(a);
        for (const b of body ?? []) if (b !== a) row.set(b, 4);
        return row;
    }

    // The 1-2, 1-3 and 1-4 neighbours of every atom along the bond graph, as LAMMPS's special list: level(i, j) is 1, 2 or
    // 3 for those pairs (the shortest bond path) and 0 for any other pair. Pairs inside one rigid molecule (rigid: lists of
    // member indices) are level 4, which pair forces always leave out. Pair forces scale special pairs by weights.
    class SpecialPairs {
        constructor(count, bonds, rigid = []) {
            const adj = Array.from({ length: count }, () => []);
            for (const [i, j] of bonds) { adj[i].push(j); adj[j].push(i); }
            const molecule = new Map();
            for (const members of rigid) for (const i of members) molecule.set(i, members);
            const rows = Array.from({ length: count }, (_, a) => specialRow(a, b => adj[b], molecule.get(a)));
            this._layout(count, rows);
        }

        // The same layout from per-atom rows: rows[i] a Map from partner to level, or empty for atoms with none.
        static fromRows(count, rows) {
            const s = Object.create(SpecialPairs.prototype);
            s._layout(count, rows);
            return s;
        }

        _layout(count, rows) {
            const start = new Int32Array(count + 1);
            for (let a = 0; a < count; a++) start[a + 1] = start[a] + (rows[a]?.size ?? 0);
            const partners = new Int32Array(start[count]), levels = new Uint8Array(start[count]);
            for (let a = 0; a < count; a++) {
                let k = start[a];
                for (const [b, level] of rows[a] ?? []) { partners[k] = b; levels[k++] = level; }
            }
            this.count = count; this.start = start; this.partners = partners; this.levels = levels;
        }

        // Three weights from 0 to 1 for the 1-2, 1-3 and 1-4 levels.
        static checkWeights(where, w) {
            if (!Array.isArray(w) || w.length !== 3 || w.some(v => !Number.isFinite(v) || v < 0 || v > 1))
                throw new RangeError(`${where}: special weights must be three numbers from 0 to 1 (1-2, 1-3, 1-4 pairs)`);
            return w;
        }

        // Special pairs are atom indices, so a force holding them cannot follow a swap-remove.
        static refuseRemoval(force) {
            throw new RangeError(`${force.constructor.name}: cannot remove a particle while special pairs are set, since they refer to atoms by index`);
        }

        level(i, j) {
            if (i >= this.count) return 0;
            const { start, partners, levels } = this;
            for (let k = start[i], e = start[i + 1]; k < e; k++) if (partners[k] === j) return levels[k];
            return 0;
        }
    }

    // Degrees of freedom the integrator moves. The integrator calls, per step: kick, drift, (thermostats on channels),
    // drift, wrap, afterDrift (write member positions), forces, gatherForces, kick, guard, afterKick (write member
    // velocities). A set owns its atoms: owns(i) is true for each, and nothing else integrates them.
    class IntegrableSet {
        // Bumped when the set takes or adopts atoms, so the simulation rebuilds the free atoms around it.
        version = 0;

        kick(h, sim) { throw new Error(`${this.constructor.name} must implement kick`); }

        drift(h, sim) { throw new Error(`${this.constructor.name} must implement drift`); }

        wrap(sim) {}

        afterDrift(sim) {}

        gatherForces(sim) {}

        guard(sim) {}

        afterKick(sim) {}

        channels() { return []; }

        kinetic() {
            let k = 0;
            for (const c of this.channels()) k += c.kinetic();
            return k;
        }

        initVelocities(kBT, rng) {}

        owns(i) { return false; }

        onRemove(index, last) {}
    }

    // One kind of velocity a thermostat can act on: entry k has its velocity components v[c][slot[k]], inertia
    // mass[slot[k]], position x[slot[k]], y[slot[k]], and belongs to atom atom[k] (for groups). Atom translation, body
    // translation and body rotation are channels; thermostats see channels, never sets, so every thermostat drives every set.
    class Channel {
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

    // v folded into [0, L): unchanged when already inside, and 0 if rounding lands on L
    function wrapCoordinate(v, L) {
        if (v >= 0 && v < L) return v;
        const r = v % L + (v < 0 ? L : 0);
        return r < L || r !== r ? r : 0;
    }

    // The cell, 0 to n - 1, that holds coordinate v when a box length L is cut into n. A periodic v is folded into the box
    // first: a rigid-body member past the edge does not wrap on its own, and belongs to its image's cell. Otherwise the
    // first and last cells take what lies outside.
    function cellIndex(v, L, n, periodic) {
        if (periodic && (v < 0 || v >= L)) v -= L * Math.floor(v / L);
        return Math.max(0, Math.min(n - 1, v / (L / n))) | 0;
    }

    // Pair loops take one image of each pair, which misses the second one when a periodic length is under twice the cutoff.
    function checkCutoff(sim, rc, who) {
        const bc = sim.boundary, periodic = bc?.isPeriodic ?? false;
        if (((bc?.periodicX ?? periodic) && rc > sim.width / 2) || ((bc?.periodicY ?? periodic) && rc > sim.height / 2)) {
            throw new RangeError(`${who}: the cutoff (${rc} Å) must be at most half of each periodic box length (${sim.width} x ${sim.height} Å)`);
        }
    }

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
    class RigidBodySet extends IntegrableSet {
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

    const SPECIES_UNITS = { mass: 'mass', q: 'charge' };
    const POSE_UNITS    = { x: 'length', y: 'length', theta: null, vx: 'velocity', vy: 'velocity', omega: 'frequency' };
    const DEFAULT_RADIUS = 1; // Å, for drawing and placement when the pair style has no sigma

    // The drawn radius of an atom of a species (internal units): half its sigma, or the default.
    const speciesRadius = sp => (Number.isFinite(sp.sigma) ? sp.sigma / 2 : DEFAULT_RADIUS);

    // The simulation's bonded terms, rigid membership and special pairs. Special levels are kept as per-atom rows
    // (partner to level) and updated locally on every edit; special() compiles them into a SpecialPairs snapshot.
    class Topology {
        constructor(sim) {
            this.sim            = sim;
            this.tables         = {
                bond: new TermTable({ kind: 'bond', arity: 2 }),
                angle: new TermTable({ kind: 'angle', arity: 3 }),
                trigonal: new TermTable({ kind: 'trigonal', arity: 4, match: 'centre' }),
            };
            this.version        = 0;
            this.specialVersion = 0;
            this.speciesVersion = 0;
            this._styles        = { bond: null, angle: null, trigonal: null, pair: null };
            this._listed        = { bond: null, angle: null, trigonal: null };
            this._readers       = { bond: null, angle: null, trigonal: null };
            this._types         = Object.fromEntries(Object.keys(this.tables).map(kind => [kind, { names: [], index: new Map(), rows: [] }]));
            this._species       = new Map();
            this._tx            = null;
            this._txCount       = 0;
            this._pair          = null;
            this._ids           = new Map();
            this._idsNext       = 0;
            this._rows          = [];
            this._rigid         = [];
            this._rigidAtoms    = 0;
            this._snapshot      = null;
            this._compiled      = { key: -1, count: -1 };
            this._find          = { bond: [0, 0], angle: [0, 0, 0], trigonal: [0, 0, 0, 0] };
            this._near1         = [];
            this._clock         = 0;
            this._specialKey    = 0;
            this._speciesKey    = 0;
            this._posKey        = 0;
            this._blends        = new Map();
            this._blendCount    = 0;
            this._blendAtoms    = new Int32Array(8);
            this._blendW        = new Float64Array(8);
            this._blendSpecies  = [];
            this._blendKey      = 0;
            this._setWeights('topology.weights', { lj: [0, 0, 0], coul: [0, 0, 0] });
        }

        get positionKey() { return this._posKey; }

        // The special weights { lj, coul } of levels 1 to 3, checked and frozen when set; a change advances specialVersion,
        // so that the forces that cache them (PackedPairForce) read them again.
        get weights() { return this._weights; }

        // A change during a run is a discrete change of the Hamiltonian: a new epoch, as LAMMPS allows special_bonds only
        // between runs, and not part of a transaction, which could not undo it.
        set weights(w) {
            const where = 'topology.weights', sim = this.sim;
            if (this._tx) throw new RangeError(`${where}: a transaction is open; change the special weights outside it`);
            this._setWeights(where, w);
            sim.markTopologyStale();
            sim._markForcesStale();
            sim.ledger.bump();
        }

        // The builders' path (the constructor, createSystem), before the run starts.
        _setWeights(where, w) {
            if (!w || typeof w !== 'object') throw new RangeError(`${where}: must be { lj, coul }`);
            rejectUnknown(where, w, ['lj', 'coul']);
            const next = Object.freeze({
                lj: Object.freeze([...SpecialPairs.checkWeights(`${where} lj`, w.lj)]),
                coul: Object.freeze([...SpecialPairs.checkWeights(`${where} coul`, w.coul)]),
            });
            if (this.tables.bond.count) this._canWeight(where, false, next);
            this._weights = next;
            this._specialChanged();
        }

        // The versions count changes. The keys name states instead: a fresh key for each change, and the key of the state
        // before begin() again after a rollback, so that a cache built for that state (a neighbour list, the special
        // snapshot) is valid again; caches keyed on them follow the special levels and weights (_specialKey) and the atoms'
        // species and charges (_speciesKey).
        _specialChanged() { this.specialVersion++; this._specialKey = ++this._clock; }

        _speciesChanged() { this.speciesVersion++; this._speciesKey = ++this._clock; }

        special() {
            if (this.tables.bond.count === 0 && this._rigidAtoms === 0) return null;
            const count = this.sim.store.count, c = this._compiled;
            if (c.key !== this._specialKey || c.count !== count) {
                this._snapshot = SpecialPairs.fromRows(count, this._rows);
                this._compiled = { key: this._specialKey, count };
            }
            return this._snapshot;
        }

        indexOf(id) {
            this._syncIds();
            return this._ids.get(id) ?? -1;
        }

        // Atoms are appended by store.add, also outside sim.addParticle, so ids past the last one mapped are at the end.
        _syncIds() {
            const { id, count, nextId } = this.sim.store;
            if (this._idsNext === nextId) return;
            for (let i = count - (nextId - this._idsNext); i < count; i++) this._ids.set(id[i], i);
            this._idsNext = nextId;
        }

        // With out, into it (emptied first), which allocates nothing.
        partners(i, out = []) {
            const b = this.tables.bond, A = b.atoms, l = b._inc[i];
            let n = 0;
            if (l) for (let k = 0; k < l.length; k++) {
                const t = l[k], j = A[2 * t] === i ? A[2 * t + 1] : A[2 * t];
                let m = 0;
                while (m < n && out[m] !== j) m++;
                if (m === n) out[n++] = j;
            }
            if (out.length !== n) out.length = n;
            return out;
        }

        bondCount(i) { return this.tables.bond.countOf(i); }

        has(kind, a, b, c, d) {
            const atoms = this._find[kind];
            if (!Object.hasOwn(this.tables, kind)) throw new RangeError(`topology.has: kind must be ${Object.keys(this.tables).map(k => `'${k}'`).join(', ')}, got ${JSON.stringify(kind)}`);
            if (arguments.length - 1 !== this.tables[kind].arity) throw new RangeError(`topology.has: a ${kind} has ${this.tables[kind].arity} atoms, got ${arguments.length - 1}`);
            if (!atoms) return this.tables[kind].find([a, b, c, d]) >= 0;
            atoms[0] = a; atoms[1] = b;
            if (atoms.length > 2) atoms[2] = c;
            if (atoms.length > 3) atoms[3] = d;
            return this.tables[kind].find(atoms) >= 0;
        }

        terms(kind, i) {
            const table = this.tables[kind], n = table.arity, names = this._types[kind].names;
            return table.termsOf(i).map(t => ({ type: names[table.type[t]], atoms: Array.from(table.atoms.subarray(t * n, t * n + n)) }));
        }

        // The special level of a pair (0 for none, 1 to 3 for 1-2 to 1-4, 4 within a rigid body), read from the per-atom rows
        // without compiling a snapshot, so it stays cheap between edits.
        level(i, j) { return this._rows[i]?.get(j) ?? 0; }

        // The species definition of atom i (mass and charge, and pair coefficients, in internal units), or undefined.
        speciesOf(i) { return this._species.get(this.sim.store.species[i]); }

        // The pair blends, { atom, species, w }, in atom order.
        blends() {
            const out = [];
            for (let k = 0; k < this._blendCount; k++) out.push({ atom: this._blendAtoms[k], species: this._blendSpecies[k], w: this._blendW[k] });
            return out;
        }

        // Sets (or with blend undefined clears) atom i's blend. The pair forces read the compact arrays, in atom order so
        // that the sum is the same whatever order the blends were set in; _blendKey changes with the atoms and species,
        // not with w, which a Switch sets every step.
        _setBlend(i, blend) {
            const old = this._blends.get(i);
            if (blend) this._blends.set(i, blend); else this._blends.delete(i);
            if (old && blend && old.species === blend.species) {
                const atoms = this._blendAtoms;
                let k = 0;
                while (atoms[k] !== i) k++;
                this._blendW[k] = blend.w;
                return;
            }
            this._blendKey = ++this._clock;
            this._packBlends();
        }

        _packBlends() {
            const m = this._blendCount = this._blends.size;
            if (this._blendAtoms.length < m) { this._blendAtoms = new Int32Array(2 * m); this._blendW = new Float64Array(2 * m); }
            const atoms = [...this._blends.keys()].sort((a, b) => a - b);
            this._blendSpecies.length = m;
            atoms.forEach((i, k) => { const b = this._blends.get(i); this._blendAtoms[k] = i; this._blendW[k] = b.w; this._blendSpecies[k] = b.species; });
        }

        // The number of atoms in rigid bodies, whose same-body pairs (level 4) the pair forces leave out.
        get rigidAtoms() { return this._rigidAtoms; }

        // Type names of a kind in type-index order, as table.type stores them.
        typeNames(kind) { return this._types[kind].names; }

        typeIndex(kind, name) { return this._types[kind].index.get(name) ?? -1; }

        // The names of the columns of coefficients(kind), from the kind's style; empty before a style is defined.
        coefficientNames(kind) { return Object.keys(this._styles[kind]?.coeffs ?? {}); }

        // ── Styles, types and species ─────────────────────────────────────

        // spec: the registered bond, angle or trigonal style (its coeffs give each coefficient's dimension, null for none),
        // or for 'pair' the pair style (its species give the per-species coefficients).
        defineStyle(kind, spec) {
            const where = 'topology.defineStyle';
            if (!Object.hasOwn(this._styles, kind)) throw new RangeError(`${where}: kind must be 'bond', 'angle', 'trigonal' or 'pair', got ${JSON.stringify(kind)}`);
            if (this._styles[kind]) throw new RangeError(`${where}: the ${kind} style is already defined`);
            if (kind === 'pair' && this._species.size) throw new RangeError(`${where}: define the pair style before any species; species ${[...this._species.keys()].join(', ')} are already defined`);
            const dims = kind === 'pair' ? spec?.species : spec?.coeffs;
            if (!dims || typeof dims !== 'object') throw new RangeError(`${where}: a ${kind} style needs ${kind === 'pair' ? 'species' : 'coeffs'} dimensions`);
            this._styles[kind] = spec;
        }

        defineBondType(name, coeffs)  { this._defineType('bond', 'topology.defineBondType', name, coeffs); }
        defineAngleType(name, coeffs) { this._defineType('angle', 'topology.defineAngleType', name, coeffs); }
        defineTrigonalType(name, coeffs) { this._defineType('trigonal', 'topology.defineTrigonalType', name, coeffs); }

        _defineType(kind, where, name, coeffs) {
            const spec = this._styles[kind], types = this._types[kind];
            if (!spec) throw new RangeError(`${where}: define a ${kind} style first`);
            if (typeof name !== 'string' || !name) throw new RangeError(`${where}: the name must be a non-empty string`);
            if (types.index.has(name)) throw new RangeError(`${where}: ${kind} type '${name}' is already defined`);
            if (!coeffs || typeof coeffs !== 'object') throw new RangeError(`${where} '${name}': coefficients must be an object`);
            rejectUnknown(`${where} '${name}'`, coeffs, Object.keys(spec.coeffs));
            const row = new Float64Array(Object.keys(spec.coeffs).length), values = {};
            Object.entries(spec.coeffs).forEach(([key, dim], k) => {
                if (!Number.isFinite(coeffs[key])) throw new RangeError(`${where} '${name}': ${key} must be a finite number`);
                values[key] = row[k] = dim ? this.sim.units.toInternal(dim, coeffs[key]) : coeffs[key];
            });
            spec.check?.(values, `${where} '${name}':`);
            types.index.set(name, types.names.length);
            types.names.push(name);
            types.rows.push(row);
        }

        coefficients(kind) { return this._types[kind].rows; }

        defineSpecies(name, values) {
            const where = 'topology.defineSpecies', pair = this._styles.pair?.species;
            if (typeof name !== 'string' || !name) throw new RangeError(`${where}: the name must be a non-empty string`);
            if (this._species.has(name)) throw new RangeError(`${where}: species '${name}' is already defined`);
            if (!values || typeof values !== 'object') throw new RangeError(`${where} '${name}': values must be an object`);
            rejectUnknown(`${where} '${name}'`, values, [...Object.keys(SPECIES_UNITS), ...Object.keys(pair ?? {})]);
            // Any subset of the pair style's per-species coefficients: which ones a species may leave out (an LJ-less site,
            // a coefficient its explicit pairs cover) is the style's own check.
            const { mass, q = 0 } = values;
            if (!Number.isFinite(mass) || mass <= 0) throw new RangeError(`${where} '${name}': mass must be finite and positive`);
            const dims = { ...pair, ...SPECIES_UNITS }, record = { ...values, q };
            for (const [key, v] of Object.entries(record)) {
                if (!Number.isFinite(v)) throw new RangeError(`${where} '${name}': ${key} must be a finite number`);
                if (dims[key]) record[key] = this.sim.units.toInternal(dims[key], v);
            }
            const adopt = this._pair && this._remakePair(`${where} '${name}'`, name, record);
            this._species.set(name, Object.freeze(record));
            adopt?.();
            this._speciesChanged();
        }

        // The forces a createSystem pair style made, followed through species defined later: the style makes them again for
        // the whole species table, which validates the new species and mixes it as at build, and each takes the new force's
        // type tables (adoptTypes). remake(species) returns the new forces.
        _followPair({ style, spec, forces, remake }) {
            this._pair = { style, spec, forces, remake };
        }

        _remakePair(where, name, record) {
            const { style, spec, forces, remake } = this._pair;
            if (!spec.coulomb && record.q !== 0) throw new RangeError(`${where}: pair style '${style}' has no Coulomb, so a species cannot be charged`);
            const fixed = forces.find(f => typeof f.adoptTypes !== 'function');
            if (fixed) throw new RangeError(`${where}: pair style '${style}' made a ${fixed.constructor.name} without adoptTypes, which cannot take species defined after the build`);
            let made;
            try { made = remake(Object.fromEntries([...this._species, [name, record]])); } catch (e) {
                throw new RangeError(`${where}: pair style '${style}' cannot take it: ${e.message}`);
            }
            if (made.length !== forces.length) throw new RangeError(`${where}: pair style '${style}' made ${made.length} forces for the new species table, not ${forces.length}`);
            return () => forces.forEach((f, k) => f.adoptTypes(made[k]));
        }

        // A bonded force a createSystem style built from its list of terms rather than on the topology (force.topology): it
        // would not see terms added or removed, so the commands refuse them.
        _keepsList(kind, style, force) { this._listed[kind] = { style, force: force.constructor.name }; }

        // The force a createSystem style made on the topology's table of a kind, which setWeight needs to weight its terms.
        _readsTable(kind, style, force) { this._readers[kind] = { style, force }; }

        _refuseListed(where, kind) {
            const l = this._listed[kind];
            if (l) throw new RangeError(`${where}: ${kind} style '${l.style}' made a ${l.force} that keeps its own list of ${kind}s, so ${kind}s cannot change during a run`);
        }

        // Bonded pairs and pairs within a rigid body need special levels, which a pair force without setSpecial ignores.
        _canWeight(where, rigid, weights = this.weights) {
            const f = this._pair?.forces.find(force => typeof force.setSpecial !== 'function');
            if (!f || (!rigid && [...weights.lj, ...weights.coul].every(w => w === 1))) return;
            throw new RangeError(`${where}: pair style '${this._pair.style}' made a ${f.constructor.name} without setSpecial, so it cannot ${rigid ? 'leave out pairs within a rigid body' : 'weight bonded pairs'}`);
        }

        species(name) { return this._species.get(name); }

        // ── Commands and transactions ─────────────────────────────────────

        get inTransaction() { return this._tx !== null; }

        // With { energy: true }, tx.dU() and the commit give the change of the potential energy in the units style. With
        // { work: true }, the caller measures the energy change of its edits and books it (tx.book), which the commit adds to
        // the ledger without evaluating the potential.
        begin(options = {}) {
            if (this._tx) throw new RangeError('topology.begin: a transaction is already open; commit or roll it back first');
            rejectUnknown('topology.begin', options, ['energy', 'work']);
            if (options.energy && options.work) throw new RangeError('topology.begin: energy and work exclude each other; the transaction measures the energy or the caller books it');
            this._txCount++;
            return (this._tx = new Transaction(this, options));
        }

        // Commits, returning what commit returns, or rolls back and rethrows if fn throws.
        edit(fn, options) {
            const tx = this.begin(options);
            try { fn(tx); } catch (e) { if (tx._open) tx.rollback(); throw e; }
            if (tx._open) return tx.commit();
        }

        addBond(type, i, j)            { this._once('addBond', tx => tx.addBond(type, i, j)); }
        removeBond(i, j)               { this._once('removeBond', tx => tx.removeBond(i, j)); }
        addAngle(type, i, j, k)        { this._once('addAngle', tx => tx.addAngle(type, i, j, k)); }
        removeAngle(i, j, k)           { this._once('removeAngle', tx => tx.removeAngle(i, j, k)); }
        addTerm(kind, atoms, type)     { this._once('addTerm', tx => tx.addTerm(kind, atoms, type)); }
        removeTerm(kind, atoms)        { this._once('removeTerm', tx => tx.removeTerm(kind, atoms)); }
        setWeight(kind, atoms, w)      { this._once('setWeight', tx => tx.setWeight(kind, atoms, w)); }
        setBlend(i, species, w)        { this._once('setBlend', tx => tx.setBlend(i, species, w)); }
        clearBlend(i)                  { this._once('clearBlend', tx => tx.clearBlend(i)); }
        setSpecies(i, name, options)   { this._once('setSpecies', tx => tx.setSpecies(i, name, options)); }
        setCharge(i, q)                { this._once('setCharge', tx => tx.setCharge(i, q)); }
        setPosition(i, x, y)           { this._once('setPosition', tx => tx.setPosition(i, x, y)); }
        setVelocity(i, vx, vy)         { this._once('setVelocity', tx => tx.setVelocity(i, vx, vy)); }
        dissolve(set, b)               { this._once('dissolve', tx => tx.dissolve(set, b)); }
        adopt(set, members, pose)      { this._once('adopt', tx => tx.adopt(set, members, pose)); }

        _once(command, fn) {
            if (this._tx) throw new RangeError(`topology.${command}: a transaction is open; call ${command} on it, or commit or roll it back first`);
            this.edit(fn);
        }

        _committed({ epoch = true } = {}) {
            this.version++;
            this.sim.topologyVersion++;
            this.sim._forcesStale = true;
            if (epoch) this.sim.ledger.bump();
        }

        // ── Atom removal (sim.removeParticle) ─────────────────────────────

        _removeAtomTerms(i) {
            if (this._rigid[i]) throw new RangeError(`topology: cannot remove atom ${i}, a member of a rigid body; dissolve the body first`);
            for (const [kind, table] of Object.entries(this.tables)) if (table.termsOf(i).length) this._refuseListed('topology', kind);
            this._syncIds();
            let removed = false;
            for (const [kind, table] of Object.entries(this.tables)) {
                for (let l; (l = table.termsOf(i)).length;) { this._removeTerm(kind, l[0]); removed = true; }
            }
            if (removed) this._committed();
        }

        // After the store moved atom `from` (its last) into the removed atom's slot `to`, which has no terms left.
        _renumber(from, to, removedId) {
            this._ids.delete(removedId);
            if (this._blends.has(to)) this._setBlend(to, undefined);
            if (from !== to && this._blends.has(from)) { const b = this._blends.get(from); this._setBlend(from, undefined); this._setBlend(to, b); }
            if (from !== to) {
                if (Object.values(this.tables).some(t => t.termsOf(from).length)) this.version++;
                for (const table of Object.values(this.tables)) table.renumber(from, to);
                const row = this._rows[from];
                this._rows[to] = row;
                for (const p of row?.keys() ?? []) {
                    const r = this._rows[p], level = r.get(from);
                    r.delete(from);
                    r.set(to, level);
                }
                const body = this._rigid[from];
                this._rigid[to] = body;
                for (const b of body ?? []) { const m = this._rigid[b], at = m.indexOf(from); if (at >= 0) m[at] = to; }
                this._ids.set(this.sim.store.id[to], to);
                this._specialChanged();
            }
            const count = this.sim.store.count;
            if (this._rows.length > count) this._rows.length = count;
            if (this._rigid.length > count) this._rigid.length = count;
        }

        // A level an edit changes has a path of at most three bonds through the edited bond whose part before it (at most
        // two bonds) exists with or without that bond, so the rows within three bonds after the edit cover every change.
        _addTerm(kind, typeIndex, atoms) {
            const t = this.tables[kind].add(typeIndex, atoms);
            if (kind === 'bond') this._touch(atoms);
            return t;
        }

        _insertTerm(kind, t, typeIndex, atoms, weight) {
            this.tables[kind].insertAt(t, typeIndex, atoms, weight);
            if (kind === 'bond') this._touch(atoms);
        }

        _removeTerm(kind, t) {
            const table = this.tables[kind], ends = kind === 'bond' && [table.atoms[2 * t], table.atoms[2 * t + 1]];
            table.removeAt(t);
            if (ends) this._touch(ends);
        }

        _touch(atoms) { this._recompute(this._near(atoms)); }

        // members: a new rigid body, with atoms its members, or null with atoms every member of one body, which they leave
        _setRigid(members, atoms) {
            const body = members ? Array.from(members) : undefined, was = this._rigid[atoms[0]];
            const whole = members
                ? atoms.length === body.length && new Set(atoms).size === body.length && atoms.every(a => body.includes(a) && !this._rigid[a])
                : was && atoms.length === was.length && atoms.every(a => this._rigid[a] === was);
            if (!whole) throw new RangeError(`topology._setRigid: atoms must be every member of one rigid body${members ? ', none in a body yet' : ''}`);
            for (const a of atoms) {
                this._rigidAtoms += (body ? 1 : 0) - (this._rigid[a] ? 1 : 0);
                this._rigid[a] = body;
            }
            this._recompute(atoms);
        }

        _near(atoms) {
            const near = new Set(atoms);
            let front = [...near];
            for (let d = 1; d <= 3 && front.length; d++) {
                const next = [];
                for (const b of front) for (const c of this.partners(b, this._near1)) if (!near.has(c)) { near.add(c); next.push(c); }
                front = next;
            }
            return near;
        }

        _recompute(atoms) {
            for (const a of atoms) this._rows[a] = this._row(a);
            this._specialChanged();
        }

        _row(a) {
            const row = specialRow(a, b => this.partners(b, this._near1), this._rigid[a]);
            return row.size ? row : undefined;
        }
    }

    // A batch of topology commands, committed together or rolled back exactly. Each command validates fully, then applies
    // itself and records its inverse; rollback replays the inverses in reverse order. The electrode charges are the
    // solvers' output rather than a command's, so they are kept at begin and put back by rollback.
    // The commands a transaction begun with { work: true } takes: those that change neither the masses, charges, positions
    // nor the degrees of freedom, whose energy only a full evaluation measures.
    const WORK_COMMANDS = new Set(['setWeight', 'setBlend', 'clearBlend', 'commit', 'rollback', 'onRollback', 'book', 'dU']);

    class Transaction {
        constructor(topology, { energy = false, work = false }) {
            const sim = topology.sim;
            this._top  = topology;
            this._booked = work ? 0 : null;
            this._undo = [];
            this._soft = 0;
            this._hooks = [];
            this._open = true;
            this._atomsChanged = false;
            this._touched = [];
            this._placed = [];
            this._id = topology._txCount;
            // Solvers of charges the other forces read (ConstantPotential): forces with resolve(store, sim) and gold.
            this._solvers = sim.forces.filter(f => typeof f.resolve === 'function' && f.enabled !== false);
            this._electrodes = this._solvers.map(s => ({ charge: this._gold(s, new Float64Array(s.gold.length)), field: s.field?.field }));
            this._states = energy ? this._solvers.map(s => s.saveState?.() ?? null) : null;
            this._forces = { stale: sim._forcesStale, evaluations: sim._forceEvaluations, marks: sim._staleMarks };
            this._keys = { special: topology._specialKey, species: topology._speciesKey, pos: topology._posKey, snapshot: topology._snapshot, compiled: topology._compiled };
            this._before = energy ? this._energy(true) : null;
        }

        // Potential energy with the electrode charges solved for the current topology, and total energy (kinetic, potential
        // and the thermostat reservoirs) before that solve, so that the ledger also takes in a jump of the solve itself;
        // kcal/mol. A solve that leaves the charges as they were, as one right after a step does, leaves the potential too.
        _energy(solve) {
            const sim = this._top.sim, kinetic = sim.kineticEnergy() / FORCE_CONV;
            let potential = sim._potentialEnergy();
            const total = kinetic + potential + sim.ledger.reservoir(sim.thermostats);
            if (solve && this._solvers.length) {
                for (const s of this._solvers) s.resolve(sim.store, sim);
                sim._forcesStale = true;
                if (this._solvers.some((s, n) => !this._kept(s, n))) potential = sim._potentialEnergy();
            }
            return { potential, total };
        }

        // The electrode charges of solver s, into out.
        _gold(s, out) {
            const charge = this._top.sim.store.charge, gold = s.gold;
            for (let a = 0; a < gold.length; a++) out[a] = charge[gold[a]];
            return out;
        }

        // Whether solver n's electrode charges and field are those kept at begin.
        _kept(s, n) {
            const charge = this._top.sim.store.charge, gold = s.gold, kept = this._electrodes[n];
            for (let a = 0; a < gold.length; a++) if (charge[gold[a]] !== kept.charge[a]) return false;
            return !s.field || s.field.field === kept.field;
        }

        _where(command) {
            if (!this._open) throw new RangeError(`topology.${command}: the transaction is closed`);
            if (this._booked !== null && !WORK_COMMANDS.has(command)) {
                throw new RangeError(`topology.${command}: a transaction begun with { work: true } takes only setWeight, setBlend, clearBlend and force edits (RestraintForce.set); begin({ energy: true }) measures the others`);
            }
            return `topology.${command}`;
        }

        _atoms(where, atoms) {
            const count = this._top.sim.store.count;
            for (const a of atoms) if (!Number.isInteger(a) || a < 0 || a >= count) throw new RangeError(`${where}: atom index ${a} is out of range 0 to ${count - 1}`);
            if (new Set(atoms).size !== atoms.length) throw new RangeError(`${where}: atoms must be different, got ${atoms.join(', ')}`);
        }

        _type(where, kind, type) {
            const t = this._top._types[kind].index.get(type);
            if (t === undefined) throw new RangeError(`${where}: unknown ${kind} type '${type}'; defined: ${this._top._types[kind].names.join(', ') || 'none'}`);
            return t;
        }

        _add(command, kind, type, atoms, exists) {
            const where = this._where(command), top = this._top;
            this._atoms(where, atoms);
            top._refuseListed(where, kind);
            const typeIndex = this._type(where, kind, type);
            if (top.tables[kind].find(atoms) >= 0) throw new RangeError(`${where}: ${exists}`);
            const body = this._body(atoms[0]);
            if (body && atoms.every(a => body.set.owns(a) && top.sim.store.body[a] === body.b)) {
                throw new RangeError(`${where}: atoms ${atoms.join(', ')} are members of ${this._bodyName(body)}, which keeps them rigid`);
            }
            if (kind === 'bond') top._canWeight(where, false);
            const t = top._addTerm(kind, typeIndex, atoms);
            this._undo.push(() => top._removeTerm(kind, t));
            this._touch(atoms);
            this._changed();
        }

        // What a command changed is seen at once by every cache keyed on the versions, so energies inside the transaction
        // are those of the edited state. The integrated sets change only with a set's membership, which refresh follows.
        _changed(atoms = false) {
            const sim = this._top.sim;
            if (atoms) this._top._speciesChanged();
            sim.topologyVersion++;
            sim._forcesStale = true;
        }

        _remove(command, kind, atoms, missing) {
            const where = this._where(command), top = this._top, table = top.tables[kind], n = table.arity;
            this._atoms(where, atoms);
            top._refuseListed(where, kind);
            if (table.find(atoms) < 0) throw new RangeError(`${where}: ${missing}`);
            for (let t; (t = table.find(atoms)) >= 0;) {
                const type = table.type[t], weight = table.weight[t], stored = Array.from(table.atoms.subarray(t * n, t * n + n));
                top._removeTerm(kind, t);
                this._undo.push(() => top._insertTerm(kind, t, type, stored, weight));
            }
            this._touch(atoms);
            this._changed();
        }

        addBond(type, i, j)      { this._add('addBond', 'bond', type, [i, j], `atoms ${i} and ${j} are already bonded`); }
        removeBond(i, j)         { this._remove('removeBond', 'bond', [i, j], `atoms ${i} and ${j} are not bonded`); }
        addAngle(type, i, j, k)  { this._add('addAngle', 'angle', type, [i, j, k], `angle ${i}-${j}-${k} already exists`); }
        removeAngle(i, j, k)     { this._remove('removeAngle', 'angle', [i, j, k], `there is no angle ${i}-${j}-${k}`); }

        // The general form for any kind, atoms in the kind's order (a trigonal's centre first).
        addTerm(kind, atoms, type) {
            this._termAtoms('addTerm', kind, atoms);
            this._add('addTerm', kind, type, atoms, `${kind} ${atoms.join('-')} already exists`);
        }

        removeTerm(kind, atoms) {
            this._termAtoms('removeTerm', kind, atoms);
            this._remove('removeTerm', kind, atoms, `there is no ${kind} ${atoms.join('-')}`);
        }

        // The weight of a term (dimensionless, 0 to 1), by which its bonded force multiplies its energy and force.
        setWeight(kind, atoms, w) {
            const where = this._where('setWeight'), top = this._top, sim = top.sim;
            this._termAtoms('setWeight', kind, atoms);
            this._atoms(where, atoms);
            this._fraction(where, w);
            top._refuseListed(where, kind);
            const table = top.tables[kind], t = table.find(atoms);
            if (t < 0) throw new RangeError(`${where}: there is no ${kind} ${atoms.join('-')}`);
            const made = top._readers[kind], type = top._types[kind].names[table.type[t]];
            for (const f of sim.forces) {
                if (f !== made?.force && f._table !== table) continue;
                if (!f.weighted) throw new RangeError(`${where}: ${made?.force === f ? `${kind} style '${made.style}' made` : 'the simulation has'} a ${f.constructor.name} that does not weight its terms (force.weighted), so ${kind} weights cannot change`);
                if (f.skipTypes?.has(type)) throw new RangeError(`${where}: ${kind} type '${type}' is held by a constraint, so its terms have no energy to weight`);
            }
            const old = table.weight[t];
            table.weight[t] = w;
            this._undo.push(() => { table.weight[t] = old; });
            this._touch(atoms);
            this._softChanged();
        }

        // Atom i interacts in the pair forces as (1 - w) times its species plus w times species (bilinear with a blended
        // partner), for everything but Coulomb; its charge is its own.
        setBlend(i, species, w) {
            const where = this._where('setBlend'), top = this._top, store = top.sim.store;
            this._atoms(where, [i]);
            if (!top._species.has(species)) throw new RangeError(`${where}: unknown species '${species}'; defined: ${[...top._species.keys()].join(', ') || 'none'}`);
            if (store.species[i] === species) throw new RangeError(`${where}: atom ${i} is species '${species}' already`);
            this._fraction(where, w);
            const pair = top._pair, f = pair?.forces.find(force => typeof force.blendCorrection !== 'function');
            if (f) throw new RangeError(`${where}: pair style '${pair.style}' made a ${f.constructor.name} without blendCorrection, so it cannot blend species`);
            if (!top.sim.forces.some(force => typeof force.blendCorrection === 'function' && force.blendsSpecies !== false)) {
                throw new RangeError(`${where}: no pair force of the simulation blends species (none has blendCorrection), so a blend would change nothing`);
            }
            this._blend(i, { species, w });
        }

        clearBlend(i) {
            const where = this._where('clearBlend');
            this._atoms(where, [i]);
            if (!this._top._blends.has(i)) throw new RangeError(`${where}: atom ${i} has no blend`);
            this._blend(i, undefined);
        }

        _blend(i, blend) {
            const top = this._top, old = top._blends.get(i);
            top._setBlend(i, blend);
            this._undo.push(() => top._setBlend(i, old));
            this._touched.push(i);
            this._softChanged();
        }

        _fraction(where, w) {
            if (typeof w !== 'number' || !(w >= 0 && w <= 1)) throw new RangeError(`${where}: w must be a number from 0 to 1, got ${w}`);
        }

        // A weight or blend changes the energy but not the topology the caches are built for: no version, no key.
        _softChanged() {
            this._soft++;
            this._top.sim._forcesStale = true;
        }

        // Whether a command other than setWeight, setBlend and clearBlend (or a projection) is to be undone.
        get _structural() { return this._undo.length > this._soft; }

        _termAtoms(command, kind, atoms) {
            const where = this._where(command), tables = this._top.tables;
            if (!Object.hasOwn(tables, kind)) throw new RangeError(`${where}: kind must be 'bond', 'angle' or 'trigonal', got ${JSON.stringify(kind)}`);
            const n = tables[kind].arity;
            if (!Array.isArray(atoms) || atoms.length !== n) throw new RangeError(`${where}: a ${kind} needs an array of ${n} atom indices, got ${JSON.stringify(atoms)}`);
        }

        setSpecies(i, name, options = {}) {
            const where = this._where('setSpecies'), store = this._top.sim.store;
            if (!options || typeof options !== 'object') throw new RangeError(`${where}: options must be { keepCharge }`);
            rejectUnknown(where, options, ['keepCharge']);
            const { keepCharge = false } = options;
            this._atoms(where, [i]);
            const sp = this._top._species.get(name);
            if (!sp) throw new RangeError(`${where}: unknown species '${name}'; defined: ${[...this._top._species.keys()].join(', ') || 'none'}`);
            const body = this._body(i);
            if (body && sp.mass !== store.mass[i]) throw new RangeError(`${where}: atom ${i} is a member of ${this._bodyName(body)}, whose mass the new species would change; dissolve the body first`);
            const old = { species: store.species[i], mass: store.mass[i], charge: store.charge[i], radius: store.radius[i] };
            store.species[i] = name;
            store.mass[i] = sp.mass;
            store.radius[i] = speciesRadius(sp);
            if (!keepCharge) store.charge[i] = sp.q;
            this._atomsChanged = true;
            this._undo.push(() => { store.species[i] = old.species; store.mass[i] = old.mass; store.charge[i] = old.charge; store.radius[i] = old.radius; });
            this._touched.push(i);
            this._changed(true);
        }

        setCharge(i, q) {
            const where = this._where('setCharge'), sim = this._top.sim, store = sim.store;
            this._atoms(where, [i]);
            if (!Number.isFinite(q)) throw new RangeError(`${where}: charge must be a finite number`);
            const pair = this._top._pair;
            if (q !== 0 && pair && !pair.spec.coulomb) throw new RangeError(`${where}: pair style '${pair.style}' has no Coulomb, so atom ${i} cannot be charged`);
            const old = store.charge[i];
            store.charge[i] = sim.units.toInternal('charge', q);
            this._atomsChanged = true;
            this._undo.push(() => { store.charge[i] = old; });
            this._touched.push(i);
            this._changed(true);
        }

        // Moves atom i to (x, y) in the units style, folded by the boundary as a step folds a position (reflecting the
        // velocity where the boundary does). Along a periodic axis the image counters take the shortest displacement from
        // the old position, so a hop across the seam keeps the unwrapped trajectory continuous whether the target is given
        // folded or not. An energy transaction's constraint projection leaves the atom where it was put. Rigid members move
        // with their body.
        setPosition(i, x, y) {
            const where = this._where('setPosition'), top = this._top, sim = top.sim, store = sim.store;
            this._atoms(where, [i]);
            this._notMember(where, i);
            if (store.kinematic[i]) throw new RangeError(`${where}: atom ${i} is moved by a KinematicSite; set the site's target instead`);
            if (this._solvers.some(s => s.gold.includes(i))) throw new RangeError(`${where}: atom ${i} is an electrode atom of a ConstantPotential, whose charges are solved for its position`);
            if (!Number.isFinite(x) || !Number.isFinite(y)) throw new RangeError(`${where}: x and y must be finite numbers, got ${x}, ${y}`);
            const restore = this._keep([i]), x0 = store.x[i], y0 = store.y[i], ix = store.imageX[i], iy = store.imageY[i];
            store.x[i] = sim.units.toInternal('length', x);
            store.y[i] = sim.units.toInternal('length', y);
            const boundary = sim.boundary;
            if (boundary && !boundary.contains(store.x[i], store.y[i], sim)) boundary.applyPosition(store, i, sim);
            if (boundary?.periodicX || boundary?.periodicY) {
                const [dx, dy] = boundary.minImage(store.x[i] - x0, store.y[i] - y0, sim);
                if (boundary.periodicX) store.imageX[i] = ix + Math.round((x0 + dx - store.x[i]) / sim.width);
                if (boundary.periodicY) store.imageY[i] = iy + Math.round((y0 + dy - store.y[i]) / sim.height);
            }
            this._undo.push(restore);
            this._touched.push(i);
            this._placed.push(i);
            top._posKey = top._speciesKey = ++top._clock;
            sim._forcesStale = true;
        }

        // Sets atom i's velocity in the units style. The kinetic energy it changes is part of the energy commit's change.
        setVelocity(i, vx, vy) {
            const where = this._where('setVelocity'), store = this._top.sim.store;
            this._atoms(where, [i]);
            this._notMember(where, i);
            if (store.fixed[i]) throw new RangeError(`${where}: atom ${i} is fixed and does not move`);
            if (!Number.isFinite(vx) || !Number.isFinite(vy)) throw new RangeError(`${where}: vx and vy must be finite numbers, got ${vx}, ${vy}`);
            const units = this._top.sim.units, restore = this._keep([i]);
            store.vx[i] = units.toInternal('velocity', vx);
            store.vy[i] = units.toInternal('velocity', vy);
            this._undo.push(restore);
            this._touched.push(i);
        }

        // The atoms the commands so far edited, in index order (constraint projections are not commands).
        touched() { return [...new Set(this._touched)].sort((a, b) => a - b); }

        _touch(atoms) { for (const a of atoms) this._touched.push(a); }

        _notMember(where, i) {
            const store = this._top.sim.store, b = store.body[i];
            if (b < 0) return;
            const body = this._body(i);
            throw new RangeError(`${where}: atom ${i} is a member of ${body ? this._bodyName(body) : `rigid body ${b}`}, which moves it; move the body instead`);
        }

        // The rigid body atom i belongs to, as { set, b }, or null.
        _body(i) {
            const b = this._top.sim.store.body[i];
            if (b < 0) return null;
            const set = this._top.sim._userSets.find(s => s instanceof RigidBodySet && s.owns(i));
            return set ? { set, b } : null;
        }

        // Body b of a set, named by the set's name or its place among the simulation's rigid-body sets.
        _bodyName({ set, b }) {
            const sets = this._top.sim._userSets.filter(s => s instanceof RigidBodySet);
            return `rigid body ${b} of ${set.name ? `set '${set.name}'` : `rigid-body set ${sets.indexOf(set)}`}`;
        }

        // A body whose mass and inertia are the template's sums carries exactly its members' momentum, angular momentum and
        // kinetic energy, which dissolve and adopt rely on.
        _rigidSet(where, set) {
            if (!(set instanceof RigidBodySet) || !this._top.sim._userSets.includes(set)) throw new RangeError(`${where}: set must be a RigidBodySet added to the simulation (sim.addRigidBodies)`);
            let M = 0, I = 0;
            for (const m of set.template) { M += m.mass; I += m.mass * (m.dx * m.dx + m.dy * m.dy); }
            const differs = (a, b) => Math.abs(a - b) > 1e-12 * b;
            if (differs(set.bodyMass, M) || differs(set.bodyInertia, I)) throw new RangeError(`${where}: the set's body mass or inertia differs from its template's sums, so its bodies cannot pass their momentum and energy to free atoms exactly`);
        }

        _templateMass(where, set, i, p) {
            const m = this._top.sim.store.mass[i], want = set.template[p].mass;
            if (Math.abs(m - want) > 1e-12 * want) throw new RangeError(`${where}: atom ${i} has mass ${m}, template member ${p} has ${want}`);
        }

        _keep(atoms) {
            const store = this._top.sim.store, keys = ['x', 'y', 'vx', 'vy', 'imageX', 'imageY', 'fixed'];
            const old = keys.map(k => atoms.map(i => store[k][i]));
            return () => keys.forEach((k, n) => atoms.forEach((i, p) => { store[k][i] = old[n][p]; }));
        }

        // Body b's members become free atoms with the velocities they have in the body, v = V + omega x r, so the momentum,
        // angular momentum and kinetic energy stay the body's; they join the free atoms at the next refresh.
        dissolve(set, b) {
            const where = this._where('dissolve'), top = this._top, t = set?.template?.length;
            this._rigidSet(where, set);
            if (!Number.isInteger(b) || b < 0 || b >= set.count) throw new RangeError(`${where}: body ${b} is out of range 0 to ${set.count - 1}`);
            const members = Array.from(set.members.subarray(b * t, b * t + t)), rows = members.map(i => top._rigid[i]), rigid = !!rows[0];
            if (rows.some(r => r !== rows[0]) || (rigid && (rows[0].length !== t || !rows[0].every(a => members.includes(a))))) {
                throw new RangeError(`${where}: the topology's same-body pairs do not match the members of body ${b}`);
            }
            members.forEach((i, p) => this._templateMass(where, set, i, p));
            const restore = this._keep(members);
            set._place(b, top.sim);
            const removed = set.remove(b);
            if (rigid) top._setRigid(null, members);
            this._undo.push(() => {
                if (rigid) top._setRigid(members, members);
                set._restore(b, removed);
                restore();
            });
            this._touch(members);
            this._changed();
        }

        // Free atoms (in template order, matching its species) become a new body of set at pose { x, y, theta, vx, vy,
        // omega } (units style), or without a pose at the one fitted to their positions and velocities (RigidBodySet.fit).
        // The members snap onto the template about the pose.
        adopt(set, members, pose) {
            const where = this._where('adopt'), top = this._top, sim = top.sim, store = sim.store;
            this._rigidSet(where, set);
            const template = set.template;
            if (!Array.isArray(members) || members.length !== template.length) throw new RangeError(`${where}: members must list the template's ${template.length} atoms`);
            this._atoms(where, members);
            members.forEach((i, p) => {
                const owner = sim._userSets.find(s => s.owns(i));
                if (owner) throw new RangeError(`${where}: atom ${i} already belongs to ${owner instanceof RigidBodySet ? this._bodyName({ set: owner, b: store.body[i] }) : `a ${owner.constructor.name}`}`);
                const want = template[p].species;
                if (want !== undefined && store.species[i] !== want) throw new RangeError(`${where}: atom ${i} is species '${store.species[i]}', template member ${p} is '${want}'`);
                this._templateMass(where, set, i, p);
                if (store.fixed[i]) throw new RangeError(`${where}: atom ${i} is fixed; free it before adopting it`);
                if (top._rigid[i]) throw new RangeError(`${where}: atom ${i} still has the same-body pairs of a rigid body; remove bodies with topology.dissolve`);
            });
            for (const [kind, table] of Object.entries(top.tables)) for (const i of members) for (const term of table.termsOf(i)) {
                const atoms = Array.from(table.atoms.subarray(term * table.arity, (term + 1) * table.arity));
                if (atoms.every(a => members.includes(a))) throw new RangeError(`${where}: atoms ${atoms.join(kind === 'bond' ? ' and ' : '-')} are ${{ bond: 'bonded', angle: 'in an angle' }[kind] ?? `in a ${kind} term`}; remove the ${kind} before making them one rigid body`);
            }
            top._canWeight(where, true);
            const at = pose === undefined ? null : this._pose(where, pose), restore = this._keep(members);
            const b = set.add(store, at ?? set.fit(sim, members), members);
            set._snap(b, sim);
            top._setRigid(members, members);
            this._undo.push(() => {
                top._setRigid(null, members);
                set.remove(b);
                restore();
            });
            this._touch(members);
            this._changed();
        }

        _pose(where, pose) {
            if (!pose || typeof pose !== 'object') throw new RangeError(`${where}: pose must be { x, y, theta, vx, vy, omega }`);
            rejectUnknown(`${where} pose`, pose, Object.keys(POSE_UNITS));
            const units = this._top.sim.units, out = {};
            for (const [key, dim] of Object.entries(POSE_UNITS)) {
                const v = pose[key] ?? (key === 'x' || key === 'y' ? undefined : 0);
                if (!Number.isFinite(v)) throw new RangeError(`${where}: pose ${key} must be a finite number`);
                out[key] = dim ? units.toInternal(dim, v) : v;
            }
            return out;
        }

        // Without { energy: true } at begin, a new epoch. With it, as dU, and the change of the energy the integrator conserves
        // (the potential, plus the kinetic energy that mass changes, adopt, dissolve and the projection move, and the
        // Nose-Hoover reservoirs, which follow the degrees of freedom) goes to the ledger's topology term; if the constraints cannot be applied, the commit rolls back.
        commit(...args) {
            const where = this._where('commit');
            this._noArguments(where, args);
            if (this._booked !== null) {
                this._close();
                const sim = this._top.sim;
                sim.ledger.topology += this._booked;
                return { dU: sim.units.toUser('energy', this._booked) };
            }
            if (this._before) {
                try { this._project(); } catch (e) {
                    this.rollback();
                    throw new RangeError(`${where}: the constraints cannot be applied to the edited topology, so the transaction was rolled back: ${e.message}`);
                }
            }
            this._close();
            if (!this._before) {
                if (!this._structural) { if (this._hooks.length || this._soft) this._top.sim.ledger.bump(); return; }
                // The new epoch starts from the reservoirs at the new degrees of freedom.
                for (const t of this._top.sim.thermostats) t.followDof?.(this._top.sim);
                this._top._committed();
                return;
            }
            if (this._structural) this._top._committed({ epoch: false });
            const sim = this._top.sim;
            for (const t of sim.thermostats) t.followDof?.(sim);
            const after = this._after();
            sim.ledger.topology += after.total - this._before.total;
            return { dU: after.dU };
        }

        // The change of the potential energy since begin({ energy: true }), in the units style, with the transaction left
        // open: the electrode charges are solved for the edited topology (dU includes the constant-potential term), and
        // constraints the edit added act at once; rollback undoes the atoms their projection moved.
        dU() {
            const where = this._where('dU');
            if (!this._before) throw new RangeError(`${where}: needs a transaction begun with { energy: true }`);
            try { this._project(); } catch (e) {
                throw new RangeError(`${where}: the constraints cannot be applied to the edited topology; roll the transaction back: ${e.message}`);
            }
            return this._after().dU;
        }

        // On a transaction begun with { work: true }: adds dU (units style), the energy change at fixed positions the caller
        // measured for its edits, to what the commit puts in the ledger's topology term.
        book(dU) {
            const where = this._where('book');
            if (this._booked === null) throw new RangeError(`${where}: needs a transaction begun with { work: true }`);
            if (!Number.isFinite(dU)) throw new RangeError(`${where}: dU must be a finite number, got ${dU}`);
            this._booked += this._top.sim.units.toInternal('energy', dU);
        }

        _after() {
            const sim = this._top.sim;
            for (const s of this._solvers) s.resolve(sim.store, sim);
            if (this._solvers.length) sim._forcesStale = true;
            const after = this._energy(false);
            return { dU: sim.units.toUser('energy', after.potential - this._before.potential), total: after.total };
        }

        rollback(...args) {
            const where = this._where('rollback');
            this._noArguments(where, args);
            this._close(true);
            for (let k = this._undo.length - 1; k >= 0; k--) this._undo[k]();
            for (let k = this._hooks.length - 1; k >= 0; k--) this._hooks[k]();
            const top = this._top, sim = top.sim, invalidated = this._restoreElectrodes();
            // The forces of the state before begin() still hold unless they were evaluated since or something else (a force
            // added) marked them stale. Caches built while the transaction was open saw its edits. No new epoch: the state is
            // the one before begin().
            const f = this._forces;
            sim._forcesStale = f.stale || invalidated || sim._forceEvaluations !== f.evaluations || sim._staleMarks !== f.marks;
            if (!this._structural) return;
            top.version++;
            if (this._atomsChanged) top.speciesVersion++;
            const k = this._keys;
            top._specialKey = k.special; top._speciesKey = k.species; top._posKey = k.pos; top._snapshot = k.snapshot; top._compiled = k.compiled;
            sim.topologyVersion++;
        }

        // Runs fn when the transaction rolls back, after the commands made before it are undone; for state a force keeps
        // (RestraintForce.set). It is not a topology change: commit and rollback leave the topology versions alone.
        onRollback(fn) {
            this._where('onRollback');
            this._hooks.push(fn);
        }

        _noArguments(where, args) {
            if (args.length) throw new RangeError(`${where}: takes no arguments; ask for the energy change with begin({ energy: true }), then tx.dU() or tx.commit()`);
        }

        // The atoms setPosition put are held in the position pass as fixed atoms are (RattleConstraint gives them no share
        // of a correction), but where a constraint joins one to another set or fixed atom, which it could then not satisfy,
        // the set atoms take their mass-weighted share. The velocities are then projected from where they were, every atom
        // taking its mass-weighted share. An atom the projection moves out of the box is folded along the periodic axes
        // only, its velocity kept: a wall would reflect it as a step's drift does and flip its velocity, which the next
        // step's wall does anyway.
        _project() {
            const sim = this._top.sim, holonomic = sim._holonomic();
            if (!holonomic.length) return;
            const store = sim.store, keys = ['x', 'y', 'vx', 'vy', 'imageX', 'imageY'], kept = keys.map(k => store[k].slice(0, store.count));
            const put = () => keys.forEach((k, n) => store[k].set(kept[n]));
            const pinned = this._pins(holonomic), fixed = store.fixed;
            try {
                if (!pinned.length) jointly(holonomic, c => c.project(sim));
                else {
                    for (const i of pinned) fixed[i] = 1;
                    try { jointly(holonomic, c => c.project(sim)); } finally { for (const i of pinned) fixed[i] = 0; }
                    store.vx.set(kept[2]); store.vy.set(kept[3]);
                    jointly(holonomic, c => c.velocities(sim));
                }
            } catch (e) { put(); throw e; }
            if (keys.every((k, n) => kept[n].every((v, i) => store[k][i] === v))) return;
            const { x, y, vx, vy, count } = store, boundary = sim.boundary, px = !!boundary?.periodicX, py = !!boundary?.periodicY;
            if (px || py) for (let i = 0; i < count; i++) {
                if ((x[i] === kept[0][i] && y[i] === kept[1][i]) || boundary.contains(x[i], y[i], sim)) continue;
                const xi = x[i], yi = y[i], vxi = vx[i], vyi = vy[i];
                boundary.applyPosition(store, i, sim);
                vx[i] = vxi; vy[i] = vyi;
                if (!px) x[i] = xi;
                if (!py) y[i] = yi;
            }
            sim._forcesStale = true;
            this._undo.push(put);
        }

        // The free atoms setPosition put, less those a constraint's pairs join to another of them or to a fixed atom.
        _pins(holonomic) {
            if (!this._placed.length) return [];
            const fixed = this._top.sim.store.fixed, placed = new Set(this._placed.filter(i => !fixed[i])), shared = new Set();
            const held = a => placed.has(a) || fixed[a];
            for (const c of holonomic) if (Array.isArray(c.pairs)) for (const [i, j] of c.pairs) if (held(i) && held(j)) { shared.add(i); shared.add(j); }
            return [...placed].filter(i => !shared.has(i));
        }

        // Forces that keep state aside for the transaction (PairForce's Verlet list) hear how it ended.
        _close(rolledBack = false) {
            this._open = false;
            this._top._tx = null;
            for (const f of this._top.sim.forces) f._transactionClosed?.(this._id, rolledBack);
        }

        // A solver that ran while the transaction was open (begin({ energy: true }) solves them) gets back the state it had
        // at begin, or without saveState solves again at the next step from the restored charges.
        _restoreElectrodes() {
            const charge = this._top.sim.store.charge;
            let invalidated = false;
            this._solvers.forEach((s, n) => {
                const kept = this._electrodes[n], state = this._states?.[n];
                let changed = !!this._before;
                const gold = s.gold;
                for (let a = 0; a < gold.length; a++) if (charge[gold[a]] !== kept.charge[a]) { charge[gold[a]] = kept.charge[a]; changed = true; }
                if (s.field && s.field.field !== kept.field) { s.field.field = kept.field; changed = true; }
                if (state) s.restoreState(state);
                else if (changed) { s.invalidate(); invalidated = true; }
            });
            return invalidated;
        }
    }

    // Neighbour queries for choosing reaction candidates. Lengths are in the units style's length, angles in degrees.
    // within() and pairs() return views of buffers reused by the next call of either: copy what you keep.
    // Cells are never finer than the longer box side over this many, so neither axis has more cells than this and the head
    // array holds at most 1024^2 entries (4 MB) whatever the radius or the aspect ratio.
    const MAX_CELLS_PER_SIDE = 1024;

    class NeighborQuery {
        constructor(sim) {
            this._sim = sim;
            this._key = new Float64Array(6);
            this._built = false;
            this._len = 0;
            this._cell = 0;
            this._nx = 1;
            this._ny = 1;
            this._head = new Int32Array(1);
            this._next = new Int32Array(0);
            this._cx = new Int32Array(0);
            this._cy = new Int32Array(0);
            this._out = new Int32Array(64);
            this.builds = 0;
        }

        _periodic() {
            const bc = this._sim.boundary;
            return !!(bc?.periodicX || bc?.periodicY);
        }

        _delta(i, j) {
            const sim = this._sim, { x, y } = sim.store;
            let dx = x[j] - x[i], dy = y[j] - y[i];
            if (this._periodic()) { const mi = sim.boundary.minImage(dx, dy, sim); dx = mi[0]; dy = mi[1]; }
            this._dx = dx; this._dy = dy;
            return dx * dx + dy * dy;
        }

        _ensure(cell) {
            const sim = this._sim, store = sim.store, n = store.count, key = this._key;
            const t = sim.timeFs, e = sim._forceEvaluations, m = sim.staleMarks, p = sim.topology.positionKey, v = sim.topologyVersion;
            const same = key[0] === t && key[1] === e && key[2] === n && key[3] === m && key[4] === p && key[5] === v && this._built;
            if (same && cell <= this._cell) return;
            const bc = sim.boundary, W = sim.width, H = sim.height, px = !!bc?.periodicX, py = !!bc?.periodicY;
            const c = Math.max(cell, same ? this._cell : 0, Math.max(W, H) / MAX_CELLS_PER_SIDE);
            const nx = Math.max(1, Math.floor(W / c)), ny = Math.max(1, Math.floor(H / c));
            const NX = this._nx = px && nx < 3 ? 1 : nx, NY = this._ny = py && ny < 3 ? 1 : ny;
            if (this._head.length < NX * NY) this._head = new Int32Array(NX * NY);
            this._head.fill(-1, 0, NX * NY);
            if (this._next.length < n) { this._next = new Int32Array(n * 2); this._cx = new Int32Array(n * 2); this._cy = new Int32Array(n * 2); }
            if (this._out.length < n) this._out = new Int32Array(n * 2);
            const { x, y } = store;
            for (let k = 0; k < n; k++) {
                const cx = cellIndex(x[k], W, NX, px), cy = cellIndex(y[k], H, NY, py);
                this._cx[k] = cx; this._cy[k] = cy;
                this._next[k] = this._head[cy * NX + cx];
                this._head[cy * NX + cx] = k;
            }
            key[0] = t; key[1] = e; key[2] = n; key[3] = m; key[4] = p; key[5] = v;
            this._built = true;
            this._cell = c;
            this.builds++;
        }

        _grow(need) {
            if (need <= this._out.length) return;
            const o = new Int32Array(Math.max(need, this._out.length * 2));
            o.set(this._out);
            this._out = o;
        }

        // Appends to _out from this._len: j for each hit (pairMode false), or i, j (pairMode true). spB null matches any species.
        _scan(i, lo2, hi2, spB, skipBelow, pairMode) {
            const NX = this._nx, NY = this._ny, bc = this._sim.boundary, sp = this._sim.store.species;
            const cx0 = this._cx[i], cy0 = this._cy[i];
            const xl = NX === 1 ? 0 : -1, xh = NX === 1 ? 0 : 1, yl = NY === 1 ? 0 : -1, yh = NY === 1 ? 0 : 1;
            for (let dy = yl; dy <= yh; dy++) {
                let cy = cy0 + dy;
                if (cy < 0 || cy >= NY) { if (!bc?.periodicY) continue; cy = (cy + NY) % NY; }
                for (let dx = xl; dx <= xh; dx++) {
                    let cx = cx0 + dx;
                    if (cx < 0 || cx >= NX) { if (!bc?.periodicX) continue; cx = (cx + NX) % NX; }
                    for (let j = this._head[cy * NX + cx]; j >= 0; j = this._next[j]) {
                        if (j === i || j < skipBelow || (spB !== null && sp[j] !== spB)) continue;
                        const d2 = this._delta(i, j);
                        if (d2 < lo2 || d2 > hi2) continue;
                        this._grow(this._len + 2);
                        if (pairMode) this._out[this._len++] = i;
                        this._out[this._len++] = j;
                    }
                }
            }
        }

        // Atoms j != i within r of atom i (minimum image). Returns a view of a buffer reused by the next within() or pairs().
        within(i, r) {
            const sim = this._sim; sim.store.count;
            this._check('within', i);
            if (!(r >= 0)) throw new RangeError(`query.within: r must be a number >= 0, got ${r}`);
            const R = sim.units.toInternal('length', r);
            this._ensure(R);
            this._len = 0;
            this._scan(i, 0, R * R, null, 0, false);
            return this._out.subarray(0, this._len);
        }

        // Flat [i0, j0, i1, j1, ...] with species a at i and b at j, rmin <= distance <= rmax; i < j when a === b.
        // Returns a view of a buffer reused by the next within() or pairs(); for a !== b the pairs are not ordered by i < j.
        pairs(a, b, rmin, rmax) {
            const sim = this._sim, n = sim.store.count, sp = sim.store.species;
            if (!(rmin >= 0) || !(rmax >= rmin)) throw new RangeError(`query.pairs: need 0 <= rmin <= rmax, got ${rmin}, ${rmax}`);
            const lo = sim.units.toInternal('length', rmin), hi = sim.units.toInternal('length', rmax);
            this._ensure(hi);
            this._len = 0;
            for (let i = 0; i < n; i++) if (sp[i] === a) this._scan(i, lo * lo, hi * hi, b, a === b ? i + 1 : 0, true);
            return this._out.subarray(0, this._len);
        }

        distance(i, j) {
            this._check('distance', i, j);
            return this._sim.units.toUser('length', Math.sqrt(this._delta(i, j)));
        }

        // Angle at vertex j between the bonds to i and k, in degrees.
        angle(i, j, k) {
            this._check('angle', i, j, k);
            this._delta(j, i); const ax = this._dx, ay = this._dy;
            this._delta(j, k);
            const c = (ax * this._dx + ay * this._dy) / (Math.hypot(ax, ay) * Math.hypot(this._dx, this._dy));
            return Math.acos(Math.max(-1, Math.min(1, c))) * 180 / Math.PI;
        }

        _check(name, ...atoms) {
            const n = this._sim.store.count;
            for (const a of atoms) if (!Number.isInteger(a) || a < 0 || a >= n) throw new RangeError(`query.${name}: atom ${a} is not in 0..${n - 1}`);
        }
    }

    // What every force shares. A force adds to store.fx and store.fy in kcal/(mol Å) when the integrator calls apply, and
    // may report its energy in kcal/mol; enabled = false skips it.
    class Force {
        enabled = true;

        apply(store, sim) {}

        potentialEnergy(store, sim) { return 0; }

        // Throws if atom index cannot be removed; checked on every part before any is renumbered.
        assertRemovable(index) {}

        onRemove(index, last, store) {}
    }

    const finite$1 = (where, name, v) => {
        if (!Number.isFinite(v)) throw new RangeError(`${where}: ${name} must be a finite number, got ${v}`);
        return v;
    };

    // Restraints, E = w (k/2) (r - r0)^2 with the boundary's minimum image. A tether { atom, point: { x, y }, k, r0 = 0, w = 1 }
    // holds an atom near a point of the box (LAMMPS fix spring tether); a distance restraint { atoms: [i, j], k, r0, w = 1 }
    // holds two atoms at r0 (LAMMPS fix restrain bond). Internal units: k in kcal/(mol A^2), r0 and the point in A.
    // set(index, { point, k, r0, w }) edits an entry and puts the energy change at fixed positions in the ledger's topology
    // term, unless a topology transaction is open: its energy commit takes it in, and its rollback undoes the edit.
    class RestraintForce extends Force {
        constructor({ entries = [] } = {}) {
            super();
            if (!Array.isArray(entries)) throw new TypeError('RestraintForce: entries must be an array');
            this.sim = null;
            this.entries = entries.map((e, n) => RestraintForce._read(`RestraintForce entry ${n}`, e));
        }

        static _read(where, e) {
            if (!e || typeof e !== 'object') throw new TypeError(`${where}: must be { atom, point, k, r0, w } or { atoms: [i, j], k, r0, w }`);
            const { k, r0 = 0, w = 1 } = e;
            const base = { k: finite$1(where, 'k', k), r0: finite$1(where, 'r0', r0), w: finite$1(where, 'w', w) };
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
            return { ...base, i: index('atom', e.atom), j: -1, px: finite$1(where, 'point.x', e.point.x), py: finite$1(where, 'point.y', e.point.y) };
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
            for (const key of ['k', 'r0', 'w']) if (changes[key] !== undefined) next[key] = finite$1(where, key, changes[key]);
            if (next.k < 0) throw new RangeError(`${where}: k must be non-negative, got ${next.k}`);
            if (next.w < 0) throw new RangeError(`${where}: w must be non-negative, got ${next.w}`);
            if (next.r0 < 0 && e.j < 0) throw new RangeError(`${where}: r0 must be non-negative, got ${next.r0}`);
            if (changes.point !== undefined) {
                if (e.j >= 0) throw new RangeError(`${where}: a distance restraint has no point`);
                const p = changes.point;
                if (!p || typeof p !== 'object') throw new TypeError(`${where}: point must be { x, y }`);
                next.px = finite$1(where, 'point.x', p.x);
                next.py = finite$1(where, 'point.y', p.y);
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

    const ARITY = { bond: 2, angle: 3, trigonal: 4 };

    // What the bonded forces share: a term table and a flat array of coefficients (keys, in that order) per term type.
    // On a topology ({ topology, kind, skipTypes }) the force reads the topology's table and coefficient rows on every
    // call, converting a coefficient with fromTopology[key] where the topology stores it in other units, and leaves out
    // the terms whose type is in skipTypes; a style multiplies each term's energy and force by table.weight[t] and says
    // so with weighted = true (topology.setWeight). A style implements applyTerms(store, sim, from, to), which apply calls
    // for every term, and potentialEnergy(store, sim, from, to); with a range both take only the terms with index from to
    // to - 1, which termEnergy and termForces read, and a weighted style must honour it. The built-in styles say they
    // weight their terms only while their own term loops run, so a subclass that replaces one says so for itself. From an
    // explicit list it holds a private table with one type per term, whose atom indices cannot follow a swap-remove, so
    // removing a particle is refused.
    const LOOPS = ['applyTerms', 'potentialEnergy', '_each', '_sum'];

    // Whether force runs Style's own term loops, which weight each term and honour a term range.
    const runsLoopsOf = (force, Style) => LOOPS.every(k => force[k] === Style.prototype[k]);

    // An assignment to an accessor property becomes a plain value on the instance, as on a class without the accessor.
    const ownValue = (object, key, value) => Object.defineProperty(object, key, { value, writable: true, enumerable: true, configurable: true });

    class BondedForce extends Force {
        constructor({ kind, keys, list, atoms, fromTopology = {} }, { topology = null, kind: given = kind, skipTypes = null } = {}) {
            super();
            this._keys = keys;
            this._fromTopology = fromTopology;
            this._skip = null;
            if (topology) {
                if (list.length) throw new RangeError(`${this.constructor.name}: give a list of terms or a topology, not both`);
                if (given !== kind) throw new RangeError(`${this.constructor.name}: kind must be '${kind}', got ${JSON.stringify(given)}`);
                if (skipTypes !== null && !(skipTypes instanceof Set)) throw new RangeError(`${this.constructor.name}: skipTypes must be a Set of ${kind} type names`);
                this.topology = topology;
                this.skipTypes = skipTypes ?? new Set();
                this._table = topology.tables[kind];
                this._coefficients = new Float64Array(0);
                this._typesSeen = 0;
                return;
            }
            this.topology = null;
            this._table = new TermTable({ kind, arity: ARITY[kind] });
            list.forEach((term, n) => this._table.add(n, atoms.map(a => term[a])));
            this._coefficients = Float64Array.from(list.flatMap(term => keys.map(k => term[k])));
        }

        // Types are only ever appended to a topology, so the rows seen so far stay valid.
        _coeffs() {
            const top = this.topology;
            if (top && top.coefficients(this._table.kind).length !== this._typesSeen) this._readTopology();
            return this._coefficients;
        }

        _readTopology() {
            const top = this.topology, kind = this._table.kind, rows = top.coefficients(kind), names = top.typeNames(kind);
            const styleKeys = top.coefficientNames(kind), columns = this._keys.map(k => styleKeys.indexOf(k));
            if (columns.includes(-1)) throw new RangeError(`${this.constructor.name}: the topology's ${kind} style has coefficients ${styleKeys.join(', ')}, not ${this._keys.join(', ')}`);
            const n = this._keys.length, c = new Float64Array(rows.length * n), skip = new Uint8Array(rows.length);
            rows.forEach((row, t) => {
                this._keys.forEach((key, k) => { const v = row[columns[k]], to = this._fromTopology[key]; c[t * n + k] = to ? to(v) : v; });
                skip[t] = this.skipTypes.has(names[t]) ? 1 : 0;
            });
            this._coefficients = c;
            this._skip = this.skipTypes.size ? skip : null;
            this._typesSeen = rows.length;
        }

        apply(store, sim) { this.applyTerms(store, sim); }

        // Adds scale times the forces of term t at weight 1 to store.fx and fy: with the weight change as scale, the force
        // change of a setWeight at fixed positions.
        termForces(store, sim, t, scale) {
            const weight = this._table.weight, w = weight[t];
            weight[t] = scale;
            try { this.applyTerms(store, sim, t, t + 1); } finally { weight[t] = w; }
        }

        // The energy of term t at weight 1 (kcal/mol, 0 for a skipped type): the derivative of the energy in the term's
        // weight, so a weight change dw at fixed positions changes the energy by dw times it.
        termEnergy(store, sim, t) {
            const weight = this._table.weight, w = weight[t];
            weight[t] = 1;
            try { return this.potentialEnergy(store, sim, t, t + 1); } finally { weight[t] = w; }
        }

        assertRemovable() {
            if (this.topology) return;
            throw new RangeError(`${this.constructor.name}: cannot remove a particle from a simulation with bonded terms, which refer to atoms by index`);
        }
    }

    // Harmonic bonds, E = K (r - r0)^2 as LAMMPS bond_style harmonic (K holds the 1/2). bonds: [{ i, j, K, r0 }], or the
    // bonds of a topology ({ topology, skipTypes }).
    class HarmonicBondForce extends BondedForce {
        get weighted() { return runsLoopsOf(this, HarmonicBondForce); }
        set weighted(v) { ownValue(this, 'weighted', v); }

        constructor({ bonds = [], ...topology } = {}) {
            super({ kind: 'bond', keys: ['K', 'r0'], list: bonds, atoms: ['i', 'j'] }, topology);
        }

        _each(store, sim, visit, from = 0, to = this._table.count) {
            const { x, y } = store, bc = sim.boundary, c = this._coeffs(), skip = this._skip;
            const { atoms, type, weight } = this._table;
            for (let b = from; b < to; b++) {
                const t = type[b], w = weight[b];
                if ((skip && skip[t]) || w === 0) continue;
                const i = atoms[2 * b], j = atoms[2 * b + 1];
                const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
                visit(i, j, dx, dy, Math.sqrt(dx * dx + dy * dy), w * c[2 * t], c[2 * t + 1]);
            }
        }

        applyTerms(store, sim, from, to) {
            const { fx, fy } = store;
            this._each(store, sim, (i, j, dx, dy, r, K, r0) => {
                if (r === 0) return;
                const f = -2 * K * (r - r0) / r;
                fx[i] += f * dx; fy[i] += f * dy;
                fx[j] -= f * dx; fy[j] -= f * dy;
            }, from, to);
        }

        potentialEnergy(store, sim, from, to) {
            let e = 0;
            this._each(store, sim, (i, j, dx, dy, r, K, r0) => { e += K * (r - r0) * (r - r0); }, from, to);
            return e;
        }
    }

    // FENE bonds as LAMMPS bond_style fene: E = -K R0^2 / 2 ln(1 - (r/R0)^2) plus a WCA repulsion
    // 4 epsilon [(sigma/r)^12 - (sigma/r)^6] + epsilon for r < 2^(1/6) sigma. bonds: [{ i, j, K, R0, epsilon, sigma }], or
    // the bonds of a topology ({ topology, skipTypes }). As in LAMMPS, a bond stretched to where 1 - (r/R0)^2 < 0.1 is
    // held at 0.1, and one past -3 throws.
    class FENEBondForce extends BondedForce {
        get weighted() { return runsLoopsOf(this, FENEBondForce); }
        set weighted(v) { ownValue(this, 'weighted', v); }

        constructor({ bonds = [], ...topology } = {}) {
            super({ kind: 'bond', keys: ['K', 'R0', 'epsilon', 'sigma'], list: bonds, atoms: ['i', 'j'] }, topology);
        }

        _each(store, sim, visit, from = 0, to = this._table.count) {
            const { x, y } = store, bc = sim.boundary, c = this._coeffs(), skip = this._skip;
            const { atoms, type, weight } = this._table;
            for (let b = from; b < to; b++) {
                const t = type[b], w = weight[b];
                if ((skip && skip[t]) || w === 0) continue;
                const i = atoms[2 * b], j = atoms[2 * b + 1], K = c[4 * t], R0 = c[4 * t + 1], epsilon = c[4 * t + 2], sigma = c[4 * t + 3];
                const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
                const r2 = dx * dx + dy * dy;
                let arg = 1 - r2 / (R0 * R0);
                if (arg < 0.1) {
                    if (arg <= -3) throw new RangeError(`FENEBondForce: bond ${i}-${j} stretched to ${Math.sqrt(r2)}, far past R0 = ${R0}`);
                    arg = 0.1;
                }
                let fWCA = 0, eWCA = 0;
                if (r2 < 2 ** (1 / 3) * sigma * sigma) {
                    const sr6 = (sigma * sigma / r2) ** 3;
                    fWCA = 24 * epsilon * (2 * sr6 * sr6 - sr6) / r2;
                    eWCA = 4 * epsilon * (sr6 * sr6 - sr6) + epsilon;
                }
                visit(i, j, dx, dy, w * (-K / arg + fWCA), w * (-0.5 * K * R0 * R0 * Math.log(arg) + eWCA));
            }
        }

        applyTerms(store, sim, from, to) {
            const { fx, fy } = store;
            this._each(store, sim, (i, j, dx, dy, f) => {
                fx[i] += f * dx; fy[i] += f * dy;
                fx[j] -= f * dx; fy[j] -= f * dy;
            }, from, to);
        }

        potentialEnergy(store, sim, from, to) {
            let e = 0;
            this._each(store, sim, (i, j, dx, dy, f, u) => { e += u; }, from, to);
            return e;
        }
    }

    // Harmonic angles, E = K (theta - theta0)^2 as LAMMPS angle_style harmonic, j the vertex. angles: [{ i, j, k, K,
    // theta0 }] with theta0 in radians, or the angles of a topology ({ topology }), whose theta0 is in degrees.
    class HarmonicAngleForce extends BondedForce {
        get weighted() { return runsLoopsOf(this, HarmonicAngleForce); }
        set weighted(v) { ownValue(this, 'weighted', v); }

        constructor({ angles = [], ...topology } = {}) {
            super({ kind: 'angle', keys: ['K', 'theta0'], list: angles, atoms: ['i', 'j', 'k'], fromTopology: { theta0: deg => deg * Math.PI / 180 } }, topology);
        }

        _each(store, sim, visit, from = 0, to = this._table.count) {
            const { x, y } = store, bc = sim.boundary, c = this._coeffs(), skip = this._skip;
            const { atoms, type, weight } = this._table;
            for (let a = from; a < to; a++) {
                const t = type[a], w = weight[a];
                if ((skip && skip[t]) || w === 0) continue;
                const i = atoms[3 * a], j = atoms[3 * a + 1], k = atoms[3 * a + 2];
                const [x1, y1] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
                const [x2, y2] = bc.minImage(x[k] - x[j], y[k] - y[j], sim);
                const r1s = x1 * x1 + y1 * y1, r2s = x2 * x2 + y2 * y2, r1 = Math.sqrt(r1s), r2 = Math.sqrt(r2s);
                const cos = Math.max(-1, Math.min(1, (x1 * x2 + y1 * y2) / (r1 * r2)));
                const s = 1 / Math.max(Math.sqrt(1 - cos * cos), 0.001);
                const dtheta = Math.acos(cos) - c[2 * t + 1], tk = w * c[2 * t] * dtheta;
                const g = -2 * tk * s, a11 = g * cos / r1s, a12 = -g / (r1 * r2), a22 = g * cos / r2s;
                visit(i, j, k, a11 * x1 + a12 * x2, a11 * y1 + a12 * y2, a22 * x2 + a12 * x1, a22 * y2 + a12 * y1, tk * dtheta);
            }
        }

        applyTerms(store, sim, from, to) {
            const { fx, fy } = store;
            this._each(store, sim, (i, j, k, f1x, f1y, f3x, f3y) => {
                fx[i] += f1x; fy[i] += f1y;
                fx[j] -= f1x + f3x; fy[j] -= f1y + f3y;
                fx[k] += f3x; fy[k] += f3y;
            }, from, to);
        }

        potentialEnergy(store, sim, from, to) {
            let e = 0;
            this._each(store, sim, (i, j, k, f1x, f1y, f3x, f3y, u) => { e += u; }, from, to);
            return e;
        }
    }

    // Planar trigonal terms, E = K |u1 + u2 + u3|^2 with u the unit vectors from the centre i to its ligands, which is
    // 2K sum over ligand pairs of (cos theta + 1/2). Its only minimum is at 120 degree gaps, where it is (K/2) sum (gap -
    // 2 pi/3)^2 to second order, so K is in energy per rad^2; unlike three harmonic angles, it leaves no minimum with the
    // ligands on one side. trigonals: [{ i, j, k, l, K }], or the trigonals of a topology ({ topology }).
    class TrigonalForce extends BondedForce {
        get weighted() { return runsLoopsOf(this, TrigonalForce); }
        set weighted(v) { ownValue(this, 'weighted', v); }

        constructor({ trigonals = [], ...topology } = {}) {
            super({ kind: 'trigonal', keys: ['K'], list: trigonals, atoms: ['i', 'j', 'k', 'l'] }, topology);
            this._u = new Float64Array(9);
        }

        // The energy, adding the forces to fx and fy when given: -2K (I - u u^T) S / r on each ligand, S the sum of the u.
        _sum(store, sim, fx, fy, from = 0, to = this._table.count) {
            const { x, y } = store, bc = sim.boundary, c = this._coeffs(), skip = this._skip, u = this._u;
            const { atoms, type, weight } = this._table;
            let e = 0;
            for (let a = from; a < to; a++) {
                const t = type[a], w = weight[a];
                if ((skip && skip[t]) || w === 0) continue;
                const i = atoms[4 * a];
                let sx = 0, sy = 0;
                for (let m = 0; m < 3; m++) {
                    const l = atoms[4 * a + 1 + m], [dx, dy] = bc.minImage(x[l] - x[i], y[l] - y[i], sim), r = Math.sqrt(dx * dx + dy * dy);
                    const inv = r > 0 ? 1 / r : 0;
                    u[3 * m] = dx * inv; u[3 * m + 1] = dy * inv; u[3 * m + 2] = inv;
                    sx += dx * inv; sy += dy * inv;
                }
                const K = w * c[t];
                e += K * (sx * sx + sy * sy);
                if (!fx) continue;
                for (let m = 0; m < 3; m++) {
                    const ux = u[3 * m], uy = u[3 * m + 1], g = -2 * K * u[3 * m + 2], dot = ux * sx + uy * sy;
                    const gx = g * (sx - dot * ux), gy = g * (sy - dot * uy), l = atoms[4 * a + 1 + m];
                    fx[l] += gx; fy[l] += gy;
                    fx[i] -= gx; fy[i] -= gy;
                }
            }
            return e;
        }

        applyTerms(store, sim, from, to) { this._sum(store, sim, store.fx, store.fy, from, to); }

        potentialEnergy(store, sim, from, to) { return this._sum(store, sim, null, null, from, to); }
    }

    const SHAPES = { linear: s => s, smooth: s => s * s * (3 - 2 * s) };
    // The styles whose single-term energy and forces (termEnergy, termForces) are known to keep to the term asked for; the
    // work in any other bonded force is measured from its whole energy, and its forces evaluated again.
    const TERM_STYLES = [HarmonicBondForce, FENEBondForce, HarmonicAngleForce, TrigonalForce];
    const byTerm = f => TERM_STYLES.some(S => runsLoopsOf(f, S));
    const RESTRAINT_KEYS = ['point', 'k', 'r0', 'w'];

    const finite = (where, name, v) => {
        if (!Number.isFinite(v)) throw new RangeError(`${where}: ${name} must be a finite number, got ${v}`);
        return v;
    };
    const fraction = (where, name, v) => {
        if (typeof v !== 'number' || !(v >= 0 && v <= 1)) throw new RangeError(`${where}: ${name} must be a number from 0 to 1, got ${v}`);
        return v;
    };
    const atom = (where, name, v) => {
        if (!Number.isInteger(v) || v < 0) throw new RangeError(`${where}: ${name} must be an atom index, got ${v}`);
        return v;
    };
    const list = (where, v) => {
        if (!Array.isArray(v)) throw new TypeError(`${where}: must be an array`);
        return v;
    };
    const entry = (where, e, keys) => {
        if (!e || typeof e !== 'object') throw new TypeError(`${where}: must be { ${keys.join(', ')} }`);
        rejectUnknown(where, e, keys);
        return e;
    };

    // A schedule that ramps bonded term weights, charges, pair blends and restraint parameters over duration (time in the
    // units style), as LAMMPS fix adapt; sim.addSwitch(sw) starts it. At each step's end w = shape(t / duration) sets every
    // quantity to from + w (to - from) in one topology transaction, and the energy change at fixed positions goes to the
    // ledger's topology term, so conserved stays flat. Without charges the change is measured from the terms, blends and
    // restraints alone and booked ({ work: true }), and the forces are patched the same way; a charge moves Coulomb,
    // k-space and constant-potential energies, so a step that sets charges, and the completion when it changes a species,
    // is measured by an energy transaction. At the end an atom blended to 1 takes its blend species (keeping its charge),
    // a blend to 0 is cleared and one in between stays, the Switch removes itself and onDone(sim) runs. Restraint values
    // are in internal units, as RestraintForce.set takes them.
    class Switch {
        constructor(options = {}) {
            rejectUnknown('Switch', options, ['duration', 'shape', 'terms', 'charges', 'blends', 'restraints', 'onDone']);
            const { duration, shape = 'smooth', terms = [], charges = [], blends = [], restraints = [], onDone = null } = options;
            if (!Number.isFinite(duration) || duration <= 0) throw new RangeError(`Switch: duration must be a positive number, got ${duration}`);
            if (!Object.hasOwn(SHAPES, shape)) throw new RangeError(`Switch: shape must be 'linear' or 'smooth', got ${JSON.stringify(shape)}`);
            if (onDone !== null && typeof onDone !== 'function') throw new TypeError('Switch: onDone must be a function');
            this.duration = duration;
            this.shape = shape;
            this.onDone = onDone;
            this.terms = list('Switch terms', terms).map((e, n) => {
                const where = `Switch terms[${n}]`;
                entry(where, e, ['kind', 'atoms', 'from', 'to']);
                if (!Array.isArray(e.atoms)) throw new TypeError(`${where}: atoms must be an array of atom indices`);
                return { kind: e.kind, atoms: e.atoms.map((a, k) => atom(where, `atoms[${k}]`, a)), from: fraction(where, 'from', e.from), to: fraction(where, 'to', e.to) };
            });
            this.charges = list('Switch charges', charges).map((e, n) => {
                const where = `Switch charges[${n}]`;
                entry(where, e, ['atom', 'from', 'to']);
                return { atom: atom(where, 'atom', e.atom), from: finite(where, 'from', e.from), to: finite(where, 'to', e.to) };
            });
            this.blends = list('Switch blends', blends).map((e, n) => {
                const where = `Switch blends[${n}]`;
                entry(where, e, ['atom', 'species', 'from', 'to']);
                if (typeof e.species !== 'string') throw new TypeError(`${where}: species must be a species name`);
                return { atom: atom(where, 'atom', e.atom), species: e.species, from: fraction(where, 'from', e.from), to: fraction(where, 'to', e.to) };
            });
            this.restraints = list('Switch restraints', restraints).map((e, n) => Switch._restraint(`Switch restraints[${n}]`, e));
            this._unique();
            this.progress = 0;
            this.done = false;
            this.work = 0;
            this._sim = null;
            this._stopped = false;
            this._elapsed = 0;
            this._duration = 0;
            this._atoms = new Set();
            this._termForces = null;
            this._wholeForces = [];
            this._restraintForces = [];
            this._fx = null;
            this._fy = null;
            this._hook = sim => this._step(sim);
        }

        static _restraint(where, e) {
            entry(where, e, ['force', 'index', 'from', 'to']);
            if (!(e.force instanceof RestraintForce)) throw new TypeError(`${where}: force must be a RestraintForce`);
            if (!Number.isInteger(e.index) || e.index < 0) throw new RangeError(`${where}: index must be an entry index, got ${e.index}`);
            const values = (side, v) => {
                entry(`${where} ${side}`, v, RESTRAINT_KEYS);
                const out = {};
                for (const key of ['k', 'r0', 'w']) if (v[key] !== undefined) out[key] = finite(`${where} ${side}`, key, v[key]);
                if (v.point !== undefined) {
                    if (!v.point || typeof v.point !== 'object') throw new TypeError(`${where} ${side}: point must be { x, y }`);
                    out.point = { x: finite(`${where} ${side}`, 'point.x', v.point.x), y: finite(`${where} ${side}`, 'point.y', v.point.y) };
                }
                return out;
            };
            const from = values('from', e.from), to = values('to', e.to), keys = Object.keys(from).sort();
            if (keys.join() !== Object.keys(to).sort().join()) throw new RangeError(`${where}: from and to must set the same values, got ${keys.join(', ') || 'none'} and ${Object.keys(to).sort().join(', ') || 'none'}`);
            return { force: e.force, index: e.index, from, to };
        }

        // A term's atoms as TermTable.find names it: an angle by its vertex and its ends either way, a trigonal by its centre
        // and its ligands in any order, others in order or reversed.
        static _termKey({ kind, atoms: a }) {
            const sorted = l => [...l].sort((x, y) => x - y);
            if (kind === 'angle' && a.length === 3) return [a[1], ...sorted([a[0], a[2]])];
            if (kind === 'trigonal' && a.length) return [a[0], ...sorted(a.slice(1))];
            const r = [...a].reverse();
            return r.join() < a.join() ? r : a;
        }

        // Two entries setting one quantity would fight over it.
        _unique() {
            const seen = new Set(), once = (key, what) => {
                if (seen.has(key)) throw new RangeError(`Switch: ${what} is set by two entries`);
                seen.add(key);
            };
            this.terms.forEach(e => once(`${e.kind} ${Switch._termKey(e)}`, `${e.kind} ${e.atoms.join('-')}`));
            this.charges.forEach(e => once(`q ${e.atom}`, `the charge of atom ${e.atom}`));
            this.blends.forEach(e => once(`blend ${e.atom}`, `the blend of atom ${e.atom}`));
            const forces = [];
            this.restraints.forEach(e => {
                if (!forces.includes(e.force)) forces.push(e.force);
                once(`restraint ${forces.indexOf(e.force)} ${e.index}`, `restraint entry ${e.index}`);
            });
        }

        // Whether the Switch, while it runs, holds atom i (an atom of one of its entries); a reaction leaves such atoms alone.
        holds(i) { return this._atoms.has(i); }

        // The atoms it holds, in index order.
        get atoms() { return [...this._atoms].sort((a, b) => a - b); }

        // sim.addSwitch: validates against the simulation, then sets the start values (w = 0) with their work booked.
        _start(sim) {
            if (this._sim || this.done || this._stopped) throw new RangeError('addSwitch: the Switch has been added to a simulation already');
            const top = sim.topology, held = new Set();
            for (const e of this.terms) e.atoms.forEach(a => held.add(a));
            for (const e of [...this.charges, ...this.blends]) held.add(e.atom);
            for (const e of this.restraints) {
                if (!sim.forces.includes(e.force)) throw new RangeError('addSwitch: a restraint entry\'s RestraintForce is not added to the simulation');
                const r = e.force.entries[e.index];
                if (!r) throw new RangeError(`addSwitch: the RestraintForce has no entry ${e.index}; it has ${e.force.entries.length}`);
                held.add(r.i);
                if (r.j >= 0) held.add(r.j);
            }
            for (const i of [...held].sort((a, b) => a - b)) if (sim.switches.some(s => s.holds(i))) throw new RangeError(`addSwitch: atom ${i} is held by another active Switch`);
            for (const e of this.blends) if (top._blends.has(e.atom)) throw new RangeError(`addSwitch: atom ${e.atom} has a blend another owner set; clear it first`);
            this._termForces = this._readers(sim);
            this._wholeForces = [...new Set([...this._termForces.values()].flat())].filter(f => !byTerm(f));
            this._restraintForces = [...new Set(this.restraints.map(e => e.force))];
            this._duration = sim.units.toInternal('time', this.duration);
            this._sim = sim;
            this._atoms = held;
            try { this._apply(sim, 0); } catch (e) { this._sim = null; this._atoms = new Set(); throw e; }
        }

        // The forces that read each term kind's table, whose energy gives the work of a step without charges.
        _readers(sim) {
            const out = new Map(), top = sim.topology;
            for (const e of this.terms) {
                if (!Object.hasOwn(top.tables, e.kind) || out.has(e.kind)) continue;
                const table = top.tables[e.kind], forces = sim.forces.filter(f => f._table === table);
                out.set(e.kind, forces);
                const f = this.charges.length ? null : forces.find(force => !byTerm(force) && typeof force.potentialEnergy !== 'function');
                if (f) throw new RangeError(`addSwitch: the ${e.kind} force ${f.constructor.name} has no potentialEnergy, so the Switch cannot measure its work`);
            }
            return out;
        }

        // sim.removeSwitch; a Switch removed by an earlier hook of the same step is still in that step's hook list.
        _stop() {
            this._stopped = true;
            this._atoms = new Set();
        }

        _step(sim) {
            if (sim._relaxing || this._stopped) return;
            if (sim.topology.inTransaction) throw new RangeError('Switch: a topology transaction is open during a step; commit or roll it back before stepping');
            const elapsed = this._elapsed + sim.dt;
            // Within rounding of the duration, so that a duration a whole number of steps long takes that many.
            this._apply(sim, elapsed >= this._duration * (1 - 1e-12) ? 1 : elapsed / this._duration, true);
            this._elapsed = elapsed;
            if (this.done) {
                sim._endSwitch(this);
                this.onDone?.(sim);
            }
        }

        // Sets every quantity to its value at progress s, and at s = 1 completes, in one transaction. With patch, in a step
        // without charges or species changes whose forces are current, the forces are brought to the new values locally
        // instead of evaluated again: the forces of what the Switch sets, after minus before, which is exact. A postForce hook
        // could set or cap forces in ways a patch would undo, so with one the forces are evaluated again instead.
        _apply(sim, s, patch = false) {
            const top = sim.topology, store = sim.store, w = SHAPES[this.shape](s), end = s >= 1;
            const mix = (a, b) => (end ? b : a + w * (b - a)), at = e => mix(e.from, e.to);
            const measured = this.charges.length > 0 || (end && this.blends.some(e => e.to === 1));
            const whole = measured ? [] : this._wholeForces.filter(f => f.enabled !== false);
            const patched = patch && !measured && !whole.length && !sim._forcesStale && !sim.hooks.postForce.length ? this._before(sim) : null;
            const tx = top.begin(measured ? { energy: true } : { work: true });
            try {
                let dU = measured ? 0 : -this._local(sim);
                for (const f of whole) dU -= f.potentialEnergy(store, sim);
                for (const e of this.terms) {
                    const value = at(e), forces = measured ? null : this._termForces.get(e.kind);
                    const t = forces ? top.tables[e.kind].find(e.atoms) : -1, old = t >= 0 ? top.tables[e.kind].weight[t] : 0;
                    tx.setWeight(e.kind, e.atoms, value);
                    if (t >= 0) for (const f of forces) if (f.enabled !== false && !whole.includes(f)) {
                        dU += (value - old) * f.termEnergy(store, sim, t);
                        if (patched && value !== old) patched.terms.push(f, t, value - old);
                    }
                }
                for (const e of this.charges) tx.setCharge(e.atom, at(e));
                for (const e of this.blends) tx.setBlend(e.atom, e.species, at(e));
                for (const e of this.restraints) {
                    const { from, to } = e, values = {};
                    for (const key of Object.keys(from)) {
                        values[key] = key === 'point' ? { x: mix(from.point.x, to.point.x), y: mix(from.point.y, to.point.y) } : mix(from[key], to[key]);
                    }
                    e.force.set(e.index, values);
                }
                if (end) for (const e of this.blends) {
                    if (e.to === 0 || e.to === 1) tx.clearBlend(e.atom);
                    if (e.to === 1) tx.setSpecies(e.atom, e.species, { keepCharge: true });
                }
                for (const f of whole) dU += f.potentialEnergy(store, sim);
                if (!measured) tx.book(sim.units.toUser('energy', dU + this._local(sim)));
                this.work += tx.commit().dU;
            } catch (e) {
                if (top.inTransaction) tx.rollback();
                throw e;
            }
            this.progress = s;
            if (end) this.done = true;
            if (patched) this._patch(sim, patched);
        }

        // The forces of the blends and restraints before the edit, into scratch arrays, and the term weight changes to come.
        _before(sim) {
            const store = sim.store, n = store.count;
            if (!this._fx || this._fx.length < n) { this._fx = new Float64Array(n); this._fy = new Float64Array(n); }
            const fx = this._fx.fill(0, 0, n), fy = this._fy.fill(0, 0, n);
            this._localForces(sim, { x: store.x, y: store.y, fx, fy });
            return { terms: [] };
        }

        _patch(sim, { terms }) {
            const store = sim.store, { fx, fy, count } = store, bx = this._fx, by = this._fy;
            try {
                for (let i = 0; i < count; i++) { fx[i] -= bx[i]; fy[i] -= by[i]; }
                this._localForces(sim, store);
                for (let k = 0; k < terms.length; k += 3) terms[k].termForces(store, sim, terms[k + 1], terms[k + 2]);
                for (const set of sim.sets) set.gatherForces(sim);
                sim._forcesStale = false;
            } catch (e) {
                sim._forcesStale = true;
                throw e;
            }
        }

        // Adds the forces of what depends on the blend weights and the restraint parameters alone to out.fx and out.fy.
        _localForces(sim, out) {
            const store = sim.store;
            if (this.blends.length) for (const f of sim.forces) if (f.enabled !== false && typeof f.blendCorrection === 'function') f.blendCorrection(store, sim, out.fx, out.fy);
            for (const f of this._restraintForces) if (f.enabled !== false) f.apply(out, sim);
        }

        // The energy (kcal/mol) of what depends on the blend weights and the restraint parameters alone: the pair forces'
        // blend corrections and the restraints' energies.
        _local(sim) {
            const store = sim.store;
            let u = 0;
            if (this.blends.length) for (const f of sim.forces) if (f.enabled !== false && typeof f.blendCorrection === 'function') u += f.blendCorrection(store, sim);
            for (const f of this._restraintForces) if (f.enabled !== false) u += f.potentialEnergy(store, sim);
            return u;
        }

        onResize(sx, sy) {
            for (const { from, to } of this.restraints) for (const v of [from, to]) if (v.point) v.point = { x: v.point.x * sx, y: v.point.y * sy };
        }

        assertRemovable(index) {
            if (this._atoms.has(index)) throw new RangeError(`Switch: cannot remove atom ${index}, which a running Switch holds`);
        }

        // After the store moved atom `last` into slot `index`.
        onRemove(index, last) {
            if (!this._atoms.has(last)) return;
            this._atoms.delete(last);
            this._atoms.add(index);
            for (const e of this.terms) e.atoms = e.atoms.map(a => (a === last ? index : a));
            for (const e of [...this.charges, ...this.blends]) if (e.atom === last) e.atom = index;
        }
    }

    // What every thermostat shares. It acts every `every` steps, with an effective time step of every * dt, on the
    // channels of its group (all channels when group is null), and tallies the heat it exchanges with the bath in
    // kcal/mol: the kinetic energy of its channels after apply, and after any constraint projection that follows, less
    // the kinetic energy before; enabled = false skips it. Subclasses implement apply(channels, dt, sim); reservoir() is the energy a deterministic
    // thermostat stores (Nose-Hoover chains), which joins the conserved quantity instead of the heat.
    class Thermostat {
        constructor({ temperature = 300, group = null, every = 1, rng = null } = {}) {
            if (!Number.isFinite(temperature) || temperature < 0) throw new RangeError(`${this.constructor.name}: temperature must be finite and non-negative`);
            if (!Number.isInteger(every) || every <= 0) throw new RangeError(`${this.constructor.name}: every must be a positive integer`);
            this.temperature = temperature;
            this.group = group;
            this.every = every;
            this.rng = rng;
            this.enabled = true;
            this.heat = 0;
            this.tallies = true;
            this.conservesMomentum = false;
            this._count = 0;
            this._cache = null;
        }

        apply(channels, dt, sim) { throw new Error(`${this.constructor.name} must implement apply`); }

        reservoir() { return 0; }

        // Called when a topology edit changes the degrees of freedom; a thermostat whose reservoir depends on them
        // updates it here, so that the energy commit takes in the jump.
        followDof(sim) {}

        // The degrees of freedom of one of its channels, less those the constraints remove from the atoms and, for a
        // thermostat on the whole system, the momentum degrees of freedom, as Simulation.temperature() counts them.
        dof(channel, sim) {
            const group = typeof this.group === 'string' ? sim.groups.get(this.group) : this.group;
            let dof = channel.dof;
            if (channel.name === 'atoms') dof -= sim.constraintDof(group);
            if (this.group === null && channel === sim.momentumChannel()) dof -= sim.momentumDof();
            return dof;
        }

        // The channels this thermostat acts on, rebuilt when the simulation rebuilds its integrated sets or adds a group.
        channels(sim) {
            if (this._cache?.version === sim._setsVersion) return this._cache.channels;
            const group = typeof this.group === 'string' ? sim.groups.get(this.group) : this.group;
            if (this.group !== null && !group) throw new RangeError(`${this.constructor.name}: unknown group '${this.group}'`);
            const all = sim.sets.flatMap(s => s.channels());
            const channels = group ? all.map(c => c.subset(i => group.has(i))).filter(c => c.count) : all;
            this._cache = { version: sim._setsVersion, channels };
            return channels;
        }

        run(sim) {
            if (this.enabled === false) return;
            if (++this._count % this.every !== 0) return;
            this.rng ??= sim.rng;
            const channels = this.channels(sim);
            const k0 = this.tallies ? kineticOf(channels) : 0;
            this.apply(channels, sim.dt * this.every, sim);
            sim.projectVelocities?.();
            if (this.tallies) this.heat += (kineticOf(channels) - k0) / FORCE_CONV;
        }
    }

    function kineticOf(channels) {
        let k = 0;
        for (const c of channels) k += c.kinetic();
        return k;
    }

    // Caps the speed of the group's atoms at maxDisplacement / dt, as LAMMPS fix nve/limit xmax. The integrator caps once a
    // step, between the drifts after the thermostats, where only the kinetic energy changes, so the heat it tallies (the
    // kinetic energy removed, kcal/mol) is exact, as a thermostat's; a cap after a kick would book a heat off by a first-
    // order term. The displacement per step is therefore about maxDisplacement: the kicks around the cap add about
    // dt^2 |F| / m. An atom held by holonomic constraints is slowed with every atom they join it to, by one factor, which
    // keeps their velocities on the constraints. The group is a Group, a name of
    // sim.groups or atom indices, copied at sim.addVelocityLimit; rigid members, fixed and kinematic atoms are left alone.
    class VelocityLimit {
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

    // The scheme that advances a simulation by one dt. Subclasses implement step(sim); the simulation holds the parts
    // (sets, forces, thermostats, constraints, hooks) and the integrator decides when each runs.
    class Integrator {
        step(sim) { throw new Error(`${this.constructor.name} must implement step`); }
    }

    // BAOAB (Leimkuhler and Matthews), with constraints as in their constrained scheme (Proc. R. Soc. A 472, 20160138,
    // 2016): half kick, half drift, thermostats, half drift, forces, half kick, with holonomic constraints projecting the
    // positions after each drift and the velocities after each kick and thermostat. Positions are then wrapped through the
    // boundary; non-holonomic constraints (recentring) act after that, then rigid sets write their members' positions and
    // kinematic sites move, before the forces. Rigid sets write their members' velocities after the last kick. Velocity
    // limits cap between the drifts, after the thermostats, where only the kinetic energy changes, so their heat is exact.
    class BAOABIntegrator extends Integrator {
        constructor() {
            super();
            this._ref = { x: null, y: null };
        }

        step(sim) {
            sim.refresh();
            if (sim._forcesStale) sim.computeForces();
            const h = 0.5 * sim.dt, holonomic = sim._holonomic(), limits = sim.velocityLimits.length ? sim.velocityLimits : null;
            if (limits && holonomic.length) for (let k = 0; k < limits.length; k++) limits[k]._check(sim, holonomic, 'VelocityLimit');
            this.kick(sim, h, holonomic);
            this.drift(sim, h, holonomic);
            this.thermostats(sim);
            if (limits) for (let k = 0; k < limits.length; k++) limits[k].cap(sim);
            this.drift(sim, h, holonomic);
            let sets = sim.sets;
            for (let k = 0; k < sets.length; k++) sets[k].wrap(sim);
            if (sim.boundary.filterParticles) {
                sim.boundary.filterParticles(sim.store, sim);
                sim.refresh();
                sets = sim.sets;
            }
            const { constraints, forces } = sim;
            for (let k = 0; k < constraints.length; k++) if (!constraints[k].holonomic) constraints[k].adjust(sim);
            for (let k = 0; k < sets.length; k++) sets[k].afterDrift(sim);
            for (let k = 0; k < forces.length; k++) { const f = forces[k]; if (f.enabled !== false && f.move) f.move(sim); }
            sim.computeForces();
            this.kick(sim, h, holonomic);
            for (let k = 0; k < sets.length; k++) sets[k].guard(sim);
            for (let k = 0; k < sets.length; k++) sets[k].afterKick(sim);
            if (sim.zeroCOMVelocity) sim.removeDrift();
            const end = sim.hooks.endOfStep;
            for (let k = 0; k < end.length; k++) end[k](sim);
            sim.timeFs += sim.dt;
        }

        kick(sim, h, holonomic) {
            const sets = sim.sets;
            for (let k = 0; k < sets.length; k++) sets[k].kick(h, sim);
            if (holonomic.length) jointly(holonomic, c => c.velocities(sim));
        }

        drift(sim, h, holonomic) {
            let ref = null;
            if (holonomic.length) {
                const { x, y, count } = sim.store;
                if (!this._ref.x || this._ref.x.length < count) this._ref = { x: new Float64Array(x.length), y: new Float64Array(y.length) };
                this._ref.x.set(x.subarray(0, count));
                this._ref.y.set(y.subarray(0, count));
                ref = this._ref;
            }
            const sets = sim.sets;
            for (let k = 0; k < sets.length; k++) sets[k].drift(h, sim);
            if (holonomic.length) jointly(holonomic, c => c.positions(sim, ref, h));
        }

        thermostats(sim) {
            const { thermostats, forces } = sim;
            for (let k = 0; k < thermostats.length; k++) thermostats[k].run(sim);
            // Forces that act on velocities rather than add forces (FlockForce) run in the same slot
            for (let k = 0; k < forces.length; k++) { const f = forces[k]; if (f.enabled !== false && f.isLangevin) f.apply(sim.store, sim); }
        }
    }

    // Velocity Verlet: BAOAB without the thermostat slot, so microcanonical (NVE) dynamics have an honest name.
    class VelocityVerletIntegrator extends BAOABIntegrator {
        thermostats() {}
    }

    const CHOICES = ['one', 'all'];
    const EVENTS = ['react', 'reject'];
    const positive$1 = (where, v) => {
        if (!Number.isFinite(v) || v <= 0) throw new RangeError(`${where} must be a positive number, got ${v}`);
        return v;
    };
    const fn = (where, v) => {
        if (typeof v !== 'function') throw new TypeError(`${where} must be a function`);
        return v;
    };

    // Instant topology edits accepted by probability or Metropolis, as LAMMPS fix bond/react without templates; added
    // with sim.addReaction, it runs from the end-of-step hooks every `every` steps (none while sim.relax runs). A round
    // takes candidates(sim, sim.query), keeps those accept(candidate, sim) passes, and tries one at random ('one') or each
    // in order ('all'). apply(tx, candidate, sim) first runs in a plain transaction that is rolled back, to read the atoms
    // it edits: a candidate that touches an atom a running Switch or stabilization holds, or under 'all' an atom an earlier
    // accepted candidate of the round edited, is not counted (under 'one' another is picked). An eligible candidate passes
    // the probability p, then under Metropolis min(1, exp(-(dU - offset) / kT)) (units style) in an energy transaction of
    // its own, where apply runs again; without Metropolis the accepted candidates are applied again in one energy
    // transaction, committed once, so a round with no acceptance evaluates no potential. apply must therefore make the
    // same edits for a given state. The energy goes to ledger.topology; stats, stabilizations and events follow the
    // round's commits. The atoms an accepted edit touched get a VelocityLimit of maxDisplacement
    // (length) and stabilize.thermostat(group, sim), if given, for stabilize.steps steps. The reaction's own rng (or seed)
    // draws the choices and acceptances, never the simulation's.
    class Reaction {
        constructor(options = {}) {
            rejectUnknown('Reaction', options, ['every', 'candidates', 'accept', 'apply', 'choose', 'probability', 'metropolis', 'stabilize', 'rng']);
            const { every = 1, candidates, accept = null, apply, choose = 'one', probability = 1, metropolis = null, stabilize = null, rng = createRng() } = options;
            if (!Number.isInteger(every) || every <= 0) throw new RangeError(`Reaction: every must be a positive integer, got ${every}`);
            if (!CHOICES.includes(choose)) throw new RangeError(`Reaction: choose must be 'one' or 'all', got ${JSON.stringify(choose)}`);
            if (typeof probability !== 'number' || !(probability >= 0 && probability <= 1)) throw new RangeError(`Reaction: probability must be a number from 0 to 1, got ${probability}`);
            this.every = every;
            this.candidates = fn('Reaction: candidates', candidates);
            this.accept = accept === null ? null : fn('Reaction: accept', accept);
            this.apply = fn('Reaction: apply', apply);
            this.choose = choose;
            this.probability = probability;
            this.metropolis = metropolis === null ? null : Reaction._metropolis(metropolis);
            this.stabilize = stabilize === null ? null : Reaction._stabilize(stabilize);
            if (Number.isInteger(rng)) this.rng = createRng(rng);
            else if (rng && typeof rng.random === 'function') this.rng = rng;
            else throw new TypeError('Reaction: rng must be a generator with random() (createRng) or an integer seed');
            this.stats = { attempts: 0, accepted: 0, rejected: 0, dU: null };
            this._listeners = { react: [], reject: [] };
            this._stabilized = [];
            this._sim = null;
            this._steps = 0;
            this._kT = 0;
            this._xmax = 0;
            this._hook = sim => this._step(sim);
        }

        static _metropolis(m) {
            if (!m || typeof m !== 'object') throw new TypeError('Reaction: metropolis must be { temperature, offset }');
            rejectUnknown('Reaction metropolis', m, ['temperature', 'offset']);
            const { temperature, offset = 0 } = m;
            if (!Number.isFinite(offset)) throw new RangeError(`Reaction metropolis: offset must be a finite number, got ${offset}`);
            return { temperature: positive$1('Reaction metropolis: temperature', temperature), offset };
        }

        static _stabilize(s) {
            if (!s || typeof s !== 'object') throw new TypeError('Reaction: stabilize must be { steps, maxDisplacement, thermostat }');
            rejectUnknown('Reaction stabilize', s, ['steps', 'maxDisplacement', 'thermostat']);
            const { steps, maxDisplacement, thermostat = null } = s;
            if (!Number.isInteger(steps) || steps <= 0) throw new RangeError(`Reaction stabilize: steps must be a positive integer, got ${steps}`);
            return { steps, maxDisplacement: positive$1('Reaction stabilize: maxDisplacement', maxDisplacement), thermostat: thermostat === null ? null : fn('Reaction stabilize: thermostat', thermostat) };
        }

        // listener({ candidate, dU }) after each accepted ('react') or rejected ('reject') attempt; dU is null without
        // Metropolis.
        on(event, listener) {
            if (!EVENTS.includes(event)) throw new RangeError(`Reaction.on: event must be 'react' or 'reject', got ${JSON.stringify(event)}`);
            this._listeners[event].push(fn('Reaction.on: listener', listener));
            return this;
        }

        // Whether atom i is under one of this reaction's stabilizations.
        holds(i) {
            for (const s of this._stabilized) if (s.limit.group.has(i)) return true;
            return false;
        }

        _attach(sim) {
            if (this._sim) throw new RangeError('addReaction: the Reaction has been added to a simulation already');
            this._thermostatting(sim, 'addReaction');
            const u = sim.units;
            if (this.metropolis) this._kT = u.toUser('energy', KB * u.toInternal('temperature', this.metropolis.temperature));
            if (this.stabilize) this._xmax = u.toInternal('length', this.stabilize.maxDisplacement);
            this._sim = sim;
        }

        _detach(sim) {
            for (const s of this._stabilized) this._release(sim, s);
            this._stabilized = [];
            this._sim = null;
        }

        _step(sim) {
            // A reaction removed by an earlier hook of the same step is still in that step's hook list.
            if (sim._relaxing || this._sim !== sim) return;
            if (sim.topology.inTransaction) throw new RangeError('Reaction: a topology transaction is open during a step; commit or roll it back before stepping');
            if (this._stabilized.length) this._settle(sim);
            if (++this._steps % this.every === 0) this._round(sim);
        }

        _round(sim) {
            const found = this.candidates(sim, sim.query);
            if (found === null || typeof found !== 'object' || typeof found[Symbol.iterator] !== 'function') throw new TypeError('Reaction: candidates must return an array of candidates');
            const list = [];
            for (const c of found) if (!this.accept || this.accept(c, sim)) list.push(c);
            const outcomes = [];
            if (this.stabilize) this._thermostatting(sim, 'Reaction');
            if (this.choose === 'all') this._all(sim, list, outcomes);
            else {
                const chosen = [];
                while (list.length) {
                    const k = Math.floor(this.rng.random() * list.length), c = list[k];
                    list[k] = list[list.length - 1];
                    list.pop();
                    if (this._attempt(sim, c, null, outcomes, chosen) === true) break;
                }
                if (chosen.length) this._commit(sim, chosen, outcomes);
            }
            for (const o of outcomes) this._record(sim, o);
        }

        // Each candidate in order, skipping those that touch an atom an earlier accepted one edits. A candidate the commit
        // drops gives its atoms back, so the candidates they alone kept out are tried again, accept included, on the state
        // the commit left.
        _all(sim, list, outcomes) {
            let pending = list, reacted = new Set();
            while (pending.length) {
                const waiting = [], chosen = [];
                for (const c of pending) {
                    const got = this._attempt(sim, c, reacted, outcomes, chosen);
                    if (Array.isArray(got)) waiting.push({ c, touched: got });
                }
                const dropped = chosen.length ? this._commit(sim, chosen, outcomes) : [];
                if (!dropped.length || !waiting.length) return;
                const freed = new Set(dropped.flatMap(o => o.touched));
                reacted = new Set(outcomes.flatMap(o => (o.accepted ? o.touched : [])));
                pending = waiting.filter(w => w.touched.some(i => freed.has(i)) && !w.touched.some(i => reacted.has(i))).map(w => w.c)
                    .filter(c => !this.accept || this.accept(c, sim));
            }
        }

        // true for a candidate attempted (accepted or rejected); 'held' for one skipped for an atom a Switch or a
        // stabilization holds, or the atoms it touches for one skipped for an atom an earlier accepted candidate of the
        // round edits, which a plain
        // transaction, rolled back, reads before any draw, so a skipped or rejected candidate evaluates nothing. Under
        // Metropolis a candidate that passes the probability is applied again in an energy transaction for its dU; without
        // it the accepted candidates are kept in chosen, for the round to apply again in one energy transaction.
        _attempt(sim, candidate, reacted, outcomes, chosen) {
            const { touched, print } = this._touches(sim, candidate);
            if (touched.some(i => Reaction._held(sim, i))) return 'held';
            if (reacted && touched.some(i => reacted.has(i))) return touched;
            const m = this.metropolis;
            let accepted = this.probability >= 1 || this.rng.random() < this.probability, dU = null;
            const outcome = { candidate, dU, accepted, touched, print };
            if (accepted && !m) chosen.push(outcome);
            else if (accepted) {
                const tx = sim.topology.begin({ energy: true });
                try {
                    this._apply(tx, candidate, sim);
                    Reaction._same(tx.touched(), touched);
                    Reaction._sameValues(Reaction._print(sim, touched), print, touched);
                    dU = tx.dU();
                    const p = Math.min(1, Math.exp(-(dU - m.offset) / this._kT));
                    accepted = p >= 1 || this.rng.random() < p;
                    if (accepted) tx.commit();
                    else tx.rollback();
                } catch (e) {
                    if (tx._open) tx.rollback();
                    throw e;
                }
            }
            if (accepted && reacted) for (const i of touched) reacted.add(i);
            Object.assign(outcome, { dU, accepted });
            outcomes.push(outcome);
            return true;
        }

        _touches(sim, candidate) {
            const tx = sim.topology.begin();
            try {
                this._apply(tx, candidate, sim);
                const touched = tx.touched();
                return { touched, print: Reaction._print(sim, touched) };
            } finally {
                if (tx._open) tx.rollback();
            }
        }

        // Each candidate runs again after the earlier accepted ones, on a state their edits changed. A candidate whose
        // second run also edits their atoms, or leaves its own atoms otherwise than its first run did, depends on them and
        // breaks the 'all' rule, so the round starts over without it, which is then not counted; for the first, which runs
        // on the state of its first run, any difference throws. Returns the dropped ones.
        _commit(sim, chosen, outcomes) {
            const dropped = [];
            while (chosen.length) {
                const tx = sim.topology.begin({ energy: true }), earlier = new Set();
                let drop = null;
                try {
                    for (const c of chosen) {
                        const start = tx._touched.length;
                        this._apply(tx, c.candidate, sim);
                        const got = [...new Set(tx._touched.slice(start))].sort((x, y) => x - y), extra = got.filter(i => !c.touched.includes(i));
                        if (earlier.size && extra.every(i => earlier.has(i)) && c.touched.every(i => got.includes(i))
                            && (extra.length || !Reaction._equal(Reaction._print(sim, got), c.print))) { drop = c; break; }
                        Reaction._same(got, c.touched);
                        Reaction._sameValues(Reaction._print(sim, got), c.print, got);
                        for (const i of got) earlier.add(i);
                    }
                    if (!drop) { tx.commit(); return dropped; }
                    tx.rollback();
                } catch (e) {
                    if (tx._open) tx.rollback();
                    throw e;
                }
                chosen = chosen.filter(c => c !== drop);
                outcomes.splice(outcomes.indexOf(drop), 1);
                dropped.push(drop);
            }
            return dropped;
        }

        static _same(got, want) {
            if (got.length !== want.length || got.some((a, k) => a !== want[k])) {
                throw new RangeError(`Reaction: apply edited atoms ${got.join(', ')} when applied again, ${want.join(', ')} at first; it must make the same edits for a given state`);
            }
        }

        static _sameValues(got, want, atoms) {
            if (!Reaction._equal(got, want)) throw new RangeError(`Reaction: apply left atoms ${atoms.join(', ')} otherwise when applied again than at first; it must make the same edits for a given state`);
        }

        static _equal(a, b) { return a.length === b.length && a.every((v, k) => Object.is(v, b[k])); }

        // What the edits left on the atoms: their store fields, blends and the terms on them, each named as its table
        // matches it, so a term given again with its atoms in an order the table takes as the same is the same.
        static _print(sim, atoms) {
            const s = sim.store, top = sim.topology, out = [];
            for (const i of atoms) {
                const b = top._blends.get(i);
                out.push(s.x[i], s.y[i], s.vx[i], s.vy[i], s.charge[i], s.mass[i], s.species[i], s.body[i], b ? `${b.species} ${b.w}` : '');
                for (const table of Object.values(top.tables)) {
                    const n = table.arity, terms = table.termsOf(i).map(t => {
                        const a = Array.from(table.atoms.subarray(t * n, t * n + n));
                        const key = table.match === 'centre' ? [a[0], ...a.slice(1).sort((p, q) => p - q)] : (a.join() > [...a].reverse().join() ? a.reverse() : a);
                        return `${table.type[t]} ${table.weight[t]} ${key.join()}`;
                    });
                    out.push(terms.sort().join(';'));
                }
            }
            return out;
        }

        _apply(tx, candidate, sim) {
            this.apply(tx, candidate, sim);
            if (!tx._open) throw new RangeError('Reaction: apply must leave the transaction open; the reaction commits or rolls it back');
        }

        _record(sim, { candidate, dU, accepted, touched }) {
            const stats = this.stats;
            stats.attempts++;
            stats.dU = dU;
            if (accepted) {
                stats.accepted++;
                // A listener of this round may have removed the reaction, which then holds nothing.
                if (this.stabilize && touched.length && this._sim === sim) this._hold(sim, touched);
            } else stats.rejected++;
            for (const listener of this._listeners[accepted ? 'react' : 'reject']) listener({ candidate, dU });
        }

        static _held(sim, i) {
            for (const s of sim.switches) if (s.holds(i)) return true;
            for (const r of sim.reactions) if (r._stabilized.length && r.holds(i)) return true;
            return false;
        }

        // VelocityVerletIntegrator has no thermostat step, so a stabilization thermostat would never act.
        _thermostatting(sim, where) {
            if (this.stabilize?.thermostat && sim.integrator instanceof VelocityVerletIntegrator) {
                throw new RangeError(`${where}: the stabilization thermostat needs an integrator with a thermostat step; the simulation's ${sim.integrator.constructor.name} has none (use BAOAB)`);
            }
        }

        _hold(sim, atoms) {
            const { steps, thermostat: make } = this.stabilize;
            const limit = new VelocityLimit({ group: new Group('reaction', atoms), maxDisplacement: this._xmax });
            sim.addVelocityLimit(limit);
            let thermostat = null;
            try {
                thermostat = make ? make(limit.group, sim) : null;
                if (thermostat !== null && !(thermostat instanceof Thermostat)) throw new TypeError('Reaction stabilize: thermostat(group, sim) must return a Thermostat');
            } catch (e) {
                sim.removeVelocityLimit(limit);
                throw e;
            }
            if (thermostat) sim.addThermostat(thermostat);
            this._stabilized.push({ remaining: steps, limit, thermostat });
        }

        _settle(sim) {
            let done = false;
            for (const s of this._stabilized) if (--s.remaining <= 0) { this._release(sim, s); done = true; }
            if (done) this._stabilized = this._stabilized.filter(s => s.remaining > 0);
        }

        _release(sim, s) {
            sim.removeVelocityLimit(s.limit);
            if (s.thermostat) sim.removeThermostat(s.thermostat);
        }
    }

    // Free atoms, integrated as point masses. The simulation builds one from every atom that is not fixed and not owned
    // by another set, and rebuilds it whenever the topology changes.
    class AtomSet extends IntegrableSet {
        constructor(store, indices) {
            super();
            this.store = store;
            this.indices = Int32Array.from(indices);
            this._channel = null;
        }

        kick(h, sim) {
            const { vx, vy, fx, fy, mass } = this.store, idx = this.indices, k = h * sim._fconv;
            for (let n = 0; n < idx.length; n++) {
                const i = idx[n];
                vx[i] += k * fx[i] / mass[i];
                vy[i] += k * fy[i] / mass[i];
            }
        }

        drift(h) {
            const { x, y, vx, vy } = this.store, idx = this.indices;
            for (let n = 0; n < idx.length; n++) {
                const i = idx[n];
                x[i] += h * vx[i];
                y[i] += h * vy[i];
            }
        }

        // Only atoms that left the box go through the boundary: folding an inside position is not exact in floating point.
        wrap(sim) {
            const store = this.store, { x, y } = store, idx = this.indices, boundary = sim.boundary;
            for (let n = 0; n < idx.length; n++) {
                const i = idx[n];
                if (!boundary.contains(x[i], y[i], sim)) boundary.applyPosition(store, i, sim);
            }
        }

        guard(sim) {
            const { vx, vy, fx, fy } = this.store, idx = this.indices, v2max = sim.maxSpeed * sim.maxSpeed;
            for (let n = 0; n < idx.length; n++) {
                const i = idx[n];
                if (!Number.isFinite(vx[i]) || !Number.isFinite(vy[i])) {
                    vx[i] = vy[i] = fx[i] = fy[i] = 0;
                    sim.stats.speedCaps++;
                    continue;
                }
                const s2 = vx[i] * vx[i] + vy[i] * vy[i];
                if (s2 > v2max) {
                    const f = sim.maxSpeed / Math.sqrt(s2);
                    vx[i] *= f; vy[i] *= f;
                    sim.stats.speedCaps++;
                }
            }
        }

        channels() {
            const s = this.store;
            if (!this._channel || this._channel.mass !== s.mass) {
                this._channel = new Channel({ name: 'atoms', slot: this.indices, v: [s.vx, s.vy], mass: s.mass, x: s.x, y: s.y });
            }
            return [this._channel];
        }

        kinetic() {
            const { vx, vy, mass } = this.store, idx = this.indices;
            let k = 0;
            for (let n = 0; n < idx.length; n++) {
                const i = idx[n];
                k += 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
            }
            return k;
        }

        initVelocities(kBT, rng) {
            const { vx, vy, mass } = this.store, idx = this.indices;
            for (let n = 0; n < idx.length; n++) {
                const i = idx[n], s = Math.sqrt(kBT / mass[i]);
                vx[i] = s * rng.gaussian();
                vy[i] = s * rng.gaussian();
            }
        }

        owns(i) { return this.indices.includes(i); }
    }

    // Langevin dynamics: the exact Ornstein-Uhlenbeck update of every velocity component, v = c1 v + sqrt((1 - c1^2) kT / m) g
    // with c1 = exp(-gamma dt), so the fluctuation-dissipation balance holds for any step. gamma is the friction in 1/fs.
    // It acts on each degree of freedom on its own, so it removes heat where it is made.
    class LangevinThermostat extends Thermostat {
        constructor({ gamma = 0.01, ...options } = {}) {
            super(options);
            if (!Number.isFinite(gamma) || gamma < 0) throw new RangeError('LangevinThermostat: gamma must be finite and non-negative');
            this.gamma = gamma;
        }

        apply(channels, dt) {
            const c1 = Math.exp(-this.gamma * dt);
            const kBT = KB * this.temperature;
            const c2sq = (1 - c1 * c1) * kBT * FORCE_CONV;
            const g = this.rng.gaussian;
            for (const { slot, v, mass } of channels) {
                const nc = v.length;
                for (let e = 0; e < slot.length; e++) {
                    const j = slot[e], c2 = Math.sqrt(c2sq / mass[j]);
                    for (let c = 0; c < nc; c++) v[c][j] = c1 * v[c][j] + c2 * g();
                }
            }
        }
    }

    const NONE = Object.freeze([]);
    const SIM_OPTIONS = ['count', 'width', 'height', 'boundary', 'maxSpeed', 'dt', 'rng', 'units', 'integrator'];
    const MIXTURE_OPTIONS = ['width', 'height', 'boundary', 'dt', 'maxSpeed', 'rng'];
    const MIXTURE_GROUP = ['species', 'count', 'radius', 'radiusMin', 'radiusMax', 'radiusSampler', 'mass'];


    // The state of a simulation and the parts that act on it: the atoms (store), the boundary, forces, integrable sets,
    // thermostats, constraints, groups, hooks and the energy ledger. The integrator (BAOAB by default) owns the order in
    // which the parts run; step() delegates to it. Atoms that are fixed or owned by another set are not integrated; every
    // other atom belongs to a default AtomSet, rebuilt whenever the topology changes.
    class Simulation {
        constructor(options = {}) {
            rejectUnknown('Simulation', options, SIM_OPTIONS);
            const { count = 0, width = 800, height = 600, boundary = new PeriodicBoundary(), maxSpeed = 50, dt = 1, rng = createRng(), units = 'real', integrator = new BAOABIntegrator() } = options;
            this.units           = createUnits(units); // the style energy() and temperature() report in; everything else is internal real
            this.rng             = rng;
            this.width           = width;
            this.height          = height;
            this.boundary        = boundary;
            this.maxSpeed        = maxSpeed;
            this.dt              = dt;
            this._fconv          = FORCE_CONV;
            this.forces          = [];
            this.constraints     = [];
            this.thermostats     = [];
            this.groups          = new Map();
            this.hooks           = { postForce: [], endOfStep: [] };
            this.switches        = [];
            this.reactions       = [];
            this.velocityLimits  = [];
            this.ledger          = new EnergyLedger();
            this.integrator      = integrator;
            this.timeFs          = 0;
            this.stats           = { speedCaps: 0, omegaCaps: 0, bodyResets: 0 };
            this.sets            = [];
            this.topologyVersion = 0;
            this._setsVersion    = 0;
            this.zeroCOMVelocity = false; // subtract COM drift every step (only meaningful without periodic boundaries)
            this._forcesStale    = true;
            this._forceEvaluations = 0;
            this._staleMarks     = 0;
            this._userSets       = [];
            this._atoms          = null;
            this._topologyStale  = true;
            this._seen           = { count: -1, vx: null, sets: 0 };
            this._relaxing       = false;
            this.store           = new ParticleStore(Math.max(count, 32));
            this.topology        = new Topology(this);
            for (let i = 0; i < count; i++) this.store.add(this._mkDesc());
        }

        get staleMarks() { return this._staleMarks; }

        get query() { return this._query ??= new NeighborQuery(this); }

        _mkDesc(species = 'default') {
            return {
                x:  this.rng.random() * this.width,
                y:  this.rng.random() * this.height,
                vx: 0,
                vy: 0,
                radius: 1.7,
                species,
            };
        }

        // ── Structured initialisers ───────────────────────────────────────

        static fromMixture(groups, options = {}) {
            rejectUnknown('Simulation.fromMixture', options, MIXTURE_OPTIONS);
            groups.forEach(g => rejectUnknown(`Simulation.fromMixture group '${g.species}'`, g, MIXTURE_GROUP));
            const { width = 800, height = 600, boundary, dt, maxSpeed, rng } = options;
            const sim   = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }), ...(rng && { rng }) });
            const random = sim.rng.random;
            const total = groups.reduce((s, g) => s + g.count, 0);

            const positions = jitteredGrid(total, width, height, random);

            let idx = 0;
            for (const { species, count, radius, radiusMin, radiusMax, radiusSampler, mass = 1.0 } of groups) {
                for (let i = 0; i < count; i++) {
                    const r = radiusSampler
                        ? radiusSampler()
                        : (radius
                            ?? (radiusMin !== undefined
                                ? radiusMin + random() * ((radiusMax ?? radiusMin) - radiusMin)
                                : 1.7));
                    const [x, y] = positions[idx++] ?? [random() * width, random() * height];
                    sim.store.add({ x, y, vx: 0, vy: 0, radius: r, mass, species });
                }
            }
            return sim;
        }

        // Particles evenly spaced on a circle.
        static fromRing(count, {
            radius = 200, cx, cy, species = 'default',
            particleRadius = 2, width = 800, height = 600, boundary, dt, maxSpeed,
        } = {}) {
            const sim = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }) });
            const ox  = cx ?? width  / 2;
            const oy  = cy ?? height / 2;
            for (let i = 0; i < count; i++) {
                const angle = (2 * Math.PI * i) / count;
                sim.store.add({
                    x: ox + radius * Math.cos(angle),
                    y: oy + radius * Math.sin(angle),
                    species,
                    radius: particleRadius,
                });
            }
            return sim;
        }

        // Particles on a regular lattice.
        static fromGrid(cols, rows, {
            spacing = 30, ox, oy, species = 'default',
            particleRadius = 2, width = 800, height = 600, boundary, dt, maxSpeed,
        } = {}) {
            const sim = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }) });
            const x0  = ox ?? (width  - (cols - 1) * spacing) / 2;
            const y0  = oy ?? (height - (rows - 1) * spacing) / 2;
            for (let r = 0; r < rows; r++) {
                for (let c = 0; c < cols; c++) {
                    sim.store.add({
                        x: x0 + c * spacing,
                        y: y0 + r * spacing,
                        species,
                        radius: particleRadius,
                    });
                }
            }
            return sim;
        }

        // ── Particle management ───────────────────────────────────────────

        addParticle(descriptor) {
            this._refuseInTransaction('addParticle');
            this.store.add(descriptor);
            this.topology._syncIds();
            this.ledger.bump();
            this._markForcesStale();
            this._topologyStale = true;
            return this;
        }

        // Fixes or frees atom i (or each of an array of indices); a fixed atom keeps zero velocity and is not integrated.
        setFixed(indices, on = true) {
            const { fixed, vx, vy } = this.store, value = on ? 1 : 0;
            let changed = false;
            for (const i of typeof indices === 'number' ? [indices] : indices) {
                if (fixed[i] !== value) { fixed[i] = value; changed = true; }
                if (on) { vx[i] = 0; vy[i] = 0; }
            }
            if (changed) {
                for (const f of this.forces) f.onSetFixed?.();
                this.ledger.bump();
            }
            this._topologyStale = true;
            return this;
        }

        _refuseInTransaction(where) {
            if (this.topology._tx) throw new RangeError(`${where}: a topology transaction is open; commit or roll it back first`);
        }

        // Remove by index (O(1) swap-with-last). The atom's bonded terms go with it, and the topology renumbers the moved
        // atom.
        removeParticle(index) {
            this._refuseInTransaction('removeParticle');
            const last = this.store.count - 1, id = this.store.id[index];
            // Forces first: a bonded force refuses by throwing, before any constraint has renumbered its indices.
            for (const part of [...this.forces, ...this.constraints, ...this._userSets, ...this.switches]) part.assertRemovable?.(index, this);
            this.topology._removeAtomTerms(index);
            for (const sw of this.switches) sw.onRemove(index, last);
            for (const c of this.constraints) c.onRemove?.(index, last, this.store);
            for (const f of this.forces) f.onRemove?.(index, last, this.store);
            for (const set of this._userSets) set.onRemove(index, last, this.store);
            for (const g of this.groups.values()) g.onRemove(index, last);
            for (const l of this.velocityLimits) l.onRemove(index, last);
            this.store.remove(index);
            this.topology._renumber(last, index, id);
            this.ledger.bump();
            this._markForcesStale();
            this._topologyStale = true;
            return this;
        }

        // ── Integrable sets, thermostats, groups and hooks ─────────────────

        addSet(set) {
            this._userSets.push(set);
            this._topologyStale = true;
            this._markForcesStale();
            return this;
        }

        addRigidBodies(set) {
            return this.addSet(set);
        }

        // The atoms of a rigid-body set become free atoms with the velocities they have in their bodies.
        removeSet(set) {
            this._refuseInTransaction('removeSet');
            if (!this._userSets.includes(set)) return this;
            if (set instanceof RigidBodySet) while (set.count) this.topology.dissolve(set, set.count - 1);
            this._userSets = this._userSets.filter(s => s !== set);
            this._topologyStale = true;
            this._markForcesStale();
            return this;
        }

        addThermostat(thermostat) {
            this._setThermostats([...this.thermostats, thermostat]);
            return this;
        }

        removeThermostat(thermostat) {
            if (!this.thermostats.includes(thermostat)) return this;
            this.ledger.retire(thermostat);
            this._setThermostats(this.thermostats.filter(t => t !== thermostat));
            return this;
        }

        // A thermostat on part of the atoms changes momentumDof, and so the reservoir of a chain on the whole system;
        // the ledger takes in that jump and a removed chain's reservoir, so conserved stays continuous.
        _setThermostats(next) {
            const ledger = this.ledger, before = ledger.reservoir(this.thermostats);
            this.thermostats = next;
            for (const t of next) t.followDof?.(this);
            ledger.keepReservoir(before - ledger.reservoir(next));
        }

        // Starts a Switch: it sets its start values now and runs from the end-of-step hooks until it completes, when it
        // removes itself. Refused inside an open transaction, whose rollback could not undo the start.
        addSwitch(sw) {
            this._refuseInTransaction('addSwitch');
            if (!(sw instanceof Switch)) throw new TypeError('addSwitch: expects a Switch');
            sw._start(this);
            this.switches.push(sw);
            this.hooks.endOfStep = [...this.hooks.endOfStep, sw._hook];
            return this;
        }

        // Stops a running Switch where it is: what it set keeps its value, a blend included (topology.clearBlend clears
        // it), nothing more is booked, its atoms are free again and onDone does not run.
        removeSwitch(sw) {
            if (!this.switches.includes(sw)) return this;
            sw._stop();
            this._endSwitch(sw);
            return this;
        }

        // New arrays rather than splicing or pushing, so that a step's hooks are those it began with, all of them run.
        _endSwitch(sw) {
            this.switches = this.switches.filter(s => s !== sw);
            this.hooks.endOfStep = this.hooks.endOfStep.filter(h => h !== sw._hook);
        }

        // Runs a Reaction from the end-of-step hooks until removed. Refused inside an open transaction.
        addReaction(reaction) {
            this._refuseInTransaction('addReaction');
            if (!(reaction instanceof Reaction)) throw new TypeError('addReaction: expects a Reaction');
            reaction._attach(this);
            this.reactions = [...this.reactions, reaction];
            this.hooks.endOfStep = [...this.hooks.endOfStep, reaction._hook];
            return this;
        }

        // Ends its stabilizations at once.
        removeReaction(reaction) {
            if (!this.reactions.includes(reaction)) return this;
            reaction._detach(this);
            this.reactions = this.reactions.filter(r => r !== reaction);
            this.hooks.endOfStep = this.hooks.endOfStep.filter(h => h !== reaction._hook);
            return this;
        }

        addVelocityLimit(limit) {
            if (!(limit instanceof VelocityLimit)) throw new TypeError('addVelocityLimit: expects a VelocityLimit');
            limit._attach(this);
            this.velocityLimits = [...this.velocityLimits, limit];
            return this;
        }

        // Its heat stays in the ledger.
        removeVelocityLimit(limit) {
            if (this.velocityLimits.includes(limit)) this.ledger.retire(limit);
            this.velocityLimits = this.velocityLimits.filter(l => l !== limit);
            return this;
        }

        addGroup(name, indices) {
            this.groups.set(name, new Group(name, indices));
            this.topologyVersion++;
            this._setsVersion++;
            return this;
        }

        // Forces must be computed again before the next kick; counted, so that a topology rollback keeps a mark made while
        // its transaction was open.
        _markForcesStale() {
            this._forcesStale = true;
            this._staleMarks++;
        }

        // Also advances topologyVersion at once, so that what is compiled from the atoms (a renderer's marks) follows an
        // edit made between steps.
        markTopologyStale() {
            this._topologyStale = true;
            this.topologyVersion++;
            return this;
        }

        // Rebuilds the default atom set when the topology changed: atoms added, removed or fixed, sets added, or the store
        // grown, and places the members of every other set. Integrators call it at the start of a step and after a
        // boundary removes atoms.
        refresh() {
            const store = this.store;
            const user = this._userSets;
            let sets = 0;
            for (let k = 0; k < user.length; k++) sets += user[k].version;
            if (!this._topologyStale && this._seen.count === store.count && this._seen.vx === store.vx && this._seen.sets === sets) return;
            const owned = new Uint8Array(store.count);
            for (const set of this._userSets) for (let i = 0; i < store.count; i++) if (set.owns(i)) owned[i] = 1;
            const free = [];
            let integrated = 0;
            for (let i = 0; i < store.count; i++) {
                if (owned[i]) integrated++;
                else if (!store.fixed[i] && !store.kinematic[i]) { free.push(i); integrated++; }
            }
            this._atoms = new AtomSet(store, free);
            this._everyAtomIntegrated = integrated === store.count;
            this.sets = [this._atoms, ...this._userSets];
            // Bodies added since the last refresh have their members placed
            for (const set of this._userSets) { set.afterDrift(this); set.afterKick(this); }
            this._topologyStale = false;
            this._seen = { count: store.count, vx: store.vx, sets };
            this.topologyVersion++;
            this._setsVersion++;
        }

        computeForces(context = {}) {
            this.store.resetForces();
            const { forces, sets } = this, post = this.hooks.postForce;
            for (let k = 0; k < forces.length; k++) {
                const force = forces[k];
                if (force.enabled === false || force.isLangevin) continue;
                force.apply(this.store, this, context);
            }
            for (let k = 0; k < post.length; k++) post[k](this);
            for (let k = 0; k < sets.length; k++) sets[k].gatherForces(this);
            this._forcesStale = false;
            this._forceEvaluations++;
        }

        // Subtracts the centre-of-mass velocity of the free atoms and, in a box with no periodic direction, their rigid
        // rotation about the centre of mass.
        removeDrift() {
            const { x, y, vx, vy, mass } = this.store, idx = this._atoms?.indices ?? [];
            if (!idx.length) return;
            let px = 0, py = 0, M = 0;
            for (const i of idx) { px += mass[i] * vx[i]; py += mass[i] * vy[i]; M += mass[i]; }
            const vcx = px / M, vcy = py / M;
            for (const i of idx) { vx[i] -= vcx; vy[i] -= vcy; }
            if (this.boundary?.periodicX || this.boundary?.periodicY) return;
            let comX = 0, comY = 0;
            for (const i of idx) { comX += mass[i] * x[i]; comY += mass[i] * y[i]; }
            comX /= M; comY /= M;
            let L = 0, I = 0;
            for (const i of idx) {
                const rx = x[i] - comX, ry = y[i] - comY;
                L += mass[i] * (rx * vy[i] - ry * vx[i]);
                I += mass[i] * (rx * rx + ry * ry);
            }
            if (I > 1e-12) {
                const omega = L / I;
                for (const i of idx) { vx[i] += omega * (y[i] - comY); vy[i] -= omega * (x[i] - comX); }
            }
        }

        // ── Force management ──────────────────────────────────────────────

        addForce(force) {
            force.attach?.(this);
            this.forces.push(force);
            this._markForcesStale();
            return this;
        }

        removeForce(force) {
            const blends = (f => typeof f.blendCorrection === 'function' && f.blendsSpecies !== false);
            if (this.forces.includes(force) && blends(force) && this.topology?._blendCount && !this.forces.some(f => f !== force && blends(f))) {
                throw new RangeError(`removeForce: the ${force.constructor.name} is the only force that blends species, and atoms still have blends (topology.setBlend); clear them first`);
            }
            this.forces = this.forces.filter(f => f !== force);
            this._markForcesStale();
            return this;
        }

        // ── Constraint management ─────────────────────────────────────────

        addConstraint(constraint) {
            if (!(constraint instanceof Constraint)) throw new TypeError('addConstraint: expects a Constraint (RattleConstraint, GroupRecenter or a subclass)');
            this.constraints.push(constraint);
            return this;
        }

        removeConstraint(constraint) {
            this.constraints = this.constraints.filter(c => c !== constraint);
            return this;
        }

        // ── Queries ───────────────────────────────────────────────────────

        get particleCount() { return this.store.count; }

        // In amu Å²/fs², the integrator's internal units; energy() gives kcal/mol.
        kineticEnergy() {
            this.refresh();
            let ke = 0;
            for (const set of this.sets) ke += set.kinetic();
            return ke;
        }

        // Kinetic, potential and total energy in the units style (kcal/mol for real), and the ledger: heat the thermostats
        // and velocity limits exchanged, work done by sites moved by code, and conserved = kinetic + potential - heat
        // - work + reservoir - topology, which stays constant up to integration error while epoch stays the same.
        energy() {
            const kinetic = this.kineticEnergy() / FORCE_CONV, potential = this._potentialEnergy(), ledger = this.ledger;
            const e = v => this.units.toUser('energy', v);
            const heat = ledger.heat(this.velocityLimits.length ? [...this.thermostats, ...this.velocityLimits] : this.thermostats);
            const work = ledger.work, reservoir = ledger.reservoir(this.thermostats);
            return {
                kinetic: e(kinetic), potential: e(potential), total: e(kinetic + potential),
                heat: e(heat), work: e(work), conserved: e(kinetic + potential - heat - work + reservoir - ledger.topology), epoch: ledger.epoch,
            };
        }

        // The sum over every enabled force, in kcal/mol.
        _potentialEnergy() {
            let potential = 0;
            for (const force of this.forces) {
                if (force.enabled === false || typeof force.potentialEnergy !== 'function') continue;
                const u = force.potentialEnergy(this.store, this);
                if (typeof u === 'number') potential += u;
                else for (const v of Object.values(u)) if (typeof v === 'number') potential += v;
            }
            return potential;
        }

        // Two per free particle, less the two of the total momentum, which is conserved only in a fully periodic
        // box with nothing pinned (forces that break it, such as a Langevin bath, are not detected).
        // Of the whole system, or of a group (a name or a Group): the channels' degrees of freedom, less those the
        // constraints remove and, for the whole system, the conserved momentum.
        degreesOfFreedom(group = null) {
            this.refresh();
            const g = typeof group === 'string' ? this.groups.get(group) : group;
            let dof = 0;
            for (const set of this.sets) for (const c of set.channels()) dof += g ? c.subset(i => g.has(i)).dof : c.dof;
            return dof - this.constraintDof(g) - (g ? 0 : this.momentumDof());
        }

        constraintDof(group = null) {
            let n = 0;
            for (const c of this.constraints) n += c.dof?.(group) ?? 0;
            return n;
        }

        // The degrees of freedom the total momentum takes: those zeroCOMVelocity removes (2, and 1 more for the rotation
        // in a box with no periodic direction), else 2 when the momentum is conserved: every atom free or in a rigid body
        // in a fully periodic box, no thermostat that kicks atoms independently, acts on part of them or scales the
        // translations of free atoms and bodies apart, and nothing recentred.
        momentumDof() {
            this.refresh();
            const bc = this.boundary;
            if (this.zeroCOMVelocity && this._atoms.indices.length > 1) return bc?.periodicX || bc?.periodicY ? 2 : 3;
            const carriers = this.sets.flatMap(s => s.channels()).filter(c => c.v.length === 2 && c.count);
            const n = carriers.reduce((k, c) => k + c.count, 0);
            const conserved = bc?.periodicX && bc?.periodicY && this._everyAtomIntegrated && n > 1
                && this.thermostats.every(t => t.enabled === false || (t.conservesMomentum && t.group === null && !(t.perChannel && carriers.length > 1)))
                && this.constraints.every(c => c.holonomic !== false);
            return conserved ? 2 : 0;
        }

        // The channel the momentum degrees of freedom are taken from: the first that carries translations.
        momentumChannel() {
            this.refresh();
            for (const set of this.sets) for (const c of set.channels()) if (c.v.length === 2 && c.count) return c;
            return null;
        }

        // Removes the velocity components the holonomic constraints forbid; thermostats call it after acting.
        projectVelocities() {
            const holonomic = this._holonomic();
            if (holonomic.length) jointly(holonomic, c => c.velocities(this));
        }

        _holonomic() { return this.constraints.length ? this.constraints.filter(c => c.holonomic) : NONE; }

        // Instantaneous temperature from 2D equipartition, KE = dof kBT / 2, in the units style (K for real).
        // KE is in amu·(Å/fs)²; kB in those units = KB * FORCE_CONV.
        temperature() {
            const dof = this.degreesOfFreedom();
            return dof ? this.units.toUser('temperature', 2 * this.kineticEnergy() / (dof * KB * FORCE_CONV)) : 0;
        }

        // Assign velocities from the Maxwell-Boltzmann distribution at `temperature` K.
        // Each component drawn from N(0, √(kBT/m)).  COM velocity is zeroed afterward
        // so the system starts with no bulk drift.
        initVelocities(temperature, rng = this.rng) {
            this.refresh();
            const { vx, vy, mass, fixed, count } = this.store;
            const kBT = KB * temperature * FORCE_CONV; // amu·(Å/fs)²
            for (let i = 0; i < count; i++) if (fixed[i] && !this._userSets.some(s => s.owns(i))) { vx[i] = 0; vy[i] = 0; }
            for (const set of this.sets) set.initVelocities(kBT, rng);
            const carriers = this.sets.flatMap(s => s.channels()).filter(c => c.v.length === 2);
            let px = 0, py = 0, M = 0;
            for (const { slot, v: [cx, cy], mass: m } of carriers) {
                for (const j of slot) { px += m[j] * cx[j]; py += m[j] * cy[j]; M += m[j]; }
            }
            if (M > 0) {
                const vcx = px / M, vcy = py / M;
                for (const { slot, v: [cx, cy] } of carriers) for (const j of slot) { cx[j] -= vcx; cy[j] -= vcy; }
            }
            for (const set of this._userSets) set.afterKick(this);
            this.projectVelocities();
            return this;
        }

        // ── Resize ────────────────────────────────────────────────────────

        // Scales the box with everything in it: atoms, the centres of rigid bodies (which keep their shape), tether points and
        // a kinematic site's target. Constrained bonds go back to their length.
        resize(width, height) {
            this._refuseInTransaction('resize');
            positive$2('resize: width', width);
            positive$2('resize: height', height);
            const sx = width  / this.width;
            const sy = height / this.height;
            this.width  = width;
            this.height = height;
            const { x, y, count } = this.store;
            for (let i = 0; i < count; i++) { x[i] *= sx; y[i] *= sy; }
            for (const part of [...this._userSets, ...this.constraints, ...this.forces, ...this.switches]) part.onResize?.(sx, sy);
            for (const set of this._userSets) set.afterDrift(this);
            const holonomic = this._holonomic();
            if (holonomic.length) jointly(holonomic, c => c.project(this));
            this.ledger.bump();
            this._markForcesStale();
        }

        // ── Step ─────────────────────────────────────────────────────────

        step() {
            this.integrator.step(this);
        }

        // Damped steps to remove overlaps: a strong Langevin thermostat in place of the thermostats, a shorter step and
        // tighter caps on speed and body spin, all restored afterwards (also when a step throws), with the clock where it
        // was. Starts a new energy epoch; the cap counters are reset after a run that finishes. Internal units.
        relax({ steps = 500, temperature, gamma = 0.1, every = 1, dt = 0.5, maxSpeed = 0.02, maxOmega = 0.1 } = {}) {
            temperature ??= this.thermostats.find(t => t.enabled !== false)?.temperature;
            if (!Number.isFinite(temperature)) throw new RangeError('relax: give a temperature when no thermostat is enabled');
            this.refresh();
            this.ledger.bump();
            const spun = this.sets.filter(s => 'maxOmega' in s);
            const saved = { integrator: this.integrator, thermostats: this.thermostats, dt: this.dt, maxSpeed: this.maxSpeed, timeFs: this.timeFs, maxOmega: spun.map(s => s.maxOmega) };
            const strong = new LangevinThermostat({ temperature, gamma, every, rng: this.rng });
            this.thermostats = [strong];
            // BAOAB for the damping: velocity Verlet (a BAOAB subclass) skips the thermostat step
            this.integrator = new BAOABIntegrator();
            this.dt = dt;
            this.maxSpeed = maxSpeed;
            for (const s of spun) s.maxOmega = maxOmega;
            this._relaxing = true;
            try {
                for (let k = 0; k < steps; k++) this.step();
            } finally {
                this._relaxing = false;
                this.integrator = saved.integrator;
                this.thermostats = saved.thermostats;
                this.ledger.retire(strong);
                this.dt = saved.dt;
                this.maxSpeed = saved.maxSpeed;
                spun.forEach((s, n) => { s.maxOmega = saved.maxOmega[n]; });
                this.timeFs = saved.timeFs;
            }
            this.stats.speedCaps = this.stats.omegaCaps = this.stats.bodyResets = 0;
            return this;
        }
    }

    // Fixed-timestep driver: decouples simulation speed from the display refresh
    // rate. Call tick() once per animation frame; it returns how many fixed-dt
    // steps to run so the simulation advances stepsPerSecond * dt per real second,
    // regardless of whether the display refreshes at 60, 120, or 144 Hz.
    class SimulationClock {
        constructor({ stepsPerSecond = 60, maxStepsPerFrame = 5, maxFrameSeconds = 0.25 } = {}) {
            this.stepsPerSecond   = stepsPerSecond;
            this.maxStepsPerFrame = maxStepsPerFrame;
            this.maxFrameSeconds  = maxFrameSeconds;
            this._last = null;
            this._acc  = 0;
        }

        reset() {
            this._last = null;
            this._acc  = 0;
        }

        tick(now) {
            if (typeof now !== 'number') now = performance.now();
            if (this._last === null) { this._last = now; return 0; }
            let elapsed = (now - this._last) / 1000;
            this._last = now;
            // Hidden tab or throttled rAF: drop the backlog instead of banking it,
            // otherwise the accumulator grows while hidden and the simulation
            // bursts to maxStepsPerFrame per frame on return
            if (elapsed > this.maxFrameSeconds) {
                this._acc = 0;
                elapsed = this.maxFrameSeconds;
            }
            this._acc += elapsed * this.stepsPerSecond;
            const steps = Math.min(this.maxStepsPerFrame, Math.floor(this._acc));
            this._acc -= steps;
            // Never bank more than one frame's worth of steps
            this._acc = Math.min(this._acc, this.maxStepsPerFrame);
            return steps;
        }
    }

    class SlabBoundary {
        isPeriodic = true;
        periodicX = false;
        periodicY = true;

        constructor() {
            this._mi = new Float64Array(2);
            this.resets = 0;
        }

        // Whether (x, y) is a position applyPosition leaves alone.
        contains(x, y, sim) { return x >= 0 && x <= sim.width && y >= 0 && y < sim.height; }

        applyPosition(store, i, sim) {
            const x = store.x[i];
            if (Number.isFinite(x)) {
                const period = 2 * sim.width;
                const fold = ((x % period) + period) % period;
                store.x[i] = fold > sim.width ? period - fold : fold;
                if (fold > sim.width) store.vx[i] = -store.vx[i];
            } else {
                this.resets++;
                store.x[i] = sim.width / 2;
                store.vx[i] = 0;
            }
            if (Number.isFinite(store.y[i])) {
                const y = store.y[i];
                store.y[i] = ((y % sim.height) + sim.height) % sim.height;
                if (store.y[i] !== y) store.imageY[i] += Math.round((y - store.y[i]) / sim.height);
            } else {
                this.resets++;
                store.y[i] = sim.height / 2;
                store.vy[i] = 0;
            }
        }

        // A body centre: null when inside, else x reflected off the walls (flipping vx) and y wrapped.
        wrapPoint(x, y, vx, vy, sim) {
            const W = sim.width, H = sim.height, period = 2 * W;
            if (x >= 0 && x <= W && y >= 0 && y < H) return null;
            const fold = ((x % period) + period) % period;
            if (!Number.isFinite(fold)) return null;
            const y1 = ((y % H) + H) % H;
            return fold > W ? { x: period - fold, y: y1, vx: -vx, vy, jumpX: 0, jumpY: Math.round((y - y1) / H) }
                : { x: fold, y: y1, vx, vy, jumpX: 0, jumpY: Math.round((y - y1) / H) };
        }

        // Returns a reused Float64Array - read immediately, do not store the reference.
        minImage(dx, dy, sim) {
            this._mi[0] = dx;
            this._mi[1] = dy - sim.height * Math.round(dy / sim.height);
            return this._mi;
        }
    }

    const near = (x, L) => (x < -L || x > 2 * L ? x - 2 * L * Math.floor(x / (2 * L)) : x);

    class ReflectiveBoundary {
        isPeriodic = false;
        periodicX = false;
        periodicY = false;

        // Whether (x, y) is a position applyPosition leaves alone.
        contains(x, y, sim) { return x >= 0 && x <= sim.width && y >= 0 && y <= sim.height; }

        // Mirror images repeat every two box lengths, so a point farther out than one box length is brought within one
        // first; nearer ones, as a step leaves them, reflect as they cross.
        applyPosition(store, i, sim) {
            store.x[i] = near(store.x[i], sim.width);
            store.y[i] = near(store.y[i], sim.height);
            while (store.x[i] < 0)           { store.x[i] = -store.x[i];                  store.vx[i] =  Math.abs(store.vx[i]); }
            while (store.x[i] > sim.width)   { store.x[i] = 2 * sim.width  - store.x[i]; store.vx[i] = -Math.abs(store.vx[i]); }
            while (store.y[i] < 0)           { store.y[i] = -store.y[i];                  store.vy[i] =  Math.abs(store.vy[i]); }
            while (store.y[i] > sim.height)  { store.y[i] = 2 * sim.height - store.y[i]; store.vy[i] = -Math.abs(store.vy[i]); }
        }

        wrapPoint(x, y, vx, vy, sim) {
            if (x >= 0 && x <= sim.width && y >= 0 && y <= sim.height) return null;
            const p = { x: near(x, sim.width), y: near(y, sim.height), vx, vy, jumpX: 0, jumpY: 0 };
            while (p.x < 0)          { p.x = -p.x;                  p.vx =  Math.abs(p.vx); }
            while (p.x > sim.width)  { p.x = 2 * sim.width - p.x;  p.vx = -Math.abs(p.vx); }
            while (p.y < 0)          { p.y = -p.y;                  p.vy =  Math.abs(p.vy); }
            while (p.y > sim.height) { p.y = 2 * sim.height - p.y; p.vy = -Math.abs(p.vy); }
            return p;
        }

        minImage(dx, dy) { return [dx, dy]; }
    }

    function pairKey(a, b) {
        return a <= b ? `${a}-${b}` : `${b}-${a}`;
    }

    // Cross terms keyed 'A-B' in either order, re-keyed by pairKey; a key naming an unknown species, or a pair given twice, throws.
    function normalizePairs(overrides, names) {
        const known = new Set(names), out = {};
        for (const [key, value] of Object.entries(overrides)) {
            const parts = key.split('-');
            if (parts.length !== 2 || !known.has(parts[0]) || !known.has(parts[1])) {
                throw new RangeError(`cross term '${key}' must be 'A-B' with A and B among ${[...known].join(', ')}`);
            }
            const k = pairKey(parts[0], parts[1]);
            if (k in out) throw new RangeError(`cross term ${k} is given twice`);
            out[k] = value;
        }
        return out;
    }

    // Cross terms of a model: the given ones merged key by key over the defaults, either key order; 'mix' removes a
    // default so the pair mixes. Returns explicit pairs only, keyed by pairKey.
    function checkLJPair(key, p) {
        if (p && typeof p === 'object') rejectUnknown(`forceField.pairs ${key}`, p, ['epsilon', 'sigma']);
        if (!p || typeof p !== 'object' || !(Number.isFinite(p.sigma) && p.sigma > 0) || !(Number.isFinite(p.epsilon) && p.epsilon >= 0)) {
            throw new RangeError(`forceField.pairs ${key} needs a finite positive sigma and a non-negative epsilon, or 'mix'`);
        }
    }

    function resolvePairs(defaults, given, sites, checkEntry = checkLJPair) {
        if (!given || typeof given !== 'object') throw new RangeError('forceField.pairs must be an object');
        const out = normalizePairs(defaults ?? {}, sites);
        for (const [key, p] of Object.entries(normalizePairs(given, sites))) {
            if (p === 'mix') { delete out[key]; continue; }
            checkEntry(key, p);
            out[key] = p;
        }
        return out;
    }

    // Lorentz-Berthelot: sigma arithmetic, epsilon geometric
    function ljMix(pA, pB) {
        return {
            sigma:   (pA.sigma + pB.sigma) / 2,
            epsilon: Math.sqrt(pA.epsilon * pB.epsilon),
        };
    }

    // Morse: De geometric, re arithmetic, a geometric
    function morseMix(pA, pB) {
        return {
            De: Math.sqrt(pA.De * pB.De),
            re: (pA.re + pB.re) / 2,
            a:  Math.sqrt(pA.a * pB.a),
        };
    }

    const pairStyles = new Map();
    const fixStyles = new Map();
    const bondStyles = new Map();
    const angleStyles = new Map();
    const trigonalStyles = new Map();
    const latticeStyles = new Map();
    const modelStyles = new Map();
    const sweepStyles = new Map();

    function register(map, fn, name, spec, { replace = false } = {}) {
        if (typeof name !== 'string' || !name) throw new RangeError(`${fn}: the name must be a non-empty string`);
        if (typeof spec?.make !== 'function') throw new RangeError(`${fn} '${name}': make must be a function`);
        if (map.has(name) && !replace) throw new RangeError(`${fn}: '${name}' is already registered; pass { replace: true } to replace it`);
        map.set(name, spec);
    }

    function registerPairStyle(name, spec, options) {
        rejectUnknown(`registerPairStyle '${name}'`, spec ?? {}, ['keys', 'species', 'coulomb', 'longRange', 'make']);
        register(pairStyles, 'registerPairStyle', name, spec && { keys: spec.keys ?? {}, species: spec.species ?? {}, coulomb: !!spec.coulomb, longRange: !!spec.longRange, make: spec.make }, options);
    }

    function registerFixStyle(name, spec, options) {
        rejectUnknown(`registerFixStyle '${name}'`, spec ?? {}, ['keys', 'topology', 'make']);
        register(fixStyles, 'registerFixStyle', name, spec && { keys: spec.keys ?? {}, topology: !!spec.topology, make: spec.make }, options);
    }

    function registerBondStyle(name, spec, options) {
        rejectUnknown(`registerBondStyle '${name}'`, spec ?? {}, ['keys', 'coeffs', 'check', 'make']);
        register(bondStyles, 'registerBondStyle', name, spec && { keys: spec.keys ?? {}, coeffs: spec.coeffs ?? {}, check: spec.check ?? null, make: spec.make }, options);
    }

    function registerAngleStyle(name, spec, options) {
        rejectUnknown(`registerAngleStyle '${name}'`, spec ?? {}, ['keys', 'coeffs', 'check', 'make']);
        register(angleStyles, 'registerAngleStyle', name, spec && { keys: spec.keys ?? {}, coeffs: spec.coeffs ?? {}, check: spec.check ?? null, make: spec.make }, options);
    }

    function registerTrigonalStyle(name, spec, options) {
        rejectUnknown(`registerTrigonalStyle '${name}'`, spec ?? {}, ['keys', 'coeffs', 'check', 'make']);
        register(trigonalStyles, 'registerTrigonalStyle', name, spec && { keys: spec.keys ?? {}, coeffs: spec.coeffs ?? {}, check: spec.check ?? null, make: spec.make }, options);
    }

    const simple = (map, fn) => (name, spec, options) => {
        rejectUnknown(`${fn} '${name}'`, spec ?? {}, ['keys', 'make']);
        register(map, fn, name, spec && { keys: spec.keys ?? {}, make: spec.make }, options);
    };

    // Lattice Monte Carlo styles for createLattice: make(params) returns a Lattice, make(params, { lattice }) a model,
    // make(params, { model }) a sweep function.
    const registerLatticeStyle = simple(latticeStyles, 'registerLatticeStyle');
    const registerModelStyle = simple(modelStyles, 'registerModelStyle');
    const registerSweepStyle = simple(sweepStyles, 'registerSweepStyle');
    const latticeStyle = name => latticeStyles.get(name);
    const modelStyle = name => modelStyles.get(name);
    const sweepStyle = name => sweepStyles.get(name);
    const latticeStyleNames = () => [...latticeStyles.keys()];
    const modelStyleNames = () => [...modelStyles.keys()];
    const sweepStyleNames = () => [...sweepStyles.keys()];

    const bondStyle = name => bondStyles.get(name);
    const angleStyle = name => angleStyles.get(name);
    const bondStyleNames = () => [...bondStyles.keys()];
    const angleStyleNames = () => [...angleStyles.keys()];
    const trigonalStyle = name => trigonalStyles.get(name);
    const trigonalStyleNames = () => [...trigonalStyles.keys()];
    const pairStyle = name => pairStyles.get(name);
    const fixStyle = name => fixStyles.get(name);
    const pairStyleNames = (filter = () => true) => [...pairStyles].filter(([, s]) => filter(s)).map(([n]) => n);
    const fixStyleNames = () => [...fixStyles.keys()];

    // The createSystem flavour of the shared checks, so messages say where the bad value came from.
    const positive = (where, v) => positive$2(`createSystem: ${where}`, v);
    const nonNegative = (where, v) => nonNegative$1(`createSystem: ${where}`, v);

    // The special pairs a pair force weights: a fixed SpecialPairs with its weights, or a Topology followed on every call
    // (its special() snapshot and its weights). w[key] holds the weights by level, [1, w12, w13, w14, 0]; the first key
    // decides whether anything is weighted.
    class SpecialWeights {
        constructor(keys) {
            this.keys = keys;
            this.special = null;
            this.topology = null;
            this.w = null;
        }

        set(where, special, weights) {
            this.topology = special instanceof Topology ? special : null;
            if (this.topology) weights = special.weights;
            this.special = this.topology ? null : special;
            this.w = special ? Object.fromEntries(this.keys.map(k => [k, [1, ...SpecialPairs.checkWeights(`${where} ${k}`, weights[k]), 0]])) : null;
        }

        // The snapshot for this call; none while the topology has nothing to weight, or (with every weight 1) nothing to
        // leave out, so the loops take the path without a lookup per pair.
        now() {
            const top = this.topology;
            if (!top) return this.special;
            const special = top.special(), weights = top.weights, first = weights[this.keys[0]];
            if (!special || (top.rigidAtoms === 0 && first[0] === 1 && first[1] === 1 && first[2] === 1)) return null;
            for (const k of this.keys) { const from = weights[k], to = this.w[k]; to[1] = from[0]; to[2] = from[1]; to[3] = from[2]; }
            return special;
        }
    }

    const CX$1 = 2, CY$1 = 3;   // cells per reach along x and y

    const grown = (a, n, Type) => (a && a.length >= n ? a : new Type(Math.max(n, 2 * (a?.length ?? 0))));

    // Half pair rows: the partners of atom order[a] are partner[start[a]] to partner[start[a + 1] - 1], each pair once.
    // Atoms are taken in cell order and only those with a non-zero mask.
    class PairRows {
        n = 0;
        stale = true;
        order = null; start = null; partner = new Int32Array(4096);
        _mask = null; _ref = null; _cell = null; _lx = null; _ly = null; _first = null;
        _count = -1; _W = 0; _H = 0; _reach = 0; _skin = 0; _px = false; _py = false;

        // Whether the rows still hold every pair within reach: same atoms, box and range, no atom newly in the mask, and
        // none further than half a skin from where the rows saw it.
        valid(store, sim, reach, skin, mask) {
            const { x, y, count } = store, W = sim.width, H = sim.height, bc = sim.boundary, px = !!bc?.periodicX, py = !!bc?.periodicY;
            if (this.stale || count !== this._count || W !== this._W || H !== this._H || reach !== this._reach || skin !== this._skin || px !== this._px || py !== this._py) return false;
            const ref = this._ref, had = this._mask, lim = 0.25 * skin * skin, hW = W / 2, hH = H / 2;
            for (let i = 0; i < count; i++) {
                if (!mask[i]) continue;
                if (!had[i]) return false;
                let dx = x[i] - ref[2 * i], dy = y[i] - ref[2 * i + 1];
                if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                if (dx * dx + dy * dy > lim) return false;
            }
            return true;
        }

        build(store, sim, reach, skin, mask) {
            const { x, y, count } = store, W = sim.width, H = sim.height, bc = sim.boundary, px = !!bc?.periodicX, py = !!bc?.periodicY;
            const rl = reach + skin, rl2 = rl * rl, hW = W / 2, hH = H / 2;
            this.stale = false;
            this._count = count; this._W = W; this._H = H; this._reach = reach; this._skin = skin; this._px = px; this._py = py;
            const order = this.order = grown(this.order, count, Int32Array), start = this.start = grown(this.start, count + 1, Int32Array);
            const lx = this._lx = grown(this._lx, count, Float64Array), ly = this._ly = grown(this._ly, count, Float64Array);
            const cell = this._cell = grown(this._cell, count, Int32Array);
            if (skin > 0) {
                const ref = this._ref = grown(this._ref, 2 * count, Float64Array), had = this._mask = grown(this._mask, count, Uint8Array);
                for (let i = 0; i < count; i++) { ref[2 * i] = x[i]; ref[2 * i + 1] = y[i]; had[i] = mask[i]; }
            }

            // A periodic box too small for its cells to hold each neighbour once is one cell, whose atoms all pair. The cells of a
            // large box are at most a few per atom, so a few atoms in a wide box do not pay for its area.
            const most = Math.max(64, Math.ceil(Math.sqrt(4 * count)));
            let nx = Math.max(1, Math.min(most, Math.floor(W * CX$1 / rl))), ny = Math.max(1, Math.min(most, Math.floor(H * CY$1 / rl)));
            const single = (px && nx < 2 * CX$1 + 1) || (py && ny < 2 * CY$1 + 1);
            if (single) nx = ny = 1;
            const first = this._first = grown(this._first, nx * ny + 1, Int32Array).fill(0, 0, nx * ny + 1);
            for (let i = 0; i < count; i++) {
                if (!mask[i]) continue;
                const c = cell[i] = cellIndex(x[i], W, nx, px) * ny + cellIndex(y[i], H, ny, py);
                first[c]++;
            }
            let n = 0;
            for (let c = 0; c <= nx * ny; c++) { const m = first[c]; first[c] = n; n += m; }
            for (let i = 0; i < count; i++) if (mask[i]) order[first[cell[i]]++] = i;
            for (let c = nx * ny; c > 0; c--) first[c] = first[c - 1];
            first[0] = 0;
            for (let a = 0; a < n; a++) { lx[a] = x[order[a]]; ly[a] = y[order[a]]; }
            this.n = n;

            const foldX = px, foldY = py, cw = W / nx, ch = H / ny;
            let partner = this.partner, m = 0;
            start[0] = 0;
            for (let a = 0; a < n; a++) {
                const xa = lx[a], ya = ly[a], c = cell[order[a]], ci = (c / ny) | 0, cj = c - ci * ny;
                if (m + n > partner.length) {
                    partner = new Int32Array(Math.max(2 * partner.length, m + n));
                    partner.set(this.partner);
                    this.partner = partner;
                }
                for (let ox = 0; ox <= CX$1; ox++) {
                    let ax = ci + ox;
                    if (ax >= nx) { if (!foldX || single) break; ax -= nx; }
                    // Cells within the reach in y, given the x distance to the column: a span, and a second one across the edge.
                    const gx = Math.max(0, ox - 1) * cw, ry = single ? 0 : Math.ceil(Math.sqrt(Math.max(0, rl2 - gx * gx)) / ch);
                    let lo = cj - ry, hi = cj + ry, lo2 = 0, hi2 = -1;
                    if (lo < 0) { if (foldY) { lo2 = ny + lo; hi2 = ny - 1; } lo = 0; }
                    if (hi >= ny) { if (foldY) { lo2 = 0; hi2 = hi - ny; } hi = ny - 1; }
                    for (let span = 0; span < 2; span++) {
                        const l = span ? lo2 : lo, h = span ? hi2 : hi;
                        if (h < l) continue;
                        const base = ax * ny, end = first[base + h + 1];
                        for (let b = ox === 0 ? Math.max(a + 1, first[base + l]) : first[base + l]; b < end; b++) {
                            let dx = xa - lx[b], dy = ya - ly[b];
                            if (foldX && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                            if (foldY && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                            if (dx * dx + dy * dy < rl2) partner[m++] = order[b];
                        }
                    }
                }
                start[a + 1] = m;
            }
        }
    }

    // The neighbour pairs of a pair force: rows within the cutoff plus a skin, kept until an atom has moved half the skin.
    // mask says which atoms take part, in both calls; an atom that joins it later makes the list rebuild.
    class VerletList {
        constructor() {
            this.rebuilds = 0;
            this._rows = new PairRows();
            this._scan = null;
            this._aside = null;
        }

        invalidate() { this._rows.stale = true; }

        // The rows for a force evaluation, brought up to date. Without a skin they are built on every call.
        update(store, sim, reach, skin, mask) {
            if (!(skin > 0)) return this._fresh(store, sim, reach, mask);
            if (!this._rows.valid(store, sim, reach, skin, mask)) {
                this._keepAside(sim.topology);
                this._rows.build(store, sim, reach, skin, mask);
                this.rebuilds++;
            }
            return this._rows;
        }

        // Rows to read energies from: the list where it is valid, else a scan that leaves it alone, so that reading an
        // energy never changes the steps after it.
        read(store, sim, reach, skin, mask) {
            return skin > 0 && this._rows.valid(store, sim, reach, skin, mask) ? this._rows : this._fresh(store, sim, reach, mask);
        }

        _fresh(store, sim, reach, mask) {
            const rows = this._scan ??= new PairRows();
            rows.build(store, sim, reach, 0, mask);
            return rows;
        }

        // Rows rebuilt inside a topology transaction leave those of the state before it aside, and a rollback takes them up
        // again, so the steps after it are those of a simulation that never began the transaction.
        _keepAside(top) {
            const a = this._aside ??= { rows: new PairRows(), tx: -1, kept: false };
            if (!top?._tx || a.kept) return;
            this._trade();
            a.tx = top._txCount;
            a.kept = true;
        }

        closed(id, rolledBack) {
            const a = this._aside;
            if (!a?.kept || a.tx !== id) return;
            if (rolledBack) {
                const stale = this._rows.stale;
                this._trade();
                this._rows.stale ||= stale;
            }
            a.kept = false;
        }

        _trade() { const a = this._aside, rows = this._rows; this._rows = a.rows; a.rows = rows; }
    }

    // The pair forces' blend correction (topology.setBlend). A blended atom i of species A, blend species B and weight w
    // interacts with a partner j as (1 - w) U(A, j) + w U(B, j), and with a blended partner bilinearly; the main kernel has
    // added U(A, j), so this adds the rest. Charges are not blended. The force supplies, on its own type tables,
    // _blendType(name) (-1 for a species it has no type for), _blendScale(i, j) (the pair's special weight, 0 to leave it
    // out as the main kernel does) and _blendPair(ta, tb, d2, i, j, energy) (for a pair of types, both >= 0, at d2 > 0: with
    // energy its energy, else the force over r).
    class BlendPartners {
        constructor() {
            this.start = new Int32Array(9);
            this.list = new Int32Array(256);
            this.slot = new Int32Array(0);
            this.tB = new Int32Array(8);
            this._ref = new Float64Array(16);
            this._stamp = new Float64Array(6).fill(NaN);
            this._sum = 0;
        }

        // Whether the stamp differs from the one at the last build, which keeps it.
        stale(a, b, c, d, e, f) {
            const s = this._stamp;
            if (s[0] === a && s[1] === b && s[2] === c && s[3] === d && s[4] === e && s[5] === f) return false;
            s[0] = a; s[1] = b; s[2] = c; s[3] = d; s[4] = e; s[5] = f;
            return true;
        }

        // Whether a blended atom has moved more than sqrt(lim2) since the build.
        moved(store, sim, top, lim2) {
            const { x, y } = store, ref = this._ref, atoms = top._blendAtoms, W = sim.width, H = sim.height;
            const px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
            for (let k = 0, m = top._blendCount; k < m; k++) {
                let dx = x[atoms[k]] - ref[2 * k], dy = y[atoms[k]] - ref[2 * k + 1];
                if (px) dx -= W * Math.round(dx / W);
                if (py) dy -= H * Math.round(dy / H);
                if (dx * dx + dy * dy > lim2) return true;
            }
            return false;
        }

        // For each blended atom, the atoms within r of it in index order: the blended ones and those keep(j) passes (all
        // without keep).
        build(store, sim, top, r, keep = null) {
            const { x, y, count } = store, m = top._blendCount, atoms = top._blendAtoms, r2 = r * r;
            const W = sim.width, H = sim.height, hW = 0.5 * W, hH = 0.5 * H, px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
            if (this.slot.length < count) this.slot = new Int32Array(Math.max(count, 2 * this.slot.length));
            if (this.start.length < m + 1) this.start = new Int32Array(2 * m + 1);
            if (this._ref.length < 2 * m) this._ref = new Float64Array(4 * m);
            const slot = this.slot.fill(-1, 0, count), start = this.start, ref = this._ref;
            for (let k = 0; k < m; k++) slot[atoms[k]] = k;
            let n = 0;
            for (let k = 0; k < m; k++) {
                const i = atoms[k], xi = x[i], yi = y[i];
                start[k] = n; ref[2 * k] = xi; ref[2 * k + 1] = yi;
                for (let j = 0; j < count; j++) {
                    if (j === i || (keep && slot[j] < 0 && !keep(j))) continue;
                    let dx = xi - x[j];
                    if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                    if (dx * dx >= r2) continue;
                    let dy = yi - y[j];
                    if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                    if (dx * dx + dy * dy >= r2) continue;
                    if (n >= this.list.length) { const l = new Int32Array(2 * this.list.length); l.set(this.list); this.list = l; }
                    this.list[n++] = j;
                }
            }
            start[m] = n;
        }

        // Adds the correction's forces to fx and fy when given, else returns its energy. typeOf: the atoms' present types;
        // r2max: the square of the largest cutoff.
        correct(store, sim, top, force, typeOf, r2max, fx, fy) {
            const { x, y } = store, W = sim.width, H = sim.height, hW = 0.5 * W, hH = 0.5 * H;
            const px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
            const m = top._blendCount, atoms = top._blendAtoms, w = top._blendW, names = top._blendSpecies;
            if (this.tB.length < m) this.tB = new Int32Array(2 * m);
            const tB = this.tB, { start, list, slot } = this, energy = !fx;
            for (let k = 0; k < m; k++) tB[k] = force._blendType(names[k]);
            let e = 0;
            for (let k = 0; k < m; k++) {
                const wi = w[k];
                if (wi === 0) continue;
                const i = atoms[k], ai = typeOf[i], bi = tB[k];
                for (let p = start[k], end = start[k + 1]; p < end; p++) {
                    const j = list[p], l = slot[j], wj = l >= 0 ? w[l] : 0;
                    if (wj > 0 && l < k) continue;
                    let dx = x[i] - x[j], dy = y[i] - y[j];
                    if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                    if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                    const d2 = dx * dx + dy * dy;
                    if (d2 === 0 || d2 >= r2max) continue;
                    const s = force._blendScale(i, j);
                    if (s === 0) continue;
                    const aj = typeOf[j];
                    this._sum = 0;
                    if (wj === 0) {
                        this._term(force, -wi, ai, aj, d2, i, j, energy);
                        this._term(force, wi, bi, aj, d2, i, j, energy);
                    } else {
                        const bj = tB[l];
                        this._term(force, wi * wj - wi - wj, ai, aj, d2, i, j, energy);
                        this._term(force, wi * (1 - wj), bi, aj, d2, i, j, energy);
                        this._term(force, wj * (1 - wi), ai, bj, d2, i, j, energy);
                        this._term(force, wi * wj, bi, bj, d2, i, j, energy);
                    }
                    const g = s * this._sum;
                    if (energy) e += g;
                    else { fx[i] += g * dx; fy[i] += g * dy; fx[j] -= g * dx; fy[j] -= g * dy; }
                }
            }
            return e;
        }

        _term(force, c, ta, tb, d2, i, j, energy) {
            if (c !== 0 && ta >= 0 && tb >= 0) this._sum += c * force._blendPair(ta, tb, d2, i, j, energy);
        }
    }

    // The shared engine of the species pair styles: a table of per-pair entries built from species coefficients, a
    // mixing rule and explicit pairs, a neighbour list (kept between steps with skin > 0), and special-pair weights. A
    // style passes entry(raw, rc) to the constructor and defines force(entry, r2), the force over r, and
    // energy(entry, r2); both are only called for 0 < r2 < entry.rc2. An entry of null is a pair that does not interact. entry also gets the pair's name ('A-B') for error messages.
    // With indexed: true both also get the atoms' indices (entry, r2, i, j), so a style can read per-atom values
    // (store.properties), fetching the arrays in an apply/potentialEnergy override before calling super since growing
    // the store replaces them; the indices are opt-in because passing them slows the pair loop by a few percent.
    class PairForce extends Force {
        constructor({ species = {}, overrides = {}, mix, cutoff, entry, skin = 0, indexed = false }) {
            super();
            if (!Number.isFinite(skin) || skin < 0) throw new RangeError('skin must be finite and non-negative');
            const names = Object.keys(species);
            const n     = names.length;
            overrides   = normalizePairs(overrides, names);

            this._si = Object.fromEntries(names.map((s, i) => [s, i]));
            this._n  = n;
            this._fp = new Array(n * n).fill(null);
            this._rcOf = new Float64Array(n);
            let maxRc = 0;
            for (let i = 0; i < n; i++) {
                for (let j = i; j < n; j++) {
                    const key = pairKey(names[i], names[j]);
                    const raw = key in overrides ? overrides[key] : mix(species[names[i]], species[names[j]], names[i], names[j]);
                    const rc  = cutoff(raw);
                    if (rc > maxRc) maxRc = rc;
                    if (rc > this._rcOf[i]) this._rcOf[i] = rc;
                    if (rc > this._rcOf[j]) this._rcOf[j] = rc;
                    const e = entry(raw, rc, `'${names[i]}-${names[j]}'`);
                    if (e) e.rc2 = rc * rc;
                    this._fp[i * n + j] = e;
                    this._fp[j * n + i] = e;
                }
            }

            this._maxRc   = maxRc;
            this._built   = n;
            this._radius  = maxRc;
            this._indexed = indexed;
            this._typeOf  = null;
            this._mask    = null;
            this._special = new SpecialWeights(['lj']);
            this._list    = new VerletList();
            this.skin     = skin;
            this._blendPartners = null;
            this._blendSpecial = null;
        }

        get rebuilds() { return this._list.rebuilds; }

        // The largest pair cutoff.
        get maxCutoff() { return this._rcOf.reduce((a, b) => Math.max(a, b), this._maxRc); }

        // special: a SpecialPairs (or anything with level(i, j) giving 0 for ordinary pairs, 1 to 3 for 1-2, 1-3 and 1-4
        // pairs and 4 for pairs in one rigid molecule, which are left out); lj: the factors of the three bonded levels.
        // Or a Topology alone, followed on every call: its special() snapshot and its weights.lj.
        setSpecial(special, { lj } = {}) {
            this._special.set(`${this.constructor.name}.setSpecial`, special, { lj });
            return this;
        }

        // The type tables of a force of the same class made for a larger species table (topology.defineSpecies).
        // The list's radius stays the build's largest cutoff while no atom has a species defined later, so an unused species
        // changes neither the list nor the summation order; _types widens it for the species present.
        adoptTypes(from) {
            this._si = from._si; this._n = from._n; this._fp = from._fp; this._rcOf = from._rcOf;
            this._list.invalidate();
        }

        assertRemovable() { if (this._special.special) SpecialPairs.refuseRemoval(this); }

        // Swap-remove reorders indices, so a stored pair list would point at the wrong particles.
        onRemove() { this._list.invalidate(); }

        _transactionClosed(id, rolledBack) { this._list.closed(id, rolledBack); }

        _types(store) {
            const { species, count } = store, si = this._si;
            if (!this._typeOf || this._typeOf.length < count) this._typeOf = new Int32Array(count);
            const typeOf = this._typeOf;
            for (let k = 0; k < count; k++) typeOf[k] = si[species[k]] ?? -1;
            if (this._n > this._built) {
                const built = this._built, rcOf = this._rcOf;
                let r = this._maxRc;
                for (let k = 0; k < count; k++) { const t = typeOf[k]; if (t >= built && rcOf[t] > r) r = rcOf[t]; }
                this._radius = r;
            }
            return typeOf;
        }

        // Which atoms have a species with any interaction.
        _interacting(typeOf, count) {
            const { _fp: fp, _n: n } = this;
            if (!this._mask || this._mask.length < count) this._mask = new Uint8Array(typeOf.length);
            const live = new Uint8Array(n);
            for (let k = 0; k < n * n; k++) if (fp[k]) live[(k / n) | 0] = 1;
            for (let i = 0; i < count; i++) this._mask[i] = typeOf[i] >= 0 ? live[typeOf[i]] : 0;
            return this._mask;
        }

        potentialEnergy(store, sim) {
            const { _fp: fp, _n: n, _indexed: indexed } = this, special = this._special.now(), w = this._special.w?.lj;
            const { x, y, count } = store, typeOf = this._types(store);
            const { n: rows, order, start, partner } = this._list.read(store, sim, this._radius, this.skin, this._interacting(typeOf, count));
            const W = sim.width, H = sim.height, hW = W / 2, hH = H / 2, px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
            let pe = 0;
            for (let a = 0; a < rows; a++) {
                const i = order[a], xi = x[i], yi = y[i], row = typeOf[i] * n;
                for (let k = start[a], end = start[a + 1]; k < end; k++) {
                    const j = partner[k], tj = typeOf[j];
                    if (row < 0 || tj < 0) continue;
                    const p = fp[row + tj];
                    if (!p) continue;
                    let dx = xi - x[j], dy = yi - y[j];
                    if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                    if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                    const d2 = dx * dx + dy * dy;
                    if (d2 === 0 || d2 >= p.rc2) continue;
                    const s = special ? w[special.level(i, j)] : 1;
                    if (s !== 0) pe += s * (indexed ? this.energy(p, d2, i, j) : this.energy(p, d2));
                }
            }
            if (sim.topology?._blendCount) pe += this.blendCorrection(store, sim);
            return pe;
        }

        apply(store, sim) {
            const { _fp: fp, _n: n, _indexed: indexed } = this, special = this._special.now(), w = this._special.w?.lj;
            const { x, y, fx, fy, count } = store, typeOf = this._types(store);
            const { n: rows, order, start, partner } = this._list.update(store, sim, this._radius, this.skin, this._interacting(typeOf, count));
            const W = sim.width, H = sim.height, hW = W / 2, hH = H / 2, px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
            for (let a = 0; a < rows; a++) {
                const i = order[a], xi = x[i], yi = y[i], row = typeOf[i] * n;
                let fxi = 0, fyi = 0;
                for (let k = start[a], end = start[a + 1]; k < end; k++) {
                    const j = partner[k], tj = typeOf[j];
                    if (row < 0 || tj < 0) continue;
                    const p = fp[row + tj];
                    if (!p) continue;
                    let dx = xi - x[j], dy = yi - y[j];
                    if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                    if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                    const d2 = dx * dx + dy * dy;
                    if (d2 === 0 || d2 >= p.rc2) continue;
                    let f = indexed ? this.force(p, d2, i, j) : this.force(p, d2);
                    if (special) {
                        const s = w[special.level(i, j)];
                        if (s === 0) continue;
                        f *= s;
                    }
                    const gx = f * dx, gy = f * dy;
                    fxi += gx; fyi += gy; fx[j] -= gx; fy[j] -= gy;
                }
                fx[i] += fxi; fy[i] += fyi;
            }
            if (sim.topology?._blendCount) this.blendCorrection(store, sim, fx, fy);
        }

        // The pair blends (topology.setBlend), after the main kernel: adds the forces to fx and fy when given, or else
        // returns the energy. The blended atoms' partners come from a scan over all atoms on every call.
        blendCorrection(store, sim, fx = null, fy = null) {
            const top = sim.topology;
            if (!top?._blendCount) return 0;
            const b = this._blendPartners ??= new BlendPartners(), rc = this.maxCutoff;
            this._blendSpecial = this._special.now();
            b.build(store, sim, top, rc);
            return b.correct(store, sim, top, this, this._types(store), rc * rc, fx, fy);
        }

        _blendType(name) { return this._si[name] ?? -1; }

        _blendScale(i, j) {
            const special = this._blendSpecial;
            return special ? this._special.w.lj[special.level(i, j)] : 1;
        }

        _blendPair(ta, tb, d2, i, j, energy) {
            const p = this._fp[ta * this._n + tb];
            if (!p || d2 >= p.rc2) return 0;
            if (this._indexed) return energy ? this.energy(p, d2, i, j) : this.force(p, d2, i, j);
            return energy ? this.energy(p, d2) : this.force(p, d2);
        }
    }

    // Lennard-Jones 12-6 pair potential with shifted potential (V(rc) = 0).
    // f = 24ε/r² [2(σ/r)¹² − (σ/r)⁶], folding 1/r into the unit vector
    class LJForce extends PairForce {
        constructor(options = {}) {
            rejectUnknown('LJForce', options, ['species', 'cutoffMult', 'cutoff', 'minDistMult', 'overrides', 'skin']);
            const { species = {}, cutoffMult = 2.5, cutoff = null, minDistMult = 0.5, overrides = {}, skin = 0 } = options;
            for (const [name, sp] of Object.entries(species)) {
                rejectUnknown(`LJForce species '${name}'`, sp, ['epsilon', 'sigma', 'mass', 'q', 'radius']);
                if (!Number.isFinite(sp.epsilon) || sp.epsilon < 0) throw new RangeError(`LJForce species '${name}': epsilon must be finite and non-negative`);
                if (!Number.isFinite(sp.sigma) || sp.sigma <= 0) throw new RangeError(`LJForce species '${name}': sigma must be finite and positive`);
            }
            super({
                species, overrides, skin, mix: ljMix,
                cutoff: raw => cutoff ?? cutoffMult * raw.sigma,
                entry: (raw, rc) => {
                    if (raw.epsilon === 0) return null;
                    const minD = minDistMult * raw.sigma;
                    // Shifted potential: subtract V(rc) so energy → 0 continuously at cutoff.
                    const src  = raw.sigma / rc;
                    const src6 = (src * src * src) * (src * src * src);
                    return {
                        sigma2:  raw.sigma * raw.sigma,
                        f24:     24 * raw.epsilon,
                        minD2:   minD * minD,
                        V_shift: 4 * raw.epsilon * (src6 * src6 - src6),
                    };
                },
            });
        }

        force(p, d2) {
            const d2eff = d2 < p.minD2 ? p.minD2 : d2;
            const sr    = p.sigma2 / d2eff;
            const sr3   = sr * sr * sr;
            const sr6   = sr3 * sr3;
            return p.f24 / d2eff * (2 * sr6 - sr3);
        }

        energy(p, d2) {
            const d2eff = d2 < p.minD2 ? p.minD2 : d2;
            const sr    = p.sigma2 / d2eff;
            const sr3   = sr * sr * sr;
            const sr6   = sr3 * sr3;
            return (p.f24 / 6) * (sr6 - sr3) - p.V_shift; // 4ε[(σ/r)¹²-(σ/r)⁶] - V(rc)
        }
    }

    // Morse pair potential: softer repulsion than LJ, asymmetric well, shifted so V(rc) = 0.
    // V(r) = De[(1 - e^{-a(r-re)})² - 1],  F = -dV/dr projected along pair vector
    class MorseForce extends PairForce {
        constructor(options = {}) {
            rejectUnknown('MorseForce', options, ['species', 'cutoffMult', 'cutoff', 'minDistMult', 'overrides', 'skin']);
            const { species = {}, cutoffMult = 4.0, cutoff = null, minDistMult = 0.3, overrides = {}, skin = 0 } = options;
            for (const [name, sp] of Object.entries(species)) rejectUnknown(`MorseForce species '${name}'`, sp, ['De', 're', 'a', 'mass', 'q', 'radius']);
            const morse = (p, d) => { const t = 1 - Math.exp(-p.a * (d - p.re)); return p.De * (t * t - 1); };
            super({
                species, overrides, skin, mix: morseMix,
                cutoff: raw => cutoff ?? raw.re * cutoffMult,
                entry: (raw, rc) => {
                    const minD = minDistMult * raw.re;
                    return { De: raw.De, re: raw.re, a: raw.a, minD2: minD * minD, a2De: 2 * raw.a * raw.De, shift: morse(raw, rc) };
                },
            });
            this._morse = morse;
        }

        force(p, d2) {
            const d     = Math.sqrt(d2 < p.minD2 ? p.minD2 : d2);
            const eterm = Math.exp(-p.a * (d - p.re));
            return -p.a2De * (1 - eterm) * eterm / d;
        }

        energy(p, d2) {
            return this._morse(p, Math.sqrt(d2 < p.minD2 ? p.minD2 : d2)) - p.shift;
        }
    }

    // Buckingham pair potential, shifted so V(rc) = 0: V(r) = A exp(-r/rho) - C/r^6. It has no mixing rule, so every
    // pair of different species must be given in overrides.
    class BuckinghamForce extends PairForce {
        constructor(options = {}) {
            rejectUnknown('BuckinghamForce', options, ['species', 'cutoff', 'overrides', 'skin']);
            const { species = {}, cutoff, overrides = {}, skin = 0 } = options;
            positive$2('BuckinghamForce cutoff', cutoff);
            for (const [name, sp] of Object.entries(species)) rejectUnknown(`BuckinghamForce species '${name}'`, sp, ['A', 'rho', 'C', 'mass', 'q', 'radius']);
            const U = (p, r) => p.A * Math.exp(-r / p.rho) - p.C / r ** 6;
            super({
                species, overrides, skin, cutoff: () => cutoff,
                mix: (a, b, na, nb) => {
                    if (na === nb) return a;
                    throw new RangeError(`BuckinghamForce: the '${na}-${nb}' pair has no mixing rule; give it explicitly`);
                },
                entry: (raw, rc, pair) => {
                    const where = `BuckinghamForce ${pair}`;
                    rejectUnknown(where, raw, ['A', 'rho', 'C', 'mass', 'q', 'radius']);
                    finite$2(`${where} A`, raw.A); positive$2(`${where} rho`, raw.rho); nonNegative$1(`${where} C`, raw.C);
                    return { A: raw.A, rho: raw.rho, C: raw.C, shift: U(raw, rc) };
                },
            });
            this._U = U;
        }

        force(p, d2) {
            const r = Math.sqrt(d2);
            return (p.A / p.rho * Math.exp(-r / p.rho) - 6 * p.C / (d2 * d2 * d2 * r)) / r;
        }

        energy(p, d2) { return this._U(p, Math.sqrt(d2)) - p.shift; }
    }

    // Screened Coulomb (Yukawa) pair potential, shifted so V(rc) = 0: V(r) = A exp(-kappa r) / r, with A mixed
    // geometrically.
    class YukawaForce extends PairForce {
        constructor(options = {}) {
            rejectUnknown('YukawaForce', options, ['species', 'kappa', 'cutoff', 'overrides', 'skin']);
            const { species = {}, kappa, cutoff, overrides = {}, skin = 0 } = options;
            nonNegative$1('YukawaForce kappa', kappa);
            positive$2('YukawaForce cutoff', cutoff);
            for (const [name, sp] of Object.entries(species)) rejectUnknown(`YukawaForce species '${name}'`, sp, ['A', 'mass', 'q', 'radius']);
            super({
                species, overrides, skin, cutoff: () => cutoff,
                mix: (a, b) => ({ A: Math.sign(a.A * b.A) * Math.sqrt(Math.abs(a.A * b.A)) }),
                entry: (raw, rc, pair) => {
                    rejectUnknown(`YukawaForce ${pair}`, raw, ['A', 'mass', 'q', 'radius']);
                    finite$2(`YukawaForce ${pair} A`, raw.A);
                    return { A: raw.A, shift: raw.A * Math.exp(-kappa * rc) / rc };
                },
            });
            this.kappa = kappa;
        }

        force(p, d2) {
            const r = Math.sqrt(d2);
            return p.A * Math.exp(-this.kappa * r) * (this.kappa * r + 1) / (d2 * r);
        }

        energy(p, d2) {
            const r = Math.sqrt(d2);
            return p.A * Math.exp(-this.kappa * r) / r - p.shift;
        }
    }

    // Soft cosine repulsion, zero at the cutoff: V(r) = A (1 + cos(pi r / rc)), with A mixed geometrically. It stays
    // finite at r = 0, so it can push overlapping atoms apart.
    class SoftForce extends PairForce {
        constructor(options = {}) {
            rejectUnknown('SoftForce', options, ['species', 'cutoff', 'overrides', 'skin']);
            const { species = {}, cutoff, overrides = {}, skin = 0 } = options;
            positive$2('SoftForce cutoff', cutoff);
            for (const [name, sp] of Object.entries(species)) rejectUnknown(`SoftForce species '${name}'`, sp, ['A', 'mass', 'q', 'radius']);
            super({
                species, overrides, skin, cutoff: () => cutoff,
                mix: (a, b) => ({ A: Math.sign(a.A * b.A) * Math.sqrt(Math.abs(a.A * b.A)) }),
                entry: (raw, rc, pair) => {
                    rejectUnknown(`SoftForce ${pair}`, raw, ['A', 'mass', 'q', 'radius']);
                    finite$2(`SoftForce ${pair} A`, raw.A);
                    return { A: raw.A, k: Math.PI / rc };
                },
            });
        }

        force(p, d2) {
            const r = Math.sqrt(d2);
            return p.A * p.k * Math.sin(p.k * r) / r;
        }

        energy(p, d2) { return p.A * (1 + Math.cos(p.k * Math.sqrt(d2))); }
    }

    function erfc(x) {
        if (x < 0) return 2 - erfc(-x);
        if (x === 0) return 1;
        if (x < 2.5) {
            let term = x, sum = x;
            for (let n = 1; n < 80; n++) {
                term *= -x * x / n;
                const t = term / (2 * n + 1);
                sum += t;
                if (Math.abs(t) < 1e-17 * Math.abs(sum)) break;
            }
            return 1 - 2 / Math.sqrt(Math.PI) * sum;
        }
        let f = 0;
        for (let k = 60; k >= 1; k--) f = k / 2 / (x + f);
        return Math.exp(-x * x) / Math.sqrt(Math.PI) / (x + f);
    }

    // The tables are uniform in r^2, so their default size grows with the cutoff past 20 (A in the real styles): consecutive
    // r^2 then stay at most 400 / 16384 apart, where linear interpolation of the 1/r^3 force is within 3e-4 at r = 1 and the
    // force within that of the energy's gradient. A cutoff up to 20 keeps 16384 entries; past 226, which would need more
    // than 2^21, the default is refused. A smoother kernel gives its own size and the squared cutoff it is enough for.
    const MAX_SIZE = 2 ** 21;
    function tableSizeFor(cutoff, where, { size = 16384, rc2 = 400 } = {}) {
        const n = Math.max(size, Math.ceil(cutoff * cutoff / rc2 * size));
        if (n > MAX_SIZE) throw new RangeError(`${where}: a cutoff of ${cutoff} needs a table of ${n} entries for accurate forces, more than the ${MAX_SIZE} allowed; use a cutoff of at most ${Math.floor(Math.sqrt(MAX_SIZE / size * rc2))}, or give tableSize`);
        return n;
    }

    // Damped shifted force 1/r Coulomb (Fennell and Gezelter, J. Chem. Phys. 124, 234104, 2006):
    // U(r) = C [erfc(a r)/r - erfc(a rc)/rc + F(rc) (r - rc)], zero energy and force at rc.
    // Energy and force/r are tabulated against r^2 with zeroed tails, so a pair loop needs no sqrt or erfc and no cutoff branch.
    class DSFKernel {
        constructor({ cutoff = 6, alpha = 2 / cutoff, coupling = COULOMB_K, tableSize, rMin = 0.3 } = {}) {
            if (!Number.isFinite(cutoff) || cutoff <= 0) throw new RangeError('cutoff must be finite and positive');
            tableSize ??= tableSizeFor(cutoff, 'DSFKernel');
            if (!Number.isFinite(alpha) || alpha < 0) throw new RangeError('alpha must be finite and non-negative');
            if (!Number.isFinite(coupling) || coupling <= 0) throw new RangeError('coupling must be finite and positive');
            if (!Number.isInteger(tableSize) || tableSize < 16) throw new RangeError('tableSize must be an integer of at least 16');
            this.rc = cutoff;
            this.rc2 = cutoff * cutoff;
            this.alpha = alpha;
            this.C = coupling;
            this.n = tableSize;
            this.rMin = rMin;
            const sp = 2 / Math.sqrt(Math.PI);
            const forceAt = r => erfc(alpha * r) / (r * r) + sp * alpha * Math.exp(-alpha * alpha * r * r) / r;
            this.Fc = forceAt(cutoff);
            this.Uc = erfc(alpha * cutoff) / cutoff;
            this.table = new Float64Array(tableSize + 2);
            this.eTable = new Float64Array(tableSize + 2);
            for (let k = 0; k <= tableSize; k++) {
                const r = Math.max(Math.sqrt(k / tableSize * this.rc2), rMin);
                this.table[k] = coupling * (forceAt(r) - this.Fc) / r;
                this.eTable[k] = this.energy(r);
            }
            this.table[tableSize] = 0;
            this.eTable[tableSize] = 0;
            this.probe = null;
            // The limit of energy(r) - C / r at r = 0: a charge's interaction with itself beyond the bare Coulomb.
            this.selfLimit = -coupling * (sp * alpha + this.Uc + this.Fc * cutoff);
        }

        energy(r) {
            if (r >= this.rc) return 0;
            return this.C * (erfc(this.alpha * r) / r - this.Uc + this.Fc * (r - this.rc));
        }

        energyR2(r2) {
            const u = r2 / this.rc2 * this.n, k = u | 0;
            if (k >= this.n) return 0;
            return this.eTable[k] + (this.eTable[k + 1] - this.eTable[k]) * (u - k);
        }

        fOverR(r2) {
            const u = r2 / this.rc2 * this.n, k = u | 0;
            if (k >= this.n) return 0;
            return this.table[k] + (this.table[k + 1] - this.table[k]) * (u - k);
        }
    }

    // Real-space Coulomb pairs within kernel.rc for any Simulation, through a neighbour list (kept between steps
    // with skin > 0) and the minimum image (needs rc below half of each periodic box length). exclude(i, j) marks pairs left out of the real-space
    // sum; with a kernel that has exclusion tables (EwaldKernel) they get its correction instead, which assumes
    // excluded pairs lie within rc of each other, as atoms of one molecule do.
    class CoulombPairForce extends Force {
        constructor({ kernel, exclude = null, skin = 0 }) {
            super();
            if (!Number.isFinite(skin) || skin < 0) throw new RangeError('skin must be finite and non-negative');
            this.kernel = kernel;
            this.exclude = exclude;
            this.skin = skin;
            this._list = new VerletList();
            this._charged = null;
            this._special = new SpecialWeights(['coul', 'lj']);
        }

        // special: a SpecialPairs; coul and lj: the weights of its 1-2, 1-3 and 1-4 levels. As LAMMPS coul/dsf and
        // coul/long, a special pair gets the kernel's term less (1 - coul) times the bare Coulomb; with coul 0 it is left
        // out when its lj weight is 0 too, and with exclusion tables (EwaldKernel) corrected as an exclusion whatever its lj
        // weight, as PackedPairForce does. Or a Topology alone, followed on every call: its special() snapshot and its
        // weights.
        setSpecial(special, { coul, lj = coul } = {}) {
            this._special.set('CoulombPairForce.setSpecial', special, { coul, lj });
            return this;
        }

        // Charges are read per atom, so a species defined later changes nothing here.
        adoptTypes() {}

        // Pair blends leave the charges alone (a Switch interpolates them with setCharge), so there is nothing to correct,
        // and a simulation with no other pair force refuses setBlend.
        blendsSpecies = false;

        blendCorrection() { return 0; }

        assertRemovable() { if (this._special.special) SpecialPairs.refuseRemoval(this); }

        get rebuilds() { return this._list.rebuilds; }

        onRemove() { this._list.invalidate(); }

        _transactionClosed(id, rolledBack) { this._list.closed(id, rolledBack); }

        // Which atoms are charged.
        _mask({ charge, count }) {
            if (!this._charged || this._charged.length < count) this._charged = new Uint8Array(charge.length);
            for (let i = 0; i < count; i++) this._charged[i] = charge[i] !== 0 ? 1 : 0;
            return this._charged;
        }

        // Adds the forces to fx and fy when given, and returns the energy otherwise.
        _sum(store, sim, rows, fx, fy) {
            const { x, y, charge } = store, { kernel: k, exclude } = this, { rc2, C } = k, corrected = !!k.exclusionFOverR;
            const special = this._special.now(), wc = this._special.w?.coul, wl = this._special.w?.lj, plain = !special && !exclude;
            const W = sim.width, H = sim.height, hW = W / 2, hH = H / 2, px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
            const { n, order, start, partner } = rows;
            let e = 0;
            for (let a = 0; a < n; a++) {
                const i = order[a], xi = x[i], yi = y[i], qi = charge[i];
                let fxi = 0, fyi = 0;
                for (let p = start[a], end = start[a + 1]; p < end; p++) {
                    const j = partner[p];
                    let dx = xi - x[j], dy = yi - y[j];
                    if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                    if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                    const r2 = dx * dx + dy * dy;
                    let excluded = false, s = 1;
                    if (!plain) {
                        const level = special ? special.level(i, j) : 0;
                        if ((level && wc[level] === 0 && (corrected || wl[level] === 0)) || (exclude && exclude(i, j))) {
                            if (!corrected) continue;
                            excluded = true;
                        } else if (level) s = wc[level];
                    }
                    if (!excluded && r2 >= rc2) continue;
                    const qq = qi * charge[j];
                    if (!fx) {
                        e += qq * (excluded ? k.exclusionEnergyR2(r2) : k.energyR2(r2) - (s === 1 ? 0 : (1 - s) * C / Math.sqrt(r2)));
                        continue;
                    }
                    const f = qq * (excluded ? k.exclusionFOverR(r2) : k.fOverR(r2) - (s === 1 ? 0 : (1 - s) * C / (r2 * Math.sqrt(r2))));
                    const gx = f * dx, gy = f * dy;
                    fxi += gx; fyi += gy; fx[j] -= gx; fy[j] -= gy;
                }
                if (fx) { fx[i] += fxi; fy[i] += fyi; }
            }
            return e;
        }

        apply(store, sim) {
            checkCutoff(sim, this.kernel.rc, 'CoulombPairForce');
            this._sum(store, sim, this._list.update(store, sim, this.kernel.rc, this.skin, this._mask(store)), store.fx, store.fy);
        }

        potentialEnergy(store, sim) {
            checkCutoff(sim, this.kernel.rc, 'CoulombPairForce');
            return this._sum(store, sim, this._list.read(store, sim, this.kernel.rc, this.skin, this._mask(store)), null, null);
        }
    }

    // Marsaglia and Tsang (2000), shape a >= 1.
    function randGamma(rng, a) {
        const randG = rng.gaussian;
        const d = a - 1 / 3, c = 1 / Math.sqrt(9 * d);
        for (;;) {
            let g, v;
            do { g = randG(); v = 1 + c * g; } while (v <= 0);
            v = v * v * v;
            const u = rng.random();
            if (u < 1 - 0.0331 * g * g * g * g) return d * v;
            if (Math.log(u) < 0.5 * g * g + d * (1 - v + Math.log(v))) return d * v;
        }
    }

    function sumSquaredGaussians(rng, n) {
        if (n >= 2) return 2 * randGamma(rng, n / 2);
        let sum = 0;
        for (let k = 0; k < n; k++) { const g = rng.gaussian(); sum += g * g; }
        return sum;
    }

    // Stochastic velocity rescaling (Bussi, Donadio and Parrinello, J. Chem. Phys. 126, 014101, 2007): the factor
    // that takes kinetic energy K of nf degrees of freedom one step of length c = exp(-dt / tau) towards kT.
    function rescaleFactor(rng, K, nf, kT, c) {
        if (nf <= 0 || !(K > 0)) return 1;
        const Kt = 0.5 * nf * kT, r = rng.gaussian();
        const Knew = K + (1 - c) * (Kt * (sumSquaredGaussians(rng, nf - 1) + r * r) / nf - K) + 2 * r * Math.sqrt(K * Kt / nf * (1 - c) * c);
        return Knew > 0 ? Math.sqrt(Knew / K) : 0;
    }

    // Stochastic velocity rescaling (Bussi, Donadio and Parrinello 2007): every velocity of a channel is scaled by one
    // factor drawn so that the kinetic energy samples the canonical distribution, relaxing with time constant tau (fs).
    // partition 'channel' draws one factor per channel; 'all' one for all its channels together. Global by design: heat
    // made in one place is removed everywhere; RegionalCSVRThermostat removes it where it is made.
    class CSVRThermostat extends Thermostat {
        constructor({ tau = 100, partition = 'channel', ...options } = {}) {
            super(options);
            this.conservesMomentum = true;
            this.perChannel = partition === 'channel';
            if (!(tau > 0)) throw new RangeError('CSVRThermostat: tau must be positive');
            if (partition !== 'channel' && partition !== 'all') throw new RangeError(`CSVRThermostat: partition must be 'channel' or 'all', got ${partition}`);
            this.tau = tau;
            this.partition = partition;
        }

        apply(channels, dt, sim) {
            const kBT = KB * this.temperature * FORCE_CONV, c = Math.exp(-dt / this.tau);
            if (this.partition === 'all') {
                let K = 0, dof = 0;
                for (const ch of channels) { K += ch.kinetic(); dof += this.dof(ch, sim); }
                const f = rescaleFactor(this.rng, K, dof, kBT, c);
                for (const ch of channels) scale(ch, f);
                return;
            }
            for (const ch of channels) scale(ch, rescaleFactor(this.rng, ch.kinetic(), this.dof(ch, sim), kBT, c));
        }
    }

    function scale({ slot, v }, f, keep = null) {
        if (f === 1) return;
        for (let e = 0; e < slot.length; e++) {
            if (keep && !keep[e]) continue;
            for (const comp of v) comp[slot[e]] *= f;
        }
    }

    // CSVR in slabs of width `region` (Å) along `axis`: each channel's entries are binned by position (a body's centre for
    // its channels), adjacent bins are merged left to right until each holds at least minDof degrees of freedom, and each
    // merged bin gets its own factor, with the degrees of freedom of its atoms less the holonomic constraints inside it. Heat made in one slab is removed there, not from the whole box, while each slab
    // still samples the canonical distribution. A slab with no entries is skipped.
    class RegionalCSVRThermostat extends Thermostat {
        constructor({ tau = 100, region = 20, axis = 'x', minDof = 10, ...options } = {}) {
            super(options);
            if (!(tau > 0)) throw new RangeError('RegionalCSVRThermostat: tau must be positive');
            if (!(region > 0)) throw new RangeError('RegionalCSVRThermostat: region must be positive');
            if (axis !== 'x' && axis !== 'y') throw new RangeError(`RegionalCSVRThermostat: axis must be 'x' or 'y', got ${axis}`);
            if (!Number.isInteger(minDof) || minDof <= 0) throw new RangeError('RegionalCSVRThermostat: minDof must be a positive integer');
            this.tau = tau;
            this.region = region;
            this.axis = axis;
            this.minDof = minDof;
        }

        apply(channels, dt, sim) {
            const kBT = KB * this.temperature * FORCE_CONV, c = Math.exp(-dt / this.tau);
            const length = this.axis === 'x' ? sim.width : sim.height;
            const nBins = Math.max(1, Math.ceil(length / this.region));
            for (const ch of channels) {
                const { slot, v, mass } = ch, pos = this.axis === 'x' ? ch.x : ch.y, nc = v.length;
                const bin = new Int32Array(slot.length), K = new Float64Array(nBins), n = new Int32Array(nBins);
                for (let e = 0; e < slot.length; e++) {
                    const j = slot[e], b = Math.min(nBins - 1, Math.max(0, Math.floor(pos[j] / this.region)));
                    bin[e] = b;
                    n[b]++;
                    let s = 0;
                    for (let k = 0; k < nc; k++) s += v[k][j] * v[k][j];
                    K[b] += 0.5 * mass[j] * s;
                }
                // merged[b] is the first bin of the group bin b belongs to
                const merged = new Int32Array(nBins), factor = new Float64Array(nBins).fill(1);
                let start = 0, dof = 0, last = -1;
                for (let b = 0; b < nBins; b++) {
                    dof += n[b] * nc;
                    merged[b] = start;
                    if (dof >= this.minDof) { last = start; start = b + 1; dof = 0; }
                }
                if (start < nBins && last >= 0) for (let b = start; b < nBins; b++) merged[b] = last;
                const groupK = new Float64Array(nBins), groupDof = new Int32Array(nBins);
                for (let b = 0; b < nBins; b++) { groupK[merged[b]] += K[b]; groupDof[merged[b]] += n[b] * nc; }
                const holonomic = ch.name === 'atoms' ? sim.constraints.filter(c => c.holonomic) : [];
                if (holonomic.length) {
                    const binOf = new Map();
                    for (let e = 0; e < slot.length; e++) binOf.set(ch.atom[e], merged[bin[e]]);
                    for (let b = 0; b < nBins; b++) {
                        if (merged[b] !== b || !groupDof[b]) continue;
                        const inside = { has: i => binOf.get(i) === b };
                        for (const c of holonomic) groupDof[b] -= c.dof(inside);
                        groupDof[b] = Math.max(1, groupDof[b]);
                    }
                }
                for (let b = 0; b < nBins; b++) {
                    if (merged[b] === b && groupDof[b] > 0) factor[b] = rescaleFactor(this.rng, groupK[b], groupDof[b], kBT, c);
                }
                for (let e = 0; e < slot.length; e++) {
                    const f = factor[merged[bin[e]]];
                    if (f !== 1) for (let k = 0; k < nc; k++) v[k][slot[e]] *= f;
                }
            }
        }
    }

    const W1 = 1 / (2 - 2 ** (1 / 3));
    const YOSHIDA = [W1, 1 - 2 * W1, W1];

    // Nose-Hoover chain (Martyna, Tuckerman and Klein, Mol. Phys. 87, 1117, 1996): `chain` heat-bath variables, the first
    // coupled to the kinetic energy of its channels and each next one to the one below, which makes the dynamics ergodic
    // where a single variable is not. Deterministic and canonical. Masses Q1 = Nf kBT tau^2 and Qj = kBT tau^2; tau (fs)
    // sets the oscillation period, about 2 pi tau. The chain is propagated over the step in nRespa sub-steps (more when it is driven hard) with the
    // third-order Suzuki-Yoshida weights, so the velocities are scaled once per step by the accumulated factor.
    // The energy it exchanges is stored in the chain, reservoir(), rather than counted as heat.
    class NoseHooverChainThermostat extends Thermostat {
        constructor({ tau = 100, chain = 3, nRespa = 4, ...options } = {}) {
            super(options);
            this.conservesMomentum = true;
            if (!(tau > 0)) throw new RangeError('NoseHooverChainThermostat: tau must be positive');
            if (!Number.isInteger(nRespa) || nRespa <= 0) throw new RangeError('nRespa must be a positive integer');
            if (!Number.isInteger(chain) || chain <= 0) throw new RangeError('chain must be a positive integer');
            this.tau = tau;
            this.nRespa = nRespa;
            this.tallies = false;
            this.eta = new Float64Array(chain);
            this.vEta = new Float64Array(chain);
            this._G = new Float64Array(chain);
            this._Q = new Float64Array(chain);
            this._nf = 0;
            this._kT = 0;
        }

        reservoir() {
            const { eta, vEta, _Q: Q, _nf: nf, _kT: kT } = this;
            let e = nf * kT * eta[0];
            for (let j = 0; j < eta.length; j++) e += 0.5 * Q[j] * vEta[j] * vEta[j] + (j ? kT * eta[j] : 0);
            return e / FORCE_CONV;
        }

        // The first mass and the reservoir follow the degrees of freedom at once, as the next apply would set them.
        followDof(sim) {
            if (!this._nf) return;
            sim.refresh();
            let nf = 0;
            for (const ch of this.channels(sim)) nf += this.dof(ch, sim);
            if (nf <= 0) return;
            this._Q[0] = nf * this._kT * (this.tau * this.tau);
            this._nf = nf;
        }

        apply(channels, dt, sim) {
            let ke2 = 0, nf = 0;
            for (const ch of channels) { ke2 += 2 * ch.kinetic(); nf += this.dof(ch, sim); }
            if (nf <= 0) return;
            const kT = KB * this.temperature * FORCE_CONV;
            const { eta, vEta: v, _G: G, _Q: Q } = this, M = eta.length;

            // T = 0 has no thermostat mass: stop the channels and reset the chain
            if (kT < 1e-30) {
                for (const { slot, v: vel } of channels) for (let e = 0; e < slot.length; e++) for (const comp of vel) comp[slot[e]] = 0;
                eta.fill(0); v.fill(0);
                return;
            }

            const tau2 = this.tau * this.tau;
            Q[0] = nf * kT * tau2;
            for (let j = 1; j < M; j++) Q[j] = kT * tau2;
            this._nf = nf;
            this._kT = kT;

            // A chain driven hard (a sudden heat spike) moves faster than nRespa sub-steps resolve, and its integration
            // diverges; the step is redone with twice the sub-steps until every chain velocity moves it less than 1 per sub-step.
            const eta0 = Float64Array.from(eta), v0 = Float64Array.from(v);
            let n = this.nRespa, scale = this._propagate(n, dt, ke2, nf, kT);
            while (n < 4096 && !this._resolved(n, dt)) {
                eta.set(eta0); v.set(v0);
                n *= 2;
                scale = this._propagate(n, dt, ke2, nf, kT);
            }
            for (const { slot, v: vel } of channels) for (let e = 0; e < slot.length; e++) for (const comp of vel) comp[slot[e]] *= scale;
        }

        _resolved(n, dt) {
            const h = YOSHIDA[1] * dt / n;
            for (const x of this.vEta) if (!(Math.abs(x * h) < 1)) return false;
            return true;
        }

        _propagate(nRespa, dt, ke2, nf, kT) {
            const { eta, vEta: v, _G: G, _Q: Q } = this, M = eta.length;
            G[0] = (ke2 - nf * kT) / Q[0];
            for (let j = 1; j < M; j++) G[j] = (Q[j - 1] * v[j - 1] * v[j - 1] - kT) / Q[j];

            let scale = 1;
            for (let r = 0; r < nRespa; r++) {
                for (const w of YOSHIDA) {
                    const h = w * dt / nRespa;
                    v[M - 1] += G[M - 1] * h / 2;
                    for (let j = M - 2; j >= 0; j--) {
                        const f = Math.exp(-v[j + 1] * h / 4);
                        v[j] = (v[j] * f + G[j] * h / 2) * f;
                    }
                    const s = Math.exp(-v[0] * h);
                    scale *= s;
                    ke2 *= s * s;
                    for (let j = 0; j < M; j++) eta[j] += v[j] * h;
                    G[0] = (ke2 - nf * kT) / Q[0];
                    for (let j = 0; j < M - 1; j++) {
                        const f = Math.exp(-v[j + 1] * h / 4);
                        v[j] = (v[j] * f + G[j] * h / 2) * f;
                        G[j + 1] = (Q[j] * v[j] * v[j] - kT) / Q[j + 1];
                    }
                    v[M - 1] += G[M - 1] * h / 2;
                }
            }
            return scale;
        }
    }

    // Berendsen weak coupling: all its channels' velocities scaled together so the kinetic energy relaxes exponentially
    // towards its target with time constant tau (fs). Smooth and robust for equilibration, but it suppresses the
    // kinetic-energy fluctuations, so it does not sample the canonical ensemble; CSVRThermostat does.
    class BerendsenThermostat extends Thermostat {
        constructor({ tau = 100, ...options } = {}) {
            super(options);
            this.conservesMomentum = true;
            if (!(tau > 0)) throw new RangeError('BerendsenThermostat: tau must be positive');
            this.tau = tau;
        }

        apply(channels, dt, sim) {
            let K = 0, dof = 0;
            for (const ch of channels) { K += ch.kinetic(); dof += this.dof(ch, sim); }
            if (K < 1e-30) return;
            const target = 0.5 * dof * KB * this.temperature * FORCE_CONV;
            // The exact solution of dK/dt = (target - K) / tau, always real and positive
            const decay = Math.exp(-dt / this.tau);
            const lam = Math.sqrt(decay + (1 - decay) * (target / K));
            for (const { slot, v } of channels) for (let e = 0; e < slot.length; e++) for (const comp of v) comp[slot[e]] *= lam;
        }
    }

    // Andersen collisions: each entry of its channels has its velocity redrawn from the Maxwell-Boltzmann distribution
    // with probability nu dt per step (nu in 1/fs). Canonical, but it destroys velocity correlations, so it does not suit
    // transport properties.
    class AndersenThermostat extends Thermostat {
        constructor({ nu = 0.01, ...options } = {}) {
            super(options);
            if (!(nu >= 0)) throw new RangeError('AndersenThermostat: nu must be non-negative');
            this.nu = nu;
        }

        apply(channels, dt) {
            const kBT = KB * this.temperature * FORCE_CONV, p = Math.min(1, this.nu * dt), rng = this.rng;
            for (const { slot, v, mass } of channels) {
                for (let e = 0; e < slot.length; e++) {
                    if (rng.random() >= p) continue;
                    const j = slot[e], sig = Math.sqrt(kBT / mass[j]);
                    for (const comp of v) comp[j] = sig * rng.gaussian();
                }
            }
        }
    }

    function checkWeights(where, { lj, coul }) {
        for (const [key, w] of [['lj', lj], ['coul', coul]]) {
            SpecialPairs.checkWeights(`${where} ${key}`, w);
            if (w.some(v => v !== 0 && v !== 1)) throw new RangeError(`${where}: special ${key} weights must be 0 or 1, got ${w.join(', ')}`);
        }
    }

    // Cells per list radius in x and y; each column of the stencil reaches only the rows within the list radius of it.
    const CX = 3, CY = 6;

    // What a build fills: the packed sites, the lists and what they were built from (_seen: the topology's keys). ljType
    // is not among them: it is the atoms' present types, which a KinematicSite shares.
    const LIST = ['map', 'lx', 'ly', 'xp', 'yp', 'lx0', 'ly0', 'lq', 'lfx', 'lfy', '_lc', '_lt', '_lm', '_lfix', '_lcell', '_lb',
        'cStart', 'fStart', 'lStart', 'cj', 'cs', 'cx', 'fj', 'fs', 'fx', 'lj', 'ls', 'lxs', 'ltp', 'xa', 'xb', 'xsx', 'xsy',
        '_builtType', '_charged', '_mol', '_bonded', '_special', '_wl', '_wc', '_seen', 'n', 'nNear', 'nFar', 'nLJ', 'nX', '_px', '_H', '_W'];
    const blank = v => (ArrayBuffer.isView(v) ? new v.constructor(v.length) : typeof v === 'number' ? 0 : null);

    // DSF Coulomb and shifted-force Lennard-Jones over cell-sorted, packed copies of the sites.
    // Per step the sites are gathered into local arrays in cell order, each site's y is kept unwrapped,
    // and every listed pair carries the periodic y shift found at build time, so the pair loops have no
    // minimum-image branch. Lists are CSR (i-major) Verlet lists, rebuilt when any site has moved more
    // than skin/2. Coulomb pairs inside the cutoff at build are evaluated every step without a distance
    // test. The rest, the skin shell, can only enter the cutoff during the list's life; they are evaluated
    // every shellEvery-th step as an impulse of shellEvery times their force, which keeps the integrator
    // time-reversible (shellEvery = 1 is exact).
    // The LJ force is shifted in force/r, so it is the exact derivative of
    // U(r) - U(rc) + fc (r^2 - rc^2) / 2 with fc = f(rc) the force/r at the cutoff.
    // With a boundary periodic in x, x is handled like y (unwrapped, per-pair shift). Below r = clamp (default sqrt(3) Å)
    // the LJ force is held at its value there.
    // On a topology, pairs within one rigid molecule (level 4) and bonded pairs whose special weight is 0 are left out of
    // the lists; special weights must be 0 or 1. With a kernel that has exclusion tables (EwaldKernel), left-out charged
    // pairs get its correction every step, since the reciprocal sum includes them. LJ types (ljTypes by species name),
    // charges and exclusions are read at each list build, and a topology edit that changes them or a change in atom count
    // rebuilds the lists at the next evaluation. alwaysCharged flags neutral atoms kept in the Coulomb lists because they
    // are charged between builds (electrodes); pairs between two anchored atoms have no LJ while both are fixed and in no
    // rigid body. Atoms added later are not always charged, and are anchored when fixed.
    class PackedPairForce extends Force {
        constructor({ kernel, ljCutoff, skin = 2.0, shellEvery = 1, topology = null, ljTypes = {}, ljPairs = [], alwaysCharged = null, anchored = null, clamp = null }) {
            super();
            // r² = 3 exactly by default: sqrt(3) squared is not 3 in floating point, and the scenes' trajectories use 3.
            this.clamp2 = clamp === null ? 3 : clamp * clamp;
            this.k = kernel;
            this.rcC = kernel.rc;
            this.rcL = ljCutoff;
            this.rcL2 = ljCutoff * ljCutoff;
            this.skin = skin;
            this.shellEvery = shellEvery;
            const names = Object.keys(ljTypes), nt = names.length;
            this._typeOf = new Map(names.map((name, t) => [name, t]));
            this.nt = nt;
            this.a12 = new Float64Array(nt * nt);
            this.a6 = new Float64Array(nt * nt);
            this.fc = new Float64Array(nt * nt);
            const explicit = new Map();
            for (const { types: [a, b], epsilon, sigma } of ljPairs) {
                const ta = this._typeOf.get(a), tb = this._typeOf.get(b);
                if (ta === undefined || tb === undefined) throw new RangeError(`PackedPairForce: ljPairs ${a}-${b} names a species not in ljTypes`);
                explicit.set(ta * nt + tb, { epsilon, sigma });
                explicit.set(tb * nt + ta, { epsilon, sigma });
            }
            for (let i = 0; i < nt; i++) for (let j = 0; j < nt; j++) {
                const m = explicit.get(i * nt + j) ?? ljMix(ljTypes[names[i]], ljTypes[names[j]]);
                const s6 = m.sigma ** 6;
                const a12 = 48 * m.epsilon * s6 * s6, a6 = 24 * m.epsilon * s6;
                this.a12[i * nt + j] = a12;
                this.a6[i * nt + j] = a6;
                this.fc[i * nt + j] = a12 / this.rcL2 ** 7 - a6 / this.rcL2 ** 4;
            }
            this.ljType = new Int32Array(0);
            this.alwaysCharged = alwaysCharged ?? new Uint8Array(0);
            this.anchored = anchored ?? new Uint8Array(0);
            this._flagged = Math.min(this.alwaysCharged.length, this.anchored.length);
            this.topology = null;
            this._seen = { special: -1, species: -1, pos: -1, count: -1 };
            this._charged = new Uint8Array(0);
            this._builtType = new Int32Array(0);
            this._spare = null;
            this._blendPartners = null;
            if (topology) this.setSpecial(topology);
            this.stale = true;
            this.phase = 0;
            this.rebuilds = 0;
            this.buildMs = 0;
            this.n = 0;
            this.nNear = 0; this.nFar = 0; this.nLJ = 0;
            const c = 1 << 15;
            this.cj = new Int32Array(c); this.cs = new Float64Array(c); this.cx = new Float64Array(c);
            this.fj = new Int32Array(c); this.fs = new Float64Array(c); this.fx = new Float64Array(c);
            this.lj = new Int32Array(c); this.ls = new Float64Array(c); this.lxs = new Float64Array(c);
            this.ltp = new Uint16Array(c);
            this.xa = new Int32Array(256); this.xb = new Int32Array(256); this.xsx = new Float64Array(256); this.xsy = new Float64Array(256);
            this.nX = 0;
        }

        // Follows the topology's special pairs and weights, which must be 0 or 1 at every level.
        setSpecial(topology) {
            if (!(topology instanceof Topology)) throw new RangeError('PackedPairForce.setSpecial: give the simulation\'s topology');
            checkWeights('PackedPairForce.setSpecial', topology.weights);
            this.topology = topology;
            this._types(topology.sim.store);
            this.invalidate();
            return this;
        }

        invalidate() { this.stale = true; this._spare = null; }

        // The LJ tables of a force made for a larger species table (topology.defineSpecies). The clamp stays this force's:
        // its default comes from the smallest sigma, and an unused species must not change the system.
        adoptTypes(from) {
            for (const key of ['_typeOf', 'nt', 'a12', 'a6', 'fc']) this[key] = from[key];
            this.invalidate();
        }

        _grow(...names) {
            for (const name of names) {
                const old = this[name], next = new old.constructor(old.length * 2);
                next.set(old);
                this[name] = next;
            }
        }

        _buf(name, Type, length) {
            let b = this[name];
            if (!b || b.length < length) b = this[name] = new Type(Math.max(length, b ? b.length * 2 : 0));
            return b;
        }

        // The moved atom takes the removed one's flags; the topology renumbers its special pairs.
        onRemove(index, last, store) {
            this._flags(store);
            const { alwaysCharged: ac, anchored: an } = this;
            ac[index] = ac[last]; an[index] = an[last];
            ac[last] = 0; an[last] = 0;
            this._flagged = last;
            this.invalidate();
        }

        // An anchored atom set free takes part in LJ again, which the lists leave out.
        onSetFixed() { this.invalidate(); }

        // Atoms added since the flags were last sized: not always charged, anchored as store.fixed.
        _flags(store) {
            const { count, fixed } = store;
            if (this._flagged >= count) return;
            for (const name of ['alwaysCharged', 'anchored']) {
                const old = this[name];
                if (old.length < count) { const next = new Uint8Array(Math.max(count, 2 * old.length)); next.set(old); this[name] = next; }
            }
            for (let i = this._flagged; i < count; i++) { this.alwaysCharged[i] = 0; this.anchored[i] = fixed[i] ? 1 : 0; }
            this._flagged = count;
        }

        // Per-atom LJ type from the species, and from the special snapshot each atom's rigid molecule (its lowest index, -1
        // for none) and whether it has bonded partners whose weights leave the pair out.
        _types(store) {
            const { count, species } = store, typeOf = this._typeOf;
            if (this.ljType.length < count) this.ljType = new Int32Array(Math.max(count, 2 * this.ljType.length));
            const ljType = this.ljType;
            for (let i = 0; i < count; i++) ljType[i] = typeOf.get(species[i]) ?? -1;
            const top = this.topology, special = top?.special() ?? null;
            this._special = special;
            if (!special) return;
            const mol = this._buf('_mol', Int32Array, count), bonded = this._buf('_bonded', Uint8Array, count);
            checkWeights('PackedPairForce', top.weights);
            const { lj, coul } = top.weights, wl = this._wl = [1, ...lj, 0], wc = this._wc = [1, ...coul, 0];
            const out = [false, wl[1] === 0 || wc[1] === 0, wl[2] === 0 || wc[2] === 0, wl[3] === 0 || wc[3] === 0, false];
            const { start, partners, levels } = special;
            for (let i = 0; i < count; i++) {
                let m = -1, b = 0;
                for (let k = start[i], e = start[i + 1]; k < e; k++) {
                    if (levels[k] === 4) { if (m < 0) m = i; if (partners[k] < m) m = partners[k]; }
                    else if (out[levels[k]]) b = 1;
                }
                mol[i] = m; bonded[i] = b;
            }
        }

        // Lists go stale on a change in atom count, or on a topology edit that changes what they were built from: special
        // levels or weights, or an atom's LJ type or whether it is charged. During a transaction the lists of the state
        // before it are kept aside, and a rollback, which gives that state its key back, takes them up again, so the steps
        // after it are those of a simulation that never began the transaction.
        _current(store) {
            const top = this.topology, seen = this._seen;
            if (store.count !== seen.count) { this.stale = true; return; }
            if (!top || this.stale || (top._specialKey === seen.special && top._speciesKey === seen.species)) return;
            const spare = this._spare?._seen;
            if (spare && spare.count === store.count && spare.special === top._specialKey && spare.species === top._speciesKey) {
                this._swap();
                this.ljType.set(this._builtType.subarray(0, store.count));
                return;
            }
            if (top._specialKey === seen.special && top._posKey === seen.pos && this._sameSites(store)) { seen.species = top._speciesKey; return; }
            if (top._tx && this._spare?.tx !== top._txCount) { this._swap(); this._spare.tx = top._txCount; }
            this.stale = true;
        }

        _swap() {
            const spare = this._spare ??= {};
            for (const k of LIST) { const v = this[k]; this[k] = k in spare ? spare[k] : blank(v); spare[k] = v; }
            this._seen ??= { special: -1, species: -1, pos: -1, count: -1 };
        }

        // Whether every atom has the LJ type and the charged flag the lists were built with.
        _sameSites(store) {
            const { count, species, charge } = store, { _typeOf: typeOf, _builtType: built, _charged: charged, alwaysCharged } = this;
            for (let i = 0; i < count; i++) {
                if ((typeOf.get(species[i]) ?? -1) !== built[i] || (charge[i] !== 0 || alwaysCharged[i] ? 1 : 0) !== charged[i]) return false;
            }
            return true;
        }

        build(store, sim) {
            const t0 = performance.now();
            const { x, y, charge, fixed, body, count } = store;
            this._flags(store);
            this._types(store);
            const W = sim.width, H = sim.height, hH = 0.5 * H, hW = 0.5 * W;
            const px = !!sim.boundary?.periodicX, excl = !!this.k.exclusionFOverR;
            const { ljType, alwaysCharged, anchored, nt, _special: special } = this;
            const charged = this._buf('_charged', Uint8Array, count);
            for (let i = 0; i < count; i++) charged[i] = charge[i] !== 0 || alwaysCharged[i] ? 1 : 0;
            this._buf('_builtType', Int32Array, count).set(ljType.subarray(0, count));
            const top = this.topology, seen = this._seen;
            seen.count = count;
            if (top) { seen.special = top._specialKey; seen.species = top._speciesKey; seen.pos = top._posKey; }
            const molId = special ? this._mol : null, bonded = special ? this._bonded : null, wl = this._wl, wc = this._wc;
            const rl = Math.max(this.rcC, this.rcL) + this.skin, rl2 = rl * rl;
            const rC2 = (this.rcC + this.skin) ** 2, rL2 = (this.rcL + this.skin) ** 2;
            if (H < 2.5 * rl) throw new RangeError('height must be at least 2.5 times (cutoff + skin)');
            if (px && W < 2.5 * rl) throw new RangeError('a box periodic in x must be at least 2.5 times (cutoff + skin) wide');
            const nx = Math.max(1, Math.floor(W / (rl / CX))), ny = Math.floor(H / (rl / CY));
            const cw = W / nx, ch = H / ny;
            const reach = this._reach ??= new Int32Array(CX + 1);
            for (let ox = 0; ox <= CX; ox++) {
                const gx = Math.max(0, ox - 1) * cw;
                reach[ox] = Math.min(CY, Math.ceil(Math.sqrt(Math.max(0, rl2 - gx * gx)) / ch));
            }
            const nCells = nx * ny;
            const cellOf = this._buf('_cellOf', Int32Array, count).fill(-1, 0, count);
            const cstart = this._buf('_cstart', Int32Array, nCells + 1).fill(0, 0, nCells + 1);
            let n = 0;
            for (let i = 0; i < count; i++) {
                if (ljType[i] < 0 && charge[i] === 0 && !alwaysCharged[i]) continue;
                const c = cellIndex(x[i], W, nx, px) * ny + cellIndex(y[i], H, ny, true);
                cellOf[i] = c;
                cstart[c + 1]++;
                n++;
            }
            for (let c = 0; c < nx * ny; c++) cstart[c + 1] += cstart[c];
            const fill = this._buf('_fill', Int32Array, nCells);
            for (let c = 0; c < nCells; c++) fill[c] = cstart[c];
            const map = this._buf('map', Int32Array, n);
            for (let i = 0; i < count; i++) if (cellOf[i] >= 0) map[fill[cellOf[i]]++] = i;
            this.n = n;
            this.map = map;
            for (const name of ['lx', 'ly', 'xp', 'yp', 'lx0', 'ly0', 'lq', 'lfx', 'lfy']) this._buf(name, Float64Array, n);
            this.lfx.fill(0, 0, n); this.lfy.fill(0, 0, n);
            const lx = this.lx, ly = this.ly;
            const lc = this._buf('_lc', Uint8Array, n), lt = this._buf('_lt', Int32Array, n), lm = this._buf('_lm', Int32Array, n);
            const lfix = this._buf('_lfix', Uint8Array, n), lcell = this._buf('_lcell', Int32Array, n), lb = this._buf('_lb', Uint8Array, n);
            for (let a = 0; a < n; a++) {
                const m = map[a];
                lx[a] = x[m]; ly[a] = y[m]; this.xp[a] = x[m]; this.yp[a] = y[m]; this.lx0[a] = x[m]; this.ly0[a] = y[m];
                this.lq[a] = charge[m];
                lc[a] = charge[m] !== 0 || alwaysCharged[m] ? 1 : 0;
                lt[a] = ljType[m]; lm[a] = molId ? molId[m] : -1; lb[a] = bonded ? bonded[m] : 0; lfix[a] = anchored[m] && fixed[m] && body[m] < 0 ? 1 : 0; lcell[a] = cellOf[m];
            }
            this._buf('cStart', Int32Array, n + 1); this._buf('fStart', Int32Array, n + 1); this._buf('lStart', Int32Array, n + 1);
            let nC = 0, nF = 0, nL = 0, nX = 0;
            const nearLim = this.rcC * this.rcC;
            for (let a = 0; a < n; a++) {
                const c = lcell[a], ci = (c / ny) | 0, cj = c - ci * ny;
                const xa = lx[a], ya = ly[a], ca = lc[a], ta = lt[a], ma = lm[a], fa = lfix[a], ba = lb[a];
                for (let ox = 0; ox <= CX; ox++) {
                    const yl = cj - reach[ox], yh = cj + reach[ox];
                    let s1l = yl, s1h = yh, s2l = 0, s2h = -1;
                    if (yl < 0) { s1l = 0; s2l = ny + yl; s2h = ny - 1; }
                    else if (yh >= ny) { s1h = ny - 1; s2h = yh - ny; }
                    let ax = ci + ox;
                    if (ax >= nx) { if (!px) continue; ax -= nx; }
                    const base = ax * ny;
                    for (let span = 0; span < 2; span++) {
                        const lo = span ? s2l : s1l, hi = span ? s2h : s1h;
                        if (hi < lo) continue;
                        const bEnd = cstart[base + hi + 1];
                        // Within the own column only later sites pair with a; other columns hold each pair once.
                        for (let b = ox === 0 ? Math.max(a + 1, cstart[base + lo]) : cstart[base + lo]; b < bEnd; b++) {
                            let dx = xa - lx[b], sx = 0;
                            if (px) { if (dx > hW) sx = -W; else if (dx < -hW) sx = W; dx += sx; }
                            if (dx * dx >= rl2) continue;
                            let dy = ya - ly[b], sy = 0;
                            if (dy > hH) sy = -H; else if (dy < -hH) sy = H;
                            dy += sy;
                            const d2 = dx * dx + dy * dy;
                            if (d2 >= rl2) continue;
                            let outC = ma >= 0 && lm[b] === ma, outL = outC;
                            if (ba && lb[b]) {
                                const level = special.level(map[a], map[b]);
                                if (level) { outC = wc[level] === 0; outL = wl[level] === 0; }
                            }
                            if (d2 < rC2 && ca && lc[b] && !outC) {
                                if (d2 < nearLim) {
                                    if (nC >= this.cj.length) this._grow('cj', 'cs', 'cx');
                                    this.cj[nC] = b; this.cs[nC] = sy; if (px) this.cx[nC] = sx; nC++;
                                } else {
                                    if (nF >= this.fj.length) this._grow('fj', 'fs', 'fx');
                                    this.fj[nF] = b; this.fs[nF] = sy; if (px) this.fx[nF] = sx; nF++;
                                }
                            } else if (outC && excl && ca && lc[b]) {
                                if (nX >= this.xa.length) this._grow('xa', 'xb', 'xsx', 'xsy');
                                this.xa[nX] = a; this.xb[nX] = b; this.xsx[nX] = sx; this.xsy[nX++] = sy;
                            }
                            const tb = lt[b];
                            if (d2 < rL2 && ta >= 0 && tb >= 0 && !outL && !(fa && lfix[b])) {
                                if (nL >= this.lj.length) this._grow('lj', 'ls', 'lxs', 'ltp');
                                this.lj[nL] = b; this.ls[nL] = sy; if (px) this.lxs[nL] = sx; this.ltp[nL++] = ta * nt + tb;
                            }
                        }
                    }
                }
                this.cStart[a + 1] = nC; this.fStart[a + 1] = nF; this.lStart[a + 1] = nL;
            }
            this.nNear = nC; this.nFar = nF; this.nLJ = nL; this.nX = nX;
            this._px = px;
            this.stale = false;
            this.rebuilds++;
            this.buildMs += performance.now() - t0;
        }

        _gather(store, sim) {
            const { x, y, charge } = store, { map, lx, ly, xp, yp, lx0, ly0, lq, lfx, lfy, n } = this;
            const H = sim.height, hh = 0.5 * H, W = sim.width, hw = 0.5 * W, lim = 0.25 * this.skin * this.skin;
            const px = !!sim.boundary?.periodicX;
            let moved = false;
            if (px) {
                for (let a = 0; a < n; a++) {
                    const xx = x[map[a]];
                    let e = xx - xp[a];
                    if (e > hw) e -= W; else if (e < -hw) e += W;
                    lx[a] += e;
                    xp[a] = xx;
                }
            }
            for (let a = 0; a < n; a++) {
                const m = map[a];
                if (!px) lx[a] = x[m];
                const yy = y[m];
                let d = yy - yp[a];
                if (d > hh) d -= H; else if (d < -hh) d += H;
                ly[a] += d;
                yp[a] = yy;
                lq[a] = charge[m];
                lfx[a] = 0; lfy[a] = 0;
                const ex = lx[a] - lx0[a], ey = ly[a] - ly0[a];
                if (ex * ex + ey * ey > lim) moved = true;
            }
            return moved;
        }

        _prepare(store, sim) {
            this._current(store);
            if (this.stale || sim.height !== this._H || sim.width !== this._W) {
                this._H = sim.height;
                this._W = sim.width;
                this.build(store, sim);
            } else if (this._gather(store, sim)) {
                this.build(store, sim);
            }
        }

        // Near pairs are almost all inside the cutoff and the table is zero beyond it, so their loop stays
        // branch-free; most far pairs are still beyond the cutoff, so the far loop skips them.
        _coulomb(start, jj, ss, xs, outX, outY, skipBeyond, weight = 1) {
            const { lx, ly, lq, n } = this;
            const tab = this.k.table, tn = this.k.n, scale = tn / this.k.rc2;
            for (let a = 0; a < n; a++) {
                const qa = weight * lq[a];
                if (qa === 0) continue;
                const xa = lx[a], ya = ly[a];
                let fxa = 0, fya = 0;
                for (let p = start[a], e = start[a + 1]; p < e; p++) {
                    const b = jj[p];
                    const dx = xa - lx[b] + xs[p], dy = ya - ly[b] + ss[p];
                    const u = (dx * dx + dy * dy) * scale;
                    if (skipBeyond && u >= tn) continue;
                    const t = u < tn ? u | 0 : tn;
                    const f = qa * lq[b] * (tab[t] + (tab[t + 1] - tab[t]) * (u - t));
                    const gx = f * dx, gy = f * dy;
                    fxa += gx; fya += gy; outX[b] -= gx; outY[b] -= gy;
                }
                outX[a] += fxa; outY[a] += fya;
            }
        }

        // The walled (non-periodic x) copy without x shifts: reading them costs about 6% of a hero step.
        _coulombWalled(start, jj, ss, outX, outY, skipBeyond, weight = 1) {
            const { lx, ly, lq, n } = this;
            const tab = this.k.table, tn = this.k.n, scale = tn / this.k.rc2;
            for (let a = 0; a < n; a++) {
                const qa = weight * lq[a];
                if (qa === 0) continue;
                const xa = lx[a], ya = ly[a];
                let fxa = 0, fya = 0;
                for (let p = start[a], e = start[a + 1]; p < e; p++) {
                    const b = jj[p];
                    const dx = xa - lx[b], dy = ya - ly[b] + ss[p];
                    const u = (dx * dx + dy * dy) * scale;
                    if (skipBeyond && u >= tn) continue;
                    const t = u < tn ? u | 0 : tn;
                    const f = qa * lq[b] * (tab[t] + (tab[t + 1] - tab[t]) * (u - t));
                    const gx = f * dx, gy = f * dy;
                    fxa += gx; fya += gy; outX[b] -= gx; outY[b] -= gy;
                }
                outX[a] += fxa; outY[a] += fya;
            }
        }

        _exclusions(outX, outY) {
            const { lx, ly, lq, xa, xb, xsx, xsy, nX, k } = this;
            for (let p = 0; p < nX; p++) {
                const a = xa[p], b = xb[p], dx = lx[a] - lx[b] + xsx[p], dy = ly[a] - ly[b] + xsy[p];
                const f = lq[a] * lq[b] * k.exclusionFOverR(dx * dx + dy * dy);
                outX[a] += f * dx; outY[a] += f * dy; outX[b] -= f * dx; outY[b] -= f * dy;
            }
        }

        apply(store, sim) {
            this._prepare(store, sim);
            const { lfx, lfy } = this;
            if (this._px) {
                this._coulomb(this.cStart, this.cj, this.cs, this.cx, lfx, lfy);
                if (this.phase === 0) this._coulomb(this.fStart, this.fj, this.fs, this.fx, lfx, lfy, true, this.shellEvery);
            } else {
                this._coulombWalled(this.cStart, this.cj, this.cs, lfx, lfy);
                if (this.phase === 0) this._coulombWalled(this.fStart, this.fj, this.fs, lfx, lfy, true, this.shellEvery);
            }
            this.phase = (this.phase + 1) % this.shellEvery;
            if (this.nX) this._exclusions(lfx, lfy);
            const { lx, ly, lStart, lj, ltp, a12, a6, fc, ls, lxs, rcL2, n, _px: px, clamp2 } = this;
            for (let a = 0; a < n; a++) {
                const xa = lx[a], ya = ly[a];
                let fxa = 0, fya = 0;
                for (let p = lStart[a], e = lStart[a + 1]; p < e; p++) {
                    const b = lj[p], tp = ltp[p];
                    const dx = xa - lx[b] + (px ? lxs[p] : 0), dy = ya - ly[b] + ls[p];
                    let d2 = dx * dx + dy * dy;
                    if (d2 >= rcL2) continue;
                    if (d2 < clamp2) d2 = clamp2;
                    const r2i = 1 / d2, r6i = r2i * r2i * r2i;
                    const f = r2i * (a12[tp] * r6i * r6i - a6[tp] * r6i) - fc[tp];
                    const gx = f * dx, gy = f * dy;
                    fxa += gx; fya += gy; lfx[b] -= gx; lfy[b] -= gy;
                }
                lfx[a] += fxa; lfy[a] += fya;
            }
            const { fx, fy } = store, map = this.map;
            for (let a = 0; a < n; a++) { const m = map[a]; fx[m] += lfx[a]; fy[m] += lfy[a]; }
            if (sim.topology?._blendCount) this._blendCorrection(store, sim, fx, fy);
        }

        // The LJ part of the pair blends (topology.setBlend): adds the forces to fx and fy when given, or else returns the
        // energy, with the lists brought up to date first as apply and potentialEnergy do.
        blendCorrection(store, sim, fx = null, fy = null) {
            if (!sim.topology?._blendCount) return 0;
            this._prepare(store, sim);
            return this._blendCorrection(store, sim, fx, fy);
        }

        // After _prepare, which the partner list's validity rests on. The blended atoms' partners come from a scan at the LJ
        // cutoff plus two skins, kept while the lists stand and no blended atom has moved half a skin: a listed site moves
        // at most a skin meanwhile, and a blended atom need not be a site.
        _blendCorrection(store, sim, fx, fy) {
            const top = sim.topology;
            const b = this._blendPartners ??= new BlendPartners(), ljType = this.ljType;
            if (b.stale(this.rebuilds, top._specialKey, top._speciesKey, top._posKey, store.count, top._blendKey) || b.moved(store, sim, top, 0.25 * this.skin * this.skin)) {
                b.build(store, sim, top, this.rcL + 2 * this.skin, j => ljType[j] >= 0);
            }
            return b.correct(store, sim, top, this, ljType, this.rcL2, fx, fy);
        }

        _blendType(name) { return this._typeOf.get(name) ?? -1; }

        _blendScale(i, j) {
            const an = this.anchored, special = this._special;
            if (an[i] && an[j]) return 0;
            return special ? this._wl[special.level(i, j)] : 1;
        }

        _blendPair(ta, tb, d2, i, j, energy) {
            const tp = ta * this.nt + tb, { a12, a6, fc, rcL2, clamp2 } = this;
            const r2 = d2 < clamp2 ? clamp2 : d2;
            if (!energy) { const r2i = 1 / r2, r6i = r2i * r2i * r2i; return r2i * (a12[tp] * r6i * r6i - a6[tp] * r6i) - fc[tp]; }
            const i6 = 1 / (r2 * r2 * r2), c6 = 1 / (rcL2 * rcL2 * rcL2);
            let u = a12[tp] / 12 * i6 * i6 - a6[tp] / 6 * i6 - (a12[tp] / 12 * c6 * c6 - a6[tp] / 6 * c6) + fc[tp] * (r2 - rcL2) / 2;
            if (d2 < clamp2) u += (i6 / r2 * (a12[tp] * i6 - a6[tp]) - fc[tp]) * (clamp2 - d2) / 2;
            return u;
        }

        potentialEnergy(store, sim) {
            this._prepare(store, sim);
            const { lx, ly, lq, n, k, rcL2, _px: px } = this;
            let lj = 0;
            const et = k.eTable, tn = k.n, krc2 = k.rc2;
            const sum = (start, jj, ss, xs) => {
                let e = 0;
                for (let a = 0; a < n; a++) {
                    const xa = lx[a], ya = ly[a], qa = lq[a];
                    for (let p = start[a], end = start[a + 1]; p < end; p++) {
                        const b = jj[p], dx = xa - lx[b] + (px ? xs[p] : 0), dy = ya - ly[b] + ss[p];
                        const u = (dx * dx + dy * dy) / krc2 * tn, t = u | 0;
                        if (t < tn) e += qa * lq[b] * (et[t] + (et[t + 1] - et[t]) * (u - t));
                    }
                }
                return e;
            };
            let coul = sum(this.cStart, this.cj, this.cs, this.cx) + sum(this.fStart, this.fj, this.fs, this.fx);
            for (let p = 0; p < this.nX; p++) {
                const a = this.xa[p], b = this.xb[p], dx = lx[a] - lx[b] + this.xsx[p], dy = ly[a] - ly[b] + this.xsy[p];
                coul += lq[a] * lq[b] * k.exclusionEnergyR2(dx * dx + dy * dy);
            }
            const { lStart, lj: lji, ltp, a12, a6, fc, ls, lxs, clamp2 } = this;
            const rc4 = rcL2 * rcL2;
            for (let a = 0; a < n; a++) {
                for (let p = lStart[a]; p < lStart[a + 1]; p++) {
                    const b = lji[p], tp = ltp[p], dx = lx[a] - lx[b] + (px ? lxs[p] : 0), dy = ly[a] - ly[b] + ls[p];
                    const d2 = dx * dx + dy * dy;
                    if (d2 >= rcL2) continue;
                    // Below the clamp the force is held at its value there, so the energy continues linearly in r².
                    const r2 = d2 < clamp2 ? clamp2 : d2, i6 = 1 / (r2 * r2 * r2), c6 = 1 / (rc4 * rcL2);
                    const u = a12[tp] / 12 * i6 * i6 - a6[tp] / 6 * i6;
                    const uc = a12[tp] / 12 * c6 * c6 - a6[tp] / 6 * c6;
                    lj += u - uc + fc[tp] * (r2 - rcL2) / 2;
                    if (d2 < clamp2) lj += (i6 / r2 * (a12[tp] * i6 - a6[tp]) - fc[tp]) * (clamp2 - d2) / 2;
                }
            }
            if (sim.topology?._blendCount) lj += this._blendCorrection(store, sim, null, null);
            return { coulomb: coul, lj };
        }
    }

    const SQRT_PI = Math.sqrt(Math.PI);

    function erf(x) {
        if (x > 0.5) return 1 - erfc(x);
        let term = x, sum = x;
        for (let n = 1; n < 40; n++) {
            term *= -x * x / n;
            const t = term / (2 * n + 1);
            sum += t;
            if (Math.abs(t) < 1e-17 * Math.abs(sum)) break;
        }
        return 2 / SQRT_PI * sum;
    }

    // Real-space part of the Ewald sum: U(r) = C erfc(a r)/r inside rc, zero beyond, unshifted, tabulated against r^2
    // like DSFKernel so the same pair loops use it. Pairs excluded from the real-space sum (same molecule) still
    // appear in the reciprocal sum; the exclusion tables hold the correction -C erf(a r)/r that removes them.
    class EwaldKernel {
        static alphaFor(cutoff, accuracy) {
            let lo = 0, hi = 20 / cutoff;
            for (let k = 0; k < 200; k++) {
                const mid = 0.5 * (lo + hi);
                if (erfc(mid * cutoff) > accuracy) lo = mid; else hi = mid;
            }
            return 0.5 * (lo + hi);
        }

        constructor({ cutoff = 6, accuracy = 1e-5, alpha = EwaldKernel.alphaFor(cutoff, accuracy), coupling = COULOMB_K, tableSize, rMin = 0.3 } = {}) {
            if (!Number.isFinite(cutoff) || cutoff <= 0) throw new RangeError('cutoff must be finite and positive');
            tableSize ??= tableSizeFor(cutoff, 'EwaldKernel');
            if (!Number.isFinite(accuracy) || accuracy <= 0 || accuracy >= 1) throw new RangeError('accuracy must be in (0, 1)');
            if (!Number.isFinite(alpha) || alpha <= 0) throw new RangeError('alpha must be finite and positive');
            if (!Number.isFinite(coupling) || coupling <= 0) throw new RangeError('coupling must be finite and positive');
            if (!Number.isInteger(tableSize) || tableSize < 16) throw new RangeError('tableSize must be an integer of at least 16');
            this.rc = cutoff;
            this.rc2 = cutoff * cutoff;
            this.alpha = alpha;
            this.accuracy = accuracy;
            this.C = coupling;
            this.n = tableSize;
            this.rMin = rMin;
            this.selfCoefficient = -coupling * alpha / SQRT_PI;
            this.selfLimit = 2 * this.selfCoefficient;   // the limit of energy(r) - C / r at r = 0
            this.probe = null;
            const a = alpha, sp = 2 / SQRT_PI;
            const fPair = r => coupling * (erfc(a * r) / (r * r) + sp * a * Math.exp(-a * a * r * r) / r) / r;
            this.table = new Float64Array(tableSize + 2);
            this.eTable = new Float64Array(tableSize + 2);
            this.xTable = new Float64Array(tableSize + 2);
            this.xeTable = new Float64Array(tableSize + 2);
            for (let k = 0; k <= tableSize; k++) {
                const r2 = k / tableSize * this.rc2, r = Math.sqrt(r2), rr = Math.max(r, rMin);
                this.table[k] = fPair(rr);
                this.eTable[k] = coupling * erfc(a * rr) / rr;
                this.xeTable[k] = this._exclusionEnergy(r);
                this.xTable[k] = this._exclusionFOverR(r);
            }
            this.table[tableSize] = 0;
            this.eTable[tableSize] = 0;
        }

        _exclusionEnergy(r) {
            const a = this.alpha;
            if (a * r < 1e-4) return -this.C * 2 * a / SQRT_PI * (1 - a * a * r * r / 3);
            return -this.C * erf(a * r) / r;
        }

        _exclusionFOverR(r) {
            const a = this.alpha, x = a * r;
            if (x < 1e-2) return -this.C * 4 / 3 * a ** 3 / SQRT_PI * (1 - 3 * x * x / 5);
            return this.C * (2 * a / SQRT_PI * Math.exp(-x * x) / (r * r) - erf(x) / (r * r * r));
        }

        energy(r) {
            if (r >= this.rc) return 0;
            return this.C * erfc(this.alpha * r) / r;
        }

        energyR2(r2) {
            const u = r2 / this.rc2 * this.n, k = u | 0;
            if (k >= this.n) return 0;
            return this.eTable[k] + (this.eTable[k + 1] - this.eTable[k]) * (u - k);
        }

        fOverR(r2) {
            const u = r2 / this.rc2 * this.n, k = u | 0;
            if (k >= this.n) return 0;
            return this.table[k] + (this.table[k + 1] - this.table[k]) * (u - k);
        }

        exclusionEnergyR2(r2) {
            const u = Math.min(r2 / this.rc2 * this.n, this.n), k = Math.min(u | 0, this.n - 1);
            return this.xeTable[k] + (this.xeTable[k + 1] - this.xeTable[k]) * (u - k);
        }

        exclusionFOverR(r2) {
            const u = Math.min(r2 / this.rc2 * this.n, this.n), k = Math.min(u | 0, this.n - 1);
            return this.xTable[k] + (this.xTable[k + 1] - this.xTable[k]) * (u - k);
        }
    }

    // Uniform electric field along +x (kcal/(mol A e)) on every charge, as LAMMPS fix efield; with a box periodic
    // in x it applies a potential drop field * width across the cell (finite-field method, Dufils et al., PRL 123,
    // 195501, 2019). The energy -field * sum q x uses each charge's unwrapped x, x + imageX * width, so the sawtooth of
    // -field * x lies where no charge crosses (a scene can start atoms one image on to place it).
    // probe ({ x, y, q }), if given, is a charge outside the store; its force is added to probe.fx.
    class FiniteFieldForce extends Force {
        constructor({ field = 0, probe = null } = {}) {
            super();
            if (!Number.isFinite(field)) throw new RangeError('field must be finite');
            this.field = field;
            this.probe = probe;
        }


        apply(store) {
            const E = this.field;
            if (E === 0) return;
            const { charge, count, fx } = store;
            for (let i = 0; i < count; i++) if (charge[i] !== 0) fx[i] += charge[i] * E;
            const p = this.probe;
            if (p && p.q) p.fx = (p.fx ?? 0) + p.q * E;
        }

        potentialEnergy(store, sim) {
            const { x, imageX, charge, count } = store, W = sim.width;
            let m = 0;
            for (let i = 0; i < count; i++) if (charge[i] !== 0) m += charge[i] * (x[i] + imageX[i] * W);
            const p = this.probe;
            if (p && p.q) m += p.q * p.x;
            return -this.field * m;
        }
    }

    const isPow2$1 = n => Number.isInteger(n) && n > 0 && (n & (n - 1)) === 0;

    // Bit-reversal pairs to swap and the factors exp(-2 pi i k / n), kept per size.
    const plans = new Map();
    function planOf(n) {
        let p = plans.get(n);
        if (p) return p;
        const swaps = [], cos = new Float64Array(n), sin = new Float64Array(n);
        for (let i = 1, j = 0; i < n; i++) {
            let bit = n >> 1;
            for (; j & bit; bit >>= 1) j ^= bit;
            j ^= bit;
            if (i < j) swaps.push(i, j);
        }
        for (let k = 0; k < n; k++) { cos[k] = Math.cos(2 * Math.PI * k / n); sin[k] = -Math.sin(2 * Math.PI * k / n); }
        p = { swaps: Int32Array.from(swaps), cos, sin, odd: (31 - Math.clz32(n)) % 2 === 1 };
        plans.set(n, p);
        return p;
    }

    // Forward transform of n points starting at o: radix-4 stages, after one radix-2 stage when log2 n is odd.
    function fftRow(re, im, n, o) {
        const { swaps, cos, sin, odd } = planOf(n);
        for (let s = 0; s < swaps.length; s += 2) {
            const a = o + swaps[s], b = o + swaps[s + 1];
            let t = re[a]; re[a] = re[b]; re[b] = t;
            t = im[a]; im[a] = im[b]; im[b] = t;
        }
        if (odd) {
            for (let a = o; a < o + n; a += 2) {
                const r = re[a + 1], i = im[a + 1];
                re[a + 1] = re[a] - r; im[a + 1] = im[a] - i;
                re[a] += r; im[a] += i;
            }
        }
        for (let q = odd ? 2 : 1; q < n; q *= 4) {
            const step = n / (4 * q);
            for (let k = 0; k < q; k++) {
                const t = k * step, c1 = cos[t], s1 = sin[t], c2 = cos[2 * t], s2 = sin[2 * t], c3 = cos[3 * t], s3 = sin[3 * t];
                for (let a = o + k; a < o + n; a += 4 * q) {
                    const b = a + q, c = b + q, d = c + q;
                    const br = re[b] * c2 - im[b] * s2, bi = re[b] * s2 + im[b] * c2;
                    const cr = re[c] * c1 - im[c] * s1, ci = re[c] * s1 + im[c] * c1;
                    const dr = re[d] * c3 - im[d] * s3, di = re[d] * s3 + im[d] * c3;
                    const ar = re[a] + br, ai = im[a] + bi, er = re[a] - br, ei = im[a] - bi;
                    const gr = cr + dr, gi = ci + di, hr = cr - dr, hi = ci - di;
                    re[a] = ar + gr; im[a] = ai + gi; re[c] = ar - gr; im[c] = ai - gi;
                    re[b] = er + hi; im[b] = ei - hr; re[d] = er - hi; im[d] = ei + hr;
                }
            }
        }
    }

    // The same along x for columns 0 to m - 1 of rows of length ny, all columns of a butterfly at a time, so that memory is
    // read in order.
    function fftColumns(re, im, nx, ny, m) {
        const { swaps, cos, sin, odd } = planOf(nx);
        for (let s = 0; s < swaps.length; s += 2) {
            for (let a = swaps[s] * ny, b = swaps[s + 1] * ny, end = a + m; a < end; a++, b++) {
                let t = re[a]; re[a] = re[b]; re[b] = t;
                t = im[a]; im[a] = im[b]; im[b] = t;
            }
        }
        if (odd) {
            for (let i = 0; i < nx; i += 2) {
                for (let a = i * ny, b = a + ny, end = a + m; a < end; a++, b++) {
                    const r = re[b], v = im[b];
                    re[b] = re[a] - r; im[b] = im[a] - v;
                    re[a] += r; im[a] += v;
                }
            }
        }
        for (let q = odd ? 2 : 1; q < nx; q *= 4) {
            const step = nx / (4 * q), gap = q * ny;
            for (let k = 0; k < q; k++) {
                const t = k * step, c1 = cos[t], s1 = sin[t], c2 = cos[2 * t], s2 = sin[2 * t], c3 = cos[3 * t], s3 = sin[3 * t];
                for (let i = k; i < nx; i += 4 * q) {
                    for (let a = i * ny, b = a + gap, c = b + gap, d = c + gap, end = a + m; a < end; a++, b++, c++, d++) {
                        const br = re[b] * c2 - im[b] * s2, bi = re[b] * s2 + im[b] * c2;
                        const cr = re[c] * c1 - im[c] * s1, ci = re[c] * s1 + im[c] * c1;
                        const dr = re[d] * c3 - im[d] * s3, di = re[d] * s3 + im[d] * c3;
                        const ar = re[a] + br, ai = im[a] + bi, er = re[a] - br, ei = im[a] - bi;
                        const gr = cr + dr, gi = ci + di, hr = cr - dr, hi = ci - di;
                        re[a] = ar + gr; im[a] = ai + gi; re[c] = ar - gr; im[c] = ai - gi;
                        re[b] = er + hi; im[b] = ei - hr; re[d] = er - hi; im[d] = ei + hr;
                    }
                }
            }
        }
    }

    // 2D FFT in place on row-major [ix * ny + iy] arrays; forward uses exp(-i k.r), inverse exp(+i k.r) scaled by 1 / (nx ny).
    function fft2d(re, im, nx, ny, inverse = false) {
        if (!isPow2$1(nx) || !isPow2$1(ny)) throw new RangeError('FFT sizes must be powers of two');
        // The inverse is the forward transform with the real and imaginary parts swapped.
        if (inverse) { const t = re; re = im; im = t; }
        for (let ix = 0; ix < nx; ix++) fftRow(re, im, ny, ix * ny);
        fftColumns(re, im, nx, ny, ny);
        if (inverse) {
            const s = 1 / (nx * ny);
            for (let k = 0; k < nx * ny; k++) { re[k] *= s; im[k] *= s; }
        }
    }

    // The forward 2D FFT of real values in re (im is overwritten), in about half the time: two real rows go through one
    // transform, and half of the columns follow from the other half.
    function realFft2d(re, im, nx, ny) {
        if (!isPow2$1(nx) || !isPow2$1(ny)) throw new RangeError('FFT sizes must be powers of two');
        if (nx < 2) { im.fill(0); fft2d(re, im, nx, ny); return; }
        const half = ny >> 1;
        for (let ix = 0; ix < nx; ix += 2) {
            const o = ix * ny, p = o + ny;
            for (let j = 0; j < ny; j++) im[o + j] = re[p + j];
            fftRow(re, im, ny, o);
            for (let j = 0; j <= half; j++) {
                const a = o + j, b = o + ((ny - j) & (ny - 1)), zr = re[a], zi = im[a], wr = re[b], wi = im[b];
                re[a] = 0.5 * (zr + wr); im[a] = 0.5 * (zi - wi);
                re[p + j] = 0.5 * (zi + wi); im[p + j] = 0.5 * (wr - zr);
            }
        }
        fftColumns(re, im, nx, ny, half + 1);
        for (let ix = 0; ix < nx; ix++) {
            const o = ix * ny, m = ((nx - ix) & (nx - 1)) * ny;
            for (let j = half + 1; j < ny; j++) { re[o + j] = re[m + ny - j]; im[o + j] = -im[m + ny - j]; }
        }
    }

    function nextPow2(n) {
        let p = 1;
        while (p < n) p <<= 1;
        return p;
    }

    // Shared pieces of the quasi-2D Ewald sum: charges in the plane, 3D 1/r interaction, periodic in x and y.
    // The 2D Fourier transform of erf(a r)/r is (2 pi/k) erfc(k/2a), so the reciprocal energy is
    // (1/2) sum_{k != 0} greens(k) |S(k)|^2 with S(k) = sum_j q_j exp(i k.r_j).

    function greens(kx, ky, alpha, C, area) {
        const k = Math.hypot(kx, ky);
        if (k === 0) return 0;
        return C / area * 2 * Math.PI / k * erfc(k / (2 * alpha));
    }

    // The k = 0 term regularized for a net charge Q: the limit of (2 pi/k)(erfc(k/2a) - 1) is -2 sqrt(pi)/a.
    function backgroundEnergy(Q, alpha, C, area) {
        return -C * Math.sqrt(Math.PI) * Q * Q / (area * alpha);
    }

    // Largest |k| kept: greens(k) falls as exp(-(k/2a)^2).
    function kCutoff(alpha, accuracy) {
        return 2 * alpha * Math.sqrt(-Math.log(accuracy));
    }

    function checkPeriodicBox(sim, rc) {
        const bc = sim.boundary;
        if (!(bc?.periodicX && bc?.periodicY)) throw new RangeError('long-range Coulomb needs a boundary periodic in x and y');
        if (!(rc < sim.width / 2 && rc < sim.height / 2)) throw new RangeError('the real-space cutoff must be below half the box width and height');
    }

    const signed$1 = (i, n) => (i < n / 2 ? i : i - n);

    // Reciprocal pair potential psi(dx, dy) = sum_{k != 0} greens(k) cos(k.r) on a grid from one inverse FFT per
    // derivative, read by bicubic Hermite interpolation with the exact (spectral) derivatives at the nodes.
    function reciprocalPairTable({ alpha, width, height, coupling, spacing = 0.25 }) {
        const nx = nextPow2(Math.ceil(width / spacing)), ny = nextPow2(Math.ceil(height / spacing));
        const area = width * height, N = nx * ny;
        const grids = [];
        for (const deriv of ['f', 'x', 'y', 'xy']) {
            const re = new Float64Array(N), im = new Float64Array(N);
            for (let i = 0; i < nx; i++) {
                const kx = 2 * Math.PI * signed$1(i, nx) / width;
                for (let j = 0; j < ny; j++) {
                    const ky = 2 * Math.PI * signed$1(j, ny) / height, g = greens(kx, ky, alpha, coupling, area) * N;
                    if (deriv === 'f') re[i * ny + j] = g;
                    else if (deriv === 'x') im[i * ny + j] = kx * g;
                    else if (deriv === 'y') im[i * ny + j] = ky * g;
                    else re[i * ny + j] = -kx * ky * g;
                }
            }
            fft2d(re, im, nx, ny, true);
            grids.push(re);
        }
        const [F, Fx, Fy, Fxy] = grids, hx = width / nx, hy = height / ny;
        const h0 = t => (2 * t - 3) * t * t + 1, h1 = t => ((t - 2) * t + 1) * t, h2 = t => (3 - 2 * t) * t * t, h3 = t => (t - 1) * t * t;
        return {
            nx, ny,
            at(dx, dy) {
                let u = dx / hx, v = dy / hy;
                u -= nx * Math.floor(u / nx); v -= ny * Math.floor(v / ny);
                let i0 = Math.floor(u), j0 = Math.floor(v);
                const t = u - i0, s = v - j0;
                if (i0 >= nx) i0 -= nx;
                if (j0 >= ny) j0 -= ny;
                const i1 = i0 + 1 === nx ? 0 : i0 + 1, j1 = j0 + 1 === ny ? 0 : j0 + 1;
                const a = [h0(t), h2(t)], da = [h1(t) * hx, h3(t) * hx], b = [h0(s), h2(s)], db = [h1(s) * hy, h3(s) * hy];
                const I = [i0, i1], J = [j0, j1];
                let sum = 0;
                for (let p = 0; p < 2; p++) for (let q = 0; q < 2; q++) {
                    const k = I[p] * ny + J[q];
                    sum += a[p] * b[q] * F[k] + da[p] * b[q] * Fx[k] + a[p] * db[q] * Fy[k] + da[p] * db[q] * Fxy[k];
                }
                return sum;
            },
        };
    }

    const MODES = ['potential', 'charge', 'thermo'];
    // The arrays a solve leaves for the next one; the others are filled before each use.
    const STATE = ['volt', 'x', 'yL', 'yR', 'active', '_actA', '_mask', '_cholL', '_cholR'];

    // A_ii = e(selfRadius = 1 A) keeps A positive definite and sets the capacitance. With eta instead, the electrode charges
    // are Gaussians (eta^2/pi)^(3/2) exp(-eta^2 r^2), as LAMMPS fix electrode: A_ii gets their self energy sqrt(2/pi) eta C, and
    // the terms -C erfc(eta r)/r of an electrode charge with a point charge and -C erfc(eta r/sqrt(2))/r of two electrode charges
    // are added here (matrix, potential, forces and energy), so the Coulomb force keeps treating every charge as a point. The probe
    // sees the electrode charges as points.
    // Add before the Coulomb force: the charges it solves make that force the exact derivative of E = U_coul - sum q V.
    // Each solve finds the charges the electrolyte induces at zero potential (s = -A^-1 phi) and each electrode's response to
    // a unit potential (A^-1 1_L, A^-1 1_R); their sums form the 2 x 2 macro capacitance (as LAMMPS fix electrode), from which
    // mode 'potential' fixes the potential difference, 'charge' the charge Q on the left electrode (-Q on the right), and
    // 'thermo' moves Q as the thermo-potentiostat of Deissenbeck et al. (PRL 126, 136803, 2021), as LAMMPS fix electrode/thermo.
    // With a k-space solver (EwaldForce or PPPMForce, box periodic in x and y) the matrix is dense: A_ij is the full periodic
    // pair potential, its reciprocal part read from a table, and the electrolyte potential comes from the solver; a
    // SlabCorrection takes the images along x off both, which makes left and right two conductors as in a walled box. With a
    // FiniteFieldForce as well, the gold is one conductor (the halves meet through the x boundary): every site obeys
    // phi_i - E x_i = psi with x unwrapped by the image flags, the field E takes the place of psi_L - psi_R as the macro
    // variable (LAMMPS fix electrode ffield), and the potential difference is E times the box width. Mode 'charge' is
    // not offered under the field: solving E for a fixed left charge lets the field source do work E dM (in this planar
    // geometry the total dipole M does not follow W Q), and holding M instead does not hold the electrode charge.
    class ConstantPotential extends Force {
        constructor({ coulomb, left, right, potential = 0, every = 1, tolerance = 1e-6,
                      maxIterations = 200, selfRadius = null, eta = null, sites = 'surface', planeLeft, planeRight, invertEvery = 0,
                      mode = 'potential', charge = 0, temperature = 300, thermoTau = 100, rng = createRng(), kspace = null, slab = null, field = null }) {
            super();
            if (!MODES.includes(mode)) throw new RangeError(`Unknown constant-potential mode: ${mode}`);
            if (!Number.isFinite(charge)) throw new RangeError('charge must be finite');
            if (!Number.isFinite(thermoTau) || thermoTau <= 0) throw new RangeError('thermoTau must be finite and positive');
            if (!Number.isInteger(every) || every <= 0) throw new RangeError('every must be a positive integer');
            if (!Number.isInteger(invertEvery) || invertEvery < 0) throw new RangeError('invertEvery must be a non-negative integer');
            if (!Number.isFinite(tolerance) || tolerance <= 0) throw new RangeError('tolerance must be finite and positive');
            if (!Number.isInteger(maxIterations) || maxIterations <= 0) throw new RangeError('maxIterations must be a positive integer');
            if (eta !== null) {
                if (selfRadius !== null) throw new RangeError('give eta or selfRadius, not both: each sets the self energy of the electrode charges');
                if (!Number.isFinite(eta) || eta <= 0) throw new RangeError('eta must be finite and positive');
                if (coulomb.selfLimit === undefined) throw new RangeError('eta needs a 1/r Coulomb kernel (DSFKernel or EwaldKernel)');
                if (erfc(eta * coulomb.rc / Math.SQRT2) > 1e-5) throw new RangeError(`eta ${eta} makes the electrode charges too wide for the Coulomb cutoff ${coulomb.rc}: eta must be at least ${(4.42 / coulomb.rc).toPrecision(3)}`);
            } else selfRadius ??= 1;
            if (eta === null && (!Number.isFinite(selfRadius) || selfRadius <= 0)) throw new RangeError('selfRadius must be finite and positive');
            if (!['surface', 'all'].includes(sites)) throw new RangeError(`Unknown cpmSites: ${sites}`);
            if (!Number.isFinite(planeLeft) || !Number.isFinite(planeRight)) throw new RangeError('planeLeft and planeRight must be finite');
            if (field && !kspace) throw new RangeError('a finite field needs a k-space solver');
            if (kspace && kspace.kernel !== coulomb) throw new RangeError('kspace must use the same kernel as coulomb, or the solved charges do not match the forces');
            if (slab && (!kspace || field)) throw new RangeError('slab needs a k-space solver and no finite field');
            if (field && mode === 'charge') throw new RangeError("mode 'charge' is not available under a finite field; use 'potential' or 'thermo'");
            this.coulomb       = coulomb;
            this.kspace        = kspace;
            this.slab          = slab;
            this.field         = field;
            this.selfRadius    = selfRadius;
            this.eta           = eta;
            this._selfGauss    = eta === null ? 0 : Math.sqrt(2 / Math.PI) * eta * coulomb.C;
            this._near         = eta === null ? null : new VerletList();
            this._slot         = null;
            this._nearMask     = null;
            this._diagLR       = 0;
            this._table        = null;
            this.mode          = mode;
            this.targetCharge  = charge;
            this.temperature   = temperature;
            this.thermoTau     = thermoTau;
            this.rng           = rng;
            this.charge        = 0;
            this.potentialDifference = 0;
            this.vacuumCapacitance   = 0;
            this._steps        = 0;
            this.sites         = sites;
            this.planeLeft     = planeLeft;
            this.planeRight    = planeRight;
            this.every         = every;
            this.invertEvery   = invertEvery;
            this.tolerance     = tolerance;
            this.maxIterations = maxIterations;
            this.diag          = eta === null ? coulomb.energy(selfRadius) : this._selfGauss + coulomb.selfLimit;
            if (eta !== null && !kspace && !(this.diag > 0)) throw new RangeError(`eta ${eta} is too small for this kernel: the self term of an electrode charge would be negative`);
            this.gold          = Int32Array.from([...left, ...right]);
            this.nLeft         = left.length;
            const n = this.gold.length;
            this.n    = n;
            this.volt = new Float64Array(n);
            this.phi  = new Float64Array(n);
            this.x    = new Float64Array(n);
            this.yL   = new Float64Array(n);
            this.yR   = new Float64Array(n);
            this.active  = new Int32Array(n);
            this.nActive = 0;
            this.siteChanges = 0;
            this._actA = new Int32Array(n);
            this._mask = new Uint8Array(n);
            this._cx = new Float64Array(n);
            this._cl = new Float64Array(n);
            this._cr = new Float64Array(n);
            this._onesL = new Float64Array(n);
            this._onesR = new Float64Array(n);
            this._xt = new Float64Array(n);
            this._cw = new Float64Array(n);
            this._phiK = new Float64Array(n);
            this._r   = new Float64Array(n);
            this._p   = new Float64Array(n);
            this._Ap  = new Float64Array(n);
            this._b   = new Float64Array(n);
            this._rowStart = new Int32Array(n + 1);
            this._cols = new Int32Array(n * 64);
            this._vals = new Float64Array(n * 64);
            this._since = 0;
            this._stale = true;
            this.solves = 0;
            this.iterations = 0;
            this.failures = 0;
            this._ys = new Int32Array(3);
            this._chol = null;
            this._cholN = 0;
            this._cholL = null;
            this._cholR = null;
            this._cholKept = false;
            this._factorAge = 0;
            this._needFactor = true;
            this.factorizations = 0;
            this.setPotential(potential);
        }

        setPotential(dV) {
            if (!Number.isFinite(dV)) throw new RangeError('potential must be finite');
            this.potential = dV;
            this.volt.fill(dV / 2, 0, this.nLeft);
            this.volt.fill(-dV / 2, this.nLeft);
            this._stale = true;
        }

        setCharge(Q) {
            if (!Number.isFinite(Q)) throw new RangeError('charge must be finite');
            if (this.field) throw new RangeError("mode 'charge' is not available under a finite field; use 'potential' or 'thermo'");
            this.mode = 'charge';
            this.targetCharge = Q;
            this._stale = true;
        }

        // Electrostatic energy of the electrode charges beyond the pair terms: self energy, and the work of the potentiostat
        // (-sum q V) at constant potential. Pair energy plus this is conserved when the charges are solved every step.
        potentialEnergy(store, sim) {
            const { charge } = store;
            // The solver's energy already holds each charge's interaction with its own images, (1/2) madelung q^2.
            const diag = this.kspace ? this._diagLR - this.kspace.madelung : this.diag, volt = this.mode === 'potential' && !this.field;
            let e = 0;
            for (let a = 0; a < this.n; a++) {
                const q = charge[this.gold[a]];
                e += 0.5 * diag * q * q;
                if (volt) e -= q * this.volt[a];
            }
            if (this.eta !== null) {
                const C = this.coulomb.C;
                this._eachSmeared(store, sim, (i, j, a, b, dx, dy, r2, w) => { const r = Math.sqrt(r2); e -= C * charge[i] * charge[j] * erfc(w * r) / r; });
            }
            return e;
        }

        setSites(mode) {
            if (!['surface', 'all'].includes(mode)) throw new RangeError(`Unknown cpmSites: ${mode}`);
            this.sites = mode;
            this._stale = true;
            this._needFactor = true;
        }

        invalidate() { this._stale = true; }

        // Its whole state (warm starts, site selection, factorization, schedule and counters), so that a rolled-back
        // topology transaction that re-solved it leaves the next steps as they would have been. The factorization is kept
        // rather than copied: a refactorization while it is kept writes a new array.
        saveState() {
            const own = {};
            for (const [key, v] of Object.entries(this)) if (v === null || (typeof v !== 'object' && typeof v !== 'function')) own[key] = v;
            for (const key of STATE) own[key] = this[key]?.slice() ?? null;
            this._cholKept = true;
            return { own, chol: this._chol, field: this.field?.field };
        }

        restoreState({ own, chol, field }) {
            Object.assign(this, own);
            this._chol = chol;
            if (this.field) this.field.field = field;
        }

        // Re-solves the charges now, for the current positions, charges and topology. Mode 'thermo' keeps its dynamical
        // state: the sites share the present electrode charge Q, without a thermostat step or using up the elapsed time.
        resolve(store, sim) { this.update(store, sim, true); }

        apply(store, sim) {
            this._factorAge++;
            this._steps++;
            if (this._stale || ++this._since >= this.every) this.update(store, sim);
            if (this.eta !== null) this._smearedForces(store, sim);
        }

        // Calls visit(i, j, a, b, dx, dy, r2, w) for each pair within the range of the Gaussian terms that has an active electrode
        // atom; a and b are the atoms' places in active, -1 for others, and the pair's term is -C q_i q_j erfc(w r)/r.
        _eachSmeared(store, sim, visit) {
            const { x, y, charge, count } = store, { active, nActive, nLeft, eta, coulomb } = this, W = sim.width, H = sim.height;
            const px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
            if (!this._slot || this._slot.length < count) { this._slot = new Int32Array(charge.length); this._nearMask = new Uint8Array(charge.length); }
            const slot = this._slot.fill(-1, 0, count), mask = this._nearMask.fill(0, 0, count);
            // erfc(5) is 1.5e-12
            const mixed = Math.min(coulomb.rc, 5 / eta), both = Math.min(coulomb.rc, 5 * Math.SQRT2 / eta);
            const bands = [[Infinity, -Infinity], [Infinity, -Infinity]];
            for (let a = 0; a < nActive; a++) {
                const i = active[a], band = bands[this._actA[a] < nLeft ? 0 : 1];
                slot[i] = a; mask[i] = 1;
                band[0] = Math.min(band[0], x[i]); band[1] = Math.max(band[1], x[i]);
            }
            for (const [lo, hi] of bands) {
                const mid = (lo + hi) / 2, reach = (hi - lo) / 2 + mixed;
                if (!(reach > 0)) continue;
                for (let j = 0; j < count; j++) {
                    if (charge[j] === 0) continue;
                    let d = x[j] - mid;
                    if (px) d -= W * Math.round(d / W);
                    if (Math.abs(d) < reach) mask[j] = 1;
                }
            }
            const { n, order, start, partner } = this._near.update(store, sim, both, 0, mask), m2 = mixed * mixed;
            for (let p = 0; p < n; p++) {
                const i = order[p], a = slot[i];
                for (let k = start[p]; k < start[p + 1]; k++) {
                    const j = partner[k], b = slot[j], pair = a >= 0 && b >= 0;
                    if (a < 0 && b < 0) continue;
                    let dx = x[i] - x[j], dy = y[i] - y[j];
                    if (px) dx -= W * Math.round(dx / W);
                    if (py) dy -= H * Math.round(dy / H);
                    const r2 = dx * dx + dy * dy;
                    if (r2 > 0 && (pair || r2 < m2)) visit(i, j, a, b, dx, dy, r2, pair ? eta / Math.SQRT2 : eta);
                }
            }
        }

        _smearedForces(store, sim) {
            const { charge, fx, fy } = store, C = this.coulomb.C;
            this._eachSmeared(store, sim, (i, j, a, b, dx, dy, r2, w) => {
                const r = Math.sqrt(r2);
                const f = -C * charge[i] * charge[j] * (erfc(w * r) / r + 2 * w / Math.sqrt(Math.PI) * Math.exp(-w * w * r2)) / r2;
                fx[i] += f * dx; fy[i] += f * dy; fx[j] -= f * dx; fy[j] -= f * dy;
            });
        }

        // The matrix term of two electrode charges at squared distance r2, beyond the kernel.
        _smearedPair(r2) {
            const r = Math.sqrt(r2);
            return this.eta === null || r >= this.coulomb.rc ? 0 : -this.coulomb.C * erfc(this.eta * r / Math.SQRT2) / r;
        }

        update(store, sim, hold = false) {
            const bc = sim.boundary, lr = !!this.kspace;
            if (!lr && (bc?.periodicX ?? bc?.isPeriodic)) {
                throw new Error('ConstantPotential needs a boundary that is not periodic in x');
            }
            if (lr) this._setupLR(store, sim);
            const m = this._selectSites(store, sim);
            const { charge } = store;
            for (let a = 0; a < this.n; a++) if (!this._mask[a]) charge[this.gold[a]] = 0;
            if (m === 0) {
                for (let a = 0; a < this.n; a++) charge[this.gold[a]] = 0;
                this._stale = false;
                this._since = 0;
                return;
            }
            const direct = (lr || this.invertEvery > 0) && this._refactor(store, sim, m);
            if (lr && !direct) { this.failures++; return; }
            if (!direct) this._assemble(store, sim);
            if (lr) this._electrolytePotentialLR(store, sim); else this._electrolytePotential(store, sim);
            if (this.eta !== null) {
                const { phi } = this, C = this.coulomb.C;
                this._eachSmeared(store, sim, (i, j, a, b, dx, dy, r2, w) => {
                    if (a >= 0 && b >= 0) return;
                    const r = Math.sqrt(r2);
                    phi[a >= 0 ? a : b] -= C * charge[a >= 0 ? j : i] * erfc(w * r) / r;
                });
            }
            const { nLeft, _cx: cs, _cl: cl, _cr: cr, _b, _onesL, _onesR, phi, volt, _actA: actA } = this;
            let q0 = 0;
            for (let c = 0; c < m; c++) {
                const a = actA[c], left = a < nLeft;
                if (left) q0 += charge[this.gold[a]];
                _b[c] = -phi[c];
                _onesL[c] = left ? 1 : 0;
                _onesR[c] = left ? 0 : 1;
                cs[c] = this.x[a];
                cl[c] = this.yL[a];
                cr[c] = this.yR[a];
            }
            const elapsed = this._steps * sim.dt;
            if (!hold) this._steps = 0;
            this._since = 0;
            if (direct) {
                this._cholSolve(_b, cs);
                cl.set(this._cholL.subarray(0, m));
                cr.set(this._cholR.subarray(0, m));
            } else {
                const is = this._solve(cs, _b), il = this._solve(cl, _onesL), ir = this._solve(cr, _onesR);
                if (is < 0 || il < 0 || ir < 0) {
                    this.failures++;
                    this.x.fill(0); this.yL.fill(0); this.yR.fill(0);
                    return;
                }
                this.iterations += is + il + ir;
            }
            if (this.field) { this._solveField(store, sim, m, q0, elapsed, hold); return; }
            let sL = 0, sR = 0, LL = 0, LR = 0, RL = 0, RR = 0;
            for (let c = 0; c < m; c++) {
                if (actA[c] < nLeft) { sL += cs[c]; LL += cl[c]; LR += cr[c]; } else { sR += cs[c]; RL += cl[c]; RR += cr[c]; }
            }
            if (!Number.isFinite(sL + sR + LL + LR + RL + RR)) { this.failures++; return; }
            const CLR = 0.5 * (LR + RL), det = LL * RR - CLR * CLR;
            this.vacuumCapacitance = det > 0 ? det / (LL + RR + 2 * CLR) : 0;
            let psiL, psiR;
            const atCharge = Q => {
                psiL = ((Q - sL) * RR - CLR * (-Q - sR)) / det;
                psiR = (LL * (-Q - sR) - CLR * (Q - sL)) / det;
            };
            if (this.mode === 'potential' || !(det > 0)) {
                const vL = volt[0], vR = volt[this.n - 1];
                const mu = (sL + sR + vL * (LL + RL) + vR * (LR + RR)) / (LL + LR + RL + RR);
                psiL = vL - mu;
                psiR = vR - mu;
            } else if (this.mode === 'charge') {
                atCharge(this.targetCharge);
            } else if (hold) {
                atCharge(q0);
            } else {
                atCharge(q0);
                const C0 = this.vacuumCapacitance, c = Math.exp(-elapsed / this.thermoTau);
                const kT = KB * this.temperature;
                const Q = q0 - C0 * (psiL - psiR - this.potential) * (1 - c) + Math.sqrt(Math.max(0, kT * C0 * (1 - c * c))) * this.rng.gaussian();
                atCharge(Q);
            }
            this.solves++;
            let qL = 0;
            for (let a = 0; a < this.n; a++) charge[this.gold[a]] = 0;
            for (let c = 0; c < m; c++) {
                const a = actA[c], q = cs[c] + psiL * cl[c] + psiR * cr[c];
                this.x[a] = cs[c];
                this.yL[a] = cl[c];
                this.yR[a] = cr[c];
                charge[this.active[c]] = q;
                if (a < nLeft) qL += q;
            }
            this.charge = qL;
            this.potentialDifference = psiL - psiR;
            this._stale = false;
        }

        _selectSites(store, sim) {
            const { n, gold, nLeft, _mask: mask, _actA: actA, active } = this;
            const { x, imageX } = store, W = this.field ? sim.width : 0;
            const xt = this._xt;
            for (let a = 0; a < n; a++) xt[a] = this.field ? x[gold[a]] + imageX[gold[a]] * W : x[gold[a]];
            let comL = 0, comR = 0;
            if (this.sites === 'surface') {
                for (let a = 0; a < nLeft; a++) comL += xt[a];
                for (let a = nLeft; a < n; a++) comR += xt[a];
                comL = comL / nLeft + this.planeLeft;
                comR = comR / (n - nLeft) + this.planeRight;
            }
            const all = this.sites === 'all';
            let m = 0, changed = false;
            for (let a = 0; a < n; a++) {
                const xi = xt[a];
                const on = (all || (a < nLeft ? xi > comL : xi < comR)) ? 1 : 0;
                if (on !== mask[a]) {
                    changed = true;
                    mask[a] = on;
                    this.x[a] = 0;
                    this.yL[a] = 0;
                    this.yR[a] = 0;
                }
                if (on) { actA[m] = a; active[m++] = gold[a]; }
            }
            if (changed) this._needFactor = true;
            if (changed && this._selected) this.siteChanges++;
            this._selected = true;
            this.nActive = m;
            return m;
        }

        onResize() { this._stale = true; this._needFactor = true; }

        assertRemovable(index) {
            if (this.gold.includes(index)) throw new RangeError(`ConstantPotential: cannot remove atom ${index}, which belongs to an electrode`);
        }

        onRemove(index, last) {
            const a = this.gold.indexOf(last);
            if (a >= 0) this.gold[a] = index;
            for (let c = 0; c < this.nActive; c++) if (this.active[c] === last) this.active[c] = index;
            this._stale = true;
        }

        _solve(q, b) {
            const it = this._cg(q, b);
            if (it >= 0) return it;
            q.fill(0);
            return this._cg(q, b);
        }

        // Between factorizations the inverse is that of the gold positions at the last one, so the charges lag the gold motion slightly.
        _refactor(store, sim, m) {
            if (!this._needFactor && this._factorAge < this.invertEvery && this._cholN === m) return true;
            if (!this._chol || this._chol.length < m * m) { this._chol = new Float64Array(m * m); this._cholL = new Float64Array(m); this._cholR = new Float64Array(m); }
            else if (this._cholKept) this._chol = new Float64Array(this._chol.length);
            this._cholKept = false;
            const L = this._chol.fill(0, 0, m * m);
            if (this.kspace) this._fillDense(L, store, sim, m);
            else {
                this._assemble(store, sim);
                const { diag, _rowStart, _cols, _vals } = this;
                for (let a = 0; a < m; a++) {
                    L[a * m + a] = diag;
                    for (let k = _rowStart[a], e = _rowStart[a + 1]; k < e; k++) L[_cols[k] * m + a] = _vals[k];
                }
            }
            for (let j = 0; j < m; j++) {
                const rj = j * m;
                let d = L[rj + j];
                for (let k = 0; k < j; k++) d -= L[rj + k] * L[rj + k];
                if (!(d > 0)) { this._cholN = 0; this._needFactor = true; return false; }
                const ljj = Math.sqrt(d);
                L[rj + j] = ljj;
                for (let i = j + 1; i < m; i++) {
                    const ri = i * m;
                    let v = L[ri + j];
                    for (let k = 0; k < j; k++) v -= L[ri + k] * L[rj + k];
                    L[ri + j] = v / ljj;
                }
            }
            this._cholN = m;
            this._factorAge = 0;
            this._needFactor = false;
            this.factorizations++;
            const { _onesL, _onesR, _actA, nLeft } = this;
            for (let c = 0; c < m; c++) { _onesL[c] = _actA[c] < nLeft ? 1 : 0; _onesR[c] = 1 - _onesL[c]; }
            this._cholSolve(_onesL, this._cholL);
            this._cholSolve(_onesR, this._cholR);
            return true;
        }

        _setupLR(store, sim) {
            const W = sim.width, H = sim.height, k = this.coulomb;
            if (!this._table || this._tableW !== W || this._tableH !== H) {
                this._table = reciprocalPairTable({ alpha: k.alpha, width: W, height: H, coupling: k.C });
                this._tableW = W; this._tableH = H;
                this._needFactor = true;
            }
            this.kspace.setup(sim, store);
            this._diagLR = this.eta === null ? k.energy(this.selfRadius) + this._table.at(this.selfRadius, 0) : this._selfGauss + this.kspace.madelung;
        }

        // Lower triangle of the dense matrix: real space at the minimum image plus the tabulated reciprocal part.
        _fillDense(L, store, sim, m) {
            const { x, y } = store, { active, coulomb, slab, _table: table, _diagLR: diag } = this;
            const W = sim.width, H = sim.height, rc2 = coulomb.rc2;
            for (let a = 0; a < m; a++) {
                const i = active[a], xi = x[i], yi = y[i];
                L[a * m + a] = diag;
                for (let b = a + 1; b < m; b++) {
                    const j = active[b];
                    let dx = xi - x[j], dy = yi - y[j];
                    dx -= W * Math.round(dx / W); dy -= H * Math.round(dy / H);
                    const r2 = dx * dx + dy * dy;
                    L[b * m + a] = (r2 < rc2 ? coulomb.energy(Math.sqrt(r2)) + this._smearedPair(r2) : 0) + table.at(dx, dy) + (slab ? slab.pair(xi - x[j], sim) : 0);
                }
            }
        }

        // Real-space potential of the non-gold charges and the probe at the active sites (minimum image in x and y),
        // plus the solver's reciprocal and background part.
        _electrolytePotentialLR(store, sim) {
            const { x, y, charge, count } = store;
            const { n, gold, active, nActive, coulomb, phi, _phiK: phiK } = this;
            const rc = coulomb.rc, rc2 = coulomb.rc2, W = sim.width, H = sim.height;
            if (!this._isGold || this._isGold.length < count) this._isGold = new Uint8Array(count);
            const isGold = this._isGold.fill(0);
            for (let a = 0; a < n; a++) isGold[gold[a]] = 1;
            const nx = Math.max(1, Math.floor(W / rc)), ny = Math.max(1, Math.floor(H / rc));
            if (!this._head || this._head.length !== nx * ny) this._head = new Int32Array(nx * ny);
            if (!this._next || this._next.length < count) this._next = new Int32Array(count);
            const head = this._head.fill(-1), next = this._next;
            const cx = v => cellIndex(v, W, nx, true), cy = v => cellIndex(v, H, ny, true);
            for (let j = 0; j < count; j++) {
                if (isGold[j] || charge[j] === 0) continue;
                const c = cx(x[j]) * ny + cy(y[j]);
                next[j] = head[c]; head[c] = j;
            }
            const cols = [], rows = [];
            for (let a = 0; a < nActive; a++) {
                const i = active[a], xi = x[i], yi = y[i], ci = cx(xi), cj = cy(yi);
                cols.length = 0; rows.length = 0;
                for (let o = -1; o <= 1; o++) {
                    const ax = (ci + o + nx) % nx, ay = (cj + o + ny) % ny;
                    if (!cols.includes(ax)) cols.push(ax);
                    if (!rows.includes(ay)) rows.push(ay);
                }
                let v = 0;
                for (const ax of cols) for (const ay of rows) {
                    for (let j = head[ax * ny + ay]; j !== -1; j = next[j]) {
                        let dx = xi - x[j], dy = yi - y[j];
                        dx -= W * Math.round(dx / W); dy -= H * Math.round(dy / H);
                        const d2 = dx * dx + dy * dy;
                        if (d2 < rc2) v += charge[j] * coulomb.energyR2(d2);
                    }
                }
                const p = coulomb.probe;
                if (p && p.q) {
                    const pk = coulomb.probeKernel ?? coulomb;
                    let dx = xi - p.x, dy = yi - p.y;
                    dx -= W * Math.round(dx / W); dy -= H * Math.round(dy / H);
                    const d2 = dx * dx + dy * dy;
                    if (d2 < pk.rc2) v += p.q * pk.energyR2(d2);
                }
                phi[a] = v;
            }
            this.kspace.potentialAt(store, sim, active.subarray(0, nActive), phiK, isGold);
            if (this.slab) this.slab.addPotentialAt(store, sim, active.subarray(0, nActive), phiK, isGold);
            for (let a = 0; a < nActive; a++) phi[a] += phiK[a];
        }

        // One conductor under a field E: q = s + psi u + E w with u = A^-1 1 and w = A^-1 x (unwrapped); neutrality fixes psi,
        // so the left charge is Q0 + K E. The modes pick E: from the potential, from the charge, or by the thermo-potentiostat.
        _solveField(store, sim, m, q0, elapsed, hold) {
            const { nLeft, _cx: cs, _cl: cl, _cr: cr, _cw: cw, _b: b, _xt: xt, _actA: actA } = this, Wd = sim.width;
            for (let c = 0; c < m; c++) b[c] = xt[actA[c]];
            this._cholSolve(b, cw);
            let S = 0, U = 0, Wt = 0, SL = 0, UL = 0, WL = 0;
            for (let c = 0; c < m; c++) {
                const u = cl[c] + cr[c];
                S += cs[c]; U += u; Wt += cw[c];
                if (actA[c] < nLeft) { SL += cs[c]; UL += u; WL += cw[c]; }
            }
            const K = WL - Wt * UL / U, Q0 = SL - S * UL / U;
            if (!Number.isFinite(K + Q0) || !(K > 0)) { this.failures++; return; }
            const C0 = K / Wd;
            this.vacuumCapacitance = C0;
            let E;
            if (this.mode === 'potential') E = this.potential / Wd;
            else if (hold) E = (q0 - Q0) / K;
            else {
                const c = Math.exp(-elapsed / this.thermoTau), kT = KB * this.temperature, dPsi = Wd * (q0 - Q0) / K;
                const Q = q0 - C0 * (dPsi - this.potential) * (1 - c) + Math.sqrt(Math.max(0, kT * C0 * (1 - c * c))) * this.rng.gaussian();
                E = (Q - Q0) / K;
            }
            const psi = -(S + E * Wt) / U, { charge } = store;
            this.solves++;
            let qL = 0;
            for (let a = 0; a < this.n; a++) charge[this.gold[a]] = 0;
            for (let c = 0; c < m; c++) {
                const a = actA[c], q = cs[c] + psi * (cl[c] + cr[c]) + E * cw[c];
                this.x[a] = cs[c]; this.yL[a] = cl[c]; this.yR[a] = cr[c];
                charge[this.active[c]] = q;
                if (a < nLeft) qL += q;
            }
            this.field.field = E;
            this.charge = qL;
            this.potentialDifference = E * Wd;
            this._stale = false;
        }

        _cholSolve(b, out) {
            const L = this._chol, m = this._cholN;
            for (let i = 0; i < m; i++) {
                const ri = i * m;
                let v = b[i];
                for (let k = 0; k < i; k++) v -= L[ri + k] * out[k];
                out[i] = v / L[ri + i];
            }
            for (let i = m - 1; i >= 0; i--) {
                let v = out[i];
                for (let k = i + 1; k < m; k++) v -= L[k * m + i] * out[k];
                out[i] = v / L[i * m + i];
            }
        }

        _assemble(store, sim) {
            const { x, y } = store;
            const { nActive: n, active: gold, coulomb, _rowStart } = this;
            const rc2 = coulomb.rc2, H = sim.height;
            const bc = sim.boundary, wrap = bc?.isPeriodic ?? false;
            checkCutoff(sim, coulomb.rc, 'ConstantPotential');
            let cols = this._cols, vals = this._vals, nnz = 0;
            for (let a = 0; a < n; a++) {
                _rowStart[a] = nnz;
                const i = gold[a], xi = x[i], yi = y[i];
                if (nnz + n > cols.length) {
                    const grown = new Int32Array(cols.length * 2), grownV = new Float64Array(cols.length * 2);
                    grown.set(cols); grownV.set(vals);
                    this._cols = cols = grown; this._vals = vals = grownV;
                }
                for (let b = a + 1; b < n; b++) {
                    const j = gold[b];
                    const dx = xi - x[j];
                    if (dx * dx >= rc2) continue;
                    let dy = yi - y[j];
                    if (wrap) dy -= H * Math.round(dy / H);
                    const d2 = dx * dx + dy * dy;
                    if (d2 < rc2) { cols[nnz] = b; vals[nnz++] = coulomb.energyR2(d2) + this._smearedPair(d2); }
                }
            }
            _rowStart[n] = nnz;
        }

        _electrolytePotential(store, sim) {
            const { x, y, charge, count } = store;
            const { n, gold, active, nActive, coulomb, phi } = this;
            const rc = coulomb.rc, rc2 = coulomb.rc2, H = sim.height;
            const bc = sim.boundary, wrap = bc?.isPeriodic ?? false;

            if (!this._isGold || this._isGold.length < count) this._isGold = new Uint8Array(count);
            const isGold = this._isGold.fill(0);
            for (let a = 0; a < n; a++) isGold[gold[a]] = 1;

            const nx = Math.max(1, Math.floor(sim.width / rc));
            const ny = Math.max(1, Math.floor(sim.height / rc));
            if (!this._head || this._head.length !== nx * ny) this._head = new Int32Array(nx * ny);
            if (!this._next || this._next.length < count) this._next = new Int32Array(count);
            const head = this._head.fill(-1), next = this._next;
            const cx = v => cellIndex(v, sim.width, nx, false);
            const cy = v => cellIndex(v, H, ny, wrap);
            // Only sites within rc of an active gold atom contribute: skip the band between the electrodes.
            const mid = 0.5 * sim.width;
            let reachL = -Infinity, reachR = Infinity;
            for (let a = 0; a < nActive; a++) {
                const xa = x[active[a]];
                if (xa < mid) reachL = Math.max(reachL, xa + rc); else reachR = Math.min(reachR, xa - rc);
            }
            for (let j = 0; j < count; j++) {
                if (isGold[j] || charge[j] === 0) continue;
                if (x[j] > reachL && x[j] < reachR) continue;
                const c = cx(x[j]) * ny + cy(y[j]);
                next[j] = head[c];
                head[c] = j;
            }

            const ys = this._ys;
            for (let a = 0; a < nActive; a++) {
                const i = active[a], xi = x[i], yi = y[i];
                const ci = cx(xi), cj = cy(yi);
                let nys = 0;
                if (wrap && ny < 3) for (let k = 0; k < ny; k++) ys[nys++] = k;
                else for (let o = -1; o <= 1; o++) {
                    const ay = wrap ? (cj + o + ny) % ny : cj + o;
                    if (ay >= 0 && ay < ny) ys[nys++] = ay;
                }
                let v = 0;
                for (let ox = -1; ox <= 1; ox++) {
                    const ax = ci + ox;
                    if (ax < 0 || ax >= nx) continue;
                    for (let m = 0; m < nys; m++) {
                        const ay = ys[m];
                        for (let j = head[ax * ny + ay]; j !== -1; j = next[j]) {
                            const dx = xi - x[j];
                            let dy = yi - y[j];
                            if (wrap) dy -= H * Math.round(dy / H);
                            const d2 = dx * dx + dy * dy;
                            if (d2 < rc2) v += charge[j] * coulomb.energyR2(d2);
                        }
                    }
                }
                const p = coulomb.probe;
                if (p) {
                    const pk = coulomb.probeKernel ?? coulomb;
                    const dx = xi - p.x;
                    let dy = yi - p.y;
                    if (wrap) dy -= H * Math.round(dy / H);
                    const d2 = dx * dx + dy * dy;
                    if (d2 < pk.rc2) v += p.q * pk.energyR2(d2);
                }
                phi[a] = v;
            }
        }

        _matvec(v, out) {
            const { nActive: n, diag, _rowStart, _cols, _vals } = this;
            for (let a = 0; a < n; a++) out[a] = diag * v[a];
            for (let a = 0; a < n; a++) {
                const va = v[a];
                let s = 0;
                for (let k = _rowStart[a], e = _rowStart[a + 1]; k < e; k++) {
                    const b = _cols[k], w = _vals[k];
                    s += w * v[b];
                    out[b] += w * va;
                }
                out[a] += s;
            }
        }

        _cg(q, b) {
            const { nActive: n, _r: r, _p: p, _Ap: Ap } = this;
            this._matvec(q, Ap);
            let rr = 0, bb = 0;
            for (let a = 0; a < n; a++) {
                r[a] = b[a] - Ap[a];
                p[a] = r[a];
                rr += r[a] * r[a];
                bb += b[a] * b[a];
            }
            if (!Number.isFinite(rr + bb)) return -1;
            const target = this.tolerance * this.tolerance * bb;
            let it = 0;
            while (rr > target && rr > 1e-300 && it < this.maxIterations) {
                this._matvec(p, Ap);
                let pAp = 0;
                for (let a = 0; a < n; a++) pAp += p[a] * Ap[a];
                if (!(pAp > 0) || !Number.isFinite(pAp)) return -1;
                const alpha = rr / pAp;
                let rn = 0;
                for (let a = 0; a < n; a++) {
                    q[a] += alpha * p[a];
                    r[a] -= alpha * Ap[a];
                    rn += r[a] * r[a];
                }
                const beta = rn / rr;
                for (let a = 0; a < n; a++) p[a] = r[a] + beta * p[a];
                if (!Number.isFinite(rn)) return -1;
                rr = rn;
                it++;
            }
            return rr > target && rr > 1e-300 ? -1 : it;
        }
    }

    function checkLJ(species, pairs) {
        for (const [name, sp] of Object.entries(species)) {
            positive(`forceField '${name}' sigma`, sp.sigma);
            nonNegative(`forceField '${name}' epsilon`, sp.epsilon);
        }
        for (const [key, p] of Object.entries(pairs)) {
            if (!(Number.isFinite(p.sigma) && p.sigma > 0) || !(Number.isFinite(p.epsilon) && p.epsilon >= 0))
                throw new RangeError(`forceField.pairs ${key} needs a finite positive sigma and a non-negative epsilon, or 'mix'`);
        }
    }

    function ljForce({ cutoff }, { species, pairs, neighbor, checkCutoff }) {
        positive('pair cutoff', cutoff);
        checkLJ(species, pairs);
        checkCutoff('pair cutoff', cutoff);
        const ljSpecies = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, { epsilon: sp.epsilon, sigma: sp.sigma }]));
        return new LJForce({ species: ljSpecies, cutoff, overrides: pairs, ...(neighbor.skin !== undefined && { skin: neighbor.skin }) });
    }

    const LJ_SPECIES = { epsilon: 'energy', sigma: 'length' };

    registerPairStyle('lj/cut', { keys: { cutoff: 'length' }, species: LJ_SPECIES, make: ljForce });

    registerPairStyle('lj/cut/coul/dsf', {
        keys: { cutoff: 'length', coulCutoff: 'length', alpha: 'inverseLength' }, species: LJ_SPECIES, coulomb: true,
        make(params, context) {
            const lj = ljForce(params, context);
            const cutoff = params.coulCutoff ?? params.cutoff;
            positive('pair coulCutoff', cutoff);
            context.checkCutoff('pair coulCutoff', cutoff);
            return [lj, new CoulombPairForce({ skin: context.neighbor.skin ?? 0, kernel: new DSFKernel({ cutoff, coupling: context.coupling, ...(params.alpha !== undefined && { alpha: params.alpha }) }) })];
        },
    });

    // Shifted-force LJ (the exact derivative of U(r) - U(rc) + fc (r^2 - rc^2) / 2, with fc the force over r at rc; LAMMPS
    // lj/smooth/linear shifts the force itself, so the two differ by a few percent inside the cutoff) and Coulomb
    // on one PackedPairForce, which needs a box periodic in y and leaves out pairs within a rigid molecule and bonded pairs
    // of special weight 0; species with no epsilon and sigma carry no LJ site. Pairs between two frozen atoms are skipped.
    function packedPair(style, params, { sim, species, pairs, neighbor, checkCutoff, frozen, charged, weights }, makeKernel) {
        const { cutoff, coulCutoff = cutoff, shellEvery = 1, clamp } = params;
        positive('pair cutoff', cutoff);
        positive('pair coulCutoff', coulCutoff);
        checkCutoff('pair cutoff', cutoff);
        checkCutoff('pair coulCutoff', coulCutoff);
        if (!Number.isInteger(shellEvery) || shellEvery < 1) throw new RangeError(`createSystem pair '${style}': shellEvery must be a positive integer`);
        if (!sim.boundary.periodicY) throw new RangeError(`createSystem pair '${style}': needs a boundary periodic in y; use 'lj/cut/coul/dsf' for others`);
        if ([...weights.lj, ...weights.coul].some(w => w !== 0 && w !== 1)) throw new RangeError(`createSystem pair '${style}': special weights must be 0 or 1; use 'lj/cut/coul/dsf' for others`);
        const ljTypes = {};
        for (const [name, { epsilon, sigma }] of Object.entries(species)) {
            if (epsilon === undefined && sigma === undefined) continue;
            positive(`forceField '${name}' sigma`, sigma);
            nonNegative(`forceField '${name}' epsilon`, epsilon);
            ljTypes[name] = { epsilon, sigma };
        }
        const ljPairs = Object.entries(pairs).map(([key, p]) => {
            const [a, b] = key.split('-');
            if (!(a in ljTypes) || !(b in ljTypes)) throw new RangeError(`createSystem pair '${style}': forceField.pairs ${key} names a species without epsilon and sigma`);
            if (!(p.sigma > 0) || !(p.epsilon >= 0)) throw new RangeError(`forceField.pairs ${key} needs a finite positive sigma and a non-negative epsilon, or 'mix'`);
            return { types: [a, b], epsilon: p.epsilon, sigma: p.sigma };
        });
        const minSigma = Math.min(...Object.values(ljTypes).map(t => t.sigma));
        if (clamp !== undefined) positive('pair clamp', clamp);
        return new PackedPairForce({
            kernel: makeKernel(coulCutoff), ljCutoff: cutoff, skin: neighbor.skin ?? 2.0, shellEvery, ljTypes, ljPairs,
            alwaysCharged: charged, anchored: frozen, clamp: clamp ?? (Number.isFinite(minSigma) ? minSigma / 2 : null),
        });
    }

    registerPairStyle('lj/sf/coul/dsf', {
        keys: { cutoff: 'length', coulCutoff: 'length', alpha: 'inverseLength', shellEvery: null, clamp: 'length' }, species: LJ_SPECIES, coulomb: true,
        make: (params, context) => packedPair('lj/sf/coul/dsf', params, context,
            rc => new DSFKernel({ cutoff: rc, coupling: context.coupling, ...(params.alpha !== undefined && { alpha: params.alpha }) })),
    });

    // As lj/sf/coul/dsf with the real-space part of an Ewald sum; the top-level kspace adds the reciprocal part.
    registerPairStyle('lj/sf/coul/long', {
        keys: { cutoff: 'length', coulCutoff: 'length', shellEvery: null, clamp: 'length' }, species: LJ_SPECIES, coulomb: true, longRange: true,
        make: (params, context) => packedPair('lj/sf/coul/long', params, context,
            rc => new EwaldKernel({ cutoff: rc, coupling: context.coupling, accuracy: context.kspaceInput.accuracy ?? 1e-5 })),
    });

    // Constant-potential electrodes on two groups, as LAMMPS fix electrode/conp, solved with the pair style's Coulomb
    // kernel and, when present, the kspace solver and the efield fix. createSystem puts it first among the forces.
    registerFixStyle('electrode/conp', {
        keys: {
            left: null, right: null, potential: 'energy/charge', mode: null, charge: 'charge', sites: null, every: null, selfRadius: 'length', eta: 'inverseLength',
            invertEvery: null, planeLeft: 'length', planeRight: 'length', temperature: 'temperature', thermoTau: 'time',
        },
        make({ left, right, planeLeft, planeRight, ...rest }, { sim, rng, coulomb, kspace, slab, field }) {
            if (!coulomb) throw new RangeError("createSystem fix 'electrode/conp': needs a pair style with Coulomb");
            const indices = name => {
                const g = sim.groups.get(name);
                if (!g) throw new RangeError(`createSystem fix 'electrode/conp': unknown group '${name}'`);
                return g.indices;
            };
            if (kspace && !field && !slab) throw new RangeError("createSystem fix 'electrode/conp': with kspace it needs the efield fix, which sets the potential drop across the periodic x boundary, or kspace slab: true with a vacuum gap at that boundary, which makes the electrodes two conductors");
            if (field && slab) throw new RangeError("createSystem fix 'electrode/conp': the efield fix and kspace slab: true exclude each other");
            if (planeLeft === undefined || planeRight === undefined) throw new RangeError("createSystem fix 'electrode/conp': needs planeLeft and planeRight");
            return new ConstantPotential({ ...rest, coulomb, left: indices(left), right: indices(right), planeLeft, planeRight, kspace, slab, field, rng });
        },
    });

    // A uniform field along +x on every charge, as LAMMPS fix efield (kcal/(mol Å e) in real units).
    registerFixStyle('efield', {
        keys: { field: 'energy/length/charge' },
        make({ field }, context) {
            if (!Number.isFinite(field)) throw new RangeError("createSystem fix 'efield': field must be finite");
            return (context.field = new FiniteFieldForce({ field }));
        },
    });

    // Tethers to a point and distance restraints: entries [{ atom, point: { x, y }, k, r0, w }] and [{ atoms: [i, j], k, r0, w }]
    // with k in energy/length^2 and r0 and the point in length.
    registerFixStyle('restrain', {
        keys: { entries: null },
        make({ entries }, { sim }) {
            if (!Array.isArray(entries)) throw new TypeError("createSystem fix 'restrain': entries must be an array");
            const u = sim.units, length = v => (typeof v === 'number' ? u.toInternal('length', v) : v);
            return new RestraintForce({
                entries: entries.map(e => !e || typeof e !== 'object' ? e : {
                    ...e,
                    ...(typeof e.k === 'number' && { k: u.toInternal('energy/length^2', e.k) }),
                    ...(e.r0 !== undefined && { r0: length(e.r0) }),
                    ...(e.point && typeof e.point === 'object' && { point: { x: length(e.point.x), y: length(e.point.y) } }),
                }),
            });
        },
    });

    const skinOf = neighbor => (neighbor.skin !== undefined ? { skin: neighbor.skin } : {});
    const withCutoff = build => (params, context) => {
        positive('pair cutoff', params.cutoff);
        context.checkCutoff('pair cutoff', params.cutoff);
        return build(params, context);
    };

    registerPairStyle('buck', {
        keys: { cutoff: 'length' }, species: { A: 'energy', rho: 'length', C: 'energy*length^6' },
        make: withCutoff(({ cutoff }, { species, pairs, neighbor }) => new BuckinghamForce({ species, overrides: pairs, cutoff, ...skinOf(neighbor) })),
    });

    registerPairStyle('yukawa', {
        keys: { kappa: 'inverseLength', cutoff: 'length' }, species: { A: 'energy*length' },
        make: withCutoff(({ kappa, cutoff }, { species, pairs, neighbor }) => {
            nonNegative('pair kappa', kappa);
            return new YukawaForce({ species, overrides: pairs, kappa, cutoff, ...skinOf(neighbor) });
        }),
    });

    registerPairStyle('soft', {
        keys: { cutoff: 'length' }, species: { A: 'energy' },
        make: withCutoff(({ cutoff }, { species, pairs, neighbor }) => new SoftForce({ species, overrides: pairs, cutoff, ...skinOf(neighbor) })),
    });

    registerPairStyle('wca', {
        keys: {}, species: LJ_SPECIES,
        make(params, { species, pairs, neighbor, checkCutoff }) {
            checkLJ(species, pairs);
            const ljSpecies = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, { epsilon: sp.epsilon, sigma: sp.sigma }]));
            const force = new LJForce({ species: ljSpecies, overrides: pairs, cutoffMult: 2 ** (1 / 6), ...skinOf(neighbor) });
            checkCutoff('the wca cutoff 2^(1/6) sigma', force.maxCutoff);
            return force;
        },
    });

    const toMorse = (where, c) => {
        nonNegative(`${where} D0`, c.D0);
        positive(`${where} alpha`, c.alpha);
        positive(`${where} r0`, c.r0);
        return { De: c.D0, a: c.alpha, re: c.r0 };
    };
    registerPairStyle('morse', {
        keys: { cutoff: 'length' }, species: { D0: 'energy', alpha: 'inverseLength', r0: 'length' },
        make: withCutoff(({ cutoff }, { species, pairs, neighbor }) => new MorseForce({
            species: Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, toMorse(`forceField '${n}'`, sp)])),
            overrides: Object.fromEntries(Object.entries(pairs).map(([k, p]) => [k, toMorse(`forceField.pairs ${k}`, p)])),
            cutoff, minDistMult: 0, ...skinOf(neighbor),
        })),
    });

    // Every thermostat style also takes an optional group (a name from the input's groups) and every (act every n steps).
    const thermostat = (keys, build) => ({
        keys: { ...keys, group: null, every: null },
        make(params, context) {
            for (const k of Object.keys(keys)) (k === 'temperature' ? nonNegative : positive)(`fix '${context.style}' ${k}`, params[k]);
            const { group = null, every = 1 } = params;
            if (group !== null && !context.sim.groups.has(group)) throw new RangeError(`createSystem fix '${context.style}': unknown group '${group}'`);
            return build(params, { ...context, scope: { group, every, rng: context.rng } });
        },
    });

    // Fixes the group's atoms (zero velocity, not integrated), as LAMMPS fix setforce 0 0 0 on a group; it is applied before
    // the pair style, which may skip pairs between two frozen atoms.
    registerFixStyle('freeze', {
        keys: { group: null },
        topology: true,
        make({ group }, { sim, frozen }) {
            const g = sim.groups.get(group);
            if (!g) throw new RangeError(`createSystem fix 'freeze': unknown group '${group}'`);
            if (g.indices.some(i => sim.store.body[i] >= 0)) throw new RangeError(`createSystem fix 'freeze': group '${group}' holds rigid-body members, which the body set integrates`);
            sim.setFixed(g.indices, true);
            for (const i of g.indices) frozen[i] = 1;
            return null;
        },
    });
    // Caps the group's speed once a step, between the drifts, at xmax (length) per step, as LAMMPS fix nve/limit but with
    // an approximate displacement bound, tallying the kinetic energy it removes as heat.
    registerFixStyle('nve/limit', {
        keys: { group: null, xmax: 'length' },
        make({ group, xmax }, { sim }) {
            positive("createSystem fix 'nve/limit' xmax", xmax);
            if (!sim.groups.has(group)) throw new RangeError(`createSystem fix 'nve/limit': unknown group '${group}'`);
            sim.addVelocityLimit(new VelocityLimit({ group, maxDisplacement: xmax }));
            return null;
        },
    });
    registerFixStyle('langevin', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { scope }) => new LangevinThermostat({ temperature: f.temperature, gamma: 1 / f.damp, ...scope })));
    registerFixStyle('nvt', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { scope }) => new NoseHooverChainThermostat({ temperature: f.temperature, tau: f.damp, ...scope })));
    registerFixStyle('temp/berendsen', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { scope }) => new BerendsenThermostat({ temperature: f.temperature, tau: f.damp, ...scope })));
    registerFixStyle('temp/csvr', thermostat({ temperature: 'temperature', damp: 'time' }, (f, { scope }) => new CSVRThermostat({ temperature: f.temperature, tau: f.damp, ...scope })));
    registerFixStyle('temp/csvr/regional', thermostat({ temperature: 'temperature', damp: 'time', region: 'length' }, (f, { scope }) => new RegionalCSVRThermostat({ temperature: f.temperature, tau: f.damp, region: f.region, ...scope })));
    registerFixStyle('andersen', thermostat({ temperature: 'temperature', nu: 'frequency' }, (f, { scope }) => new AndersenThermostat({ temperature: f.temperature, nu: f.nu, ...scope })));

    // check(coeffs, where) gets one type's coefficients in internal units, from createSystem and topology.defineBondType alike.
    registerBondStyle('harmonic', {
        coeffs: { K: 'energy/length^2', r0: 'length' },
        check: (c, where) => { nonNegative$1(`${where} K`, c.K); nonNegative$1(`${where} r0`, c.r0); },
        make: (params, { topology, skipTypes }) => new HarmonicBondForce({ topology, skipTypes }),
    });

    registerBondStyle('fene', {
        coeffs: { K: 'energy/length^2', R0: 'length', epsilon: 'energy', sigma: 'length' },
        check: (c, where) => { nonNegative$1(`${where} K`, c.K); positive$2(`${where} R0`, c.R0); nonNegative$1(`${where} epsilon`, c.epsilon); positive$2(`${where} sigma`, c.sigma); },
        make: (params, { topology, skipTypes }) => new FENEBondForce({ topology, skipTypes }),
    });

    registerAngleStyle('harmonic', {
        coeffs: { K: 'energy', theta0: null },
        check: (c, where) => {
            nonNegative$1(`${where} K`, c.K);
            if (!Number.isFinite(c.theta0) || c.theta0 < 0 || c.theta0 > 180) throw new RangeError(`${where} theta0 must be between 0 and 180 degrees`);
        },
        make: (params, { topology }) => new HarmonicAngleForce({ topology }),
    });

    // E = K |u1 + u2 + u3|^2; K in energy per rad^2, as the harmonic angle's K.
    registerTrigonalStyle('cosine', {
        coeffs: { K: 'energy' },
        check: (c, where) => nonNegative$1(`${where} K`, c.K),
        make: (params, { topology }) => new TrigonalForce({ topology }),
    });

    // Fixed distances between atom pairs, [[i, j, length], ...] in Å. Positions by SHAKE (Ryckaert, Ciccotti and
    // Berendsen 1977) against the bond vectors before the drift, which also corrects the velocities by the displacement
    // over h; velocities by RATTLE (Andersen 1983), removing each pair's relative velocity along its bond. Iterates until
    // every length is within tolerance (relative) and every stretching rate below tolerance (1/fs), and throws past
    // maxIter. Fixed atoms do not move.
    class RattleConstraint extends Constraint {
        constructor({ pairs, tolerance = 1e-10, maxIter = 500 }) {
            super();
            if (!Array.isArray(pairs)) throw new RangeError('RattleConstraint: pairs must be [[i, j, length], ...]');
            for (const p of pairs) {
                if (!Array.isArray(p) || p.length !== 3 || !Number.isInteger(p[0]) || !Number.isInteger(p[1]) || p[0] === p[1] || !(p[2] > 0)) {
                    throw new RangeError(`RattleConstraint: each pair must be [i, j, length] with i != j and length > 0, got ${JSON.stringify(p)}`);
                }
            }
            if (!(tolerance > 0)) throw new RangeError('RattleConstraint: tolerance must be positive');
            if (!Number.isInteger(maxIter) || maxIter <= 0) throw new RangeError('RattleConstraint: maxIter must be a positive integer');
            this._pairs = pairs.map(p => [...p]);
            this._view = null;
            this.tolerance = tolerance;
            this.maxIter = maxIter;
        }

        // A view of the topology's bonds of the given types, each held at its type's r0, followed on every call: adding or
        // removing such a bond adds or removes a constraint, and atom removal needs no renumbering here.
        static fromTopology(topology, types, { tolerance, maxIter } = {}) {
            if (!(types instanceof Set)) throw new RangeError('RattleConstraint.fromTopology: types must be a Set of bond type names');
            const c = new RattleConstraint({ pairs: [], ...(tolerance !== undefined && { tolerance }), ...(maxIter !== undefined && { maxIter }) });
            c._view = { topology, types, version: -1, typesSeen: -1 };
            return c;
        }

        get pairs() {
            const view = this._view;
            if (!view) return this._pairs;
            const top = view.topology, table = top.tables.bond, rows = top.coefficients('bond');
            if (view.version !== table.version || view.typesSeen !== rows.length) {
                const columns = top.coefficientNames('bond'), r0 = columns.indexOf('r0'), names = top.typeNames('bond'), pairs = [];
                for (let b = 0; b < table.count; b++) {
                    const t = table.type[b];
                    if (!view.types.has(names[t])) continue;
                    if (r0 < 0) throw new RangeError(`RattleConstraint: bond type '${names[t]}' has ${columns.join(', ')}, without the r0 a bond is held at`);
                    const d = rows[t][r0];
                    if (!(d > 0)) throw new RangeError(`RattleConstraint: bond type '${names[t]}' needs a positive r0 to be constrained`);
                    pairs.push([table.atoms[2 * b], table.atoms[2 * b + 1], d]);
                }
                this._pairs = pairs;
                view.version = table.version;
                view.typesSeen = rows.length;
            }
            return this._pairs;
        }

        dof(group = null) {
            const pairs = this.pairs;
            if (!group) return pairs.length;
            let n = 0;
            for (const [i, j] of pairs) if (group.has(i) && group.has(j)) n++;
            return n;
        }

        positions(sim, reference, h) {
            const { x, y, vx, vy, mass, fixed } = sim.store, bc = sim.boundary, tol2 = 2 * this.tolerance, pairs = this.pairs;
            for (let iter = 0; iter < this.maxIter; iter++) {
                let done = true;
                for (const [i, j, d] of pairs) {
                    const wi = fixed[i] ? 0 : 1 / mass[i], wj = fixed[j] ? 0 : 1 / mass[j];
                    if (wi + wj === 0) continue;
                    const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
                    const d2 = d * d, diff = d2 - (dx * dx + dy * dy);
                    if (Math.abs(diff) <= tol2 * d2) continue;
                    done = false;
                    const [rx, ry] = bc.minImage(reference.x[i] - reference.x[j], reference.y[i] - reference.y[j], sim);
                    const dot = rx * dx + ry * dy;
                    if (!(Math.abs(dot) > 1e-12 * d2)) throw new Error(`RattleConstraint: bond ${i}-${j} turned perpendicular to itself in one step; reduce the time step`);
                    const g = diff / (2 * dot * (wi + wj));
                    x[i] += g * wi * rx; y[i] += g * wi * ry;
                    x[j] -= g * wj * rx; y[j] -= g * wj * ry;
                    vx[i] += g * wi * rx / h; vy[i] += g * wi * ry / h;
                    vx[j] -= g * wj * rx / h; vy[j] -= g * wj * ry / h;
                }
                if (done) return iter > 0;
            }
            throw new Error(`RattleConstraint did not converge in ${this.maxIter} iterations; reduce the time step or loosen the tolerance`);
        }

        // SHAKE along the present bond vectors, then RATTLE. An infinite h makes the position move instantaneous, so it
        // leaves the velocities to RATTLE.
        project(sim) {
            const { x, y, count } = sim.store;
            const moved = this.positions(sim, { x: x.slice(0, count), y: y.slice(0, count) }, Infinity);
            return this.velocities(sim) || moved;
        }

        velocities(sim) {
            const { x, y, vx, vy, mass, fixed } = sim.store, bc = sim.boundary, pairs = this.pairs;
            for (let iter = 0; iter < this.maxIter; iter++) {
                let done = true;
                for (const [i, j, d] of pairs) {
                    const wi = fixed[i] ? 0 : 1 / mass[i], wj = fixed[j] ? 0 : 1 / mass[j];
                    if (wi + wj === 0) continue;
                    const [dx, dy] = bc.minImage(x[i] - x[j], y[i] - y[j], sim);
                    const dvx = vx[i] - vx[j], dvy = vy[i] - vy[j];
                    const dot = dx * dvx + dy * dvy, d2 = dx * dx + dy * dy;
                    if (Math.abs(dot) <= this.tolerance * d2) continue;
                    done = false;
                    const k = dot / (d2 * (wi + wj));
                    vx[i] -= k * wi * dx; vy[i] -= k * wi * dy;
                    vx[j] += k * wj * dx; vy[j] += k * wj * dy;
                }
                if (done) return iter > 0;
            }
            throw new Error(`RattleConstraint did not converge in ${this.maxIter} iterations; reduce the time step or loosen the tolerance`);
        }

        assertRemovable(index) {
            if (this._view) return;
            if (this._pairs.some(([i, j]) => i === index || j === index)) {
                throw new RangeError(`RattleConstraint: cannot remove atom ${index}, which is constrained`);
            }
        }

        onRemove(index, last) {
            if (this._view) return;
            for (const p of this._pairs) {
                if (p[0] === last) p[0] = index;
                if (p[1] === last) p[1] = index;
            }
        }
    }

    // Holds the centre of mass of a group of atoms where it was at its first application, and its momentum at zero: once
    // a step, after the drifts and before the forces, the group is shifted back and its mean velocity removed. Non-holonomic, so it acts
    // once rather than in every drift; it removes the group's two centre-of-mass degrees of freedom.
    class GroupRecenter extends Constraint {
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

    const TOLERANCE = 1e-10, MAX_REACH = 0.45, STEP = 0.025;

    // ln(sin(pi d) / (pi d))
    const logSinc = d => { const s = Math.PI * d; return Math.abs(s) < 1e-4 ? -s * s / 6 : Math.log(Math.sin(s) / s); };

    // Coefficients C_ab of logSinc(r (v - w)) = sum C_ab T_a(v) T_b(w) for v and w in [-1, 1]. The nearest singularity, one box
    // away, sets how many Chebyshev polynomials the tolerance takes: about 30 where the charges fill 90% of the box.
    function expansion(r) {
        const z = (1 - r) / r, n = Math.ceil(-Math.log(TOLERANCE) / Math.log(z + Math.sqrt(z * z - 1))) + 1;
        const T = (a, k) => Math.cos(Math.PI * a * (k + 0.5) / n), node = Float64Array.from({ length: n }, (_, k) => T(1, k));
        const values = new Float64Array(n * n), half = new Float64Array(n * n), C = new Float64Array(n * n);
        for (let k = 0; k < n; k++) for (let l = 0; l < n; l++) values[k * n + l] = logSinc(r * (node[k] - node[l]));
        for (const [from, to] of [[values, half], [half, C]]) {
            for (let a = 0; a < n; a++) for (let l = 0; l < n; l++) {
                let s = 0;
                for (let k = 0; k < n; k++) s += T(a, k) * from[k * n + l];
                to[l * n + a] = s * (a ? 2 : 1) / n;
            }
        }
        return { n, C };
    }

    // Takes the periodic images along x off an Ewald or PPPM sum, for a slab with a vacuum gap at the x boundary (the purpose of
    // LAMMPS kspace_modify slab, for charges in a plane). Averaged over y, a charge of the lattice has the potential
    // -(2 C / H) ln|sin(pi x / W)| and a row of charges along y alone -(2 C / H) ln|x|, so each pair gets the difference
    // (2 C / H) ln(sin(pi x / W) / (pi x / W)), summed over all pairs through its Chebyshev expansion. What is left of the
    // images varies along y and falls as exp(-2 pi gap / H).
    class SlabCorrection extends Force {
        constructor({ kernel }) {
            super();
            this.kernel = kernel;
            this._reach = 0;
            this._n = 0;
            this._C = null;
            this._sum = null;
            this._value = null;
            this._slope = null;
            this._v = null;
            this._q = null;
            this._f = null;
        }

        // The correction of a pair of unit charges dx apart.
        pair(dx, sim) { return 2 * this.kernel.C / sim.height * logSinc(dx / sim.width); }

        // The potential of the charges not skipped, and its derivative, as Chebyshev series over the part of the box they fill.
        _build(store, sim, skip = null) {
            const { x, charge, count } = store, W = sim.width, p = this.kernel.probe, probed = p && p.q;
            let far = 0;
            for (let i = 0; i < count; i++) {
                if (charge[i] === 0 && !skip?.[i]) continue;
                const u = Math.abs(x[i] / W - Math.floor(x[i] / W) - 0.5);
                if (u > far) far = u;
            }
            if (probed) far = Math.max(far, Math.abs(p.x / W - Math.floor(p.x / W) - 0.5));
            if (far > MAX_REACH) throw new RangeError(`SlabCorrection: the charges span ${(200 * far).toFixed(0)}% of the box width; leave a vacuum gap of at least 10% at the x boundary`);
            const reach = Math.max(STEP, Math.ceil(far / STEP - 1e-9) * STEP);
            if (reach !== this._reach) {
                ({ n: this._n, C: this._C } = expansion(reach));
                this._reach = reach;
                for (const k of ['_sum', '_value', '_slope']) this[k] = new Float64Array(this._n + 2);
            }
            const { _n: n, _C: C, _sum: sum, _value: value, _slope: slope } = this;
            sum.fill(0);
            // Four charges at a time: each recurrence waits on its last step, so four run in about the time of one.
            const v = this._places(count + 4), q = this._q;
            let m = 0;
            for (let i = 0; i < count; i++) if (charge[i] !== 0 && !skip?.[i]) { q[m] = charge[i]; v[m++] = (x[i] / W - Math.floor(x[i] / W) - 0.5) / reach; }
            if (probed) { q[m] = p.q; v[m++] = (p.x / W - Math.floor(p.x / W) - 0.5) / reach; }
            while (m % 4) { q[m] = 0; v[m++] = 0; }
            for (let i = 0; i < m; i += 4) {
                const v0 = 2 * v[i], v1 = 2 * v[i + 1], v2 = 2 * v[i + 2], v3 = 2 * v[i + 3];
                let a0 = q[i], a1 = q[i + 1], a2 = q[i + 2], a3 = q[i + 3], b0 = a0 * v0 / 2, b1 = a1 * v1 / 2, b2 = a2 * v2 / 2, b3 = a3 * v3 / 2;
                for (let k = 0; k < n; k++) {
                    sum[k] += a0 + a1 + a2 + a3;
                    const c0 = v0 * b0 - a0, c1 = v1 * b1 - a1, c2 = v2 * b2 - a2, c3 = v3 * b3 - a3;
                    a0 = b0; b0 = c0; a1 = b1; b1 = c1; a2 = b2; b2 = c2; a3 = b3; b3 = c3;
                }
            }
            const K = 2 * this.kernel.C / sim.height;
            for (let a = 0; a < n; a++) {
                let s = 0;
                for (let b = 0; b < n; b++) s += C[a * n + b] * sum[b];
                value[a] = K * s;
            }
            slope.fill(0);
            for (let a = n - 1; a > 0; a--) slope[a - 1] = slope[a + 1] + 2 * a * value[a];
            slope[0] /= 2;
            for (let a = 0; a < n; a++) slope[a] /= reach * W;
        }

        _places(n) {
            if (!this._v || this._v.length < n) for (const k of ['_v', '_q', '_f']) this[k] = new Float64Array(n + 64);
            return this._v;
        }

        // Clenshaw's sum of a series at x.
        _at(series, x, W) {
            const v = (x / W - Math.floor(x / W) - 0.5) / this._reach, v2 = 2 * v;
            let a = 0, b = 0;
            for (let k = this._n - 1; k > 0; k--) { const c = v2 * a - b + series[k]; b = a; a = c; }
            return v * a - b + series[0];
        }

        apply(store, sim) {
            this._build(store, sim);
            const { fx, charge, count } = store, W = sim.width, p = this.kernel.probe, { _v: v, _f: f, _slope: s, _n: n } = this;
            let m = 0;
            for (let i = 0; i < count; i++) if (charge[i] !== 0) m++;
            // The build left the charges' places in v, in this order.
            for (let i = 0; i < m; i += 4) {
                const v0 = 2 * v[i], v1 = 2 * v[i + 1], v2 = 2 * v[i + 2], v3 = 2 * v[i + 3];
                let a0 = 0, a1 = 0, a2 = 0, a3 = 0, b0 = 0, b1 = 0, b2 = 0, b3 = 0;
                for (let k = n - 1; k > 0; k--) {
                    const sk = s[k], c0 = v0 * a0 - b0 + sk, c1 = v1 * a1 - b1 + sk, c2 = v2 * a2 - b2 + sk, c3 = v3 * a3 - b3 + sk;
                    b0 = a0; a0 = c0; b1 = a1; a1 = c1; b2 = a2; a2 = c2; b3 = a3; a3 = c3;
                }
                f[i] = v0 * a0 / 2 - b0 + s[0]; f[i + 1] = v1 * a1 / 2 - b1 + s[0]; f[i + 2] = v2 * a2 / 2 - b2 + s[0]; f[i + 3] = v3 * a3 / 2 - b3 + s[0];
            }
            m = 0;
            for (let i = 0; i < count; i++) if (charge[i] !== 0) fx[i] -= charge[i] * f[m++];
            if (p && p.q) p.fx = (p.fx ?? 0) - p.q * this._at(this._slope, p.x, W);
        }

        potentialEnergy(store, sim) {
            this._build(store, sim);
            const { x, charge, count } = store, W = sim.width, p = this.kernel.probe;
            let e = p && p.q ? p.q * this._at(this._value, p.x, W) : 0;
            for (let i = 0; i < count; i++) if (charge[i] !== 0) e += charge[i] * this._at(this._value, x[i], W);
            return 0.5 * e;
        }

        // The potential of the charges not skipped, added to out at the sites.
        addPotentialAt(store, sim, sites, out, skip) {
            this._build(store, sim, skip);
            for (let a = 0; a < sites.length; a++) out[a] += this._at(this._value, store.x[sites[a]], sim.width);
        }
    }

    const TWO_PI$1 = 2 * Math.PI;

    // Reciprocal, self and background terms of the quasi-2D Ewald sum by direct summation over k-vectors, the
    // reference solver (cost N times the number of k-vectors). The real-space part is a pair force with the same
    // EwaldKernel. kernel.probe ({ x, y, q }), if set, is a charge outside the store; its force is added to probe.fx, probe.fy.
    class EwaldForce extends Force {
        constructor({ kernel, accuracy = kernel.accuracy ?? 1e-5 }) {
            super();
            if (!Number.isFinite(accuracy) || accuracy <= 0 || accuracy >= 1) throw new RangeError('accuracy must be in (0, 1)');
            this.kernel = kernel;
            this.accuracy = accuracy;
            this._W = NaN;
            this._H = NaN;
            this.madelung = 0;
        }

        setup(sim) {
            if (sim.width === this._W && sim.height === this._H) return;
            checkPeriodicBox(sim, this.kernel.rc);
            const W = sim.width, H = sim.height, { alpha, C } = this.kernel, A = W * H;
            const kmax = kCutoff(alpha, this.accuracy);
            const mmax = Math.floor(kmax * W / TWO_PI$1), nmax = Math.floor(kmax * H / TWO_PI$1);
            const km = [], kn = [], kx = [], ky = [], g = [];
            for (let m = 0; m <= mmax; m++) {
                for (let n = m === 0 ? 1 : -nmax; n <= nmax; n++) {
                    const x = TWO_PI$1 * m / W, y = TWO_PI$1 * n / H;
                    if (x * x + y * y > kmax * kmax) continue;
                    km.push(m); kn.push(n); kx.push(x); ky.push(y); g.push(greens(x, y, alpha, C, A));
                }
            }
            this.nk = g.length;
            this.km = Int32Array.from(km);
            this.kn = Int32Array.from(kn);
            this.kx = Float64Array.from(kx);
            this.ky = Float64Array.from(ky);
            this.g = Float64Array.from(g);
            this.mmax = mmax;
            this.nmax = nmax;
            this.Sr = new Float64Array(this.nk);
            this.Si = new Float64Array(this.nk);
            this._exr = new Float64Array(mmax + 1);
            this._exi = new Float64Array(mmax + 1);
            this._eyr = new Float64Array(2 * nmax + 1);
            this._eyi = new Float64Array(2 * nmax + 1);
            this._W = W;
            this._H = H;
            this._area = A;
            this.madelung = this.pairPotential(0, 0) - 2 * C * alpha / Math.sqrt(Math.PI);
        }

        _phases(x, y) {
            const { mmax, nmax, _exr: xr, _exi: xi, _eyr: yr, _eyi: yi } = this;
            const ax = TWO_PI$1 * x / this._W, ay = TWO_PI$1 * y / this._H;
            const c1 = Math.cos(ax), s1 = Math.sin(ax);
            xr[0] = 1; xi[0] = 0;
            for (let m = 1; m <= mmax; m++) { xr[m] = xr[m - 1] * c1 - xi[m - 1] * s1; xi[m] = xr[m - 1] * s1 + xi[m - 1] * c1; }
            const c2 = Math.cos(ay), s2 = Math.sin(ay);
            yr[nmax] = 1; yi[nmax] = 0;
            for (let n = 1; n <= nmax; n++) {
                const r = yr[nmax + n - 1] * c2 - yi[nmax + n - 1] * s2, i = yr[nmax + n - 1] * s2 + yi[nmax + n - 1] * c2;
                yr[nmax + n] = r; yi[nmax + n] = i;
                yr[nmax - n] = r; yi[nmax - n] = -i;
            }
        }

        // S(k) over charged particles not skipped, plus the probe; returns their total charge.
        _structure(store, skip = null) {
            const { nk, km, kn, nmax, Sr, Si, _exr: xr, _exi: xi, _eyr: yr, _eyi: yi } = this;
            Sr.fill(0); Si.fill(0);
            const { x, y, charge, count } = store;
            let Q = 0;
            const add = (px, py, q) => {
                this._phases(px, py);
                Q += q;
                for (let k = 0; k < nk; k++) {
                    const m = km[k], n = kn[k] + nmax;
                    Sr[k] += q * (xr[m] * yr[n] - xi[m] * yi[n]);
                    Si[k] += q * (xr[m] * yi[n] + xi[m] * yr[n]);
                }
            };
            for (let i = 0; i < count; i++) if (charge[i] !== 0 && !(skip && skip[i])) add(x[i], y[i], charge[i]);
            const p = this.kernel.probe;
            if (p && p.q) add(p.x, p.y, p.q);
            return Q;
        }

        // Force on a charge q at (px, py) from the current S(k), written to out[0], out[1].
        _force(px, py, q, out) {
            const { nk, km, kn, nmax, kx, ky, g, Sr, Si, _exr: xr, _exi: xi, _eyr: yr, _eyi: yi } = this;
            this._phases(px, py);
            let fx = 0, fy = 0;
            for (let k = 0; k < nk; k++) {
                const m = km[k], n = kn[k] + nmax;
                const c = xr[m] * yr[n] - xi[m] * yi[n], s = xr[m] * yi[n] + xi[m] * yr[n];
                const f = 2 * g[k] * q * (Sr[k] * s - Si[k] * c);
                fx += f * kx[k]; fy += f * ky[k];
            }
            out[0] = fx; out[1] = fy;
        }

        apply(store, sim) {
            this.setup(sim);
            this._structure(store);
            const { x, y, charge, count, fx, fy } = store, f = [0, 0];
            for (let i = 0; i < count; i++) {
                if (charge[i] === 0) continue;
                this._force(x[i], y[i], charge[i], f);
                fx[i] += f[0]; fy[i] += f[1];
            }
            const p = this.kernel.probe;
            if (p && p.q) {
                this._force(p.x, p.y, p.q, f);
                p.fx = (p.fx ?? 0) + f[0];
                p.fy = (p.fy ?? 0) + f[1];
            }
        }

        potentialEnergy(store, sim) {
            this.setup(sim);
            const Q = this._structure(store);
            let reciprocal = 0, q2 = 0;
            for (let k = 0; k < this.nk; k++) reciprocal += this.g[k] * (this.Sr[k] ** 2 + this.Si[k] ** 2);
            const { charge, count } = store;
            for (let i = 0; i < count; i++) q2 += charge[i] * charge[i];
            const p = this.kernel.probe;
            if (p && p.q) q2 += p.q * p.q;
            const { alpha, C, selfCoefficient } = this.kernel;
            return { reciprocal, self: selfCoefficient * q2, background: backgroundEnergy(Q, alpha, C, this._area) };
        }

        // Reciprocal and background potential at each site from the charges not skipped (and the probe): the
        // derivative of those energy terms with respect to the site's charge, excluding its own.
        potentialAt(store, sim, sites, out, skip) {
            this.setup(sim);
            const Q = this._structure(store, skip);
            const { nk, km, kn, nmax, g, Sr, Si, _exr: xr, _exi: xi, _eyr: yr, _eyi: yi } = this;
            const { alpha, C } = this.kernel, bg = -2 * C * Math.sqrt(Math.PI) * Q / (this._area * alpha);
            const { x, y } = store;
            for (let a = 0; a < sites.length; a++) {
                this._phases(x[sites[a]], y[sites[a]]);
                let v = 0;
                for (let k = 0; k < nk; k++) {
                    const m = km[k], n = kn[k] + nmax;
                    v += g[k] * ((xr[m] * yr[n] - xi[m] * yi[n]) * Sr[k] + (xr[m] * yi[n] + xi[m] * yr[n]) * Si[k]);
                }
                out[a] = 2 * v + bg;
            }
        }

        // Reciprocal pair potential sum_{k != 0} greens(k) cos(k.d); setup(sim) must have run.
        pairPotential(dx, dy) {
            let v = 0;
            for (let k = 0; k < this.nk; k++) v += this.g[k] * Math.cos(this.kx[k] * dx + this.ky[k] * dy);
            return 2 * v;
        }
    }

    const TWO_PI = 2 * Math.PI;
    const ALIASES = 2;
    const MIN_MESH = 8;
    const MAX_POINTS = 1 << 18;

    const sinc = x => (Math.abs(x) < 1e-12 ? 1 : Math.sin(x) / x);
    const MESH_STATE = ['_W', '_H', '_area', '_qScale', '_table', '_madelung', 'mx', 'my', 'hx', 'hy', 'G', 'estimatedError', '_re', '_im', '_fr', '_fi'];
    const isPow2 = n => Number.isInteger(n) && n > 0 && (n & (n - 1)) === 0;
    const signed = (i, n) => (i < n / 2 ? i : i - n);

    // Particle-particle particle-mesh for the reciprocal part of the quasi-2D Ewald sum (Hockney and Eastwood):
    // B-spline charge assignment of order P, the influence function optimal for ik-differentiation, and the
    // same weights to interpolate the mesh field back, so total momentum is conserved. Accuracy is the RMS force
    // error relative to the force between two unit charges 1 A apart, as LAMMPS: by default the mesh is the coarsest
    // power-of-two mesh, refined along the coarser spacing, whose Hockney-Eastwood error estimate meets it.
    class PPPMForce extends Force {
        constructor({ kernel, accuracy = 1e-5, order = 5, mesh = null }) {
            super();
            if (!Number.isFinite(accuracy) || accuracy <= 0 || accuracy >= 1) throw new RangeError('accuracy must be in (0, 1)');
            if (!Number.isInteger(order) || order < 2 || order > 7) throw new RangeError('order must be an integer from 2 to 7');
            if (mesh !== null && !(Array.isArray(mesh) && mesh.length === 2 && mesh.every(isPow2))) throw new RangeError('mesh must be [mx, my], two powers of two, or null');
            this.kernel = kernel;
            this.accuracy = accuracy;
            this.order = order;
            this.mesh = mesh;
            this._W = NaN;
            this._H = NaN;
            this._table = null;
            this._aside = null;
        }

        // The mesh is chosen for the box and the charges present (as LAMMPS does at init), and again when the charges have
        // grown until its error estimate no longer meets the accuracy; it is never coarsened in between.
        setup(sim, store = null) {
            const sameBox = sim.width === this._W && sim.height === this._H;
            if (sameBox && (this.mesh || !store)) return;
            let q2 = 0, nq = 0;
            if (store) { const { charge, count } = store; for (let i = 0; i < count; i++) { const q = charge[i]; if (q !== 0) { q2 += q * q; nq++; } } }
            const qScale = nq ? q2 / Math.sqrt(nq) : 1;
            if (sameBox && (!nq || this.estimatedError / this._qScale * qScale <= this.accuracy)) return;
            checkPeriodicBox(sim, this.kernel.rc);
            const tx = sim.topology?._tx;
            if (tx && !this._aside) this._aside = { tx: sim.topology._txCount, state: MESH_STATE.map(k => this[k]) };
            try {
                this._choose(sim, qScale);
            } catch (e) {
                this._W = NaN;
                throw e;
            }
        }

        // A mesh chosen inside a transaction goes with its rollback, so the steps after it are as if it had never begun.
        _transactionClosed(id, rolledBack) {
            const a = this._aside;
            if (!a || a.tx !== id) return;
            if (rolledBack) MESH_STATE.forEach((k, n) => { this[k] = a.state[n]; });
            this._aside = null;
        }

        _choose(sim, qScale) {
            this._qScale = qScale;
            const W = sim.width, H = sim.height;
            this._W = W; this._H = H; this._area = W * H;
            this._table = null;
            this._madelung = null;
            let mx, my;
            if (this.mesh) {
                [mx, my] = this.mesh;
                this._influence(mx, my);
            } else {
                mx = MIN_MESH; my = MIN_MESH;
                for (;;) {
                    this._influence(mx, my);
                    if (this.estimatedError <= this.accuracy) break;
                    if (mx * my >= MAX_POINTS) {
                        throw new RangeError(`no PPPM mesh up to ${MAX_POINTS} points meets accuracy ${this.accuracy} `
                            + `(estimate ${this.estimatedError.toExponential(1)}); raise the cutoff or the order, or pass mesh`);
                    }
                    if (W / mx >= H / my) mx *= 2; else my *= 2;
                }
            }
            const N = mx * my;
            this._re = new Float64Array(N); this._im = new Float64Array(N);
            this._fr = new Float64Array(N); this._fi = new Float64Array(N);
        }

        // Optimal influence function G(k) and the RMS force error estimate: sqrt(Q) per unit charge pair times sum q^2 / sqrt(N).
        _influence(mx, my) {
            const W = this._W, H = this._H, A = this._area, { alpha, C } = this.kernel, P = this.order;
            const hx = W / mx, hy = H / my, G = new Float64Array(mx * my);
            // Squared assignment weights of the aliases, per axis.
            const weights = (n, L, h) => Float64Array.from({ length: n * (2 * ALIASES + 1) }, (_, k) => {
                const i = Math.floor(k / (2 * ALIASES + 1)), a = k % (2 * ALIASES + 1) - ALIASES;
                return sinc((TWO_PI * signed(i, n) / L + TWO_PI * a / h) * h / 2) ** (2 * P);
            });
            const wx = weights(mx, W, hx), wy = weights(my, H, hy);
            let Q = 0;
            for (let i = 0; i < mx; i++) {
                const si = signed(i, mx), kx = TWO_PI * si / W;
                for (let j = 0; j < my; j++) {
                    const sj = signed(j, my), ky = TWO_PI * sj / H, k2 = kx * kx + ky * ky;
                    if (k2 === 0) continue;
                    let sumU2 = 0, num = 0, ref = 0;
                    for (let a = -ALIASES; a <= ALIASES; a++) {
                        const kxm = kx + TWO_PI * a / hx, ux2 = wx[(2 * ALIASES + 1) * i + a + ALIASES];
                        for (let b = -ALIASES; b <= ALIASES; b++) {
                            const kym = ky + TWO_PI * b / hy, u2 = ux2 * wy[(2 * ALIASES + 1) * j + b + ALIASES], g = greens(kxm, kym, alpha, C, A);
                            sumU2 += u2;
                            num += u2 * (kx * kxm + ky * kym) * g;
                            ref += (kxm * kxm + kym * kym) * g * g;
                        }
                    }
                    const nyquist = 2 * si === -mx || 2 * sj === -my;
                    const Gk = nyquist ? 0 : num / (k2 * sumU2 * sumU2);
                    G[i * my + j] = Gk;
                    Q += ref - (nyquist ? 0 : num * num / (k2 * sumU2 * sumU2));
                }
            }
            this.mx = mx; this.my = my; this.hx = hx; this.hy = hy;
            this.G = G;
            this.estimatedError = Math.sqrt(Math.max(0, Q)) * this._qScale / C;
        }

        // Cardinal B-spline weights M_P(f + j), j = 0..P-1, written at w[o..], raised from order 2 by the Cox-de Boor recurrence.
        _weights(f, w, o) {
            const P = this.order;
            w[o] = f; w[o + 1] = 1 - f;
            for (let k = 2; k < P; k++) {
                w[o + k] = 0;
                for (let j = k; j >= 0; j--) w[o + j] = ((f + j) * w[o + j] + (k + 1 - f - j) * (j > 0 ? w[o + j - 1] : 0)) / k;
            }
        }

        // Stencil of charge slot n at (px, py): its P mesh rows (as offsets) and columns and their weights.
        _place(n, px, py) {
            const { mx, my, hx, hy, order: P } = this, o = n * P;
            const u = px / hx, v = py / hy, gu = Math.floor(u), gv = Math.floor(v);
            this._weights(u - gu, this._wx, o);
            this._weights(v - gv, this._wy, o);
            for (let a = 0; a < P; a++) {
                let gx = (gu - a) % mx; if (gx < 0) gx += mx;
                let gy = (gv - a) % my; if (gy < 0) gy += my;
                this._gx[o + a] = gx * my;
                this._gy[o + a] = gy;
            }
        }

        // Stencils of the charged particles not skipped, then the probe (index -1), once per pass; returns their number.
        _prepare(store, skip = null) {
            const { x, y, charge, count } = store, P = this.order, cap = count + 1;
            if (!this._q || this._q.length < cap) {
                this._idx = new Int32Array(cap); this._q = new Float64Array(cap);
                this._gx = new Int32Array(cap * P); this._gy = new Int32Array(cap * P);
                this._wx = new Float64Array(cap * P); this._wy = new Float64Array(cap * P);
            }
            let n = 0;
            for (let i = 0; i < count; i++) {
                if (charge[i] === 0 || (skip && skip[i])) continue;
                this._idx[n] = i; this._q[n] = charge[i]; this._place(n++, x[i], y[i]);
            }
            const p = this.kernel.probe;
            if (p && p.q) { this._idx[n] = -1; this._q[n] = p.q; this._place(n++, p.x, p.y); }
            return n;
        }

        // Mesh charge of the n prepared charges, transformed in place; returns their total charge.
        _spread(n) {
            const re = this._re.fill(0), im = this._im, P = this.order;
            const { _gx: gx, _gy: gy, _wx: wx, _wy: wy, _q: qs } = this;
            let Q = 0;
            for (let c = 0; c < n; c++) {
                const q = qs[c], o = c * P;
                Q += q;
                for (let a = 0; a < P; a++) {
                    const row = gx[o + a], qa = q * wx[o + a];
                    for (let b = 0; b < P; b++) re[row + gy[o + b]] += qa * wy[o + b];
                }
            }
            realFft2d(re, im, this.mx, this.my);
            return Q;
        }

        apply(store, sim) {
            this.setup(sim, store);
            const n = this._prepare(store);
            this._spread(n);
            const { mx, my, G, _re: re, _im: im, _fr: fr, _fi: fi, _W: W, _H: H } = this, N = mx * my, P = this.order;
            // E(k) = -i k G rho(k); both field components are real, so Ex + i Ey goes through one inverse transform.
            for (let i = 0; i < mx; i++) {
                const kx = TWO_PI * signed(i, mx) / W;
                for (let j = 0; j < my; j++) {
                    const k = i * my + j, ky = TWO_PI * signed(j, my) / H, g = G[k] * N;
                    fr[k] = g * (kx * im[k] + ky * re[k]);
                    fi[k] = g * (ky * im[k] - kx * re[k]);
                }
            }
            fft2d(fr, fi, mx, my, true);
            const { fx, fy } = store, { _gx: gx, _gy: gy, _wx: wx, _wy: wy, _q: qs, _idx: idx } = this, p = this.kernel.probe;
            for (let c = 0; c < n; c++) {
                const o = c * P;
                let ex = 0, ey = 0;
                for (let a = 0; a < P; a++) {
                    const row = gx[o + a], wa = wx[o + a];
                    for (let b = 0; b < P; b++) {
                        const k = row + gy[o + b], w = wa * wy[o + b];
                        ex += w * fr[k]; ey += w * fi[k];
                    }
                }
                const q = qs[c], i = idx[c];
                if (i >= 0) { fx[i] += q * ex; fy[i] += q * ey; }
                else { p.fx = (p.fx ?? 0) + q * ex; p.fy = (p.fy ?? 0) + q * ey; }
            }
        }

        potentialEnergy(store, sim) {
            this.setup(sim, store);
            const Q = this._spread(this._prepare(store)), { G, _re: re, _im: im } = this;
            let reciprocal = 0;
            for (let k = 0; k < G.length; k++) reciprocal += G[k] * (re[k] * re[k] + im[k] * im[k]);
            reciprocal *= 0.5;
            const { charge, count } = store;
            let q2 = 0;
            for (let i = 0; i < count; i++) q2 += charge[i] * charge[i];
            const p = this.kernel.probe;
            if (p && p.q) q2 += p.q * p.q;
            const { alpha, C, selfCoefficient } = this.kernel;
            return { reciprocal, self: selfCoefficient * q2, background: backgroundEnergy(Q, alpha, C, this._area) };
        }

        potentialAt(store, sim, sites, out, skip) {
            this.setup(sim, store);
            const Q = this._spread(this._prepare(store, skip)), { mx, my, G, _re: re, _im: im } = this, N = mx * my, P = this.order;
            for (let k = 0; k < N; k++) { const g = G[k] * N; re[k] *= g; im[k] *= g; }
            fft2d(re, im, mx, my, true);
            const { alpha, C } = this.kernel, bg = -2 * C * Math.sqrt(Math.PI) * Q / (this._area * alpha);
            const { x, y } = store, { _gx: gx, _gy: gy, _wx: wx, _wy: wy } = this;
            for (let a = 0; a < sites.length; a++) {
                this._place(0, x[sites[a]], y[sites[a]]);
                let v = 0;
                for (let i = 0; i < P; i++) for (let j = 0; j < P; j++) v += wx[i] * wy[j] * re[gx[i] + gy[j]];
                out[a] = v + bg;
            }
        }

        _pairTable() {
            this._table ??= reciprocalPairTable({ alpha: this.kernel.alpha, width: this._W, height: this._H, coupling: this.kernel.C });
            return this._table;
        }

        // Reciprocal pair potential (exact, from a table); setup(sim) must have run.
        pairPotential(dx, dy) { return this._pairTable().at(dx, dy); }

        // Reciprocal pair potential at zero separation, by direct k-sum, less 2 C alpha / sqrt(pi); setup(sim) must have run.
        get madelung() {
            if (this._madelung === null) {
                const { alpha, C } = this.kernel, W = this._W, H = this._H, kmax = kCutoff(alpha, 1e-14);
                const mmax = Math.floor(kmax * W / TWO_PI), nmax = Math.floor(kmax * H / TWO_PI);
                let v = 0;
                for (let m = -mmax; m <= mmax; m++) {
                    for (let n = -nmax; n <= nmax; n++) {
                        const kx = TWO_PI * m / W, ky = TWO_PI * n / H;
                        if ((m || n) && kx * kx + ky * ky <= kmax * kmax) v += greens(kx, ky, alpha, C, this._area);
                    }
                }
                this._madelung = v - 2 * C * alpha / Math.sqrt(Math.PI);
            }
            return this._madelung;
        }
    }

    // The bonded terms of a createSystem input: a style per kind (bond, angle, trigonal), coefficients per type in
    // forceField.bonds / .angles / .trigonals, and lists of [type, atom indices] (an angle's vertex in the middle, a
    // trigonal's centre first). key names a term the same whichever order its atoms may be given in.
    const sorted = atoms => [...atoms].sort((a, b) => a - b);
    const TERMS = {
        bond:     { list: 'bonds',     arity: 2, atoms: ['i', 'j'],           find: bondStyle,     names: bondStyleNames,     key: a => sorted(a).join('-') },
        angle:    { list: 'angles',    arity: 3, atoms: ['i', 'j', 'k'],      find: angleStyle,    names: angleStyleNames,    key: ([i, j, k]) => { const [a, b] = sorted([i, k]); return `${a}-${j}-${b}`; } },
        trigonal: { list: 'trigonals', arity: 4, atoms: ['i', 'j', 'k', 'l'], find: trigonalStyle, names: trigonalStyleNames, key: ([i, ...l]) => `${i}:${sorted(l).join('-')}` },
    };

    function findTermStyle(kind, style, list) {
        const t = TERMS[kind];
        if (style === undefined || style === null) {
            if (Array.isArray(list) && list.length) throw new RangeError(`createSystem: ${t.list} need a ${kind} style (${t.names().join(', ')})`);
            return null;
        }
        if (typeof style !== 'object') throw new RangeError(`createSystem: ${kind} must be { style, ... }, got ${JSON.stringify(style)}`);
        const spec = t.find(style.style);
        if (!spec) throw new RangeError(`createSystem: unknown ${kind} style '${style?.style}'; known: ${t.names().join(', ')}`);
        return spec;
    }

    // Returns { params, types, entries } with each entry { type, i, j[, k], ...that type's coefficients }, or null.
    function readTerms(kind, spec, style, types = {}, list = [], atomCount) {
        const t = TERMS[kind];
        if (!spec) {
            if (types !== undefined && types !== null && Object.keys(types).length) throw new RangeError(`createSystem: forceField.${t.list} needs a ${kind} style (${t.names().join(', ')})`);
            return null;
        }
        const { style: name, ...params } = style;
        rejectUnknown(`createSystem ${kind} '${name}'`, params, Object.keys(spec.keys));
        if (!types || typeof types !== 'object' || Array.isArray(types)) throw new RangeError(`createSystem: forceField.${t.list} must be an object of ${kind} types`);
        for (const [type, c] of Object.entries(types)) {
            if (!c || typeof c !== 'object') throw new RangeError(`createSystem: forceField.${t.list} '${type}' must be an object of coefficients`);
            rejectUnknown(`createSystem forceField.${t.list} '${type}'`, c, Object.keys(spec.coeffs));
        }
        if (!Array.isArray(list)) throw new RangeError(`createSystem: ${t.list} must be an array of [type, ${t.atoms.join(', ')}]`);
        const seen = new Map();
        const entries = list.map((term, n) => {
            if (!Array.isArray(term) || term.length !== t.arity + 1) throw new RangeError(`createSystem: ${t.list}[${n}] must be [type, ${t.atoms.join(', ')}]`);
            const [type, ...atoms] = term;
            if (!(type in types)) throw new RangeError(`createSystem: ${t.list}[${n}] type '${type}' is not in forceField.${t.list}`);
            if (atoms.some(a => !Number.isInteger(a) || a < 0 || a >= atomCount) || new Set(atoms).size !== atoms.length)
                throw new RangeError(`createSystem: ${t.list}[${n}] needs ${t.arity} different atom indices from 0 to ${atomCount - 1}`);
            const key = t.key(atoms);
            if (seen.has(key)) throw new RangeError(`createSystem: ${t.list}[${n}] ${JSON.stringify(term)} repeats ${t.list}[${seen.get(key)}]; each ${kind} is listed once`);
            seen.set(key, n);
            return { type, ...Object.fromEntries(t.atoms.map((k, m) => [k, atoms[m]])), ...types[type] };
        });
        return { params, types, entries };
    }

    const SPECIAL_DEFAULT = [0, 0, 0];

    // Weights of 1-2, 1-3 and 1-4 pairs as LAMMPS special_bonds, for Lennard-Jones-like and Coulomb pairs; default 0.
    function readSpecial(special = {}) {
        if (!special || typeof special !== 'object') throw new RangeError('createSystem: special must be { lj, coul }');
        rejectUnknown('createSystem special', special, ['lj', 'coul']);
        const read = key => {
            const w = special[key] ?? SPECIAL_DEFAULT;
            if (!Array.isArray(w) || w.length !== 3 || w.some(v => !Number.isFinite(v) || v < 0 || v > 1))
                throw new RangeError(`createSystem: special ${key} must be three weights from 0 to 1 (1-2, 1-3, 1-4 pairs)`);
            return w;
        };
        return { lj: read('lj'), coul: read('coul') };
    }

    const KSPACE_STYLES = ['ewald', 'pppm'];

    const TOP$1 = ['units', 'box', 'boundary', 'timestep', 'forceField', 'atoms', 'pair', 'bond', 'angle', 'trigonal', 'bonds', 'angles', 'trigonals', 'special', 'neighbor', 'velocity', 'fixes', 'seed', 'properties', 'integrator', 'groups', 'constraints', 'rigid', 'limit', 'kspace', 'dielectric'];
    const INTEGRATORS = { baoab: BAOABIntegrator, verlet: VelocityVerletIntegrator };
    const BASE_SPECIES = { mass: 'mass', q: 'charge' };
    const ATOM_FIELDS = { x: 'length', y: 'length', vx: 'velocity', vy: 'velocity', q: 'charge' };
    const IMAGE_FIELDS = ['ix', 'iy'];
    const BOUNDARIES = { 'p p': PeriodicBoundary, 'f p': SlabBoundary, 'f f': ReflectiveBoundary };

    function makeBoundary(boundary) {
        if (typeof boundary !== 'string') {
            if (boundary && typeof boundary.applyPosition === 'function') return boundary;
            throw new RangeError(`createSystem: boundary must be one of '${Object.keys(BOUNDARIES).join("', '")}' or a boundary object`);
        }
        const Boundary = BOUNDARIES[boundary];
        if (!Boundary) throw new RangeError(`createSystem: unknown boundary '${boundary}'; known: ${Object.keys(BOUNDARIES).join(', ')}`);
        return new Boundary();
    }

    function findPairStyle(pair) {
        if (pair === undefined) throw new RangeError(`createSystem: pair is required; use a style (${pairStyleNames().join(', ')}) or null for none`);
        if (pair === null) return null;
        if (typeof pair !== 'object') throw new RangeError(`createSystem: pair must be { style, ... } or null, got ${JSON.stringify(pair)}`);
        const spec = pairStyle(pair.style);
        if (!spec) throw new RangeError(`createSystem: unknown pair style '${pair.style}'; known: ${pairStyleNames().join(', ')}`);
        return spec;
    }

    function readForceField(forceField, coeffs) {
        if (!forceField || typeof forceField !== 'object') throw new RangeError('createSystem: forceField is required');
        const { pairs = {}, bonds, angles, trigonals, ...species } = forceField;
        const names = Object.keys(species);
        if (!names.length) throw new RangeError('createSystem: forceField needs at least one species');
        const allowed = [...Object.keys(BASE_SPECIES), ...Object.keys(coeffs)];
        for (const [name, sp] of Object.entries(species)) {
            rejectUnknown(`createSystem forceField species '${name}'`, sp, allowed);
            positive(`forceField '${name}' mass`, sp.mass);
            if (sp.q !== undefined && !Number.isFinite(sp.q)) throw new RangeError(`createSystem: forceField '${name}' q must be finite`);
        }
        const checkEntry = (key, p) => {
            if (!p || typeof p !== 'object') throw new RangeError(`createSystem: forceField.pairs ${key} must be an object of pair coefficients or 'mix'`);
            rejectUnknown(`forceField.pairs ${key}`, p, Object.keys(coeffs));
        };
        return { species, pairs: resolvePairs({}, pairs, names, checkEntry) };
    }

    function addProperties(store, properties) {
        if (properties === undefined) return [];
        if (!properties || typeof properties !== 'object' || Array.isArray(properties)) throw new RangeError('createSystem: properties must be an object of { type, value } per property name');
        for (const [name, spec] of Object.entries(properties)) {
            rejectUnknown(`createSystem property '${name}'`, spec ?? {}, ['type', 'value']);
            store.addProperty(name, spec ?? {});
        }
        return Object.keys(properties);
    }

    function placeAtoms(sim, atoms, species, box, rng, props) {
        const add = (name, x, y, vx = 0, vy = 0, values, q) => {
            const sp = species[name];
            return sim.store.add({ ...values, x, y, vx, vy, species: name, mass: sp.mass, charge: q ?? sp.q ?? 0, radius: speciesRadius(sp) });
        };
        if (Array.isArray(atoms)) {
            const allowed = ['species', ...Object.keys(ATOM_FIELDS), ...IMAGE_FIELDS, ...props];
            for (const a of atoms) {
                rejectUnknown('createSystem atom', a, allowed);
                if (!(a.species in species)) throw new RangeError(`createSystem: atom species '${a.species}' is not in forceField`);
                if (!Number.isFinite(a.x) || !Number.isFinite(a.y)) throw new RangeError('createSystem: atoms need finite x and y');
                for (const p of props) {
                    if (a[p] === undefined) continue;
                    const int = sim.store.properties[p] instanceof Int32Array;
                    if (!Number.isFinite(a[p]) || (int && !Number.isInteger(a[p]))) throw new RangeError(`createSystem: atom property '${p}' must be a finite ${int ? 'integer' : 'number'}`);
                }
                for (const f of IMAGE_FIELDS) if (a[f] !== undefined && !Number.isInteger(a[f])) throw new RangeError(`createSystem: atom ${f} must be an integer image flag`);
                if (a.q !== undefined && !Number.isFinite(a.q)) throw new RangeError('createSystem: atom q must be finite');
                const i = add(a.species, a.x, a.y, a.vx, a.vy, props.length ? a : undefined, a.q);
                sim.store.imageX[i] = a.ix ?? 0;
                sim.store.imageY[i] = a.iy ?? 0;
            }
            return;
        }
        if (!atoms || typeof atoms !== 'object') throw new RangeError('createSystem: atoms must be counts per species or an array of atoms');
        const entries = Object.entries(atoms);
        for (const [name, n] of entries) {
            if (!(name in species)) throw new RangeError(`createSystem: atoms species '${name}' is not in forceField`);
            if (!Number.isInteger(n) || n < 0) throw new RangeError(`createSystem: atoms '${name}' must be a non-negative integer count`);
        }
        const total = entries.reduce((s, [, n]) => s + n, 0);
        const positions = jitteredGrid(total, box.width, box.height, rng.random);
        let k = 0;
        for (const [name, n] of entries) for (let i = 0; i < n; i++, k++) add(name, positions[k][0], positions[k][1]);
    }

    function addPair(sim, pair, spec, species, pairs, neighbor, weighted, build) {
        const charged = Object.values(species).some(sp => sp.q) || sim.store.charge.subarray(0, sim.store.count).some(q => q !== 0);
        const coulombStyles = () => pairStyleNames(s => s.coulomb).join(', ');
        if (spec === null) {
            if (charged) throw new RangeError(`createSystem: charged species need a pair style with Coulomb (${coulombStyles()}) (charge without a Coulomb pair style)`);
            return;
        }
        const { style, ...params } = pair;
        rejectUnknown(`createSystem pair '${style}'`, params, Object.keys(spec.keys));
        if (charged && !spec.coulomb) throw new RangeError(`createSystem: charged species need a pair style with Coulomb (${coulombStyles()}), not '${style}' (charge without a Coulomb pair style)`);
        // Pairs see only the nearest image, so a cutoff must stay under half of every periodic length.
        const periodic = [sim.boundary.periodicX && sim.width, sim.boundary.periodicY && sim.height].filter(Boolean);
        const half = Math.min(...periodic) / 2;
        const checkCutoff = (name, rc) => {
            const reach = rc + (neighbor.skin ?? 0);
            if (reach < half) return;
            const L = sim.units, len = v => `${L.toUser('length', v)} ${L.label('length')}`;
            throw new RangeError(`createSystem: ${name} plus neighbor skin (${len(reach)}) must be less than half the periodic box length (${len(half)})`);
        };
        const context = { ...build, sim, pairs, neighbor, checkCutoff }, make = sp => [spec.make(params, { ...context, species: sp })].flat().filter(Boolean);
        const forces = make(species);
        for (const force of forces) {
            if (typeof force.setSpecial === 'function') force.setSpecial(sim.topology);
            else if (weighted) throw new RangeError(`createSystem: pair style '${style}' made a force without setSpecial, so it cannot weight bonded pairs`);
        }
        for (const force of forces) sim.addForce(force);
        build.coulomb = forces.map(f => f.kernel ?? f.k).find(Boolean) ?? null;
        return { style, spec, forces, remake: make };
    }

    function setTemperature(sim, { temperature, seed }) {
        positive('velocity temperature', temperature);
        sim.initVelocities(temperature, seed === undefined ? sim.rng : createRng(seed));
        const t = sim.units.toInternal('temperature', sim.temperature());
        if (t <= 0) return;
        const s = Math.sqrt(temperature / t);
        for (const set of sim.sets) {
            for (const { slot, v } of set.channels()) for (const comp of v) for (const j of slot) comp[j] *= s;
            set.afterKick(sim);
        }
    }

    // Converts every dimensioned number of an input from its units style to the internal real units, once, using the
    // dimensions the pair and fix styles declare; anything else passes through for the checks below to judge.
    const isObj = v => v && typeof v === 'object' && !Array.isArray(v);

    function toInternal(input, u, pairSpec, termSpecs) {
        const map = (o, dims) => isObj(o) ? Object.fromEntries(Object.entries(o).map(([k, v]) => [k, dims[k] && typeof v === 'number' ? u.toInternal(dims[k], v) : v])) : o;
        const { forceField, atoms, box, timestep, pair, neighbor, velocity, fixes, bond, angle, trigonal } = input;
        const coeffs = pairSpec?.species ?? {}, speciesDims = { ...BASE_SPECIES, ...coeffs };
        let ff = forceField;
        if (isObj(forceField)) {
            const { pairs, bonds, angles, trigonals, ...species } = forceField;
            const byType = (types, dims) => isObj(types) ? Object.fromEntries(Object.entries(types).map(([k, c]) => [k, map(c, dims)])) : types;
            ff = Object.fromEntries(Object.entries(species).map(([n, sp]) => [n, map(sp, speciesDims)]));
            if (pairs !== undefined) ff.pairs = byType(pairs, coeffs);
            if (bonds !== undefined) ff.bonds = byType(bonds, termSpecs.bond?.coeffs ?? {});
            if (angles !== undefined) ff.angles = byType(angles, termSpecs.angle?.coeffs ?? {});
            if (trigonals !== undefined) ff.trigonals = byType(trigonals, termSpecs.trigonal?.coeffs ?? {});
        }
        return {
            ...input,
            forceField: ff,
            atoms: Array.isArray(atoms) ? atoms.map(a => map(a, ATOM_FIELDS)) : atoms,
            box: map(box, { width: 'length', height: 'length' }),
            timestep: typeof timestep === 'number' ? u.toInternal('time', timestep) : timestep,
            pair: map(pair, pairSpec?.keys ?? {}),
            bond: map(bond, termSpecs.bond?.keys ?? {}),
            angle: map(angle, termSpecs.angle?.keys ?? {}),
            trigonal: map(trigonal, termSpecs.trigonal?.keys ?? {}),
            neighbor: map(neighbor, { skin: 'length' }),
            velocity: map(velocity, { temperature: 'temperature' }),
            limit: map(input.limit, { speed: 'velocity', omega: 'frequency' }),
            fixes: Array.isArray(fixes) ? fixes.map(f => map(f, fixStyle(f?.style)?.keys ?? {})) : fixes,
            rigid: isObj(input.rigid) ? {
                ...input.rigid,
                templates: isObj(input.rigid.templates) ? Object.fromEntries(Object.entries(input.rigid.templates).map(([k, t]) => [k, Array.isArray(t) ? t.map(m => map(m, { dx: 'length', dy: 'length' })) : t])) : input.rigid.templates,
                molecules: Array.isArray(input.rigid.molecules) ? input.rigid.molecules.map(m => map(m, { x: 'length', y: 'length' })) : input.rigid.molecules,
            } : input.rigid,
        };
    }

    // Builds a Simulation from one LAMMPS-style input object in the given units style (default real: Å, fs, amu,
    // kcal/mol, e, K), with pair and fix styles from the registries; see the README.
    function createSystem(input = {}) {
        rejectUnknown('createSystem', input, TOP$1);
        const u = createUnits(input.units);
        const pairSpec = findPairStyle(input.pair);
        const termSpecs = Object.fromEntries(Object.entries(TERMS).map(([kind, t]) => [kind, findTermStyle(kind, input[kind], input[t.list])]));
        const {
            units = 'real', box, boundary = 'p p', timestep, forceField, atoms, pair, neighbor = {}, velocity, fixes = [], seed, bond, angle, trigonal, bonds, angles, trigonals, special, properties, integrator = 'baoab', groups = {}, constraints = [], rigid, limit, kspace, dielectric = 1,
        } = toInternal(input, u, pairSpec, termSpecs);
        if (!box || typeof box !== 'object') throw new RangeError('createSystem: box { width, height } is required');
        rejectUnknown('createSystem box', box, ['width', 'height']);
        positive('box width', box.width);
        positive('box height', box.height);
        rejectUnknown('createSystem neighbor', neighbor, ['skin']);
        if (velocity !== undefined) rejectUnknown('createSystem velocity', velocity, ['temperature', 'seed']);
        if (!Array.isArray(fixes)) throw new RangeError('createSystem: fixes must be an array');
        if (timestep !== undefined) positive('timestep', timestep);
        positive('dielectric', dielectric);
        if (limit !== undefined) {
            if (!isObj(limit)) throw new RangeError('createSystem: limit must be { speed, omega }');
            rejectUnknown('createSystem limit', limit, ['speed', 'omega']);
            for (const k of ['speed', 'omega']) if (limit[k] !== undefined) positive(`limit ${k}`, limit[k]);
        }

        const { species, pairs } = readForceField(forceField, pairSpec?.species ?? {});
        if (kspace !== undefined) {
            if (!isObj(kspace)) throw new RangeError("createSystem: kspace must be { style: 'ewald' | 'pppm', accuracy?, order?, mesh?, slab? }");
            rejectUnknown('createSystem kspace', kspace, ['style', 'accuracy', 'order', 'mesh', 'slab']);
            if (!KSPACE_STYLES.includes(kspace.style)) throw new RangeError(`createSystem: unknown kspace style '${kspace.style}'; known: ${KSPACE_STYLES.join(', ')}`);
            if (kspace.slab !== undefined && typeof kspace.slab !== 'boolean') throw new RangeError('createSystem: kspace slab must be true or false');
        }
        if (kspace && !pairSpec?.longRange) throw new RangeError(`createSystem: kspace needs a coul/long pair style, not '${pair?.style}'`);
        if (pairSpec?.longRange && !kspace) throw new RangeError(`createSystem: pair style '${pair.style}' needs kspace { style: 'ewald' | 'pppm' }`);
        const rng = createRng(seed);
        const Integrator = INTEGRATORS[integrator];
        if (!Integrator) throw new RangeError(`createSystem: unknown integrator '${integrator}'; known: ${Object.keys(INTEGRATORS).join(', ')}`);
        const boundaryObject = makeBoundary(boundary);
        if (kspace && !(boundaryObject.periodicX && boundaryObject.periodicY)) throw new RangeError("createSystem: kspace needs boundary 'p p'");
        const sim = new Simulation({ width: box.width, height: box.height, boundary: boundaryObject, rng, units, integrator: new Integrator(), ...(timestep !== undefined && { dt: timestep }), ...(limit?.speed !== undefined && { maxSpeed: limit.speed }) });
        placeAtoms(sim, atoms, species, box, rng, addProperties(sim.store, properties));
        if ((bonds?.length || angles?.length || trigonals?.length) && !Array.isArray(atoms)) throw new RangeError('createSystem: bonds, angles and trigonals need explicit atoms (an array), whose order gives the indices');
        const terms = {
            bond: readTerms('bond', termSpecs.bond, bond, forceField.bonds ?? undefined, bonds, sim.store.count),
            angle: readTerms('angle', termSpecs.angle, angle, forceField.angles ?? undefined, angles, sim.store.count),
            trigonal: readTerms('trigonal', termSpecs.trigonal, trigonal, forceField.trigonals ?? undefined, trigonals, sim.store.count),
        };
        const molecules = addRigid(sim, rigid, species, limit?.omega);
        for (const members of molecules) sim.topology._setRigid(members, members);

        if (!groups || typeof groups !== 'object' || Array.isArray(groups)) throw new RangeError('createSystem: groups must be { name: [atom indices] }');
        for (const [name, indices] of Object.entries(groups)) {
            if (!Array.isArray(indices) || !indices.every(i => Number.isInteger(i) && i >= 0 && i < sim.store.count)) {
                throw new RangeError(`createSystem: group '${name}' must list atom indices from 0 to ${sim.store.count - 1}`);
            }
            sim.addGroup(name, indices);
        }

        // Fixes that change the topology (freeze) come before the pair style, which reads them; the rest after the forces.
        const build = { rng, frozen: new Uint8Array(sim.store.count), kspaceInput: kspace ?? null, kspace: null, slab: null, field: null, coulomb: null, coupling: COULOMB_K / dielectric };
        const fixSpecs = fixes.map(readFix);
        const makeFix = ({ spec, style, params }) => {
            const part = spec.make(params, Object.assign(build, { sim, style }));
            if (part === null || part === undefined) return;
            if (part instanceof Thermostat) { sim.addThermostat(part); return; }
            part.enabled = true;
            sim.addForce(part);
            // the electrode solver sets the charges the other forces read, so it runs first
            if (part instanceof ConstantPotential) sim.forces = [part, ...sim.forces.filter(f => f !== part)];
        };
        for (const f of fixSpecs) if (f.spec.topology) makeFix(f);

        const weights = readSpecial(special);
        // Atoms a pair force must treat as charged: charged now, or in an electrode whose solver will charge them.
        build.charged = Uint8Array.from(sim.store.charge.subarray(0, sim.store.count), q => (q !== 0 ? 1 : 0));
        for (const f of fixSpecs) {
            if (f.style !== 'electrode/conp') continue;
            for (const name of [f.params.left, f.params.right]) for (const i of sim.groups.get(name)?.indices ?? []) build.charged[i] = 1;
        }
        Object.assign(build, { molecules, weights, bonded: !!terms.bond?.entries.length });
        sim.topology._setWeights('createSystem special', weights);
        const weighted = (build.bonded || molecules.length > 0) && (molecules.length > 0 || [...weights.lj, ...weights.coul].some(w => w !== 1));
        const pairForces = addPair(sim, pair, pairSpec, species, pairs, neighbor, weighted, build);
        defineSpecies(sim.topology, pairSpec, input.forceField);
        if (pairForces) sim.topology._followPair(pairForces);
        const { shaken, others } = readConstraints(constraints, terms.bond, sim);
        if (kspace) {
            const { style, accuracy = 1e-5, order, mesh } = kspace;
            build.kspace = style === 'ewald'
                ? new EwaldForce({ kernel: build.coulomb, accuracy })
                : new PPPMForce({ kernel: build.coulomb, accuracy, ...(order !== undefined && { order }), ...(mesh !== undefined && { mesh }) });
            sim.addForce(build.kspace);
            if (kspace.slab) sim.addForce(build.slab = new SlabCorrection({ kernel: build.coulomb }));
        }
        const top = sim.topology;
        for (const [kind, t] of Object.entries(terms)) {
            if (!t) continue;
            const list = TERMS[kind].list;
            top.defineStyle(kind, termSpecs[kind]);
            const entries = kind === 'bond' ? t.entries.filter(b => !shaken.types.has(b.type)) : t.entries;
            const force = termSpecs[kind].make(t.params, { sim, types: t.types, [list]: entries, topology: top, ...(kind === 'bond' && { skipTypes: shaken.types }) });
            for (const [name, coeffs] of Object.entries(input.forceField[list] ?? {})) top._defineType(kind, `createSystem forceField.${list}`, name, coeffs);
            for (const e of t.entries) top._addTerm(kind, top.typeIndex(kind, e.type), TERMS[kind].atoms.map(a => e[a]));
            if (force && force.topology !== top) top._keepsList(kind, input[kind].style, force);
            else if (force) top._readsTable(kind, input[kind].style, force);
            if (force) sim.addForce(force);
        }

        // efield first, so a later fix (electrode/conp) finds it in the build context as field
        for (const f of fixSpecs) if (!f.spec.topology && f.style === 'efield') makeFix(f);
        for (const f of fixSpecs) if (!f.spec.topology && f.style !== 'efield') makeFix(f);

        for (const c of shaken.constraints) sim.addConstraint(c);
        for (const c of others) sim.addConstraint(c);

        if (velocity) setTemperature(sim, velocity);
        // Places the rigid members, so that positions read before the first step (sim.query, store.x) are the bodies'.
        sim.refresh();
        return sim;
    }

    // rigid: { templates: { name: [{ species, dx, dy }] }, molecules: [{ template, x, y, theta }] }: each molecule is a
    // rigid body of its template's members, appended after the atoms; offsets are taken from the template's centre of mass.
    // Returns the member index lists, whose pairs the pair force leaves out.
    function addRigid(sim, rigid, species, maxOmega = Infinity) {
        if (rigid === undefined) return [];
        if (!isObj(rigid)) throw new RangeError('createSystem: rigid must be { templates, molecules }');
        rejectUnknown('createSystem rigid', rigid, ['templates', 'molecules']);
        const { templates, molecules = [] } = rigid;
        if (!isObj(templates)) throw new RangeError('createSystem rigid: templates must be { name: [{ species, dx, dy }] }');
        if (!Array.isArray(molecules)) throw new RangeError('createSystem rigid: molecules must be an array');
        const sets = {};
        for (const [name, members] of Object.entries(templates)) {
            if (!Array.isArray(members) || !members.length) throw new RangeError(`createSystem rigid: template '${name}' must list its members`);
            let M = 0, cx = 0, cy = 0;
            for (const m of members) {
                rejectUnknown(`createSystem rigid template '${name}' member`, m, ['species', 'dx', 'dy']);
                if (!(m.species in species)) throw new RangeError(`createSystem rigid: template '${name}' species '${m.species}' is not in forceField`);
                if (!Number.isFinite(m.dx) || !Number.isFinite(m.dy)) throw new RangeError(`createSystem rigid: template '${name}' members need finite dx and dy`);
                const mass = species[m.species].mass;
                M += mass; cx += mass * m.dx; cy += mass * m.dy;
            }
            cx /= M; cy /= M;
            sets[name] = new RigidBodySet({
                template: members.map(m => {
                    const sp = species[m.species];
                    return { species: m.species, mass: sp.mass, charge: sp.q ?? 0, radius: speciesRadius(sp), dx: m.dx - cx, dy: m.dy - cy };
                }),
                maxOmega,
                name,
            });
        }
        const lists = [];
        for (const mol of molecules) {
            if (!isObj(mol)) throw new RangeError('createSystem rigid: each molecule must be { template, x, y, theta }');
            rejectUnknown('createSystem rigid molecule', mol, ['template', 'x', 'y', 'theta']);
            const set = sets[mol.template];
            if (!set) throw new RangeError(`createSystem rigid: unknown template '${mol.template}'; known: ${Object.keys(sets).join(', ')}`);
            if (!Number.isFinite(mol.x) || !Number.isFinite(mol.y) || !Number.isFinite(mol.theta ?? 0)) throw new RangeError('createSystem rigid: molecules need finite x, y and theta');
            const b = set.add(sim.store, { x: mol.x, y: mol.y, theta: mol.theta ?? 0 });
            const t = set.template.length;
            lists.push(Array.from(set.members.subarray(b * t, b * t + t)));
        }
        for (const set of Object.values(sets)) if (set.count) sim.addRigidBodies(set);
        return lists;
    }

    function readFix(fix) {
        if (!fix || typeof fix !== 'object') throw new RangeError(`createSystem: each fix must be { style, ... }, got ${JSON.stringify(fix)}`);
        const spec = fixStyle(fix.style);
        if (!spec) throw new RangeError(`createSystem: unknown fix style '${fix?.style}'; known: ${fixStyleNames().join(', ')}`);
        const { style, ...params } = fix;
        rejectUnknown(`createSystem fix '${style}'`, params, Object.keys(spec.keys));
        return { spec, style, params };
    }

    // The species table, from the input's own values: the topology converts them from the units style as toInternal does.
    function defineSpecies(topology, pairSpec, forceField) {
        if (pairSpec) topology.defineStyle('pair', pairSpec);
        const { pairs, bonds, angles, trigonals, ...species } = forceField;
        for (const [name, values] of Object.entries(species)) {
            topology.defineSpecies(name, Object.fromEntries(Object.entries(values).filter(([, v]) => v !== undefined)));
        }
    }

    // constraints: [{ style: 'shake', bonds: [type, ...], tolerance?, maxIter? }]: the bonds of those types become fixed
    // distances at their r0, held by SHAKE and RATTLE, and leave the bond force; they still count as bonds for the special
    // pair weights. [{ style: 'recenter', group }]: the group's centre of mass is held where it is after the first drift.
    function readConstraints(constraints, bonds, sim) {
        if (!Array.isArray(constraints)) throw new RangeError('createSystem: constraints must be an array');
        const others = [];
        for (const c of constraints) {
            if (c?.style !== 'recenter') continue;
            rejectUnknown("createSystem constraint 'recenter'", c, ['style', 'group']);
            const group = sim.groups.get(c.group);
            if (!group) throw new RangeError(`createSystem constraint 'recenter': unknown group '${c.group}'`);
            others.push(new GroupRecenter({ indices: Array.from(group.indices) }));
        }
        return { shaken: readShake(constraints.filter(c => c?.style !== 'recenter'), bonds, sim.topology), others };
    }

    function readShake(constraints, bonds, topology) {
        const types = new Set(), out = [];
        for (const c of constraints) {
            if (!c || c.style !== 'shake') throw new RangeError(`createSystem: unknown constraint style '${c?.style}'; known: shake, recenter`);
            rejectUnknown("createSystem constraint 'shake'", c, ['style', 'bonds', 'tolerance', 'maxIter']);
            if (!Array.isArray(c.bonds) || !c.bonds.length) throw new RangeError("createSystem constraint 'shake': bonds must list bond types");
            for (const type of c.bonds) {
                if (!bonds || !(type in bonds.types)) throw new RangeError(`createSystem constraint 'shake': bond type '${type}' is not in forceField.bonds`);
                const c = bonds.types[type];
                if (!('r0' in c)) throw new RangeError(`createSystem constraint 'shake': bond type '${type}' has ${Object.keys(c).join(', ')}, without the r0 SHAKE holds a bond at; use a bond style with r0, such as harmonic`);
                if (!(c.r0 > 0)) throw new RangeError(`createSystem constraint 'shake': bond type '${type}' needs a positive r0`);
                types.add(type);
            }
            out.push(RattleConstraint.fromTopology(topology, new Set(c.bonds), { tolerance: c.tolerance, maxIter: c.maxIter }));
        }
        return { types, constraints: out };
    }

    // A lattice model at a temperature, advanced in sweeps. Internally real units like Simulation: rawEnergy and the
    // bias are in kcal/mol; energy(), temperature, setBias and averages() speak the units style.
    class LatticeSimulation {
        constructor({ model, sweep, temperature, state, rng = createRng(), units = createUnits('real') }) {
            this.model   = model;
            this.lattice = model.lattice;
            this.units   = units;
            this.random  = rng.random;
            this._sweep  = sweep;
            const n = this.lattice.count;
            if (!model.values.every(v => Number.isInteger(v) && v >= -128 && v <= 127)) throw new RangeError(`LatticeSimulation: model values must be integers from -128 to 127 (the state is an Int8Array), got ${model.values.join(', ')}`);
            this.state = new Int8Array(n);
            if (state) {
                if (state.length !== n) throw new RangeError(`LatticeSimulation: state needs ${n} entries, got ${state.length}`);
                for (let i = 0; i < n; i++) {
                    if (!model.values.includes(state[i])) throw new RangeError(`LatticeSimulation: state[${i}] = ${state[i]} is not one of ${model.values.join(', ')}`);
                    this.state[i] = state[i];
                }
            } else this.state.fill(model.values[0]);
            this.bias   = new Float64Array(n);
            this.heat   = null;
            this.sweeps = 0;
            this._moves = 0;
            this.temperature = temperature;
            this.rawEnergy = model.energy(this.state, this.bias);
            this.resetAverages();
        }

        get temperature() { return this.units.toUser('temperature', this._T); }
        set temperature(t) {
            const T = this.units.toInternal('temperature', t);
            positive$2('LatticeSimulation temperature', T);
            this._T = T;
        }
        get kT() { return KB * this._T; }

        run(sweeps = 1) {
            for (let k = 0; k < sweeps; k++) { this._sweep(this); this.sweeps++; }
            return this;
        }

        // Part of a sweep: that many single-site moves, for the sweeps made of them (metropolis, glauber, kawasaki).
        // sweeps counts the whole sweeps the moves add up to.
        runMoves(moves) {
            if (!this._sweep.partial) throw new RangeError('LatticeSimulation.runMoves: this sweep moves clusters, not single sites, so it cannot be split; use run');
            positiveInt0('LatticeSimulation.runMoves moves', moves);
            this._sweep(this, moves);
            this._moves += moves;
            const n = this.lattice.count;
            this.sweeps += Math.floor(this._moves / n);
            this._moves %= n;
            return this;
        }

        energy() { return this.units.toUser('energy', this.rawEnergy); }
        order() { return this.model.order(this.state); }

        // A per-site field in energy units (an array, a function of the site index, or null to clear), added to the
        // model's site energy.
        setBias(values) {
            const { bias, units } = this;
            for (let i = 0; i < bias.length; i++) {
                const v = values == null ? 0 : typeof values === 'function' ? values(i) : values[i];
                if (!Number.isFinite(v)) throw new RangeError(`LatticeSimulation.setBias: site ${i} got ${v}`);
                bias[i] = units.toInternal('energy', v);
            }
            this.rawEnergy = this.model.energy(this.state, bias);
            return this;
        }

        // A per-site temperature factor (an array, a function of the site index, or null to clear): a move at site i is
        // accepted at heat[i] times the temperature, so a factor above 1 is a hot spot. The energy is unchanged, and
        // averages() still divide by the uniform temperature. Single-site sweeps only: a cluster has no one temperature.
        setHeat(values) {
            if (values == null) { this.heat = null; return this; }
            if (!this._sweep.partial) throw new RangeError('LatticeSimulation.setHeat: this sweep moves clusters, which have no per-site temperature; use metropolis, glauber or kawasaki');
            const heat = new Float64Array(this.lattice.count);
            for (let i = 0; i < heat.length; i++) {
                const v = typeof values === 'function' ? values(i) : values[i];
                if (!(v > 0) || !Number.isFinite(v)) throw new RangeError(`LatticeSimulation.setHeat: site ${i} got ${v}, need a finite factor > 0`);
                heat[i] = v;
            }
            this.heat = heat;
            return this;
        }

        sample() {
            const e = this.rawEnergy, m = Math.abs(this.order()), a = this._acc;
            a.n++; a.e += e; a.e2 += e * e; a.m += m; a.m2 += m * m; a.m4 += m * m * m * m;
            return this;
        }

        resetAverages() {
            this._acc = { n: 0, e: 0, e2: 0, m: 0, m2: 0, m4: 0 };
            return this;
        }

        // Sample averages: energy (total), order (<|m|>), susceptibility N (<m^2> - <|m|>^2)/kT (per energy), heat capacity
        // (<E^2> - <E>^2)/kT^2 (in kB), Binder cumulant 1 - <m^4>/(3 <m^2>^2). At the current temperature.
        averages() {
            const { n, e, e2, m, m2, m4 } = this._acc;
            if (!n) throw new RangeError('LatticeSimulation.averages: no samples; call sample() first');
            const E = e / n, M = m / n, M2 = m2 / n, kT = this.kT;
            return {
                samples: n,
                energy: this.units.toUser('energy', E),
                order: M,
                susceptibility: this.lattice.count * (M2 - M * M) / this.units.toUser('energy', kT),
                heatCapacity: Math.max(0, e2 / n - E * E) / (kT * kT),
                binder: M2 > 0 ? 1 - (m4 / n) / (3 * M2 * M2) : 0,
            };
        }
    }

    // Sites of a periodic 2D lattice: positions (internal length), the periodic box, and neighbours in compressed rows
    // (the neighbours of site i are neighbors[offsets[i]] to neighbors[offsets[i + 1] - 1]).
    class Lattice {
        constructor({ style, x, y, width, height, spacing, neighbors }) {
            const count = x.length;
            if (y.length !== count || neighbors.length !== count) throw new RangeError('Lattice: x, y and neighbors need one entry per site');
            this.style   = style;
            this.count   = count;
            this.x       = Float64Array.from(x);
            this.y       = Float64Array.from(y);
            this.width   = width;
            this.height  = height;
            this.spacing = spacing;
            this.offsets = new Int32Array(count + 1);
            for (let i = 0; i < count; i++) this.offsets[i + 1] = this.offsets[i] + neighbors[i].length;
            this.neighbors = Int32Array.from(neighbors.flat());
        }
    }

    function checkSize(style, nx, ny, { min = [3, 3], even = [false, false] } = {}) {
        for (const [name, n, lo, ev] of [['nx', nx, min[0], even[0]], ['ny', ny, min[1], even[1]]]) {
            positiveInt(`${style} lattice ${name}`, n);
            if (n < lo || (ev && n % 2)) throw new RangeError(`${style} lattice ${name} must be ${ev ? 'an even number ' : ''}at least ${lo}, got ${n}`);
        }
    }

    const wrap = (k, n) => ((k % n) + n) % n;

    // Every lattice places its sites symmetrically inside the box [0, width] x [0, height].

    // Square lattice, 4 neighbours.
    function squareLattice({ nx, ny, spacing = 1 }) {
        checkSize('sq', nx, ny);
        positive$2('sq lattice spacing', spacing);
        const id = (ix, iy) => wrap(iy, ny) * nx + wrap(ix, nx);
        const x = [], y = [], neighbors = [];
        for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
            x.push((ix + 0.5) * spacing); y.push((iy + 0.5) * spacing);
            neighbors.push([id(ix + 1, iy), id(ix - 1, iy), id(ix, iy + 1), id(ix, iy - 1)]);
        }
        return new Lattice({ style: 'sq', x, y, width: nx * spacing, height: ny * spacing, spacing, neighbors });
    }

    // Triangular lattice, 6 neighbours: rows of nx sites, odd rows shifted by half a spacing, so ny must be even.
    function triangularLattice({ nx, ny, spacing = 1 }) {
        checkSize('tri', nx, ny, { min: [3, 4], even: [false, true] });
        positive$2('tri lattice spacing', spacing);
        const id = (ix, iy) => wrap(iy, ny) * nx + wrap(ix, nx);
        const h = spacing * Math.sqrt(3) / 2;
        const x = [], y = [], neighbors = [];
        for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
            const s = iy % 2;
            x.push((ix + 0.25 + s / 2) * spacing); y.push((iy + 0.5) * h);
            neighbors.push([id(ix + 1, iy), id(ix - 1, iy), id(ix - 1 + s, iy + 1), id(ix + s, iy + 1), id(ix - 1 + s, iy - 1), id(ix + s, iy - 1)]);
        }
        return new Lattice({ style: 'tri', x, y, width: nx * spacing, height: ny * h, spacing, neighbors });
    }

    // Honeycomb lattice, 3 neighbours, as ny zigzag rows of nx sites (a brick wall): each site bonds left and right,
    // and up when ix + iy is even, down otherwise.
    function honeycombLattice({ nx, ny, spacing = 1 }) {
        checkSize('hex', nx, ny, { min: [4, 2], even: [true, true] });
        positive$2('hex lattice spacing', spacing);
        const id = (ix, iy) => wrap(iy, ny) * nx + wrap(ix, nx);
        const x = [], y = [], neighbors = [];
        for (let iy = 0; iy < ny; iy++) for (let ix = 0; ix < nx; ix++) {
            const up = (ix + iy) % 2 === 0;
            x.push((ix + 0.5) * spacing * Math.sqrt(3) / 2); y.push((1.5 * iy + (up ? 1 : 0.5)) * spacing);
            neighbors.push([id(ix + 1, iy), id(ix - 1, iy), id(ix, up ? iy + 1 : iy - 1)]);
        }
        return new Lattice({ style: 'hex', x, y, width: nx * spacing * Math.sqrt(3) / 2, height: 1.5 * ny * spacing, spacing, neighbors });
    }

    // A lattice Hamiltonian split into a bond energy pair(a, b) and a site energy site(i, v, bias), where bias is the
    // per-site field array of the simulation. Subclasses define those two, values (the site states) and order(state);
    // propose(state, i, random) defaults to a uniformly chosen other value.
    class LatticeModel {
        constructor(lattice) {
            this.lattice = lattice;
        }

        propose(state, i, random) {
            const { values } = this;
            const k = values.indexOf(state[i]);
            return values[(k + 1 + Math.floor(random() * (values.length - 1))) % values.length];
        }

        // Energy change when site i takes the value v.
        delta(state, i, v, bias) {
            const { offsets, neighbors } = this.lattice;
            const s = state[i];
            let d = this.site(i, v, bias) - this.site(i, s, bias);
            for (let k = offsets[i], end = offsets[i + 1]; k < end; k++) {
                const t = state[neighbors[k]];
                d += this.pair(v, t) - this.pair(s, t);
            }
            return d;
        }

        energy(state, bias) {
            const { offsets, neighbors, count } = this.lattice;
            let bonds = 0, sites = 0;
            for (let i = 0; i < count; i++) {
                sites += this.site(i, state[i], bias);
                for (let k = offsets[i], end = offsets[i + 1]; k < end; k++) bonds += this.pair(state[i], state[neighbors[k]]);
            }
            return sites + bonds / 2;
        }
    }

    // E = -J sum_<ij> s_i s_j - sum_i (h + bias_i) s_i, s = +-1; the order is the magnetisation per site.
    class IsingModel extends LatticeModel {
        constructor({ lattice, J, h = 0 }) {
            super(lattice);
            finite$2('ising J', J);
            finite$2('ising h', h);
            this.J = J;
            this.h = h;
            this.values = [-1, 1];
        }

        pair(a, b) { return -this.J * a * b; }
        site(i, v, bias) { return -(this.h + bias[i]) * v; }
        propose(state, i) { return -state[i]; }

        order(state) {
            let m = 0;
            for (let i = 0; i < state.length; i++) m += state[i];
            return m / state.length;
        }
    }

    // E = -J sum_<ij> delta(s_i, s_j) - sum_i (h + bias_i) delta(s_i, 0), s = 0 .. q-1; the order is
    // (q max_k N_k / N - 1)/(q - 1), 0 when disordered and 1 when every site shares one state.
    class PottsModel extends LatticeModel {
        constructor({ lattice, q, J, h = 0 }) {
            super(lattice);
            if (!Number.isInteger(q) || q < 2 || q > 127) throw new RangeError(`potts q must be an integer from 2 to 127, got ${q}`);
            finite$2('potts J', J);
            finite$2('potts h', h);
            this.q = q;
            this.J = J;
            this.h = h;
            this.values = Array.from({ length: q }, (_, k) => k);
            this._counts = new Int32Array(q);
        }

        pair(a, b) { return a === b ? -this.J : 0; }
        site(i, v, bias) { return v === 0 ? -(this.h + bias[i]) : 0; }

        order(state) {
            const counts = this._counts.fill(0);
            for (let i = 0; i < state.length; i++) counts[state[i]]++;
            let max = 0;
            for (const c of counts) if (c > max) max = c;
            return (this.q * max / state.length - 1) / (this.q - 1);
        }
    }

    // E = -epsilon sum_<ij> n_i n_j - sum_i (mu + bias_i) n_i, n = 0 or 1 (grand canonical; kawasaki keeps N fixed);
    // the order is the coverage.
    class LatticeGasModel extends LatticeModel {
        constructor({ lattice, epsilon, mu = 0 }) {
            super(lattice);
            finite$2('latticegas epsilon', epsilon);
            finite$2('latticegas mu', mu);
            this.epsilon = epsilon;
            this.mu = mu;
            this.values = [0, 1];
        }

        pair(a, b) { return -this.epsilon * a * b; }
        site(i, v, bias) { return -(this.mu + bias[i]) * v; }
        propose(state, i) { return 1 - state[i]; }

        order(state) {
            let n = 0;
            for (let i = 0; i < state.length; i++) n += state[i];
            return n / state.length;
        }
    }

    // Sweep styles: make(params, { model }) returns sweep(sim), which attempts as many moves as there are sites and
    // adds the energy change of every accepted move to sim.rawEnergy. Single-site sweeps are marked partial and take a
    // move count, so a sweep can be split into parts, and they honour sim.heat, a per-site temperature factor.

    // One sweep of single-site moves accepted with accept(dE/kT, random).
    const singleSite = accept => () => Object.assign((sim, moves = sim.state.length) => {
        const { state, bias, model, random, heat } = sim;
        const n = state.length, beta = 1 / sim.kT;
        let e = 0;
        for (let k = 0; k < moves; k++) {
            const i = Math.floor(random() * n);
            const v = model.propose(state, i, random);
            const d = model.delta(state, i, v, bias);
            if (accept((heat ? beta / heat[i] : beta) * d, random)) { state[i] = v; e += d; }
        }
        sim.rawEnergy += e;
    }, { partial: true });

    const metropolis = singleSite((x, random) => x <= 0 || random() < Math.exp(-x));
    const glauber = singleSite((x, random) => random() < 1 / (1 + Math.exp(x)));

    // Kawasaki exchange: a random site swaps its value with a random neighbour, with Metropolis acceptance (at the mean
    // heat of the two sites), so the number of sites in each state stays fixed.
    function kawasaki() {
        return Object.assign((sim, moves = sim.state.length) => {
            const { state, bias, model, random, heat } = sim;
            const { offsets, neighbors } = model.lattice;
            const n = state.length, beta = 1 / sim.kT;
            let e = 0;
            for (let k = 0; k < moves; k++) {
                const i = Math.floor(random() * n);
                const j = neighbors[offsets[i] + Math.floor(random() * (offsets[i + 1] - offsets[i]))];
                const si = state[i], sj = state[j];
                if (si === sj) continue;
                const d1 = model.delta(state, i, sj, bias);
                state[i] = sj;
                const d = d1 + model.delta(state, j, si, bias);
                const b = heat ? 2 * beta / (heat[i] + heat[j]) : beta;
                if (d <= 0 || random() < Math.exp(-b * d)) { state[j] = si; e += d; }
                else state[i] = si;
            }
            sim.rawEnergy += e;
        }, { partial: true });
    }

    // Cluster moves need a bond energy that depends only on whether the two states match; returns the energy cost of
    // breaking a matched bond, pair(a, b) - pair(a, a), which must be >= 0.
    function bondGap(style, model) {
        const { values } = model, same = model.pair(values[0], values[0]), other = model.pair(values[0], values[1]);
        for (const a of values) for (const b of values) {
            if (model.pair(a, b) !== (a === b ? same : other)) throw new RangeError(`sweep '${style}' needs a bond energy that depends only on whether the two states match (ising, potts); ${model.constructor.name} has pair(${a}, ${b}) = ${model.pair(a, b)}`);
        }
        if (other < same) throw new RangeError(`sweep '${style}' needs a ferromagnetic coupling (J >= 0)`);
        return other - same;
    }

    // Wolff clusters grow over bonds alone (the model's pair must be Potts-like and its propose symmetric), with p = 1 - exp(-(pair(a, b) - pair(a, a))/kT); the flip is then accepted
    // with the Metropolis probability of the site energies, which keeps fields and the bias exact. One sweep is a fixed
    // number of clusters: stopping once the flipped sites reach N would sample size-biased states.
    function wolff({ clusters = 1 }, { model }) {
        positiveInt("sweep 'wolff' clusters", clusters);
        bondGap('wolff', model);
        const n = model.lattice.count;
        const mark = new Int32Array(n), members = new Int32Array(n);
        let stamp = 0;
        return sim => {
            const { state, bias, random } = sim;
            const { offsets, neighbors } = model.lattice;
            const kT = sim.kT;
            let e = 0;
            for (let c = 0; c < clusters; c++) {
                const seed = Math.floor(random() * n);
                const old = state[seed], nv = model.propose(state, seed, random);
                const p = 1 - Math.exp(-(model.pair(old, nv) - model.pair(old, old)) / kT);
                if (++stamp === 0x7fffffff) { mark.fill(0); stamp = 1; }
                mark[seed] = stamp; members[0] = seed;
                let size = 1, dField = 0;
                for (let q = 0; q < size; q++) {
                    const i = members[q];
                    dField += model.site(i, nv, bias) - model.site(i, old, bias);
                    for (let k = offsets[i], end = offsets[i + 1]; k < end; k++) {
                        const j = neighbors[k];
                        if (mark[j] !== stamp && state[j] === old && random() < p) { mark[j] = stamp; members[size++] = j; }
                    }
                }
                if (dField > 0 && random() >= Math.exp(-dField / kT)) continue;
                for (let q = 0; q < size; q++) {
                    const i = members[q];
                    e += model.delta(state, i, nv, bias);
                    state[i] = nv;
                }
            }
            sim.rawEnergy += e;
        };
    }

    // Swendsen-Wang: bonds between matching neighbours are kept with p = 1 - exp(-gap/kT), and every cluster they join
    // takes a new value drawn with weights exp(-(sum of its site energies)/kT), so fields and the bias are exact and one
    // sweep resamples all N sites at any temperature.
    function swendsenWang(params, { model }) {
        const gap = bondGap('swendsen-wang', model);
        const n = model.lattice.count, q = model.values.length;
        const parent = new Int32Array(n), weight = new Float64Array(n * q), choice = new Int32Array(n);
        const find = i => {
            while (parent[i] !== i) { parent[i] = parent[parent[i]]; i = parent[i]; }
            return i;
        };
        return sim => {
            const { state, bias, random } = sim;
            const { offsets, neighbors } = model.lattice;
            const { values } = model;
            const kT = sim.kT, p = 1 - Math.exp(-gap / kT);
            for (let i = 0; i < n; i++) parent[i] = i;
            for (let i = 0; i < n; i++) {
                for (let k = offsets[i], end = offsets[i + 1]; k < end; k++) {
                    const j = neighbors[k];
                    if (j > i && state[j] === state[i] && random() < p) {
                        const a = find(i), b = find(j);
                        if (a !== b) parent[a] = b;
                    }
                }
            }
            weight.fill(0);
            for (let i = 0; i < n; i++) {
                const r = find(i) * q;
                for (let v = 0; v < q; v++) weight[r + v] += model.site(i, values[v], bias);
            }
            for (let i = 0; i < n; i++) {
                if (parent[i] !== i) continue;
                const r = i * q;
                let min = Infinity, total = 0;
                for (let v = 0; v < q; v++) min = Math.min(min, weight[r + v]);
                for (let v = 0; v < q; v++) total += (weight[r + v] = Math.exp(-(weight[r + v] - min) / kT));
                let u = random() * total, v = 0;
                while (v < q - 1 && (u -= weight[r + v]) >= 0) v++;
                choice[i] = values[v];
            }
            let e = 0;
            for (let i = 0; i < n; i++) {
                const v = choice[find(i)];
                if (v !== state[i]) { e += model.delta(state, i, v, bias); state[i] = v; }
            }
            sim.rawEnergy += e;
        };
    }

    const SIZE = { nx: null, ny: null, spacing: 'length' };
    registerLatticeStyle('sq', { keys: SIZE, make: squareLattice });
    registerLatticeStyle('tri', { keys: SIZE, make: triangularLattice });
    registerLatticeStyle('hex', { keys: SIZE, make: honeycombLattice });

    const model = Model => (p, { lattice }) => new Model({ lattice, ...p });
    registerModelStyle('ising', { keys: { J: 'energy', h: 'energy' }, make: model(IsingModel) });
    registerModelStyle('potts', { keys: { q: null, J: 'energy', h: 'energy' }, make: model(PottsModel) });
    registerModelStyle('latticegas', { keys: { epsilon: 'energy', mu: 'energy' }, make: model(LatticeGasModel) });

    registerSweepStyle('metropolis', { make: metropolis });
    registerSweepStyle('glauber', { make: glauber });
    registerSweepStyle('wolff', { keys: { clusters: null }, make: wolff });
    registerSweepStyle('swendsen-wang', { make: swendsenWang });
    registerSweepStyle('kawasaki', { make: kawasaki });

    const TOP = ['units', 'lattice', 'model', 'sweep', 'temperature', 'init', 'seed'];

    function styled(what, block, lookup, names, u) {
        if (!block || typeof block !== 'object') throw new RangeError(`createLattice: ${what} must be { style, ... }; styles: ${names().join(', ')}`);
        const { style, ...params } = block;
        const spec = lookup(style);
        if (!spec) throw new RangeError(`createLattice: unknown ${what} style '${style}'; known: ${names().join(', ')}`);
        rejectUnknown(`createLattice ${what} '${style}'`, params, Object.keys(spec.keys));
        const internal = Object.fromEntries(Object.entries(params).map(([k, v]) => [k, spec.keys[k] && typeof v === 'number' ? u.toInternal(spec.keys[k], v) : v]));
        return { spec, params: internal };
    }

    function initialState(init, model, count, rng) {
        if (!init || typeof init !== 'object') throw new RangeError("createLattice: init must be { style: 'random' | 'uniform', ... }");
        const { values } = model;
        if (init.style === 'uniform') {
            rejectUnknown("createLattice init 'uniform'", init, ['style', 'value']);
            if (!values.includes(init.value)) throw new RangeError(`createLattice: init value must be one of ${values.join(', ')}, got ${init.value}`);
            return new Array(count).fill(init.value);
        }
        if (init.style === 'random') {
            rejectUnknown("createLattice init 'random'", init, ['style', 'fraction']);
            if (init.fraction === undefined) return Array.from({ length: count }, () => values[Math.floor(rng.random() * values.length)]);
            if (values.length !== 2) throw new RangeError(`createLattice: init fraction needs a two-state model; this one has ${values.length} states`);
            if (!(init.fraction >= 0 && init.fraction <= 1)) throw new RangeError(`createLattice: init fraction must be in [0, 1], got ${init.fraction}`);
            return Array.from({ length: count }, () => values[rng.random() < init.fraction ? 1 : 0]);
        }
        throw new RangeError(`createLattice: unknown init style '${init.style}'; known: random, uniform`);
    }

    // A lattice Monte Carlo simulation from a SPPARKS-like description: lattice, model and sweep styles, a temperature,
    // an initial state and a seed, in any units style.
    function createLattice(input) {
        if (!input || typeof input !== 'object') throw new RangeError('createLattice: input must be an object');
        rejectUnknown('createLattice', input, TOP);
        const { units = 'real', lattice, model, sweep, temperature, init = { style: 'random' }, seed } = input;
        if (temperature === undefined) throw new RangeError('createLattice: temperature is required');
        const u = createUnits(units);
        const L = styled('lattice', lattice, latticeStyle, latticeStyleNames, u);
        const lat = L.spec.make(L.params);
        const M = styled('model', model, modelStyle, modelStyleNames, u);
        const mod = M.spec.make(M.params, { lattice: lat });
        const S = styled('sweep', sweep, sweepStyle, sweepStyleNames, u);
        const sw = S.spec.make(S.params, { model: mod });
        const rng = createRng(seed);
        return new LatticeSimulation({ model: mod, sweep: sw, temperature, state: initialState(init, mod, lat.count, rng), rng, units: u });
    }

    // Modified Bessel functions K0, K1 (Abramowitz and Stegun 9.8.1-9.8.8).
    function besselI0(x) {
        const t = (x / 3.75) ** 2;
        return 1 + t * (3.5156229 + t * (3.0899424 + t * (1.2067492 + t * (0.2659732 + t * (0.0360768 + t * 0.0045813)))));
    }

    function besselI1(x) {
        const t = (x / 3.75) ** 2;
        return x * (0.5 + t * (0.87890594 + t * (0.51498869 + t * (0.15084934 + t * (0.02658733 + t * (0.00301532 + t * 0.00032411))))));
    }

    function besselK0(x) {
        if (x <= 2) {
            const t = (x / 2) ** 2;
            return -Math.log(x / 2) * besselI0(x) - 0.57721566 + t * (0.42278420 + t * (0.23069756 + t * (0.03488590 + t * (0.00262698 + t * (0.00010750 + t * 0.0000074)))));
        }
        const t = 2 / x;
        return Math.exp(-x) / Math.sqrt(x) * (1.25331414 + t * (-0.07832358 + t * (0.02189568 + t * (-0.01062446 + t * (0.00587872 + t * (-25154e-7 + t * 0.00053208))))));
    }

    function besselK1(x) {
        if (x <= 2) {
            const t = (x / 2) ** 2;
            return (x * Math.log(x / 2) * besselI1(x) + 1 + t * (0.15443144 + t * (-0.67278579 + t * (-0.18156897 + t * (-0.01919402 + t * (-110404e-8 + t * -4686e-8)))))) / x;
        }
        const t = 2 / x;
        return Math.exp(-x) / Math.sqrt(x) * (1.25331414 + t * (0.23498619 + t * (-0.0365562 + t * (0.01504268 + t * (-780353e-8 + t * (0.00325614 + t * -68245e-8))))));
    }

    // 2D screened Coulomb: U = C qi qj K0(r/lambda), shifted-force at rc.
    // Force/r is tabulated against r^2, so the pair loop has no sqrt or Bessel call; past a cutoff of 24 the default table
    // grows with its square, so that the force stays the gradient of the energy.
    class ScreenedCoulomb2DForce extends Force {
        constructor({ coupling, lambda, rcMult = 4, rMin = 1.5, tableSize }) {
            super();
            this.C      = coupling;
            this.lambda = lambda;
            this.rc     = rcMult * lambda;
            this.rc2    = this.rc * this.rc;
            tableSize ??= tableSizeFor(this.rc, 'ScreenedCoulomb2DForce', { size: 4096, rc2: 576 });
            this.n      = tableSize;

            const Fc = coupling * besselK1(rcMult) / lambda;
            const Uc = coupling * besselK0(rcMult);
            this.table = new Float64Array(tableSize + 2);
            for (let k = 0; k <= tableSize + 1; k++) {
                const r = Math.max(Math.sqrt(k / tableSize * this.rc2), rMin);
                this.table[k] = (coupling * besselK1(r / lambda) / lambda - Fc) / r;
            }

            // U_sf(r) = U(r) - U(rc) + (r - rc) F(rc).
            const shiftedEnergy = r => coupling * besselK0(r / lambda) - Uc + (r - this.rc) * Fc;
            const A = this.table[0];
            this.energy = r => r >= this.rc ? 0
                : r < rMin ? shiftedEnergy(rMin) + A * (rMin * rMin - r * r) / 2
                : shiftedEnergy(r);
            this.eTable = new Float64Array(tableSize + 2);
            for (let k = 0; k <= tableSize + 1; k++) this.eTable[k] = this.energy(Math.sqrt(k / tableSize * this.rc2));
            this._list  = new VerletList();
            this._charged = null;
            this.probe  = null;
            this.probeRepulsionSkip = null;
        }

        energyR2(r2) {
            const u = r2 / this.rc2 * this.n, k = u | 0;
            if (k >= this.n) return 0;
            return this.eTable[k] + (this.eTable[k + 1] - this.eTable[k]) * (u - k);
        }

        fOverR(r2) {
            const u = r2 / this.rc2 * this.n, k = u | 0;
            if (k >= this.n) return 0;
            return this.table[k] + (this.table[k + 1] - this.table[k]) * (u - k);
        }

        _forEachPair(store, sim, pair) {
            checkCutoff(sim, this.rc, 'ScreenedCoulomb2DForce');
            const { charge, count } = store;
            if (!this._charged || this._charged.length < count) this._charged = new Uint8Array(charge.length);
            for (let i = 0; i < count; i++) this._charged[i] = charge[i] !== 0 ? 1 : 0;
            const { n, order, start, partner } = this._list.update(store, sim, this.rc, 0, this._charged);
            for (let a = 0; a < n; a++) for (let p = start[a]; p < start[a + 1]; p++) pair(order[a], partner[p]);
        }

        potentialEnergy(store, sim) {
            const { x, y, charge } = store;
            const bc = sim.boundary;
            const periodic = bc?.isPeriodic ?? false;
            let pe = 0;
            this._forEachPair(store, sim, (i, j) => {
                let dx = x[i] - x[j], dy = y[i] - y[j];
                if (periodic) {
                    const mi = bc.minImage(dx, dy, sim);
                    dx = mi[0]; dy = mi[1];
                }
                const d2 = dx * dx + dy * dy;
                if (d2 < this.rc2) pe += charge[i] * charge[j] * this.energy(Math.sqrt(d2));
            });
            return pe;
        }

        apply(store, sim) {
            const { x, y, fx, fy, charge, count } = store;
            const bc = sim.boundary;
            const periodic = bc?.isPeriodic ?? false;
            this._forEachPair(store, sim, (i, j) => {
                let dx = x[i] - x[j], dy = y[i] - y[j];
                if (periodic) {
                    const mi = bc.minImage(dx, dy, sim);
                    dx = mi[0]; dy = mi[1];
                }
                const d2 = dx * dx + dy * dy;
                if (d2 >= this.rc2) return;
                const f = charge[i] * charge[j] * this.fOverR(d2);
                fx[i] += f * dx; fy[i] += f * dy;
                fx[j] -= f * dx; fy[j] -= f * dy;
            });

            const p = this.probe;
            if (!p) return;
            for (let i = 0; i < count; i++) {
                let dx = x[i] - p.x, dy = y[i] - p.y;
                if (periodic) {
                    const mi = bc.minImage(dx, dy, sim);
                    dx = mi[0]; dy = mi[1];
                }
                const d2 = dx * dx + dy * dy;
                if (charge[i] && d2 < this.rc2) {
                    const f = charge[i] * p.q * this.fOverR(d2);
                    fx[i] += f * dx; fy[i] += f * dy;
                }
                const s = p.sigma;
                if (d2 < s * s && !this.probeRepulsionSkip?.has(i)) {
                    const d = Math.sqrt(d2) || 0.1;
                    const f = 2.0 * (s - d) / d;
                    fx[i] += f * dx; fy[i] += f * dy;
                }
            }
        }
    }

    const bondType = (where, sim, type) => {
        const t = sim.topology.typeIndex('bond', type);
        if (t < 0) throw new RangeError(`${where}: unknown bond type '${type}'; defined: ${sim.topology.typeNames('bond').join(', ') || 'none'}`);
        return t;
    };
    const length = (where, name, v) => {
        if (!Number.isFinite(v) || v < 0) throw new RangeError(`${where}: ${name} must be a non-negative number, got ${v}`);
        return v;
    };

    // Each atom picks its best partner by better(r, best) (ties to the lower index), and only mutual picks remain, so every
    // atom is in at most one candidate, as LAMMPS bond/break and bond/create choose.
    const mutual = (pairs, better) => {
        const best = new Map(), pick = (i, j, r) => {
            const b = best.get(i);
            if (!b || better(r, b.r) || (r === b.r && j < b.j)) best.set(i, { j, r });
        };
        for (const [i, j, r] of pairs) { pick(i, j, r); pick(j, i, r); }
        const out = [];
        for (const [i, { j, r }] of best) if (i < j && best.get(j).j === i) out.push({ atoms: [i, j], r });
        return out;
    };

    // The angle and trigonal terms that contain the bond i-j: an angle with it as an arm, a trigonal with i or j as the
    // centre and the other a ligand.
    const termsOver = (top, i, j) => {
        const out = new Map();
        for (const { atoms } of top.terms('angle', i)) {
            const [a, v, c] = atoms;
            if ((v === i && (a === j || c === j)) || (v === j && (a === i || c === i))) out.set(`angle ${v} ${Math.min(a, c)} ${Math.max(a, c)}`, ['angle', atoms]);
        }
        for (const { atoms } of top.terms('trigonal', i)) {
            const [centre, ...ligands] = atoms;
            if ((centre === i && ligands.includes(j)) || (centre === j && ligands.includes(i))) out.set(`trigonal ${centre} ${[...ligands].sort((x, y) => x - y)}`, ['trigonal', atoms]);
        }
        return out.values();
    };

    // Breaks bonds of a type longer than rmax (length, units style), every `every` steps, as LAMMPS fix bond/break: each
    // atom picks its longest such bond, a bond whose two atoms both picked it breaks with the probability, and the angle
    // and trigonal terms over it go with it. The energy goes to ledger.topology.
    function bondBreak(options = {}) {
        rejectUnknown('bondBreak', options, ['type', 'rmax', 'probability', 'every', 'rng']);
        const { type, rmax, probability = 1, every = 1, rng } = options;
        if (typeof type !== 'string') throw new TypeError('bondBreak: type must be a bond type name');
        length('bondBreak', 'rmax', rmax);
        return new Reaction({
            every, probability, choose: 'all', ...(rng !== undefined && { rng }),
            candidates: (sim, query) => {
                const table = sim.topology.tables.bond, t0 = bondType('bondBreak', sim, type), long = [];
                for (let t = 0; t < table.count; t++) {
                    if (table.type[t] !== t0) continue;
                    const i = table.atoms[2 * t], j = table.atoms[2 * t + 1], r = query.distance(i, j);
                    if (r > rmax) long.push([i, j, r]);
                }
                return mutual(long, (r, best) => r > best);
            },
            apply: (tx, { atoms: [i, j] }, sim) => {
                for (const [kind, atoms] of termsOver(sim.topology, i, j)) tx.removeTerm(kind, atoms);
                tx.removeBond(i, j);
            },
        });
    }

    // Bonds pairs of species a and b from rmin to rmax apart (length, units style) with a bond of the type, every `every`
    // steps, as LAMMPS fix bond/create: each atom with fewer than maxBonds bonds of the type picks its nearest such
    // partner it is not bonded to, and a pair that picked each other bonds with the probability. The energy goes to
    // ledger.topology.
    function bondCreate(options = {}) {
        rejectUnknown('bondCreate', options, ['species', 'rmin', 'rmax', 'type', 'probability', 'maxBonds', 'every', 'rng']);
        const { species, rmin = 0, rmax, type, probability = 1, maxBonds = Infinity, every = 1, rng } = options;
        if (!Array.isArray(species) || species.length !== 2 || !species.every(s => typeof s === 'string')) throw new TypeError('bondCreate: species must be two species names, [a, b]');
        if (typeof type !== 'string') throw new TypeError('bondCreate: type must be a bond type name');
        length('bondCreate', 'rmin', rmin);
        length('bondCreate', 'rmax', rmax);
        if (rmax < rmin) throw new RangeError(`bondCreate: rmax must be at least rmin, got ${rmin} and ${rmax}`);
        if (maxBonds !== Infinity && (!Number.isInteger(maxBonds) || maxBonds < 1)) throw new RangeError(`bondCreate: maxBonds must be a positive integer, got ${maxBonds}`);
        const [a, b] = species;
        return new Reaction({
            every, probability, choose: 'all', ...(rng !== undefined && { rng }),
            candidates: (sim, query) => {
                const top = sim.topology, table = top.tables.bond, t0 = bondType('bondCreate', sim, type), near = [];
                const room = i => {
                    let n = 0;
                    for (const t of table.termsOf(i)) if (table.type[t] === t0) n++;
                    return n < maxBonds;
                };
                const p = query.pairs(a, b, rmin, rmax);
                for (let k = 0; k < p.length; k += 2) {
                    const i = p[k], j = p[k + 1];
                    if (!top.has('bond', i, j) && room(i) && room(j)) near.push([i, j, query.distance(i, j)]);
                }
                return mutual(near, (r, best) => r < best);
            },
            apply: (tx, { atoms: [i, j] }) => tx.addBond(type, i, j),
        });
    }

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
    class KinematicSite extends Force {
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

    // Constant directional gravity. gx/gy are accelerations in Å/fs².
    // Internally scales to kcal/(mol·Å) via FORCE_CONV so the BAOAB integrator
    // produces the correct acceleration regardless of particle mass.

    class GravityForce extends Force {
        constructor({ gx = 0, gy = 0 } = {}) {
            super();
            this.gx = gx; // Å/fs²
            this.gy = gy; // Å/fs²
        }

        apply(store) {
            const { fx, fy, mass, count } = store;
            const { gx, gy } = this;
            for (let i = 0; i < count; i++) {
                fx[i] += gx * mass[i] / FORCE_CONV;
                fy[i] += gy * mass[i] / FORCE_CONV;
            }
        }

        // -sum m (gx x + gy y), in kcal/mol, with x and y unwrapped by the image flags so it is continuous across the
        // boundary: the work its force does is the energy it loses.
        potentialEnergy(store, sim) {
            const { x, y, imageX, imageY, mass, count } = store, { gx, gy } = this, W = sim.width, H = sim.height;
            let u = 0;
            for (let i = 0; i < count; i++) u -= mass[i] * (gx * (x[i] + imageX[i] * W) + gy * (y[i] + imageY[i] * H));
            return u / FORCE_CONV;
        }
    }

    // Cursor interaction: linearly-decaying repulsion, plus an optional
    // "stirring" drag that relaxes nearby particles toward the cursor's velocity.
    // The drag is an exact exponential relaxation (like the OU thermostat), so it
    // is stable at any strength, and a stationary cursor damps local motion the
    // way a finger in water does.
    class MouseForce extends Force {
        constructor({ dist = 120, strength = 0.06, drag = 0, dragMax = 0.1, dragThreshold = 0.05 } = {}) {
            super();
            this.dist     = dist;
            this.strength = strength;
            this.drag     = drag;           // relaxation rate in 1/fs; 0 disables stirring
            this.dragMax  = dragMax;        // cap on the cursor speed used for the drag (A/fs)
            this.dragThreshold = dragThreshold; // stir only above this cursor speed (A/fs)
            this.x        = null;
            this.y        = null;
            this.vx       = 0;              // cursor velocity in A/fs, tracked per step
            this.vy       = 0;
            this._prev    = null;           // cursor position at the previous apply
        }

        setPosition(x, y) { this.x = x; this.y = y; }
        clear() {
            this.x = null; this.y = null;
            this.vx = 0; this.vy = 0;
            this._prev = null;
        }

        apply(store, sim) {
            if (this.x === null) return;
            const { x, y, vx, vy, fx, fy, count } = store;
            const dt   = sim?.dt ?? 1;
            const dist = this.dist, dist2 = dist * dist;
            const str  = this.strength;
            const periodic = sim?.boundary?.isPeriodic ?? false;

            // Cursor velocity from the per-step displacement, capped at dragMax
            let stirring = false;
            if (this.drag > 0) {
                if (this._prev) {
                    const dx = this.x - this._prev.x, dy = this.y - this._prev.y;
                    const sp = Math.sqrt(dx * dx + dy * dy);
                    const cap = this.dragMax * dt;
                    if (sp > cap) { this.vx = dx / sp * this.dragMax; this.vy = dy / sp * this.dragMax; }
                    else          { this.vx = dx / dt; this.vy = dy / dt; }
                } else {
                    this.vx = 0; this.vy = 0;
                }
                this._prev = { x: this.x, y: this.y };
                // Stir only when the cursor moves: a stationary cursor must not
                // damp the repulsion-driven outflow (that traps particles)
                stirring = Math.sqrt(this.vx * this.vx + this.vy * this.vy) > this.dragThreshold;
            }

            for (let i = 0; i < count; i++) {
                let dx = x[i] - this.x;
                let dy = y[i] - this.y;
                if (periodic) {
                    const mi = sim.boundary.minImage(dx, dy, sim);
                    dx = mi[0]; dy = mi[1];
                }
                const d2 = dx * dx + dy * dy;
                if (d2 === 0 || d2 >= dist2) continue;

                const d = Math.sqrt(d2);
                const w = 1 - d / dist;

                const f = w * str / d;
                fx[i] += f * dx;
                fy[i] += f * dy;

                if (stirring) {
                    const k = w * (1 - Math.exp(-this.drag * dt));
                    vx[i] += k * (this.vx - vx[i]);
                    vy[i] += k * (this.vy - vy[i]);
                }
            }
        }
    }

    // LJ interaction between the cursor (virtual particle) and all real particles.
    // Particles within sigma*cutoffMult are attracted; those closer than ~1.12*sigma are repelled.
    class MouseLJForce extends Force {
        constructor({ epsilon = 0.002, sigma = 50, cutoffMult = 2.5 } = {}) {
            super();
            this.epsilon    = epsilon;
            this.sigma      = sigma;
            this.cutoffMult = cutoffMult;
            this.x          = null;
            this.y          = null;
        }

        setPosition(x, y) { this.x = x; this.y = y; }
        clear()            { this.x = null; this.y = null; }

        apply(store, sim) {
            if (this.x === null) return;
            const { x, y, fx, fy, count } = store;
            const { epsilon, sigma } = this;
            const cutoff  = sigma * this.cutoffMult;
            const cutoff2 = cutoff * cutoff;
            const mx = this.x, my = this.y;
            const minD2 = (sigma * 0.9) ** 2;
            const periodic = sim?.boundary?.isPeriodic ?? false;

            for (let i = 0; i < count; i++) {
                let dx = x[i] - mx;
                let dy = y[i] - my;
                if (periodic) {
                    const mi = sim.boundary.minImage(dx, dy, sim);
                    dx = mi[0]; dy = mi[1];
                }
                const d2 = dx * dx + dy * dy;
                if (d2 === 0 || d2 >= cutoff2) continue;

                const d2eff = Math.max(d2, minD2);
                const sr6   = (sigma * sigma / d2eff) ** 3;
                const f     = 24 * epsilon / d2eff * (2 * sr6 * sr6 - sr6);
                fx[i] += f * dx;
                fy[i] += f * dy;
            }
        }
    }

    // Windowed histograms with O(bins) updates and exact current-window means. A weight, if given, bins each
    // particle with weight(store, i) instead of 1 (a charge profile, say).
    class RollingProfile {
        constructor({ width, bin, window, groups, axis = 'x', classify, weight = null }) {
            this.width    = width;
            this.bin      = bin;
            this.groups   = groups;
            this.axis     = axis;
            this.classify = classify;
            this.weight   = weight;
            this.bins     = Math.ceil(width / bin);
            this.setWindow(window);
        }

        setWindow(window) {
            this.window  = window;
            this._cursor = 0;
            this._filled = 0;
            this._buffer = {};
            this._sums   = {};
            for (const group of this.groups) {
                this._buffer[group] = new Float64Array(window * this.bins);
                this._sums[group]   = new Float64Array(this.bins);
            }
        }

        push(hists) {
            const offset = this._cursor * this.bins;
            for (const group of this.groups) {
                const hist   = hists[group];
                const buffer = this._buffer[group];
                const sums   = this._sums[group];
                for (let b = 0; b < this.bins; b++) {
                    sums[b] += hist[b] - buffer[offset + b];
                    buffer[offset + b] = hist[b];
                }
            }
            this._cursor = (this._cursor + 1) % this.window;
            this._filled = Math.min(this._filled + 1, this.window);
        }

        // indices, if given, limits the scan to those store slots; the histograms are reused between calls.
        sample(store, indices = null) {
            if (!this._hists) {
                this._hists = {};
                for (const group of this.groups) this._hists[group] = new Float64Array(this.bins);
            }
            const hists = this._hists;
            for (const group of this.groups) hists[group].fill(0);
            const positions = store[this.axis];
            const n = indices ? indices.length : store.count;
            for (let k = 0; k < n; k++) {
                const i = indices ? indices[k] : k;
                const group = this.classify(store, i);
                if (group === null) continue;
                const position = positions[i];
                if (!(position >= 0 && position < this.width)) continue;
                hists[group][Math.floor(position / this.bin)] += this.weight ? this.weight(store, i) : 1;
            }
            this.push(hists);
        }

        mean(group) {
            const sums = this._sums[group];
            const out  = new Float64Array(this.bins);
            for (let b = 0; b < this.bins; b++) out[b] = sums[b] / (this._filled || 1);
            return out;
        }

        // The mean per unit area: span is the box length across the binned axis (the height for an x profile).
        density(group, span) {
            const out = this.mean(group), last = this.bins - 1;
            for (let b = 0; b < last; b++) out[b] /= this.bin * span;
            out[last] /= (this.width - last * this.bin) * span;
            return out;
        }
    }

    // Radial distribution function in a slab: x is bounded, y periodic with the given height. Only origins at
    // least rMax inside the region [x0, x1] count, so every shell lies in it, and the reference density is the
    // number of partners in the region per unit area, sampled per frame.
    class RadialDistribution {
        constructor({ rMax, bin, height, region }) {
            if (rMax > height / 2) throw new RangeError(`RadialDistribution: rMax (${rMax}) must be at most half the periodic height (${height})`);
            this.rMax = rMax;
            this.bin = bin;
            this.height = height;
            this.region = region;
            this.bins = Math.ceil(rMax / bin);
            this.hist = new Float64Array(this.bins);
            this.frames = 0;
        }

        // a and b are index lists; a pair of the same index is skipped, and exclude(i, j), if given, skips others
        // (the same molecule, say).
        sample(store, a, b, exclude = null) {
            const { x, y } = store, { rMax, bin, height, hist } = this, [x0, x1] = this.region;
            const hh = 0.5 * height, r2max = rMax * rMax;
            let nb = 0, no = 0;
            for (const j of b) if (x[j] >= x0 && x[j] <= x1) nb++;
            const counts = new Float64Array(this.bins);
            for (const i of a) {
                const xi = x[i];
                if (xi < x0 + rMax || xi > x1 - rMax) continue;
                no++;
                const yi = y[i];
                for (const j of b) {
                    if (j === i) continue;
                    const dx = x[j] - xi;
                    if (dx * dx >= r2max) continue;
                    let dy = y[j] - yi;
                    if (dy > hh) dy -= height; else if (dy < -hh) dy += height;
                    const d2 = dx * dx + dy * dy;
                    if (d2 >= r2max || (exclude && exclude(i, j))) continue;
                    counts[Math.floor(Math.sqrt(d2) / bin)]++;
                }
            }
            if (!no) return;
            const self = a === b ? 1 : 0, density = (nb - self) / ((x1 - x0) * height);
            if (density <= 0) return;
            for (let k = 0; k < this.bins; k++) hist[k] += counts[k] / (no * density);
            this.frames++;
        }

        get r() { return Float64Array.from({ length: this.bins }, (_, k) => (k + 0.5) * this.bin); }

        get g() {
            const out = new Float64Array(this.bins);
            for (let k = 0; k < this.bins; k++) {
                const area = Math.PI * this.bin * this.bin * (2 * k + 1);
                out[k] = this.frames ? this.hist[k] / (this.frames * area) : 0;
            }
            return out;
        }
    }

    // Mean squared displacement over every sample as an origin, up to maxLag samples. Positions are unwrapped
    // against the periods given (Infinity for a bounded axis), so a sample must come before any particle has
    // moved half a period.
    class MeanSquaredDisplacement {
        constructor({ maxLag, width = Infinity, height = Infinity }) {
            this.maxLag = maxLag;
            this.width = width;
            this.height = height;
            this.sum = new Float64Array(maxLag + 1);
            this.count = new Float64Array(maxLag + 1);
            this.n = -1;
            this.samples = 0;
        }

        sample(store, indices) {
            const n = indices.length, L = this.maxLag + 1;
            if (this.n !== n) {
                this.n = n;
                this.samples = 0;
                this.sum.fill(0); this.count.fill(0);
                this.ux = new Float64Array(n); this.uy = new Float64Array(n);
                this.px = new Float64Array(n); this.py = new Float64Array(n);
                this.hx = new Float64Array(L * n); this.hy = new Float64Array(L * n);
            }
            const { ux, uy, px, py, hx, hy, width, height } = this;
            const unwrap = (d, p) => (Number.isFinite(p) ? d - p * Math.round(d / p) : d);
            for (let k = 0; k < n; k++) {
                const i = indices[k], xi = store.x[i], yi = store.y[i];
                if (this.samples === 0) { ux[k] = xi; uy[k] = yi; }
                else { ux[k] += unwrap(xi - px[k], width); uy[k] += unwrap(yi - py[k], height); }
                px[k] = xi; py[k] = yi;
            }
            const slot = this.samples % L;
            hx.set(ux, slot * n); hy.set(uy, slot * n);
            for (let lag = 1; lag <= Math.min(this.samples, this.maxLag); lag++) {
                const o = ((this.samples - lag) % L) * n;
                let s = 0;
                for (let k = 0; k < n; k++) { const dx = ux[k] - hx[o + k], dy = uy[k] - hy[o + k]; s += dx * dx + dy * dy; }
                this.sum[lag] += s / n;
                this.count[lag]++;
            }
            this.samples++;
        }

        get msd() {
            const out = new Float64Array(this.maxLag + 1);
            for (let lag = 1; lag <= this.maxLag; lag++) out[lag] = this.count[lag] ? this.sum[lag] / this.count[lag] : 0;
            return out;
        }
    }

    // Electrostatic potential across a slab, averaged over the periodic y, for charges binned along x.
    // table[m] is the potential (energy per unit charge, the kernel's units) of a unit charge spread
    // uniformly over one bin, averaged over a bin m bins away and over the box height: the y-average of the
    // model's own pair energy, so a charge profile convolved with it gives the model's mean potential.
    function yAveragedKernel(kernel, { bin, height }) {
        const rc = kernel.rc, M = Math.ceil(rc / bin), table = new Float64Array(M + 1);
        const nt = 1500, nu = 400;
        // g(d): the pair energy integrated over all y offsets at x distance d (Simpson's rule).
        const g = d => {
            const span2 = rc * rc - d * d;
            if (span2 <= 0) return 0;
            const T = Math.sqrt(span2), h = T / nt;
            let sum = kernel.energyR2(d * d) + kernel.energyR2(rc * rc);
            for (let i = 1; i < nt; i++) sum += (i % 2 ? 4 : 2) * kernel.energyR2(d * d + (i * h) ** 2);
            return 2 * sum * h / 3;
        };
        // Two bins uniformly filled are (m + u) bins apart with weight 1 - |u|, u in (-1, 1).
        for (let m = 0; m <= M; m++) {
            let sum = 0;
            for (let k = 0; k < nu; k++) {
                const u = -1 + (k + 0.5) * 2 / nu;
                sum += (1 - Math.abs(u)) * g(Math.abs(m + u) * bin);
            }
            table[m] = sum * 2 / nu / height;
        }
        return table;
    }

    // charge[j] is the charge in bin j (a mean over samples, say); returns the potential in each bin. periodic wraps
    // the bins (a box periodic along the profile, with a whole number of bins across it).
    function potentialProfile(charge, table, { periodic = false } = {}) {
        const n = charge.length, M = table.length - 1, out = new Float64Array(n);
        for (let j = 0; j < n; j++) {
            const q = charge[j];
            if (q === 0) continue;
            if (periodic) {
                for (let d = -M; d <= M; d++) out[((j + d) % n + n) % n] += q * table[Math.abs(d)];
                continue;
            }
            for (let i = Math.max(0, j - M), e = Math.min(n - 1, j + M); i <= e; i++) out[i] += q * table[Math.abs(i - j)];
        }
        return out;
    }

    // Weighted histogram analysis (Kumar et al., J. Comput. Chem. 13, 1011, 1992) of umbrella windows with
    // harmonic biases 0.5 k (x - center)^2. Each window is { samples, center, k }; returns the bin centres x,
    // the free energy F (minimum 0, NaN where no window sampled) and the window offsets f, in the units of kT.
    function wham(windows, { min, max, bin, kT, tol = 1e-7, maxIter = 100000 }) {
        const nb = Math.round((max - min) / bin), nw = windows.length;
        const x = Float64Array.from({ length: nb }, (_, b) => min + (b + 0.5) * bin);
        const counts = new Float64Array(nb), n = new Float64Array(nw), boltz = new Float64Array(nw * nb);
        windows.forEach(({ samples, center, k }, w) => {
            for (const s of samples) {
                const b = Math.floor((s - min) / bin);
                if (b >= 0 && b < nb) { counts[b]++; n[w]++; }
            }
            for (let b = 0; b < nb; b++) boltz[w * nb + b] = Math.exp(-0.5 * k * (x[b] - center) ** 2 / kT);
        });
        const ef = new Float64Array(nw).fill(1), p = new Float64Array(nb);
        let iterations = 0;
        for (; iterations < maxIter; iterations++) {
            for (let b = 0; b < nb; b++) {
                let den = 0;
                for (let w = 0; w < nw; w++) den += n[w] * ef[w] * boltz[w * nb + b];
                p[b] = den > 0 ? counts[b] / den : 0;
            }
            let change = 0;
            for (let w = 0; w < nw; w++) {
                let z = 0;
                for (let b = 0; b < nb; b++) z += p[b] * boltz[w * nb + b];
                const next = 1 / z;
                change = Math.max(change, Math.abs(Math.log(next / ef[w])));
                ef[w] = next;
            }
            if (change * kT < tol) break;
        }
        const F = Float64Array.from(p, v => (v > 0 ? -kT * Math.log(v) : NaN));
        let lowest = Infinity;
        for (const v of F) if (v < lowest) lowest = v;
        for (let b = 0; b < nb; b++) F[b] -= lowest;
        const f = Float64Array.from(ef, v => kT * Math.log(v));
        for (let w = nw - 1; w >= 0; w--) f[w] -= f[0];
        return { x, F, f, iterations };
    }

    // A bias for setBias: a harmonic spring 0.5 k (r - center)^2 on one particle's coordinate along axis.
    // center can be changed between steps (to steer it); energy(store) gives the spring energy.
    function harmonicRestraint({ index, center, k, axis = 'x' }) {
        const pos = axis === 'x' ? 'x' : 'y', force = axis === 'x' ? 'fx' : 'fy';
        const bias = store => { store[force][index] -= bias.k * (store[pos][index] - bias.center); };
        bias.center = center;
        bias.k = k;
        bias.energy = store => 0.5 * bias.k * (store[pos][index] - bias.center) ** 2;
        return bias;
    }

    class AbsorbingBoundary {
        isPeriodic = false;
        periodicX = false;
        periodicY = false;

        constructor({ onRemove = null } = {}) {
            this.onRemove = onRemove;
        }

        // Whether (x, y) is a position applyPosition leaves alone.
        contains(x, y, sim) { return true; }

        applyPosition() {}

        // Bodies are not removed; their members are, which a rigid set refuses.
        wrapPoint() { return null; }

        minImage(dx, dy) { return [dx, dy]; }

        // Removes through sim.removeParticle (O(1) swap-remove), so forces and constraints renumber or refuse.
        // Iterates backwards so swap-removal never skips an unprocessed index.
        filterParticles(store, sim) {
            const { width, height } = sim;
            for (let i = store.count - 1; i >= 0; i--) {
                if (store.x[i] < 0 || store.x[i] > width || store.y[i] < 0 || store.y[i] > height) {
                    if (this.onRemove) this.onRemove(store, i);
                    sim.removeParticle(i);
                }
            }
        }
    }

    // Force-field parameters shared by the scenes and their renderer: Lennard-Jones epsilon in kcal/mol,
    // sigma in Å, masses in amu, charges in e.

    const ELECTRODE_FF = {
        Na: { epsilon: 0.08744, sigma: 2.4393, mass: 22.99,  q: 1 },
        Cl: { epsilon: 0.03559, sigma: 4.4777, mass: 35.45,  q: -1 },
        W:  { epsilon: 0.102,   sigma: 3.188,  mass: 18.015, q: 0 },
        Au: { epsilon: 5.29,    sigma: 2.629,  mass: 196.97, q: 0 },
        pairs: {},
    };

    const TIP3P = {
        rOH: 0.9572, angle: 104.52 * Math.PI / 180, qO: -0.83, qH: 0.415, mO: 15.9994, mH: 1.008,
        O: { epsilon: 0.102, sigma: 3.188 },
    };

    // Explicit gold-ion Lennard-Jones terms of Roncoroni et al. (J. Chem. Phys. 2026) for Joung-Cheatham ions,
    // fitted in 3D to MLIP adsorption free energies.
    const AU_ION_3D = { Na: { epsilon: 0.010, sigma: 3.735 }, Cl: { epsilon: 3.152, sigma: 2.750 } };
    // The same terms refitted for the 2D water slab (charge scale 0.6, relaxed 2D slab, no constant potential) so
    // that umbrella-sampled ion-gold free energies match the 3D profiles of AU_ION_3D, by the paper's first-order
    // Lennard-Jones correction; Na already matches with the 3D terms.
    const AU_ION_2D = { Na: { epsilon: 0.010, sigma: 3.735 }, Cl: { epsilon: 5.50, sigma: 2.612 } };

    // The water slab's default model (createWaterSlab forceField): Joung-Cheatham ions and TIP3P water in 2D. The water
    // charges are 0.6 of TIP3P, which keeps the 2D liquid mobile; the ions carry 0.8 of the water's scale, as scaled-charge
    // models do in 3D (ions scaled, water kept), which holds ion pairing at 2.5 mol/kg near that of real NaCl solutions.
    // qH is -qO / 2; the water geometry and masses are TIP3P's. pairs are explicit cross terms between sites Au, Na, Cl
    // and O; the others mix by Lorentz-Berthelot.
    const WATER_SLAB_FF = {
        Au: { epsilon: ELECTRODE_FF.Au.epsilon, sigma: ELECTRODE_FF.Au.sigma, mass: ELECTRODE_FF.Au.mass },
        Na: { epsilon: ELECTRODE_FF.Na.epsilon, sigma: ELECTRODE_FF.Na.sigma, mass: ELECTRODE_FF.Na.mass, q: 0.48 },
        Cl: { epsilon: ELECTRODE_FF.Cl.epsilon, sigma: ELECTRODE_FF.Cl.sigma, mass: ELECTRODE_FF.Cl.mass, q: -0.48 },
        water: { qO: -0.498, epsilon: TIP3P.O.epsilon, sigma: TIP3P.O.sigma },
        pairs: { 'Au-Na': AU_ION_2D.Na, 'Au-Cl': AU_ION_2D.Cl },
    };

    // Completes a slab's potential profile under a quasi-2D Ewald sum, in place: phi holds the real-space part convolved
    // periodically; this adds the y-averaged reciprocal part (its k_y = 0 terms), subtracts the mean field E times x, and
    // offsets phi so the bins wholly inside [lo, hi] and inside its mirror [width - hi, width - lo] centre on zero.
    function longRangeProfile(phi, charge, { kernel, field, width, height, bin, lo, hi, slab = null }) {
        const nb = charge.length;
        const kmax = 2 * kernel.alpha * Math.sqrt(-Math.log(1e-12)), area = width * height;
        for (let m = 1; m * 2 * Math.PI / width <= kmax; m++) {
            const kx = m * 2 * Math.PI / width, g = 2 * greens(kx, 0, kernel.alpha, kernel.C, area);
            const s = Math.sin(kx * bin / 2) / (kx * bin / 2), w = g * s * s;
            let cr = 0, ci = 0;
            for (let j = 0; j < nb; j++) { const xj = (j + 0.5) * bin; cr += charge[j] * Math.cos(kx * xj); ci += charge[j] * Math.sin(kx * xj); }
            for (let i = 0; i < nb; i++) { const xi = (i + 0.5) * bin; phi[i] += w * (cr * Math.cos(kx * xi) + ci * Math.sin(kx * xi)); }
        }
        if (slab) {
            for (let i = 0; i < nb; i++) for (let j = 0; j < nb; j++) if (charge[j] !== 0 && i !== j) phi[i] += charge[j] * slab((i - j) * bin);
        }
        let left = 0, nl = 0, right = 0, nr = 0;
        for (let i = 0; i < nb; i++) {
            const x0 = i * bin, x1 = x0 + bin;
            phi[i] -= field * (x0 + 0.5 * bin);
            if (x0 >= lo && x1 <= hi) { left += phi[i]; nl++; }
            if (x0 >= width - hi && x1 <= width - lo) { right += phi[i]; nr++; }
        }
        const offset = nl && nr ? -0.5 * (left / nl + right / nr) : 0;
        for (let i = 0; i < nb; i++) phi[i] += offset;
        return phi;
    }

    const goldCache = new Map();

    const goldenMin = (f, lo, hi, tol = 1e-7) => {
        const r = (Math.sqrt(5) - 1) / 2;
        let a = lo, b = hi, c = b - r * (b - a), d = a + r * (b - a), fc = f(c), fd = f(d);
        while (b - a > tol) {
            if (fc < fd) { b = d; d = c; fd = fc; c = b - r * (b - a); fc = f(c); }
            else { a = c; c = d; fc = fd; d = a + r * (b - a); fd = f(d); }
        }
        return (a + b) / 2;
    };

    // Energy minimum of the bare gold slab with the scene's shifted-force Lennard-Jones: rows periodic
    // along y at `spacing` (optimised when null, as a cell relaxation) and layer gaps relaxed in x.
    function relaxGoldSlab({ auLayers = 3, ljCutoff = 6, spacing = null, gold = WATER_SLAB_FF.Au } = {}) {
        positiveInt('auLayers', auLayers);
        positive$2('ljCutoff', ljCutoff);
        if (spacing !== null) positive$2('spacing', spacing);
        const { epsilon, sigma } = gold;
        positive$2('gold.sigma', sigma);
        nonNegative$1('gold.epsilon', epsilon);
        const key = `${auLayers},${ljCutoff},${spacing},${epsilon},${sigma}`;
        if (goldCache.has(key)) return goldCache.get(key);
        const rc2 = ljCutoff * ljCutoff, s6 = sigma ** 6;
        const u = r2 => { const q = s6 / (r2 * r2 * r2); return 4 * epsilon * q * (q - 1); };
        const fcut = (48 * epsilon * s6 * s6) / rc2 ** 7 - (24 * epsilon * s6) / rc2 ** 4;
        const pair = r2 => (r2 < rc2 ? u(r2) - u(rc2) + fcut * (r2 - rc2) / 2 : 0);
        const energy = (a, gaps) => {
            const xs = [0];
            for (const g of gaps) xs.push(xs[xs.length - 1] + g);
            const kMax = Math.ceil(ljCutoff / a) + 1;
            let e = 0;
            for (let l = 0; l < auLayers; l++) for (let m = 0; m < auLayers; m++) {
                const dx2 = (xs[l] - xs[m]) ** 2;
                if (dx2 >= rc2) continue;
                const shift = 0.5 * ((l % 2) - (m % 2));
                for (let k = -kMax; k <= kMax; k++) {
                    if (l === m && k === 0) continue;
                    e += 0.5 * pair(dx2 + ((k + shift) * a) ** 2);
                }
            }
            return e / auLayers;
        };
        const relaxGaps = a => {
            const gaps = Array(auLayers - 1).fill(a * Math.sqrt(3) / 2);
            for (let sweep = 0; sweep < 50; sweep++) {
                let moved = 0;
                for (let g = 0; g < gaps.length; g++) {
                    const old = gaps[g];
                    gaps[g] = goldenMin(v => { gaps[g] = v; return energy(a, gaps); }, 0.5 * sigma, 1.5 * sigma);
                    moved = Math.max(moved, Math.abs(gaps[g] - old));
                }
                if (moved < 1e-6) break;
            }
            return gaps;
        };
        const a = spacing ?? goldenMin(v => energy(v, relaxGaps(v)), 0.9 * sigma, 1.4 * sigma, 1e-6);
        const gaps = relaxGaps(a);
        const result = { spacing: a, gaps, energy: energy(a, gaps) };
        goldCache.set(key, result);
        return result;
    }

    const STATE_VERSION = 3;
    const OVERLAP = 0.7;

    function firstDifference(a, b, path) {
        if (a && b && typeof a === 'object' && typeof b === 'object') {
            for (const k of new Set([...Object.keys(a), ...Object.keys(b)])) {
                const d = firstDifference(a[k], b[k], `${path}.${k}`);
                if (d) return d;
            }
            return null;
        }
        return a === b ? null : path;
    }

    function validateStart(start, p) {
        if (!start || typeof start !== 'object') throw new TypeError('start must be an object from exportState()');
        if (start.version !== 2 && start.version !== STATE_VERSION) throw new RangeError(`Unsupported start version: ${start.version}`);
        if (start.version === STATE_VERSION) {
            const path = firstDifference(start.forceField, p.forceField, 'forceField');
            if (path) throw new RangeError(`start was built with a different ${path}`);
        }
        for (const k of ['latticeA', 'auLayers']) {
            if (start[k] !== p[k]) throw new RangeError(`start was built with ${k} ${start[k]}, not ${p[k]}`);
        }
        if ((start.vacuum ?? 0) !== p.vacuum) throw new RangeError(`start was built with vacuum ${start.vacuum ?? 0}, not ${p.vacuum}`);
        for (const k of ['Na', 'Cl', 'O']) {
            if (start.charges?.[k] !== p.charges[k]) throw new RangeError(`start was built with ${k} charge ${start.charges?.[k]}, not ${p.charges[k]}`);
        }
        if (!(start.width > 0 && start.height > 0)) throw new RangeError('start has no box');
        if (p.width > start.width || p.height > start.height) {
            throw new RangeError(`Box ${p.width} x ${p.height} is larger than the start ${start.width} x ${start.height}`);
        }
        const { water, ions, ionSpecies } = start;
        if (!Array.isArray(water) || water.length % 3 || !Array.isArray(ions) || !Array.isArray(ionSpecies) || ions.length !== 2 * ionSpecies.length) {
            throw new RangeError('start has malformed water or ion lists');
        }
        if (ionSpecies.some(k => k !== 'Na' && k !== 'Cl')) throw new RangeError('start has an unknown ion species');
        if (![...water, ...ions].every(Number.isFinite)) throw new RangeError('start has non-finite coordinates');
    }

    function cropStart(start, { width, height, xMin, xMax, gold, pairSigma, ljIndex }) {
        const half = width / 2, shift = width - start.width;
        const mapX = x => x < half ? x : x >= start.width - half ? x + shift : null;
        const items = [];
        for (let m = 0; m < start.water.length; m += 3) {
            const x = mapX(start.water[m]), y = start.water[m + 1];
            if (x !== null && y >= 0 && y < height) items.push({ kind: 'W', x, y, theta: start.water[m + 2] });
        }
        start.ionSpecies.forEach((kind, n) => {
            const x = mapX(start.ions[2 * n]), y = start.ions[2 * n + 1];
            if (x !== null && y >= 0 && y < height) items.push({ kind, x, y });
        });
        const typeOf = it => ljIndex[it.kind === 'W' ? 'O' : it.kind];
        const oCom = 2 * TIP3P.mH * TIP3P.rOH * Math.cos(TIP3P.angle / 2) / (TIP3P.mO + 2 * TIP3P.mH);
        for (const it of items) {
            it.hx = it.kind === 'W' ? it.x - oCom * Math.cos(it.theta) : it.x;
            it.hy = it.kind === 'W' ? it.y - oCom * Math.sin(it.theta) : it.y;
        }
        const alive = new Uint8Array(items.length).fill(1);
        const close = (a, b, dx, dy) => {
            dy -= height * Math.round(dy / height);
            const r = OVERLAP * pairSigma(a, b);
            return dx * dx + dy * dy < r * r;
        };
        items.forEach((it, i) => {
            const t = typeOf(it);
            if (it.x < xMin || it.x > xMax) { alive[i] = 0; return; }
            for (const g of gold) if (close(t, 0, it.hx - g.x, it.hy - g.y)) { alive[i] = 0; break; }
        });
        for (let i = 0; i < items.length; i++) {
            if (!alive[i]) continue;
            for (let j = i + 1; j < items.length; j++) {
                if (!alive[j] || !alive[i]) continue;
                const a = items[i], b = items[j];
                if (!close(typeOf(a), typeOf(b), a.hx - b.hx, a.hy - b.hy)) continue;
                if (a.kind !== 'W' && b.kind === 'W') alive[j] = 0; else alive[i] = 0;
            }
        }
        const waterPos = [], ionList = [];
        items.forEach((it, i) => { if (alive[i]) (it.kind === 'W' ? waterPos : ionList).push(it); });
        const excess = ionList.filter(it => it.kind === 'Na').length - ionList.filter(it => it.kind === 'Cl').length;
        if (excess !== 0) {
            const species = excess > 0 ? 'Na' : 'Cl';
            const drop = new Set(ionList.filter(it => it.kind === species)
                .sort((p, q) => Math.abs(p.x - half) - Math.abs(q.x - half)).slice(0, Math.abs(excess)));
            return { waterPos, ionList: ionList.filter(it => !drop.has(it)) };
        }
        return { waterPos, ionList };
    }

    function exportStart({ width, height, latticeA, auLayers, vacuum, charges, forceField, electrodeMode, water, store, ionFrom, ionCount }) {
        const round = v => Math.round(v * 1000) / 1000;
        const { x: bx, y: by, theta: th, count: nW } = water;
        const { x, y } = store;
        const waterList = [], ions = [], ionSpecies = [];
        const roundY = v => { const r = round(v); return r < height ? r : r - height; };
        for (let b = 0; b < nW; b++) {
            waterList.push(round(bx[b]), roundY(by[b]), round(((th[b] % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI)));
        }
        for (let i = ionFrom; i < ionFrom + ionCount; i++) { ionSpecies.push(store.species[i]); ions.push(round(x[i]), roundY(y[i])); }
        return { version: STATE_VERSION, width, height, latticeA, auLayers, ...(vacuum && { vacuum }), charges, forceField: structuredClone(forceField), electrodeMode, water: waterList, ions, ionSpecies };
    }

    // Electrode code shared by the slab scenes (createWaterSlab, createElectrodeSlab): force-field checks, gold layers,
    // fluid placement, electrode modes and charge control.

    const ELECTRODE_MODES = ['anchored', 'frozen', 'recenter'];

    function checkElectrodeOptions({ auLayers, electrodeMode, charge, chargeMode, chargeModes, potential, cpmEvery, cpmSites }) {
        positiveInt('auLayers', auLayers);
        oneOf('electrode mode', electrodeMode, ELECTRODE_MODES);
        finite$2('charge', charge);
        oneOf('charge mode', chargeMode, chargeModes);
        finite$2('potential', potential);
        positiveInt('cpmEvery', cpmEvery);
        oneOf('cpmSites', cpmSites, ['surface', 'all']);
    }

    // defaults with whole entries replaced by those given and pairs merged key by key, checked: fields lists the
    // required fields of each entry, pairSpecies the names pair keys may use.
    function resolveSlabForceField(defaults, given = {}, { fields, pairSpecies }) {
        if (!given || typeof given !== 'object') throw new RangeError('forceField must be an object');
        const { pairs: givenPairs = {}, ...entries } = given;
        const ff = { ...defaults, ...entries };
        for (const key of Object.keys(ff)) if (key !== 'pairs' && !fields[key]) throw new RangeError(`Unknown forceField entry: ${key}`);
        for (const [key, required] of Object.entries(fields)) {
            const e = ff[key];
            if (!e || typeof e !== 'object') throw new RangeError(`forceField.${key} must be an object`);
            for (const f of Object.keys(e)) if (!required.includes(f)) throw new RangeError(`Unknown field forceField.${key}.${f}`);
            for (const f of required) {
                const v = e[f];
                if (!Number.isFinite(v)) throw new RangeError(`forceField.${key}.${f} must be finite`);
                if ((f === 'sigma' || f === 'mass') && v <= 0) throw new RangeError(`forceField.${key}.${f} must be positive`);
                if (f === 'epsilon' && v < 0) throw new RangeError(`forceField.${key}.epsilon must be non-negative`);
            }
        }
        ff.pairs = resolvePairs(defaults.pairs, givenPairs, pairSpecies);
        return ff;
    }

    // auLayers layers of nRows gold atoms per side, left side first, back layer (0) outermost; layerX(layer, side) is the
    // layer's x and staggered(layer, side) shifts its rows by half a spacing.
    function addElectrodes(store, { auLayers, nRows, ySp, layerX, staggered, gold, charge }) {
        const electrodes = { left: [], right: [] };
        const surfL = [], surfR = [], backL = [], backR = [];
        for (const side of ['left', 'right']) {
            for (let layer = 0; layer < auLayers; layer++) {
                const xpos = layerX(layer, side), shift = staggered(layer, side) ? 0.5 : 0;
                for (let row = 0; row < nRows; row++) {
                    const i = store.add({
                        x: xpos, y: (row + shift) * ySp,
                        mass: gold.mass, species: 'Au', radius: gold.sigma / 2, charge, fixed: false,
                    });
                    electrodes[side].push(i);
                    if (layer === 0) (side === 'left' ? backL : backR).push(i);
                    if (layer === auLayers - 1) (side === 'left' ? surfL : surfR).push(i);
                }
            }
        }
        return { electrodes, surfL, surfR, backL, backR };
    }

    // Water ('W') and ion pairs ('Na', 'Cl') shuffled over a jittered grid between xMin and xMax, in placement order.
    function fluidSlots({ xMin, xMax, height, waterDensity, pairsPerWater, rng }) {
        const nW = Math.round((xMax - xMin) * height * waterDensity), nPair = Math.round(nW * pairsPerWater);
        const kinds = [];
        for (let i = 0; i < nPair; i++) kinds.push('Na', 'Cl');
        for (let i = 0; i < nW; i++) kinds.push('W');
        for (let i = kinds.length - 1; i > 0; i--) {
            const j = (rng.random() * (i + 1)) | 0;
            [kinds[i], kinds[j]] = [kinds[j], kinds[i]];
        }
        const cols = Math.ceil(Math.sqrt(kinds.length * (xMax - xMin) / height));
        const rows = Math.ceil(kinds.length / cols);
        return kinds.map((kind, n) => ({
            kind,
            x: xMin + ((n % cols) + 0.5 + (rng.random() - 0.5) * 0.3) * (xMax - xMin) / cols,
            y: (((n / cols) | 0) + 0.5 + (rng.random() - 0.5) * 0.3) * height / rows,
        }));
    }

    // 'anchored' fixes the back layers, 'frozen' all gold, 'recenter' none but holds each electrode's centre of mass
    // with a GroupRecenter constraint added to sim. anchored, when given, flags the fixed gold for the pair force;
    // constraints are recenter constraints already in sim that set() replaces.
    function electrodeModes({ sim, store, electrodes, back, anchored = null, constraints: initial = [] }) {
        let constraints = [...initial];
        const gold = [...electrodes.left, ...electrodes.right];
        return {
            get constraints() { return constraints; },
            set(mode) {
                oneOf('electrode mode', mode, ELECTRODE_MODES);
                for (const constraint of constraints) sim.removeConstraint(constraint);
                constraints = [];
                sim.setFixed(gold, false);
                if (anchored) for (const i of gold) anchored[i] = 0;
                if (mode === 'recenter') {
                    for (const indices of [electrodes.left, electrodes.right]) {
                        const constraint = new GroupRecenter({ indices });
                        constraints.push(constraint);
                        sim.addConstraint(constraint);
                    }
                    return;
                }
                for (const i of mode === 'frozen' ? gold : back) {
                    sim.setFixed(i, true);
                    if (anchored) anchored[i] = 1;
                }
            },
        };
    }

    // Surface charges in 'uniform' mode, the constant-potential solver cpm otherwise; onChange runs first on every call.
    function electrodeCharges({ sim, store, cpm, surfL, surfR, onChange = () => {} }) {
        return {
            setCharge(q) {
                onChange();
                if (cpm) throw new Error(`setCharge needs chargeMode 'uniform'; use ${cpm.mode === 'charge' ? 'setElectrodeCharge' : 'setPotential'}`);
                finite$2('charge', q);
                for (const i of surfL) store.charge[i] = q;
                for (const i of surfR) store.charge[i] = -q;
            },
            setPotential(dV) {
                onChange();
                if (!cpm || cpm.mode === 'charge') throw new Error(`setPotential needs a constant-potential chargeMode; use ${cpm ? 'setElectrodeCharge' : 'setCharge'}`);
                cpm.setPotential(dV);
                if (cpm.enabled !== false) cpm.update(store, sim);
            },
            setElectrodeCharge(Q) {
                onChange();
                if (!cpm || cpm.mode !== 'charge') throw new Error("setElectrodeCharge needs chargeMode 'charge'");
                cpm.setCharge(Q);
                if (cpm.enabled !== false) cpm.update(store, sim);
            },
            setCpmSites(mode) {
                onChange();
                if (!cpm) throw new Error("setCpmSites needs a chargeMode other than 'uniform'");
                cpm.setSites(mode);
                if (cpm.enabled !== false) cpm.update(store, sim);
            },
        };
    }

    const WATER_SLAB_OPTIONS = [
        'width', 'height', 'dt', 'temperature', 'thermostat', 'tau', 'gamma', 'ionGamma', 'maxSpeed', 'waterDensity', 'pairsPerWater',
        'forceField', 'coulomb', 'accuracy', 'pppmOrder', 'pppmMesh', 'coulombCutoff', 'coulombAlpha', 'ljCutoff', 'skin', 'shellEvery',
        'thermostatEvery', 'auLayers', 'latticeA', 'electrodeMode', 'charge', 'chargeMode', 'potential', 'electrodeCharge', 'thermoTau',
        'cpmEvery', 'cpmSites', 'cpmInvertEvery', 'ionBin', 'waterBin', 'window', 'selfRadius', 'eta', 'vacuum', 'cursorSigma', 'cursorEpsilon',
        'cursorCharge', 'cursorCutoff', 'cursorGrowSteps', 'start', 'healSteps', 'seed', 'region',
    ];
    const THERMOSTATS = ['csvr', 'langevin', 'csvr/regional', 'nose-hoover'];

    // The thermostat fixes of a built-in kind, at temperature T.
    const thermostatFixes = (kind, o, T = o.temperature) => {
        const t = { temperature: T, every: o.thermostatEvery };
        return {
            csvr: () => [{ style: 'temp/csvr', ...t, damp: o.tau, group: 'gold' }, { style: 'temp/csvr', ...t, damp: o.tau, group: 'fluid' }],
            // gamma 0 is no thermostat
            langevin: () => [[o.gamma, 'waters'], [o.ionGamma, 'ionsAndGold']].filter(([g]) => g > 0).map(([g, group]) => ({ style: 'langevin', ...t, damp: 1 / g, group })),
            'csvr/regional': () => [{ style: 'temp/csvr/regional', ...t, damp: o.tau, region: o.region }],
            'nose-hoover': () => [{ style: 'nvt', ...t, damp: o.tau }],
        }[kind]();
    };
    const LJ_INDEX = { Au: 0, Na: 1, Cl: 2, O: 3 };
    const FF_FIELDS = { Au: ['epsilon', 'sigma', 'mass'], Na: ['epsilon', 'sigma', 'mass', 'q'], Cl: ['epsilon', 'sigma', 'mass', 'q'], water: ['qO', 'epsilon', 'sigma'] };

    // The scene's force field: WATER_SLAB_FF with whole entries replaced by those given and pairs merged key by key, checked.
    function resolveForceField(given) {
        const ff = resolveSlabForceField(WATER_SLAB_FF, given, { fields: FF_FIELDS, pairSpecies: Object.keys(LJ_INDEX) });
        // The liquid is kept neutral by matching ion counts.
        if (ff.Cl.q !== -ff.Na.q) throw new RangeError('forceField Cl.q must be -Na.q');
        return ff;
    }

    const PROFILE_INSET = 1.5; // Å from each electrode surface

    function resolveOptions({
        width, height,
        dt = 2.0, temperature = 300, thermostat: thermostatKind = 'csvr', tau = 100, gamma = 0.005, ionGamma = 0.01, maxSpeed = 0.05,
        waterDensity = 0.08, pairsPerWater = 1 / 22,
        forceField: givenForceField,
        coulomb: coulombKind = 'dsf', accuracy = 1e-5, pppmOrder = 5, pppmMesh = null,
        coulombCutoff = 6, coulombAlpha = 0.2, ljCutoff = 6, skin = 2.5, shellEvery = 2, thermostatEvery = 6,
        auLayers = 3, latticeA = null,
        electrodeMode = 'anchored', charge = 0.5,
        chargeMode = 'potential', potential = 0, electrodeCharge = 0, thermoTau = 100, cpmEvery = 1, cpmSites = 'surface', cpmInvertEvery = 0,
        ionBin = 1.0, waterBin = 0.5, window = 900,
        selfRadius = null, eta = null, vacuum = 0,
        cursorSigma = 4.0, cursorEpsilon = 3.0, cursorCharge = 1, cursorCutoff = 8, cursorGrowSteps = 40,
        start = null, healSteps = null, seed, region = 20,
        ...rest
    } = {}) {
        for (const k of ['ionScale', 'waterScale', 'ionMassScale', 'auIon']) {
            if (k in rest) throw new RangeError(`${k} was removed: set charges, masses and cross terms in forceField`);
        }
        for (const k of Object.keys(rest)) throw new RangeError(`createWaterSlab: unknown option '${k}'; accepted: ${WATER_SLAB_OPTIONS.join(', ')}`);
        const ff = resolveForceField(givenForceField);
        const LJ_TYPES = [ff.Au, ff.Na, ff.Cl, { epsilon: ff.water.epsilon, sigma: ff.water.sigma }];
        const charges = { Na: ff.Na.q, Cl: ff.Cl.q, O: ff.water.qO };
        for (const [name, v] of Object.entries({ width, height, dt, coulombCutoff, ljCutoff, maxSpeed, cursorSigma, cursorCutoff })) positive$2(name, v);
        positiveInt('auLayers', auLayers);
        if (latticeA === null) latticeA = relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, gold: ff.Au }).spacing;
        positive$2('latticeA', latticeA);
        for (const [name, v] of Object.entries({ coulombAlpha, temperature, cursorEpsilon, gamma, ionGamma, waterDensity, pairsPerWater, skin })) nonNegative$1(name, v);
        for (const [name, v] of Object.entries({ shellEvery, thermostatEvery })) positiveInt(name, v);
        const custom = thermostatKind instanceof Thermostat || (Array.isArray(thermostatKind) && thermostatKind.length && thermostatKind.every(t => t instanceof Thermostat));
        if (!custom) oneOf('thermostat', thermostatKind, THERMOSTATS);
        positive$2('region', region);
        positive$2('tau', tau);
        checkElectrodeOptions({ auLayers, electrodeMode, charge, chargeMode, chargeModes: ['uniform', 'potential', 'charge', 'thermo'], potential, cpmEvery, cpmSites });
        oneOf('coulomb solver', coulombKind, ['dsf', 'ewald', 'pppm']);
        const longRange = coulombKind !== 'dsf';
        nonNegative$1('vacuum', vacuum);
        if (vacuum && !longRange) throw new RangeError("vacuum needs a long-range coulomb: with 'dsf' the box is walled in x");
        if (vacuum && vacuum < coulombCutoff) throw new RangeError('vacuum must be at least coulombCutoff');
        if (longRange && chargeMode === 'uniform') throw new RangeError("a long-range coulomb needs chargeMode 'potential', 'thermo' or, with vacuum, 'charge'");
        if (longRange && !vacuum && chargeMode === 'charge') throw new RangeError("chargeMode 'charge' with a long-range coulomb needs vacuum, a gap that makes the electrodes two conductors");
        finite$2('electrodeCharge', electrodeCharge);
        positive$2('thermoTau', thermoTau);
        finite$2('cursorCharge', cursorCharge);
        positiveInt0('cursorGrowSteps', cursorGrowSteps);
        if (healSteps !== null) nonNegative$1('healSteps', healSteps);
        const ljPairs = Object.entries(ff.pairs ?? {}).map(([key, p]) => {
            const [a, b] = key.split('-');
            return { types: [LJ_INDEX[a], LJ_INDEX[b]], epsilon: p.epsilon, sigma: p.sigma };
        });
        const pairSigma = (a, b) => ljPairs.find(p => (p.types[0] === a && p.types[1] === b) || (p.types[0] === b && p.types[1] === a))?.sigma
            ?? 0.5 * (LJ_TYPES[a].sigma + LJ_TYPES[b].sigma);
        if (start) validateStart(start, { width, height, latticeA, auLayers, vacuum, charges, forceField: ff });
        if (height < 3 * (Math.max(coulombCutoff, ljCutoff) + skin)) {
            throw new RangeError('height must be at least 3 times (largest cutoff + skin)');
        }
        // Under long range the two halves are one slab joined through the x boundary; recentering each would fold gold across it.
        if (longRange && electrodeMode === 'recenter') throw new RangeError("electrodeMode 'recenter' is not available with a long-range coulomb; use 'anchored' or 'frozen'");
        if (cursorCutoff > height / 2) throw new RangeError('cursorCutoff must not exceed height / 2');
        for (const t of LJ_TYPES) {
            if (0.5 * (t.sigma + cursorSigma) * 2 ** (1 / 6) >= cursorCutoff) throw new RangeError('cursorSigma puts the repulsive core beyond cursorCutoff');
        }
        return {
            width, height, dt, temperature, thermostatKind, tau, gamma, ionGamma, maxSpeed, waterDensity, pairsPerWater, coulombKind, accuracy,
            pppmOrder, pppmMesh, coulombCutoff, coulombAlpha, ljCutoff, skin, shellEvery, thermostatEvery, auLayers, latticeA, electrodeMode,
            charge, chargeMode, potential, electrodeCharge, thermoTau, cpmEvery, cpmSites, cpmInvertEvery, ionBin, waterBin, window, selfRadius, eta, vacuum,
            cursorSigma, cursorEpsilon, cursorCharge, cursorCutoff, cursorGrowSteps, start, healSteps, seed, region,
            ff, LJ_TYPES, charges, custom, longRange, pairSigma,
        };
    }

    // The water slab as a createSystem input (real units), and the layout the scene layer needs: gold (left electrode then
    // right, back layer first), ions, the cursor (species P), then each rigid water's O, H, H. Custom Thermostat instances
    // are not part of the input; createWaterSlab adds them.
    function waterSlabInput(options) {
        const o = resolveOptions(options);
        const { width, height, auLayers, ljCutoff, ff, longRange, chargeMode, electrodeMode, start } = o;
        const rng = createRng(o.seed);
        const nRows = Math.max(3, Math.round(height / o.latticeA));
        const ySp = height / nRows;
        // The two electrodes are halves of one slab of 2 * auLayers layers that continues through the
        // x boundary, in ABAB stacking, so the back layers face each other across the relaxed central gap.
        const { gaps } = relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, spacing: ySp, gold: ff.Au });
        // With vacuum they are two electrodes, each half the gap further in.
        const layerX = [(gaps[auLayers - 1] + o.vacuum) / 2], finiteField = longRange && !o.vacuum;
        for (let k = 0; k < auLayers - 1; k++) layerX.push(layerX[k] + gaps[auLayers + k]);
        const surfGap = gaps[2 * auLayers - 2];
        const surfXL = layerX[auLayers - 1], surfXR = width - surfXL;
        if (surfXR - surfXL - 5.2 <= 0) throw new RangeError('Electrode geometry leaves no positive fluid extent');

        const atoms = [];
        const { electrodes, surfL, surfR, backL, backR } = addElectrodes({ add: a => atoms.push({ species: 'Au', x: a.x, y: a.y }) - 1 }, {
            auLayers, nRows, ySp, gold: ff.Au, charge: 0,
            layerX: (layer, side) => side === 'left' ? layerX[layer] : width - layerX[layer],
            staggered: (layer, side) => (layer + (side === 'right' ? 1 : 0)) % 2 === 1,
        });
        const nAu = atoms.length;
        // The left gold half sits one box width on (image flag 1), so the field's sawtooth lies inside the gold; image
        // flags then keep every charge's x unwrapped and the field energy continuous.
        if (finiteField) for (const i of electrodes.left) atoms[i].ix = 1;
        if (chargeMode === 'uniform') {
            for (const i of surfL) atoms[i].q = o.charge;
            for (const i of surfR) atoms[i].q = -o.charge;
        }

        let waterPos, ionList;
        if (start) {
            ({ waterPos, ionList } = cropStart(start, { width, height, xMin: surfXL, xMax: surfXR, gold: atoms.slice(), pairSigma: o.pairSigma, ljIndex: LJ_INDEX }));
        } else {
            waterPos = [];
            ionList = [];
            for (const slot of fluidSlots({ xMin: surfXL + 2.6, xMax: surfXR - 2.6, height, waterDensity: o.waterDensity, pairsPerWater: o.pairsPerWater, rng })) {
                (slot.kind === 'W' ? waterPos : ionList).push(slot);
            }
        }
        for (const { kind, x, y } of ionList) atoms.push({ species: kind, x, y });
        const nIon = atoms.length - nAu;
        const cursor = atoms.length;
        atoms.push({ species: 'P', x: 0, y: 0 });
        const nPoint = atoms.length, nW = waterPos.length;
        const molecules = waterPos.map(p => ({ template: 'water', x: p.x, y: p.y, theta: p.theta ?? rng.random() * 2 * Math.PI }));

        const ions = Int32Array.from({ length: nIon }, (_, k) => nAu + k);
        const oIndex = Int32Array.from({ length: nW }, (_, b) => nPoint + 3 * b);
        const hIndex = Int32Array.from({ length: 2 * nW }, (_, k) => nPoint + 3 * (k >> 1) + 1 + (k & 1));
        const gold = [...electrodes.left, ...electrodes.right];
        const groups = {
            gold, fluid: [...ions, ...oIndex], waters: [...oIndex], ionsAndGold: [...gold, ...ions],
            left: electrodes.left, right: electrodes.right, back: [...backL, ...backR],
        };

        const fixes = [];
        if (electrodeMode !== 'recenter') fixes.push({ style: 'freeze', group: electrodeMode === 'frozen' ? 'gold' : 'back' });
        const constraints = electrodeMode === 'recenter' ? [{ style: 'recenter', group: 'left' }, { style: 'recenter', group: 'right' }] : [];
        if (!o.custom) fixes.push(...thermostatFixes(o.thermostatKind, o));
        if (finiteField) fixes.push({ style: 'efield', field: 0 });
        const meanX = list => list.reduce((s, i) => s + atoms[i].x, 0) / list.length;
        if (chargeMode !== 'uniform') fixes.push({
            style: 'electrode/conp', left: 'left', right: 'right', potential: o.potential, mode: chargeMode, charge: o.electrodeCharge,
            sites: o.cpmSites, every: o.cpmEvery, ...(o.eta !== null ? { eta: o.eta } : {}), ...(o.selfRadius !== null ? { selfRadius: o.selfRadius } : {}), invertEvery: o.cpmInvertEvery, temperature: o.temperature, thermoTau: o.thermoTau,
            planeLeft: surfXL - surfGap / 2 - meanX(electrodes.left), planeRight: surfXR + surfGap / 2 - meanX(electrodes.right),
        });

        const { rOH, angle, mO, mH } = TIP3P, qO = ff.water.qO;
        const hx = rOH * Math.cos(angle / 2), hy = rOH * Math.sin(angle / 2);
        const lj = e => ({ epsilon: e.epsilon, sigma: e.sigma });
        const pair = { cutoff: ljCutoff, coulCutoff: o.coulombCutoff, shellEvery: o.shellEvery, clamp: Math.sqrt(3) };
        const input = {
            units: 'real', box: { width, height }, boundary: longRange ? 'p p' : 'f p', timestep: o.dt,
            ...(o.seed !== undefined && { seed: Math.floor(rng.random() * 2 ** 31) }),
            forceField: {
                Au: { mass: ff.Au.mass, ...lj(ff.Au) }, Na: { mass: ff.Na.mass, q: ff.Na.q, ...lj(ff.Na) }, Cl: { mass: ff.Cl.mass, q: ff.Cl.q, ...lj(ff.Cl) },
                O: { mass: mO, q: qO, ...lj(ff.water) }, H: { mass: mH, q: -qO / 2 }, P: { mass: 1 },
                pairs: Object.fromEntries(Object.entries(ff.pairs ?? {}).map(([k, p]) => [k, lj(p)])),
            },
            atoms, groups, fixes, constraints,
            rigid: { templates: { water: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: hx, dy: hy }, { species: 'H', dx: hx, dy: -hy }] }, molecules },
            pair: longRange ? { style: 'lj/sf/coul/long', ...pair } : { style: 'lj/sf/coul/dsf', ...pair, alpha: o.coulombAlpha },
            ...(longRange && { kspace: { style: o.coulombKind, accuracy: o.accuracy, ...(o.vacuum && { slab: true }), ...(o.coulombKind === 'pppm' && { order: o.pppmOrder, ...(o.pppmMesh !== null && { mesh: o.pppmMesh }) }) } }),
            neighbor: { skin: o.skin },
            limit: { speed: o.maxSpeed, omega: 0.3 },
        };
        const layout = {
            options: o, nAu, nIon, nWater: nW, cursor, surfXL, surfXR, layerX, electrodes, surfL, surfR, back: groups.back, ions, o: oIndex, h: hIndex,
        };
        return { input, layout };
    }

    function createWaterSlab(options) {
        const { input, layout } = waterSlabInput(options);
        const {
            width, height, temperature, thermostatKind, gamma, auLayers, latticeA, longRange, electrodeMode, charge, ionBin, waterBin, window,
            cursorSigma, cursorEpsilon, cursorCharge, cursorCutoff, cursorGrowSteps, start, healSteps, thermostatEvery, ff, LJ_TYPES, charges, custom,
        } = layout.options;
        const { nAu, nIon, nWater: nW, cursor: cur, surfXL, surfXR, layerX, electrodes, surfL, surfR, o: oIndex, h: hIndex } = layout;
        const nPoint = nAu + nIon + 1;
        const sim = createSystem(input);
        const store = sim.store, rng = sim.rng, builtCharge = Float64Array.from(store.charge.subarray(0, store.count));
        const find = (...types) => sim.forces.find(f => types.some(T => f instanceof T)) ?? null;
        const pairs = find(PackedPairForce), cpm = find(ConstantPotential), kspace = find(EwaldForce, PPPMForce), field = find(FiniteFieldForce), slab = find(SlabCorrection);
        const coulomb = pairs.k;
        // Every gold atom stays in the Coulomb lists: setCharge charges the surface after the lists are built.
        for (let i = 0; i < nAu; i++) pairs.alwaysCharged[i] = 1;
        sim.refresh();
        const water = sim.sets.find(s => s instanceof RigidBodySet) ?? null;
        const M = water?.bodyMass ?? 0, Iz = water?.bodyInertia ?? 0;
        const view = k => (water ? water[k].subarray(0, nW) : new Float64Array(0));
        const body = {
            count: nW, mass: M, inertia: Iz, o: oIndex, h: hIndex,
            x: view('x'), y: view('y'), theta: view('theta'), vx: view('vx'), vy: view('vy'), omega: view('omega'),
        };

        const cursorKernel = longRange ? new EwaldKernel({ cutoff: cursorCutoff, alpha: coulomb.alpha }) : new DSFKernel({ cutoff: cursorCutoff });
        coulomb.probeKernel = cursorKernel;
        const profiles = {
            ions: new RollingProfile({
                width, bin: ionBin, window, groups: ['Na', 'Cl'],
                classify: (s, i) => s.species[i] === 'Na' || s.species[i] === 'Cl' ? s.species[i] : null,
            }),
            water: new RollingProfile({
                width, bin: waterBin, window, groups: ['W'],
                classify: (s, i) => s.species[i] === 'O' ? 'W' : null,
            }),
            charge: new RollingProfile({
                width, bin: waterBin, window, groups: ['q'],
                classify: (s, i) => (i === cur ? null : 'q'), weight: (s, i) => s.charge[i],
            }),
        };
        const chargeSamples = new Float64Array(window), fieldSamples = new Float64Array(window);
        // The charge profile binned directly: its classify and weight closures cost five times more per sample.
        const chargeHist = { q: new Float64Array(profiles.charge.bins) };
        const sampleCharge = () => {
            const h = chargeHist.q.fill(0), { x: xs, charge: q, count } = store;
            for (let i = 0; i < count; i++) {
                const xi = xs[i];
                if (i === cur || !(xi >= 0 && xi < width)) continue;
                h[Math.floor(xi / waterBin)] += q[i];
            }
            profiles.charge.push(chargeHist);
        };
        let chargeSampled = 0, potentialTable = null;

        const ionSlots = layout.ions;
        const ionsOf = sp => ionSlots.filter(i => store.species[i] === sp);
        const gold = Int32Array.from([...electrodes.left, ...electrodes.right]);
        const indices = { Au: gold, Na: ionsOf('Na'), Cl: ionsOf('Cl'), O: oIndex, H: hIndex };
        const stats = sim.stats;
        // The ledger's heat is the energy the thermostats put in, its work the energy the moving cursor put in, and its
        // epoch counts discrete external changes (settings, cursor on, off or growing, relax), across which the conserved
        // energy jumps.
        const bump = () => sim.ledger.bump();
        const { x, y, vx, vy, mass, fixed } = store;

        const modes = electrodeModes({ sim, store, electrodes, back: layout.back, anchored: pairs.anchored, constraints: sim.constraints.filter(c => c instanceof GroupRecenter) });
        const setElectrodeMode = mode => {
            bump();
            if (longRange && mode === 'recenter') throw new RangeError("electrodeMode 'recenter' is not available with a long-range coulomb; use 'anchored' or 'frozen'");
            modes.set(mode);
            pairs.invalidate();
        };

        // The cursor is a kinematic site; under long range it is also a charge the k-space solver and the field see
        // (its probe), whose push from them is taken off the cursor's own force.
        const site = new KinematicSite({
            index: cur, cutoff: cursorCutoff, sigma: cursorSigma, epsilon: cursorEpsilon, types: LJ_TYPES, ljType: pairs.ljType, kernel: cursorKernel,
            charge: cursorCharge, growSteps: cursorGrowSteps, minR2: 3,
            onActivate: s => { coulomb.probe = s.probe; if (field) field.probe = s.probe; cpm?.invalidate(); },
            onDeactivate: () => { coulomb.probe = null; if (field) field.probe = null; cpm?.invalidate(); },
        });
        if (kspace) site.extraForce = site.probe;

        // After the input's forces (electrodes, pairs, k-space, field), then setBias's function
        sim.addForce(site);
        let bias = null;
        sim.hooks.postForce.push(() => { if (bias) bias(store, sim); });

        if (custom) for (const t of [thermostatKind].flat()) sim.addThermostat(t);

        const { setCharge, setPotential, setElectrodeCharge, setCpmSites } = electrodeCharges({ sim, store, cpm, surfL, surfR, onChange: bump });
        let currentTemperature = temperature, kind = custom ? 'custom' : thermostatKind, chargeScale = 1, ionChargeScale = 1;
        // tau, gamma and ionGamma given here are kept for later kinds.
        const times = { tau: layout.options.tau, gamma: layout.options.gamma, ionGamma: layout.options.ionGamma };
        const setThermostat = (next, given = {}) => {
            oneOf('thermostat', next, THERMOSTATS);
            rejectUnknown('setThermostat', given, Object.keys(times));
            if (given.tau !== undefined) positive$2('tau', given.tau);
            for (const name of ['gamma', 'ionGamma']) if (given[name] !== undefined) nonNegative$1(name, given[name]);
            Object.assign(times, given);
            for (const t of [...sim.thermostats]) sim.removeThermostat(t);
            for (const { style, ...params } of thermostatFixes(next, { ...layout.options, ...times }, currentTemperature)) {
                sim.addThermostat(fixStyle(style).make(params, { sim, rng, style }));
            }
            kind = next;
            bump();
        };
        // 'uniform' stops the constant-potential solve and uncharges the gold; the scene's own constant-potential mode solves
        // again at the next force pass.
        const setChargeMode = mode => {
            if (mode === 'uniform') {
                if (cpm) cpm.enabled = false;
                store.charge.fill(0, 0, nAu);
            } else {
                if (!cpm) throw new RangeError(`setChargeMode('${mode}') needs a scene built with constant potential, not chargeMode 'uniform'`);
                if (mode !== cpm.mode) throw new RangeError(`setChargeMode: the scene's constant potential runs in mode '${cpm.mode}', not '${mode}'`);
                cpm.enabled = true;
                cpm.invalidate();
            }
            bump();
        };
        // Water charges (and with ions, the ion charges) at k times their values at build; gold and the cursor are unchanged.
        const setChargeScale = (k, { ions = false } = {}) => {
            if (!Number.isFinite(k) || k < 0) throw new RangeError('charge scale must be finite and non-negative');
            const q = store.charge;
            for (const i of oIndex) q[i] = k * builtCharge[i];
            for (const i of hIndex) q[i] = k * builtCharge[i];
            const s = ions ? k : 1;
            for (let i = nAu; i < nAu + nIon; i++) q[i] = s * builtCharge[i];
            chargeScale = k;
            ionChargeScale = s;
            pairs.invalidate();
            cpm?.invalidate();
            bump();
        };
        const setTemperature = T => {
            if (!Number.isFinite(T) || T < 0) throw new RangeError('temperature must be finite and non-negative');
            currentTemperature = T;
            for (const t of sim.thermostats) t.temperature = T;
            if (cpm) cpm.temperature = T;
        };
        const setCursorCharge = q => {
            if (!Number.isFinite(q)) throw new RangeError('cursor charge must be finite');
            site.setCharge(q);
            if (cpm) cpm.invalidate();
        };
        const setProbe = (p, steps = 1) => {
            if (p !== null && p !== undefined) {
                for (const k of ['x', 'y']) if (!Number.isFinite(p[k])) throw new RangeError(`probe ${k} must be finite`);
                positiveInt('steps', steps);
            }
            site.setTarget(p, steps);
        };

        // Pair energy, the electrode self and potentiostat terms, and the cursor's interaction with every site.
        const potentialEnergy = () => {
            const e = pairs.potentialEnergy(store, sim);
            let u = e.coulomb + e.lj + (cpm ? cpm.potentialEnergy(store, sim) : 0) + site.potentialEnergy(store, sim);
            if (kspace) {
                const k = kspace.potentialEnergy(store, sim);
                u += k.reciprocal + k.self + k.background + (field ? field.potentialEnergy(store, sim) : 0) + (slab ? slab.potentialEnergy(store, sim) : 0);
            }
            return u;
        };

        // Free atoms in index order, then each water's vx, vy and omega; no centre-of-mass correction
        const initVelocities = () => {
            sim.refresh();
            const kBT = KB * currentTemperature * FORCE_CONV;
            for (const set of sim.sets) set.initVelocities(kBT, rng);
        };

        setElectrodeMode(electrodeMode);
        if (!cpm) setCharge(charge);
        initVelocities();
        water?.afterDrift(sim);
        if (cpm) cpm.update(store, sim);
        sim.computeForces();
        water?.afterKick(sim);

        // Relaxes with a strong Langevin thermostat on everything, a short step and tight speed caps, restoring the
        // thermostats, step, caps and clock afterwards.
        const relax = (steps = 3000) => { sim.relax({ steps, temperature: currentTemperature, every: thermostatEvery }); };

        const step = () => sim.step();

        if (start) {
            const cropped = width < start.width || height < start.height;
            const steps = healSteps ?? (cropped ? 500 : 0);
            if (steps > 0) {
                relax(steps);
                initVelocities();
                water?.afterKick(sim);
            }
        }

        function kinetic() {
            let gold = 0, ions = 0, trans = 0, rot = 0, nGold = 0;
            for (let i = 0; i < nPoint; i++) {
                if (fixed[i]) continue;
                const e = 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
                if (i < nAu) { gold += e; nGold++; } else ions += e;
            }
            const { vx: bvx, vy: bvy, omega: om } = body;
            for (let b = 0; b < nW; b++) {
                trans += 0.5 * M * (bvx[b] * bvx[b] + bvy[b] * bvy[b]);
                rot += 0.5 * Iz * om[b] * om[b];
            }
            const c = 1 / FORCE_CONV;
            return { gold: gold * c, ions: ions * c, trans: trans * c, rot: rot * c, nGold, total: (gold + ions + trans + rot) * c };
        }

        const exportState = () => exportStart({
            width, height, latticeA, auLayers, vacuum: layout.options.vacuum, charges, forceField: ff, electrodeMode, water: body, store, ionFrom: nAu, ionCount: nIon,
        });

        return {
            sim, store, coulomb, pairs, cpm, profiles, stats, forceField: ff,
            get thermostat() { return sim.thermostats[0] ?? null; },
            state: {
                get thermostat() { return kind; },
                get chargeMode() { return cpm && cpm.enabled !== false ? cpm.mode : 'uniform'; },
                get chargeScale() { return chargeScale; },
                get ionChargeScale() { return ionChargeScale; },
                get tau() { return times.tau; },
                get gamma() { return times.gamma; },
                get ionGamma() { return times.ionGamma; },
                get maxOmega() { return water?.maxOmega ?? 0.3; },
                set maxOmega(v) { if (water) water.maxOmega = v; },
            },
            water: body, electrodes, cursor: {
                index: cur, sigma: cursorSigma,
                get active() { return site.active; },
                get charge() { return site.charge; },
                get x() { return x[cur]; },
                get y() { return y[cur]; },
            }, surfXL, surfXR, nAu, nIon, nWater: nW, indices,
            step, exportState, setCharge, setPotential, setElectrodeCharge, setCpmSites, setElectrodeMode, setProbe, setCursorCharge, setTemperature,
            setThermostat, setChargeMode, setChargeScale, relax,
            setBias(fn) {
                if (fn !== null && typeof fn !== 'function') throw new TypeError('setBias takes a function or null');
                bias = fn;
                bump();
            },
            sample() {
                profiles.ions.sample(store, ionSlots);
                profiles.water.sample(store, oIndex);
                sampleCharge();
                if (cpm && cpm.enabled !== false) {
                    if (field) fieldSamples[chargeSampled % window] = field.field;
                    chargeSamples[chargeSampled++ % window] = cpm.charge;
                }
            },
            // Mean profiles divided by their mean over the middle of the cell, for the x range between the electrode
            // surfaces less an inset. Each series holds one value per bin from ceil(from / bin), water and ions on their own bins.
            relativeProfiles() {
                const bulkOf = (arr, bin) => {
                    const lo = Math.floor(width * 0.35 / bin), hi = Math.floor(width * 0.65 / bin);
                    let a = 0;
                    for (let b = lo; b < hi; b++) a += arr[b];
                    return a / (hi - lo) || 1;
                };
                const from = surfXL + PROFILE_INSET, to = surfXR - PROFILE_INSET;
                const rel = (prof, group) => {
                    const raw = prof.mean(group), bin = prof.bin, bulk = bulkOf(raw, bin), x = [], value = [];
                    for (let b = Math.ceil(from / bin), hi = Math.floor(to / bin) - 1; b <= hi; b++) { x.push((b + 0.5) * bin); value.push(raw[b] / bulk); }
                    return { x, value };
                };
                return { from, to, water: rel(profiles.water, 'W'), Na: rel(profiles.ions, 'Na'), Cl: rel(profiles.ions, 'Cl') };
            },
            // Mean electrostatic potential across x over the sampling window, averaged over y, in kcal/(mol e) per
            // charge-profile bin; it is the model's own DSF potential, so it is exact up to the binning.
            // Under a long-range solver: the real-space part convolved periodically, plus the y-averaged reciprocal part
            // (its k_y = 0 terms), minus the mean field times x, offset so the gold halves read about +dV/2 and -dV/2; with vacuum, less the images along x.
            potentialProfile() {
                potentialTable ??= yAveragedKernel(coulomb, { bin: waterBin, height });
                const q = profiles.charge.mean('q');
                const phi = potentialProfile(q, potentialTable, { periodic: longRange });
                if (!longRange) return phi;
                const n = Math.min(chargeSampled, window);
                let E = 0;
                for (let k = 0; k < n; k++) E += fieldSamples[k];
                E = n ? E / n : field?.field ?? 0;
                // Gauge: bins wholly inside the gold between its back two layers (clear of the charged surface plane),
                // centred on zero between the halves.
                const [lo, hi] = auLayers > 1 ? [layerX[0], layerX[1]] : [0, surfXL];
                return longRangeProfile(phi, q, { kernel: coulomb, field: E, width, height, bin: waterBin, lo, hi, slab: slab && (dx => slab.pair(dx, sim)) });
            },
            // Differential capacitance var(Q)/kT of the left electrode over the sampling window, in e^2/(kcal/mol),
            // the units of cpm.vacuumCapacitance; null where the charge does not fluctuate at fixed potential.
            capacitance() {
                if (!cpm || cpm.enabled === false || !['potential', 'thermo'].includes(cpm.mode) || chargeSampled < 2) return null;
                const n = Math.min(chargeSampled, window);
                let mean = 0, sq = 0;
                for (let k = 0; k < n; k++) mean += chargeSamples[k];
                mean /= n;
                for (let k = 0; k < n; k++) sq += (chargeSamples[k] - mean) ** 2;
                return sq / n / (KB * currentTemperature);
            },
            kinetic,
            temperatures() {
                const k = kinetic();
                const T = (e, n) => (n ? e / (n * KB) : 0);
                return { waterTrans: T(k.trans, nW), waterRot: T(k.rot, 0.5 * nW), ions: T(k.ions, nIon), gold: T(k.gold, k.nGold) };
            },
            potentialEnergy,
            // The conserved energy is kinetic + potential - heat - work + reservoir - topology, as Simulation.energy(); it is
            // defined for the 'uniform', 'potential' and 'charge' modes with charges solved every step, and excludes setBias
            // forces.
            energy() {
                const k = kinetic().total, u = potentialEnergy(), ledger = sim.ledger;
                const heat = ledger.heat([...sim.thermostats, ...sim.velocityLimits]), work = ledger.work, reservoir = ledger.reservoir(sim.thermostats);
                return { kinetic: k, potential: u, heat, work, conserved: k + u - heat - work + reservoir - ledger.topology, epoch: ledger.epoch };
            },
            get timeFs() { return sim.timeFs; },
        };
    }

    const ELECTRODE_OPTIONS = [
        'width', 'height', 'dt', 'temperature', 'gamma', 'waterDensity', 'pairsPerWater', 'coupling', 'lambda', 'ljCutoff', 'ljSkin',
        'forceField', 'auLayers', 'latticeA', 'electrodeMode', 'charge', 'chargeMode', 'potential', 'cpmEvery', 'cpmSites', 'ionBin', 'waterBin',
        'window', 'seed',
    ];

    function createElectrodeSlab(options = {}) {
        rejectUnknown('createElectrodeSlab', options, ELECTRODE_OPTIONS);
        const {
            width, height, forceField,
            dt = 0.75,
            temperature = 300, gamma = 0.01,
            waterDensity = 0.060,
            pairsPerWater = 1 / 22,
            coupling = 2.0, lambda = 6.0, ljCutoff = 10, ljSkin = 1.5,
            auLayers = 3, latticeA = 2.94,
            electrodeMode = 'anchored', charge = 0.5,
            chargeMode = 'uniform', potential = 0, cpmEvery = 1, cpmSites = 'surface',
            ionBin = 1.0, waterBin = 0.5, window = 900, seed,
        } = options;
        const sites = Object.keys(ELECTRODE_FF).filter(k => k !== 'pairs');
        const ff = resolveSlabForceField(ELECTRODE_FF, forceField, {
            fields: Object.fromEntries(sites.map(k => [k, ['epsilon', 'sigma', 'mass', 'q']])), pairSpecies: sites,
        });
        const rng = createRng(seed);
        for (const [name, value] of Object.entries({ width, height, latticeA, lambda, ljCutoff })) positive$2(name, value);
        nonNegative$1('ljSkin', ljSkin);
        nonNegative$1('coupling', coupling);
        checkElectrodeOptions({ auLayers, electrodeMode, charge, chargeMode, chargeModes: ['uniform', 'potential'], potential, cpmEvery, cpmSites });
        const nRows = Math.max(3, Math.round(height / latticeA));
        const ySp = height / nRows;
        const rowGap = ySp * Math.sqrt(3) / 2;
        const surfXL = 1.2 + (auLayers - 1) * rowGap, surfXR = width - surfXL;
        if (surfXR - surfXL - 5.2 <= 0) {
            throw new RangeError('Electrode geometry leaves no positive fluid extent');
        }

        const sim = new Simulation({ count: 0, width, height, boundary: new SlabBoundary(), dt, maxSpeed: 0.25, rng });
        const store = sim.store;
        const x0 = 1.2;
        const { electrodes, surfL, surfR, backL, backR } = addElectrodes(store, {
            auLayers, nRows, ySp, gold: ff.Au, charge: ff.Au.q,
            layerX: (layer, side) => side === 'left' ? x0 + layer * rowGap : width - x0 - layer * rowGap,
            staggered: layer => layer % 2 === 1,
        });

        for (const { kind, x, y } of fluidSlots({ xMin: surfXL + 2.6, xMax: surfXR - 2.6, height, waterDensity, pairsPerWater, rng })) {
            store.add({ x, y, mass: ff[kind].mass, species: kind, radius: ff[kind].sigma / 2, charge: ff[kind].q, fixed: false });
        }

        const { pairs: _pairs, ...speciesOnly } = ff;
        const lj = new LJForce({ species: speciesOnly, overrides: ff.pairs, cutoff: ljCutoff, skin: ljSkin });
        const coulomb = new ScreenedCoulomb2DForce({ coupling, lambda });
        coulomb.probeRepulsionSkip = new Set([...electrodes.left, ...electrodes.right]);
        const thermostat = new LangevinThermostat({ temperature, gamma, rng });
        const meanX = list => list.reduce((t, i) => t + store.x[i], 0) / list.length;
        const cpm = chargeMode === 'potential'
            ? new ConstantPotential({
                coulomb, left: electrodes.left, right: electrodes.right, potential, every: cpmEvery, sites: cpmSites,
                planeLeft: surfXL - rowGap / 2 - meanX(electrodes.left),
                planeRight: surfXR + rowGap / 2 - meanX(electrodes.right),
            })
            : null;
        sim.addForce(lj);
        if (cpm) sim.addForce(cpm);
        sim.addForce(coulomb).addThermostat(thermostat);

        const profiles = {
            ions: new RollingProfile({
                width, bin: ionBin, window, groups: ['Na', 'Cl'],
                classify: (s, i) => s.species[i] === 'Na' || s.species[i] === 'Cl' ? s.species[i] : null,
            }),
            water: new RollingProfile({
                width, bin: waterBin, window, groups: ['W'],
                classify: (s, i) => s.species[i] === 'W' ? 'W' : null,
            }),
        };

        const { set: setElectrodeMode } = electrodeModes({ sim, store, electrodes, back: [...backL, ...backR] });
        const { setCharge, setPotential, setCpmSites } = electrodeCharges({ sim, store, cpm, surfL, surfR });
        setElectrodeMode(electrodeMode);
        if (cpm) cpm.update(store, sim);
        else setCharge(charge);

        return {
            sim, store, forceField: ff, coulomb, cpm, thermostat, profiles, surfXL, surfXR, electrodes,
            setCharge,
            setPotential,
            setCpmSites,
            setElectrodeMode,
            setProbe(p) { coulomb.probe = p; },
            relax(steps = 500) { sim.relax({ steps, gamma: 0.2, maxSpeed: 0.05 }); },
            sample() {
                profiles.ions.sample(store);
                profiles.water.sample(store);
            },
            get timeFs() { return sim.timeFs; },
        };
    }

    // Uniform cell list for O(n) spatial neighbour queries.
    // build() assigns particle indices to grid cells; forEachPair() visits each
    // unique pair exactly once using the half-space neighbour stencil.
    const STENCIL_X = [1, -1, 0, 1], STENCIL_Y = [0, 1, 1, 1];

    class CellGrid {
        constructor() {
            this._cells = null;
            this._nx    = 0;
            this._ny    = 0;
            this._occupied = [];
            this._sparse = true;
        }

        // store: ParticleStore. A boundary periodic in x or y folds that coordinate into the box, so an atom outside it
        // (a rigid-body member, which does not wrap on its own) lands in its image's cell.
        build(store, cutoff, width, height, boundary = null) {
            const nx = Math.max(1, Math.floor(width  / cutoff));
            const ny = Math.max(1, Math.floor(height / cutoff));
            this._nx    = nx;
            this._ny    = ny;

            const total = nx * ny;
            if (!this._cells || this._cells.length !== total) {
                this._cells = new Array(total);
                this._occupied = [];
            } else {
                for (const c of this._occupied) this._cells[c].length = 0;
                this._occupied.length = 0;
            }

            const { x, y, count } = store, foldX = !!boundary?.periodicX, foldY = !!boundary?.periodicY;
            const cells = this._cells, occupied = this._occupied;
            for (let k = 0; k < count; k++) {
                const c = cellIndex(y[k], height, ny, foldY) * nx + cellIndex(x[k], width, nx, foldX), cell = cells[c] ??= [];
                if (!cell.length) occupied.push(c);
                cell.push(k);
            }
            // Pairs are visited in ascending cell order: a sparse grid sorts its occupied cells, a dense one scans them all.
            this._sparse = occupied.length * 8 < total;
            if (this._sparse) occupied.sort((a, b) => a - b);
        }

        // Calls cb(i, j) for each unique unordered pair of particle indices whose
        // cells are within one cell of each other.  Requires nx >= 3 && ny >= 3
        // when periodic to guarantee no pair is visited twice.
        forEachPair(count, cb, periodic = false) {
            const { _nx: nx, _ny: ny, _cells: cells } = this;

            // Tiny periodic box: half-space stencil would double-count pairs - fall back.
            if (periodic && (nx < 3 || ny < 3)) {
                for (let a = 0; a < count; a++)
                    for (let b = a + 1; b < count; b++) cb(a, b);
                return;
            }

            // Half-space stencil: each unordered cell pair visited exactly once.
            const sparse = this._sparse, occupied = this._occupied, m = sparse ? occupied.length : nx * ny;
            for (let k = 0; k < m; k++) {
                const c = sparse ? occupied[k] : k, cellA = cells[c];
                if (!cellA?.length) continue;
                const cy = (c / nx) | 0, cx = c - cy * nx;

                // (0,0) - same cell, upper triangle only
                for (let a = 0; a < cellA.length; a++)
                    for (let b = a + 1; b < cellA.length; b++)
                        cb(cellA[a], cellA[b]);

                // Cross-cell neighbours (+1,0), (-1,+1), (0,+1), (+1,+1)
                for (let d = 0; d < 4; d++) {
                    let ncx = cx + STENCIL_X[d];
                    let ncy = cy + STENCIL_Y[d];

                    if (periodic) {
                        ncx = ((ncx % nx) + nx) % nx;
                        ncy = ((ncy % ny) + ny) % ny;
                    } else if (ncx < 0 || ncx >= nx || ncy < 0 || ncy >= ny) {
                        continue;
                    }

                    const cellB = cells[ncy * nx + ncx];
                    if (!cellB?.length) continue;

                    for (let a = 0; a < cellA.length; a++)
                        for (let b = 0; b < cellB.length; b++)
                            cb(cellA[a], cellB[b]);
                }
            }
        }
    }

    // Pairwise soft repulsion between all particles
    class RepulsionForce extends Force {
        constructor({ dist = 45, strength = 0.06, minDistFrac = 0.05 } = {}) {
            super();
            this.dist        = dist;
            this.strength    = strength;
            this.minDistFrac = minDistFrac;
            this._grid       = new CellGrid();
        }

        apply(store, sim) {
            const { x, y, fx, fy, count } = store;
            const dist     = this.dist;
            const dist2    = dist * dist;
            const strength = this.strength;
            const minD2    = (dist * this.minDistFrac) ** 2;
            const bc       = sim?.boundary;
            const periodic = bc?.isPeriodic ?? false;

            this._grid.build(store, dist, sim.width, sim.height, bc);

            this._grid.forEachPair(count, (i, j) => {
                let dx = x[i] - x[j];
                let dy = y[i] - y[j];
                if (periodic) {
                    const mi = bc.minImage(dx, dy, sim);
                    dx = mi[0]; dy = mi[1];
                }
                const d2 = dx * dx + dy * dy;
                if (d2 === 0 || d2 >= dist2) return;

                const d2eff = d2 < minD2 ? minD2 : d2;
                const d     = Math.sqrt(d2eff);
                const f     = (1 - d / dist) * strength / d;
                fx[i] += f * dx;  fy[i] += f * dy;
                fx[j] -= f * dx;  fy[j] -= f * dy;
            }, periodic);
        }
    }

    // Harmonic spring between explicitly bonded particle index pairs.
    // bonds: [[i, j, restLength?], ...]  - an omitted restLength is the current distance when calibrate() runs, and until then
    // the bond exerts no force
    // Includes optional velocity damping along the bond axis to prevent oscillation.
    class SpringForce extends Force {
        constructor({ bonds = [], stiffness = 0.1, damping = 0.02 } = {}) {
            super();
            this.stiffness = stiffness;
            this.damping   = damping;
            // Normalise bond entries to [i, j, rest]
            this.bonds = bonds.map(b => [b[0], b[1], b[2] ?? null]);
        }

        // Convenience: set rest length from current particle positions.
        // Call after particles are placed if rest lengths were omitted; with sim, distances take the boundary's minimum image.
        calibrate(store, sim = null) {
            for (const b of this.bonds) {
                if (b[2] !== null) continue;
                if (b[0] >= store.count || b[1] >= store.count) continue;
                let dx = store.x[b[0]] - store.x[b[1]], dy = store.y[b[0]] - store.y[b[1]];
                if (sim) [dx, dy] = sim.boundary.minImage(dx, dy, sim);
                b[2] = Math.sqrt(dx * dx + dy * dy);
            }
        }

        apply(store, sim) {
            const { x, y, vx, vy, fx, fy, count } = store;
            const { stiffness, damping } = this, periodic = sim?.boundary?.isPeriodic ?? false;

            for (const [i, j, rest] of this.bonds) {
                if (i >= count || j >= count) continue;

                let dx = x[i] - x[j], dy = y[i] - y[j];
                if (periodic) { const mi = sim.boundary.minImage(dx, dy, sim); dx = mi[0]; dy = mi[1]; }
                const d2 = dx * dx + dy * dy;
                if (d2 === 0) continue;
                const d = Math.sqrt(d2);

                const r       = rest ?? d;
                const stretch = d - r;
                const fs      = stiffness * stretch / d;

                // Velocity damping along bond axis
                const dvx = vx[i] - vx[j];
                const dvy = vy[i] - vy[j];
                const fd  = damping * (dvx * dx + dvy * dy) / d2;

                const f = fs + fd;
                fx[i] -= f * dx;  fy[i] -= f * dy;
                fx[j] += f * dx;  fy[j] += f * dy;
            }
        }

        // The removed atom's springs go with it; the atom moved into its slot keeps its own.
        onRemove(index, last) {
            this.bonds = this.bonds.filter(b => b[0] !== index && b[1] !== index)
                .map(([i, j, rest]) => [i === last ? index : i, j === last ? index : j, rest]);
        }
    }

    // Point gravity well at a fixed (x, y).  All particles are pulled toward it with
    // force proportional to mass (so all species accelerate equally, like gravity).
    // falloff controls the radial power-law: 1 = inverse-r, 2 = inverse-square.
    class AttractorForce extends Force {
        constructor({ x = 0, y = 0, strength = 0.05, falloff = 1, minDist = 10 } = {}) {
            super();
            this.x        = x;
            this.y        = y;
            this.strength = strength;
            this.falloff  = falloff;
            this.minDist  = minDist;
        }

        apply(store) {
            const { x, y, fx, fy, mass, count } = store;
            const { x: ax, y: ay, strength, falloff, minDist } = this;
            const minD2 = minDist * minDist;

            for (let i = 0; i < count; i++) {
                const dx = ax - x[i];
                const dy = ay - y[i];
                const d2 = Math.max(minD2, dx * dx + dy * dy);
                const d  = Math.sqrt(d2);
                const f  = strength * mass[i] * Math.pow(d, -(falloff + 1));
                fx[i] += f * dx;
                fy[i] += f * dy;
            }
        }
    }

    // Tangential (curl) force around a fixed centre - produces swirling without attraction.
    // Positive strength = counterclockwise; negative = clockwise.
    class VortexForce extends Force {
        constructor({ x = 0, y = 0, strength = 0.05, falloff = 1, minDist = 10 } = {}) {
            super();
            this.x        = x;
            this.y        = y;
            this.strength = strength;
            this.falloff  = falloff;
            this.minDist  = minDist;
        }

        apply(store) {
            const { x, y, fx, fy, count } = store;
            const { x: vx, y: vy, strength, falloff, minDist } = this;
            const minD2 = minDist * minDist;

            for (let i = 0; i < count; i++) {
                const dx = x[i] - vx;
                const dy = y[i] - vy;
                const d2 = Math.max(minD2, dx * dx + dy * dy);
                const d  = Math.sqrt(d2);
                // Tangential unit vector perpendicular to radial: (-dy, dx) / d
                const f  = strength * Math.pow(d, -(falloff + 1));
                fx[i] += f * (-dy);
                fy[i] += f * ( dx);
            }
        }
    }

    // Soft repulsion from box edges - a gentler alternative to ReflectiveBoundary.
    // Particles feel no force beyond `margin` (Å) from a wall; force grows as a
    // power law reaching the acceleration `strength` (Å/fs²) at the wall itself.

    class BoundaryForce extends Force {
        constructor({ margin = 30, strength = 0.05, power = 2 } = {}) {
            super();
            this.margin   = margin;   // Å
            this.strength = strength; // Å/fs² at wall (acceleration)
            this.power    = power;
        }

        apply(store, sim) {
            const { x, y, fx, fy, mass, count } = store;
            const { margin, power } = this;
            const { width, height } = sim;
            const invMargin = 1 / margin;

            for (let i = 0; i < count; i++) {
                const str = this.strength * mass[i] / FORCE_CONV; // kcal/(mol·Å)
                if (x[i] < margin) {
                    fx[i] += str * Math.pow((margin - x[i]) * invMargin, power);
                } else if (x[i] > width - margin) {
                    fx[i] -= str * Math.pow((x[i] - (width - margin)) * invMargin, power);
                }
                if (y[i] < margin) {
                    fy[i] += str * Math.pow((margin - y[i]) * invMargin, power);
                } else if (y[i] > height - margin) {
                    fy[i] -= str * Math.pow((y[i] - (height - margin)) * invMargin, power);
                }
            }
        }
    }

    // Boid-style flocking: separation (avoid crowding), alignment (match heading),
    // cohesion (steer toward group centre).  Uses CellGrid for O(n) pair detection.
    //
    // Runs in the Langevin (O) slot so that weights act as direct per-step velocity
    // changes, not as forces attenuated by FORCE_CONV.  At typical thermal velocities
    // (~0.02 Å/fs at 300 K) the default weights give gentle, responsive boid behaviour.
    class FlockForce extends Force {
        constructor({
            perceptionRadius = 80,
            separationRadius = 25,
            separationWeight = 0.002,
            alignmentWeight  = 0.1,
            cohesionWeight   = 0.0002,
        } = {}) {
            super();
            this.perceptionRadius = perceptionRadius;
            this.separationRadius = separationRadius;
            this.separationWeight = separationWeight;
            this.alignmentWeight  = alignmentWeight;
            this.cohesionWeight   = cohesionWeight;
            this.isLangevin = true;
            this._grid = new CellGrid();
        }

        apply(store, sim) {
            const { x, y, vx, vy, count } = store;
            if (count < 2) return;

            const { perceptionRadius: pr, separationRadius: sr,
                    separationWeight: sw, alignmentWeight: aw, cohesionWeight: cw } = this;
            const pr2 = pr * pr;
            const sr2 = sr * sr;
            const bc       = sim?.boundary;
            const periodic = bc?.isPeriodic ?? false;

            this._grid.build(store, pr, sim.width, sim.height, bc);

            if (!this._buf || this._buf.length < count * 7) this._buf = new Float32Array(count * 7);
            const buf = this._buf;
            buf.fill(0, 0, count * 7);
            // Layout per particle i: [sepX, sepY, aliX, aliY, cohX, cohY, count]
            //                         i*7+0  +1    +2    +3    +4    +5    +6

            this._grid.forEachPair(count, (i, j) => {
                let dx = x[i] - x[j];
                let dy = y[i] - y[j];
                if (periodic) {
                    const mi = bc.minImage(dx, dy, sim);
                    dx = mi[0]; dy = mi[1];
                }
                const d2 = dx * dx + dy * dy;
                if (d2 === 0 || d2 >= pr2) return;

                const bi = i * 7, bj = j * 7;

                buf[bi + 4] -= dx;  buf[bi + 5] -= dy;
                buf[bj + 4] += dx;  buf[bj + 5] += dy;

                buf[bi + 2] += vx[j];  buf[bi + 3] += vy[j];
                buf[bj + 2] += vx[i];  buf[bj + 3] += vy[i];

                buf[bi + 6]++;  buf[bj + 6]++;

                if (d2 < sr2) {
                    const d = Math.sqrt(d2);
                    const s = (sr - d) / (d * sr);
                    buf[bi    ] += s * dx;  buf[bi + 1] += s * dy;
                    buf[bj    ] -= s * dx;  buf[bj + 1] -= s * dy;
                }
            }, periodic);

            for (let i = 0; i < count; i++) {
                const bi = i * 7;
                const nb = buf[bi + 6];

                vx[i] += sw * buf[bi    ];
                vy[i] += sw * buf[bi + 1];

                if (nb > 0) {
                    const invNb = 1 / nb;
                    vx[i] += cw * buf[bi + 4] * invNb;
                    vy[i] += cw * buf[bi + 5] * invNb;
                    vx[i] += aw * (buf[bi + 2] * invNb - vx[i]);
                    vy[i] += aw * (buf[bi + 3] * invNb - vy[i]);
                }
            }
        }
    }

    // Validates a look description and fills in the defaults; see docs/reference.md#renderers for the format.
    const SPRITE = ['fill', 'stroke', 'strokeWidth', 'radius', 'inset', 'opacity', 'glyph', 'glyphWidth', 'hatch', 'wobble', 'shadow', 'angle'];
    const SPRITE_DEFAULTS = {
        fill: '#ffffff', stroke: null, strokeWidth: 1, radius: 1, inset: 0, opacity: 1, glyph: null, glyphWidth: null,
        hatch: 0, wobble: null, shadow: 0, angle: 0,
    };
    const MARKS = {
        disc: { channels: SPRITE, defaults: SPRITE_DEFAULTS, select: true, points: true },
        square: { channels: SPRITE, defaults: SPRITE_DEFAULTS, select: true, points: true },
        triangle: { channels: SPRITE, defaults: SPRITE_DEFAULTS, select: true, points: true },
        glow: { channels: ['color', 'radius', 'opacity'], defaults: { color: '#ffffff', radius: 1, opacity: 1 }, select: true, points: true },
        links: { channels: ['within', 'color', 'width', 'opacity'], defaults: { within: null, color: '#ffffff', width: 1, opacity: 1 }, select: true },
        box: { channels: ['color', 'width'], defaults: { color: '#ffffff', width: 1 } },
    };

    // The encodings each channel takes; a channel not listed takes constants only.
    const ENCODABLE = {
        fill: ['species', 'property', 'charge'], stroke: ['species', 'property', 'charge'], color: ['species', 'property', 'charge'],
        radius: ['species', 'property', 'radius'], opacity: ['species', 'property', 'charge'], glyph: ['species', 'property', 'charge'],
        angle: ['velocity'],
    };

    const fail = (where, msg) => { throw new RangeError(`${where}: ${msg}`); };
    const reject = (where, given, allowed, what = 'key') => {
        for (const k of Object.keys(given)) if (!allowed.includes(k)) fail(where, `unknown ${what} '${k}'; accepted: ${allowed.join(', ')}`);
    };
    const isObject = v => v !== null && typeof v === 'object' && !Array.isArray(v);

    function checkConstant(where, name, v) {
        const num = (ok, need) => { if (typeof v !== 'number' || !Number.isFinite(v) || !ok(v)) fail(where, `${name} needs ${need}, got ${v}`); };
        switch (name) {
            case 'fill': case 'stroke':
                if (v !== null && typeof v !== 'string') fail(where, `${name} needs a CSS colour or null, got ${v}`); break;
            case 'color':
                if (typeof v !== 'string') fail(where, `color needs a CSS colour, got ${v}`); break;
            case 'radius': case 'within': num(x => x > 0, 'a number > 0'); break;
            case 'opacity': num(x => x >= 0 && x <= 1, 'a number in [0, 1]'); break;
            case 'angle': num(() => true, 'a finite number'); break;
            case 'glyphWidth': if (v !== null) num(x => x >= 0, 'a number >= 0 or null'); break;
            case 'glyph': if (v !== null && v !== '+' && v !== '-') fail(where, `glyph needs '+', '-' or null, got ${v}`); break;
            case 'wobble':
                if (v === null) break;
                if (!isObject(v)) fail(where, `wobble needs { amplitude, variants, seed } or null, got ${v}`);
                reject(`${where} wobble`, v, ['amplitude', 'variants', 'seed']);
                if (!(Number.isFinite(v.amplitude) && v.amplitude >= 0)) fail(where, `wobble amplitude needs a number >= 0, got ${v.amplitude}`);
                if (v.variants !== undefined && !(Number.isInteger(v.variants) && v.variants > 0)) fail(where, `wobble variants needs a positive integer, got ${v.variants}`);
                if (v.seed !== undefined && !(Number.isInteger(v.seed) && v.seed >= 0)) fail(where, `wobble seed needs an integer >= 0, got ${v.seed}`);
                break;
            default: num(x => x >= 0, 'a number >= 0');
        }
    }

    function checkEncoding(where, name, enc) {
        const allowed = ENCODABLE[name];
        if (!allowed) fail(where, `${name} takes a constant, not an encoding`);
        if (!allowed.includes(enc.by)) fail(where, `${name}: unknown by '${enc.by}'; accepted: ${allowed.join(', ')}`);
        const w = `${where} ${name}`;
        const values = (keys = null) => {
            if (!isObject(enc.values)) fail(w, 'values needs an object');
            if (keys) reject(w + ' values', enc.values, keys);
            for (const v of Object.values(enc.values)) checkConstant(w, name, v);
        };
        if (enc.by === 'species' || enc.by === 'property') {
            reject(w, enc, enc.by === 'species' ? ['by', 'values', 'default'] : ['by', 'name', 'values', 'default']);
            if (enc.by === 'property' && typeof enc.name !== 'string') fail(w, 'property encoding needs a name');
            values();
            if (enc.default !== undefined) checkConstant(w, name, enc.default);
            return { ...enc };
        }
        if (enc.by === 'charge') {
            if (name === 'glyph') { reject(w, enc, ['by']); return { by: 'charge' }; }
            if (name === 'opacity') {
                reject(w, enc, ['by', 'abs', 'normalize', 'cutoff']);
                const { abs = true, normalize = null, cutoff = 0 } = enc;
                if (typeof abs !== 'boolean') fail(w, 'abs needs a boolean');
                checkConstant(w, 'cutoff', cutoff);
                let norm = null;
                if (normalize !== null) {
                    if (!isObject(normalize)) fail(w, 'normalize needs { fraction, smoothMs, min } or null');
                    reject(w + ' normalize', normalize, ['fraction', 'smoothMs', 'min']);
                    norm = { fraction: 0.35, smoothMs: 325, min: 0.005, ...normalize };
                    for (const k of ['fraction', 'smoothMs', 'min']) checkConstant(w + ' normalize', k, norm[k]);
                }
                return { by: 'charge', abs, normalize: norm, cutoff };
            }
            reject(w, enc, ['by', 'values']);
            values(['positive', 'negative', 'zero']);
            return { by: 'charge', values: { ...enc.values } };
        }
        reject(w, enc, ['by']);
        return { by: enc.by };
    }

    function checkSelect(where, select) {
        if (!isObject(select)) fail(where, 'select needs an object');
        reject(where + ' select', select, ['species', 'kinematic', 'fixed', 'indices']);
        const out = {};
        if (select.species !== undefined) {
            const sp = typeof select.species === 'string' ? [select.species] : select.species;
            if (!Array.isArray(sp) || !sp.every(s => typeof s === 'string')) fail(where, 'select species needs a name or an array of names');
            out.species = sp;
        }
        for (const k of ['kinematic', 'fixed']) {
            if (select[k] === undefined) continue;
            if (typeof select[k] !== 'boolean') fail(where, `select ${k} needs a boolean`);
            out[k] = select[k];
        }
        if (select.indices !== undefined) {
            const idx = Array.from(select.indices ?? []);
            if (!idx.every(i => Number.isInteger(i) && i >= 0)) fail(where, 'select indices needs non-negative integers');
            out.indices = idx;
        }
        return out;
    }

    function normalizeMark(raw, k) {
        const where = `look marks[${k}]`;
        if (!isObject(raw)) fail(where, 'needs an object');
        const def = MARKS[raw.mark];
        if (!def) fail(where, `unknown mark '${raw.mark}'; accepted: ${Object.keys(MARKS).join(', ')}`);
        const at = `${where} (${raw.mark})`;
        reject(at, raw, ['id', 'mark', 'visible', ...(def.select ? ['select'] : []), ...(def.points ? ['points'] : []), ...def.channels]);
        if (raw.id !== undefined && typeof raw.id !== 'string') fail(at, 'id needs a string');
        if (raw.visible !== undefined && typeof raw.visible !== 'boolean') fail(at, 'visible needs a boolean');
        if (raw.select !== undefined && raw.points !== undefined) fail(at, 'give select or points, not both');
        const mark = { id: raw.id ?? null, mark: raw.mark, visible: raw.visible ?? true, select: null, points: null, channels: {} };
        if (raw.select !== undefined) mark.select = checkSelect(at, raw.select);
        if (raw.points !== undefined) {
            if (!Array.isArray(raw.points) || !raw.points.every(p => Array.isArray(p) && p.length === 2 && p.every(Number.isFinite))) fail(at, 'points needs an array of [x, y] in Å');
            mark.points = raw.points.map(([x, y]) => [x, y]);
        }
        for (const name of def.channels) {
            const v = raw[name] === undefined ? def.defaults[name] : raw[name];
            if (isObject(v) && 'by' in v) {
                if (mark.points) fail(at, `${name}: a points mark takes constants only`);
                mark.channels[name] = checkEncoding(at, name, v);
            } else {
                if (name === 'within' && v === null) fail(at, 'within (Å) is required');
                checkConstant(at, name, v);
                mark.channels[name] = name === 'wobble' && v ? { amplitude: v.amplitude, variants: v.variants ?? 4, seed: v.seed ?? k } : v;
            }
        }
        return mark;
    }

    function normalizeLook(look) {
        if (!isObject(look)) fail('look', 'needs an object');
        reject('look', look, ['background', 'referenceScale', 'marks']);
        const { background = null, referenceScale = 0, marks = [] } = look;
        if (background !== null && typeof background !== 'string') fail('look', `background needs a CSS colour or null, got ${background}`);
        if (!(Number.isFinite(referenceScale) && referenceScale >= 0)) fail('look', `referenceScale needs a number >= 0, got ${referenceScale}`);
        if (!Array.isArray(marks)) fail('look', 'marks needs an array');
        const out = marks.map(normalizeMark);
        const ids = out.map(m => m.id).filter(Boolean);
        const dup = ids.find((id, k) => ids.indexOf(id) !== k);
        if (dup) fail('look', `mark id '${dup}' is used twice`);
        return { background, referenceScale, marks: out };
    }

    // Sprites drawn once with the 2D canvas API, and the atlas they are packed into for both backends.
    const WOBBLE_POINTS = 24;
    const GLOW_RES = 0.5; // glows are rasterised at this fraction of the device resolution: a radial fade loses nothing
    const PAD = 2;

    const defaultMakeCanvas = (w, h = w) => {
        if (typeof OffscreenCanvas === 'function') return new OffscreenCanvas(w, h);
        const c = document.createElement('canvas');
        c.width = w;
        c.height = h;
        return c;
    };

    // A smooth closed jitter: three low harmonics with seeded phases, scaled so the largest excursion is `amp`.
    function wobbleRadii(amp, seed) {
        let s = seed * 2654435761 >>> 0;
        const rand = () => { s = (Math.imul(1664525, s) + 1013904223) >>> 0; return s / 0x100000000; };
        const waves = [2, 3, 5].map(k => [k, rand() * 2 * Math.PI, 0.5 + rand()]);
        const raw = Array.from({ length: WOBBLE_POINTS }, (_, j) => {
            const t = 2 * Math.PI * j / WOBBLE_POINTS;
            return waves.reduce((a, [k, phase, w]) => a + w * Math.sin(k * t + phase), 0);
        });
        const peak = Math.max(...raw.map(Math.abs)) || 1;
        return raw.map(v => amp * v / peak);
    }

    function glowSprite({ color, radius, opacity = 1 }, dpr, makeCanvas) {
        const size = Math.max(1, Math.ceil(2 * radius * dpr * GLOW_RES));
        const c = makeCanvas(size);
        const g = c.getContext('2d');
        const mid = size / 2;
        g.globalAlpha = opacity;
        g.fillStyle = color;
        g.fillRect(0, 0, size, size);
        g.globalAlpha = 1;
        const fade = g.createRadialGradient(mid, mid, 0, mid, mid, mid);
        fade.addColorStop(0, 'black');
        fade.addColorStop(1, 'transparent');
        g.globalCompositeOperation = 'destination-in';
        g.fillStyle = fade;
        g.fillRect(0, 0, size, size);
        return { canvas: c, half: radius, dw: 2 * radius * dpr, dh: 2 * radius * dpr };
    }

    // spec: { shape: 'disc' | 'square' | 'triangle' | 'glow', fill, stroke, strokeWidth, radius, inset, opacity, glyph,
    // glyphWidth, hatch, wobble, seed, shadow, color }, lengths in CSS px. Returns the canvas, its half-size in CSS px and
    // the device size to draw it at. Triangles point along +x. Opacity is the fill's; outlines and glyphs stay opaque.
    function spriteFor(spec, { dpr = 1, makeCanvas = defaultMakeCanvas } = {}) {
        if (spec.shape === 'glow') return glowSprite(spec, dpr, makeCanvas);
        const {
            shape, fill = null, stroke = null, strokeWidth = 0, radius, inset = 0, opacity = 1, glyph = null,
            glyphWidth = null, hatch = 0, wobble = 0, seed = 0, shadow = 0,
        } = spec;
        const r = Math.max(0, radius - inset), ink = stroke ?? '#000000';
        const size = Math.ceil((2 * (r + wobble + shadow) + 4) * dpr);
        const c = makeCanvas(size);
        const g = c.getContext('2d');
        g.scale(dpr, dpr);
        const mid = size / dpr / 2;
        const radii = shape === 'disc' && wobble > 0 ? wobbleRadii(wobble, seed) : null;
        // Squares have whole device pixel sides, so cells one spacing apart meet without a seam.
        const side = Math.ceil(2 * r * dpr) / dpr;
        const outline = (d = 0) => {
            g.beginPath();
            const cx = mid + d, cy = mid + d;
            if (shape === 'square') { g.rect(cx - side / 2, cy - side / 2, side, side); return; }
            if (shape === 'triangle') {
                g.moveTo(cx + r, cy); g.lineTo(cx - 0.7 * r, cy + 0.6 * r); g.lineTo(cx - 0.7 * r, cy - 0.6 * r); g.closePath();
                return;
            }
            if (!radii) { g.arc(cx, cy, r, 0, Math.PI * 2); return; }
            radii.forEach((dr, j) => {
                const t = 2 * Math.PI * j / WOBBLE_POINTS, x = cx + (r + dr) * Math.cos(t), y = cy + (r + dr) * Math.sin(t);
                j ? g.lineTo(x, y) : g.moveTo(x, y);
            });
            g.closePath();
        };
        // The shadow is cut out under the shape so a translucent fill does not show it through.
        if (shadow > 0) {
            outline(shadow); g.fillStyle = ink; g.fill();
            g.globalCompositeOperation = 'destination-out';
            outline(); g.fill();
            g.globalCompositeOperation = 'source-over';
        }
        outline();
        if (fill !== null) { g.globalAlpha = opacity; g.fillStyle = fill; g.fill(); g.globalAlpha = 1; }
        if (hatch > 0) {
            g.save(); g.clip();
            g.lineWidth = 1; g.strokeStyle = ink; g.beginPath();
            for (let k = -2 * r; k <= 2 * r; k += hatch * Math.SQRT2) { g.moveTo(mid + k - r, mid + r); g.lineTo(mid + k + r, mid - r); }
            g.stroke(); g.restore();
            outline();
        }
        if (stroke !== null && strokeWidth > 0) { g.lineWidth = strokeWidth; g.strokeStyle = stroke; g.lineJoin = 'round'; g.stroke(); }
        if (glyph) {
            const a = r * 0.45;
            g.lineWidth = glyphWidth ?? strokeWidth; g.strokeStyle = ink; g.lineCap = 'round';
            g.beginPath(); g.moveTo(mid - a, mid); g.lineTo(mid + a, mid);
            if (glyph === '+') { g.moveTo(mid, mid - a); g.lineTo(mid, mid + a); }
            g.stroke();
        }
        return { canvas: c, half: size / dpr / 2, dw: size, dh: size };
    }

    // Shelf packing, tallest first, with PAD px of empty space around every sprite so linear filtering never bleeds in a
    // neighbour. Returns the atlas canvas and one rect per sprite, in device px, in the order given.
    function packAtlas(sprites, makeCanvas = defaultMakeCanvas) {
        const order = sprites.map((s, i) => i).sort((a, b) => sprites[b].canvas.height - sprites[a].canvas.height);
        let area = 0, widest = 0;
        for (const s of sprites) { area += (s.canvas.width + PAD) * (s.canvas.height + PAD); widest = Math.max(widest, s.canvas.width); }
        const width = Math.max(widest + 2 * PAD, 2 ** Math.ceil(Math.log2(Math.max(64, Math.sqrt(area)))));
        const rects = new Array(sprites.length);
        let x = PAD, y = PAD, shelf = 0;
        for (const i of order) {
            const { width: w, height: h } = sprites[i].canvas;
            if (x + w + PAD > width) { x = PAD; y += shelf + PAD; shelf = 0; }
            rects[i] = { x, y, w, h };
            x += w + PAD;
            shelf = Math.max(shelf, h);
        }
        const height = Math.max(1, y + shelf + PAD);
        const canvas = makeCanvas(width, height);
        const g = canvas.getContext('2d');
        sprites.forEach((s, i) => g.drawImage(s.canvas, rects[i].x, rects[i].y));
        return { canvas, rects };
    }

    // The distinct sprites of a renderer, each drawn once and keyed by its spec; pack() lays them out in one atlas.
    class SpriteSet {
        constructor({ dpr = 1, makeCanvas = defaultMakeCanvas } = {}) {
            this.dpr = dpr;
            this.makeCanvas = makeCanvas;
            this.list = [];
            this.atlas = null;
            this.dirty = false;
            this._keys = new Map();
        }

        id(spec) {
            const key = JSON.stringify(spec);
            let id = this._keys.get(key);
            if (id === undefined) {
                id = this.list.length;
                this.list.push(spriteFor(spec, this));
                this._keys.set(key, id);
                this.dirty = true;
            }
            return id;
        }

        pack() {
            const { canvas, rects } = packAtlas(this.list, this.makeCanvas);
            this.list.forEach((s, i) => { s.rect = rects[i]; });
            this.atlas = canvas;
            this.dirty = false;
            return canvas;
        }
    }

    // Turns a normalized look and a source into instance buffers. compileMarks resolves selections and sprite tables when
    // the look, the scale or the topology changes; buildFrame runs every frame and only reads positions and the data of
    // per-frame encodings (charge sign and opacity, property values, radius, velocity) into the buffers.

    const SPRITE_FLOATS = 11; // dx, dy, dw, dh, sx, sy, sw, sh (device px), alpha, angle, sprite id
    const LINE_FLOATS = 5;    // x0, y0, x1, y1, alpha; device px

    const isEncoding = v => v !== null && typeof v === 'object' && 'by' in v;
    const SHAPE_CHANNELS = ['fill', 'stroke', 'radius', 'glyph', 'opacity', 'color'];
    const FALLBACK = { fill: '#ffffff', stroke: null, radius: 1, glyph: null, opacity: 1, color: null };

    function createFrame() {
        return { sprites: new Float32Array(1024), nSprites: 0, lines: new Float32Array(256), nLines: 0, batches: [], _pool: [] };
    }

    const widthsAt = (referenceScale, scale) => {
        const k = referenceScale > 0 ? scale / referenceScale : 1;
        return { k, floor: (v, f) => Math.max(Math.min(v, f), v * k) };
    };

    function selectAtoms(select, store) {
        const n = store.count;
        if (!select) return Int32Array.from({ length: n }, (_, i) => i);
        const species = select.species ? new Set(select.species) : null;
        const candidates = select.indices ? [...new Set(select.indices)].filter(i => i < n).sort((a, b) => a - b) : null;
        const out = [];
        const test = i => (!species || species.has(store.species[i]))
            && (select.kinematic === undefined || !!store.kinematic[i] === select.kinematic)
            && (select.fixed === undefined || !!store.fixed[i] === select.fixed);
        if (candidates) { for (const i of candidates) if (test(i)) out.push(i); }
        else for (let i = 0; i < n; i++) if (test(i)) out.push(i);
        return Int32Array.from(out);
    }

    // The one per-frame discrete key a sprite mark may have: the sign of the charge, or a property's value.
    function dynamicOf(mark, where) {
        let sign = false, property = null;
        for (const name of SHAPE_CHANNELS) {
            const c = mark.channels[name];
            if (!isEncoding(c)) continue;
            if (c.by === 'charge' && name !== 'opacity') sign = true;
            if (c.by === 'property') {
                if (property && property.name !== c.name) throw new RangeError(`${where}: encodes two properties, ${property.name} and ${c.name}; give one`);
                property ??= { name: c.name, keys: new Set() };
                for (const key of Object.keys(c.values)) property.keys.add(key);
            }
        }
        if (sign && property) throw new RangeError(`${where}: encodes by charge and by property; give one`);
        if (sign) return { kind: 'sign', n: 3 };
        if (!property) return { kind: 'none', n: 1 };
        const keys = [...property.keys];
        const map = new Map(keys.map((key, d) => [Number.isNaN(Number(key)) ? key : Number(key), d]));
        return { kind: 'property', name: property.name, keys, map, n: keys.length + 1 };
    }

    function compileSprites(mark, look, src, view, sprites, where) {
        const { store } = src, ch = mark.channels, { scale } = view;
        const indices = mark.points ? null : selectAtoms(mark.select, store);
        const n = mark.points ? mark.points.length : indices.length;
        const dyn = dynamicOf(mark, where);
        if (dyn.kind === 'property' && !store.properties?.[dyn.name]) throw new RangeError(`${where}: the store has no property '${dyn.name}'`);
        const { k, floor } = widthsAt(look.referenceScale, scale);
        let rmax = 0;
        if (isEncoding(ch.radius) && ch.radius.by === 'radius') {
            for (let j = 0; j < n; j++) rmax = Math.max(rmax, store.radius[indices[j]]);
            rmax ||= 1;
        }
        const wobble = mark.mark === 'disc' && ch.wobble && ch.wobble.amplitude * k > 0 ? ch.wobble : null;
        const variants = wobble ? wobble.variants : 1;
        const bySpecies = SHAPE_CHANNELS.some(name => isEncoding(ch[name]) && ch[name].by === 'species');

        const value = (name, species, d) => {
            const c = ch[name];
            if (!isEncoding(c)) return c;
            switch (c.by) {
                case 'species': return c.values[species] ?? c.default ?? FALLBACK[name];
                case 'property': {
                    const key = dyn.keys[d];
                    return (key !== undefined ? c.values[key] : undefined) ?? c.default ?? FALLBACK[name];
                }
                case 'charge':
                    if (name === 'opacity') return 1;
                    if (name === 'glyph') return ['-', null, '+'][d];
                    return [c.values.negative, c.values.zero, c.values.positive][d] ?? (name === 'color' ? null : FALLBACK[name]);
                case 'radius': return rmax;
            }
            return FALLBACK[name];
        };
        const specOf = (species, variant, d) => {
            const radius = value('radius', species, d) * scale;
            if (mark.mark === 'glow') {
                const color = value('color', species, d);
                return color === null ? null : { shape: 'glow', color, radius, opacity: value('opacity', species, d) };
            }
            return {
                shape: mark.mark, fill: value('fill', species, d), stroke: value('stroke', species, d),
                strokeWidth: floor(ch.strokeWidth, 1), radius, inset: ch.inset, opacity: value('opacity', species, d),
                glyph: value('glyph', species, d), glyphWidth: ch.glyphWidth === null ? null : floor(ch.glyphWidth, 1),
                hatch: floor(ch.hatch, 2), wobble: wobble ? wobble.amplitude * k : 0,
                seed: wobble ? wobble.seed * wobble.variants + variant : 0, shadow: ch.shadow * k,
            };
        };

        const table = new Int32Array(n * dyn.n), bySig = new Map();
        for (let j = 0; j < n; j++) {
            const i = indices ? indices[j] : j;
            const species = bySpecies ? store.species[i] : '';
            const variant = i % variants, sig = species + '#' + variant;
            let ids = bySig.get(sig);
            if (!ids) {
                ids = Int32Array.from({ length: dyn.n }, (_, d) => { const spec = specOf(species, variant, d); return spec ? sprites.id(spec) : -1; });
                bySig.set(sig, ids);
            }
            table.set(ids, j * dyn.n);
        }
        const alpha = isEncoding(ch.opacity) && ch.opacity.by === 'charge' ? ch.opacity : null;
        const angle = ch.angle === undefined ? 0 : ch.angle;
        return {
            kind: 'sprites', visible: mark.visible, indices, n, table, dyn, alpha, rmax,
            points: mark.points ? Float64Array.from(mark.points.flat()) : null,
            angleByVelocity: isEncoding(angle), angle: isEncoding(angle) ? 0 : angle, M: 0,
        };
    }

    function compileLinks(mark, look, src, view) {
        const { store } = src, ch = mark.channels;
        const { floor } = widthsAt(look.referenceScale, view.scale);
        let mask = null;
        if (mark.select) {
            mask = new Uint8Array(store.count);
            for (const i of selectAtoms(mark.select, store)) mask[i] = 1;
        }
        const c = {
            kind: 'lines', visible: mark.visible, color: ch.color, width: floor(ch.width, 1) * view.dpr,
            within: ch.within, opacity: ch.opacity, mask, grid: new CellGrid(), frame: null,
        };
        const within2 = ch.within * ch.within;
        // Set before each pass over the pairs; one closure per mark, so a frame allocates nothing.
        c.pair = (i, j) => {
            if (c.mask && !(c.mask[i] && c.mask[j])) return;
            const { s, W, H, px, py, sx, sy, ox, oy, out } = c.frame;
            const dxr = s.x[i] - s.x[j], dyr = s.y[i] - s.y[j];
            const dx = px ? dxr - W * Math.round(dxr / W) : dxr, dy = py ? dyr - H * Math.round(dyr / H) : dyr;
            const d2 = dx * dx + dy * dy;
            if (d2 >= within2) return;
            const a = c.opacity * (1 - Math.sqrt(d2) / c.within);
            pushLine(out, s.x[i] * sx + ox, s.y[i] * sy + oy, (s.x[i] - dx) * sx + ox, (s.y[i] - dy) * sy + oy, a);
            if (dx !== dxr || dy !== dyr) pushLine(out, (s.x[j] + dx) * sx + ox, (s.y[j] + dy) * sy + oy, s.x[j] * sx + ox, s.y[j] * sy + oy, a);
        };
        return c;
    }

    function compileBox(mark, look, view) {
        const { floor } = widthsAt(look.referenceScale, view.scale);
        return { kind: 'box', visible: mark.visible, color: mark.channels.color, width: floor(mark.channels.width, 1) * view.dpr };
    }

    function compileMark(mark, k, look, src, view, sprites) {
        const where = `look marks[${k}] (${mark.mark})`;
        if (mark.mark === 'links') return compileLinks(mark, look, src, view);
        if (mark.mark === 'box') return compileBox(mark, look, view);
        return compileSprites(mark, look, src, view, sprites, where);
    }

    // view: { scale (px/Å), dpr, origin: { x, y } in CSS px }; sprites: a SpriteSet the sprite tables index into.
    function compileMarks(look, src, view, sprites) {
        return { count: src.store.count, marks: look.marks.map((m, k) => compileMark(m, k, look, src, view, sprites)) };
    }

    function pushSprite(out, dx, dy, dw, dh, r, alpha, angle, id) {
        if ((out.nSprites + 1) * SPRITE_FLOATS > out.sprites.length) {
            const next = new Float32Array(out.sprites.length * 2);
            next.set(out.sprites);
            out.sprites = next;
        }
        const b = out.sprites, o = out.nSprites++ * SPRITE_FLOATS;
        b[o] = dx; b[o + 1] = dy; b[o + 2] = dw; b[o + 3] = dh;
        b[o + 4] = r.x; b[o + 5] = r.y; b[o + 6] = r.w; b[o + 7] = r.h;
        b[o + 8] = alpha; b[o + 9] = angle; b[o + 10] = id;
    }

    function pushLine(out, x0, y0, x1, y1, alpha) {
        if ((out.nLines + 1) * LINE_FLOATS > out.lines.length) {
            const next = new Float32Array(out.lines.length * 2);
            next.set(out.lines);
            out.lines = next;
        }
        const b = out.lines, o = out.nLines++ * LINE_FLOATS;
        b[o] = x0; b[o + 1] = y0; b[o + 2] = x1; b[o + 3] = y1; b[o + 4] = alpha;
    }

    function batch(out, kind, color = null, width = 0) {
        const last = out.batches[out.batches.length - 1];
        if (kind === 'sprites' && last?.kind === 'sprites') return last;
        const b = out._pool[out.batches.length] ??= {};
        b.kind = kind; b.start = kind === 'sprites' ? out.nSprites : out.nLines; b.count = 0; b.color = color; b.width = width;
        out.batches.push(b);
        return b;
    }

    function frameSprites(c, src, view, elapsedMs, out, sprites) {
        const { store: s, width: W, height: H, periodicX, periodicY } = src;
        const { scale, dpr, origin } = view, ox = origin.x, oy = origin.y;
        const { indices, table, dyn, alpha: enc, n } = c;
        const q = s.charge, prop = dyn.kind === 'property' ? s.properties[dyn.name] : null;
        let full = 1;
        if (enc) {
            let frameMax = 0;
            for (let j = 0; j < n; j++) frameMax = Math.max(frameMax, Math.abs(q[indices[j]]));
            if (enc.normalize) {
                c.M = c.M ? c.M + (1 - Math.exp(-elapsedMs / enc.normalize.smoothMs)) * (frameMax - c.M) : frameMax;
                full = Math.max(enc.normalize.min, enc.normalize.fraction * c.M);
            }
        }
        const b = batch(out, 'sprites'), before = out.nSprites;
        const emit = (x, y, spr, ks, a, ang, id) => {
            const half = spr.half * ks, dw = spr.dw * ks, dh = spr.dh * ks, r = spr.rect;
            pushSprite(out, Math.round((x * scale - half + ox) * dpr), Math.round((y * scale - half + oy) * dpr), dw, dh, r, a, ang, id);
        };
        for (let j = 0; j < n; j++) {
            const i = indices ? indices[j] : -1;
            const x = indices ? s.x[i] : c.points[2 * j], y = indices ? s.y[i] : c.points[2 * j + 1];
            let d = 0;
            if (dyn.kind === 'sign') d = q[i] > 0 ? 2 : q[i] < 0 ? 0 : 1;
            else if (prop) d = dyn.map.get(prop[i]) ?? dyn.n - 1;
            const id = table[j * dyn.n + d];
            if (id < 0) continue;
            let a = 1;
            if (enc) {
                a = Math.min(1, (enc.abs ? Math.abs(q[i]) : Math.max(0, q[i])) / full);
                if (a < enc.cutoff || a <= 0) continue;
            }
            const spr = sprites.list[id];
            const ks = c.rmax ? s.radius[i] / c.rmax : 1;
            const ang = c.angleByVelocity ? Math.atan2(s.vy[i], s.vx[i]) : c.angle;
            emit(x, y, spr, ks, a, ang, id);
            // Copies across a periodic edge for sprites that reach over it
            const rr = spr.half * ks / scale;
            const sx = periodicX ? (x < rr ? W : x > W - rr ? -W : 0) : 0;
            const sy = periodicY ? (y < rr ? H : y > H - rr ? -H : 0) : 0;
            if (sx) emit(x + sx, y, spr, ks, a, ang, id);
            if (sy) emit(x, y + sy, spr, ks, a, ang, id);
            if (sx && sy) emit(x + sx, y + sy, spr, ks, a, ang, id);
        }
        b.count += out.nSprites - before;
    }

    function buildFrame(compiled, src, view, elapsedMs, out, sprites) {
        out.nSprites = 0;
        out.nLines = 0;
        out.batches.length = 0;
        const { scale, dpr, origin } = view, sx = scale * dpr, ox = origin.x * dpr, oy = origin.y * dpr;
        for (const c of compiled.marks) {
            if (!c.visible) continue;
            if (c.kind === 'sprites') { frameSprites(c, src, view, elapsedMs, out, sprites); continue; }
            const b = batch(out, 'lines', c.color, c.width), before = out.nLines;
            if (c.kind === 'box') {
                const x0 = ox, y0 = oy, x1 = src.width * sx + ox, y1 = src.height * sx + oy;
                pushLine(out, x0, y0, x1, y0, 1); pushLine(out, x1, y0, x1, y1, 1);
                pushLine(out, x1, y1, x0, y1, 1); pushLine(out, x0, y1, x0, y0, 1);
            } else if (src.store.count > 1) {
                c.frame = { s: src.store, W: src.width, H: src.height, px: src.periodicX, py: src.periodicY, sx, sy: sx, ox, oy, out };
                c.grid.build(src.store, c.within, src.width, src.height, src);
                c.grid.forEachPair(src.store.count, c.pair, src.periodicX || src.periodicY);
                c.frame.out = null;
            }
            b.count = out.nLines - before;
        }
        return out;
    }

    const LINE_BUCKETS = 8; // line opacities are drawn in this many steps, one path each

    // The fallback backend: drawImage per sprite instance, from the sprite's own canvas (in Chrome's software 2D canvas a
    // blit from a rect of the atlas costs about a third more), lines batched by opacity.
    function createCanvas2d(canvas, { opaque }) {
        const ctx = canvas.getContext('2d', { alpha: !opaque });
        let images = [];

        function sprites(f, b) {
            const d = f.sprites;
            let alpha = 1;
            for (let k = b.start, end = b.start + b.count; k < end; k++) {
                const o = k * SPRITE_FLOATS, a = d[o + 8], ang = d[o + 9], img = images[d[o + 10]].canvas;
                if (a !== alpha) ctx.globalAlpha = alpha = a;
                if (ang) {
                    const c = Math.cos(ang), s = Math.sin(ang), w = d[o + 2], h = d[o + 3];
                    ctx.setTransform(c, s, -s, c, d[o] + w / 2, d[o + 1] + h / 2);
                    ctx.drawImage(img, -w / 2, -h / 2, w, h);
                    ctx.setTransform(1, 0, 0, 1, 0, 0);
                } else if (d[o + 2] === img.width && d[o + 3] === img.height) ctx.drawImage(img, d[o], d[o + 1]);
                else ctx.drawImage(img, d[o], d[o + 1], d[o + 2], d[o + 3]);
            }
            ctx.globalAlpha = 1;
        }

        function lines(f, b) {
            const d = f.lines;
            ctx.strokeStyle = b.color;
            ctx.lineWidth = b.width;
            ctx.lineCap = 'square';
            for (let bucket = 0; bucket < LINE_BUCKETS; bucket++) {
                let any = false;
                for (let k = b.start, end = b.start + b.count; k < end; k++) {
                    const o = k * LINE_FLOATS;
                    if (Math.min(LINE_BUCKETS - 1, Math.floor(d[o + 4] * LINE_BUCKETS)) !== bucket) continue;
                    if (!any) { ctx.beginPath(); any = true; }
                    ctx.moveTo(d[o], d[o + 1]);
                    ctx.lineTo(d[o + 2], d[o + 3]);
                }
                if (!any) continue;
                ctx.globalAlpha = (bucket + 1) / LINE_BUCKETS;
                ctx.stroke();
            }
            ctx.globalAlpha = 1;
        }

        return {
            name: 'canvas2d',
            lost: false,
            setAtlas(atlas, list) { images = list; },
            draw(f, background) {
                ctx.setTransform(1, 0, 0, 1, 0, 0);
                ctx.globalAlpha = 1;
                if (background !== null) { ctx.fillStyle = background; ctx.fillRect(0, 0, canvas.width, canvas.height); }
                else ctx.clearRect(0, 0, canvas.width, canvas.height);
                for (const b of f.batches) {
                    if (!b.count) continue;
                    if (b.kind === 'sprites') sprites(f, b); else lines(f, b);
                }
            },
            destroy() { images = []; },
        };
    }

    // Sprites are instanced quads textured from the atlas, lines instanced quads of the batch's width; both in device px,
    // with premultiplied alpha. The quad corners come from gl_VertexID, so there is no vertex buffer.
    const SPRITE_VS = `#version 300 es
layout(location = 0) in vec4 a_dst;
layout(location = 1) in vec4 a_src;
layout(location = 2) in vec2 a_misc;
uniform vec2 u_canvas;
uniform vec2 u_atlas;
out vec2 v_uv;
out float v_alpha;
void main() {
    vec2 c = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1));
    vec2 p = (c - 0.5) * a_dst.zw;
    float s = sin(a_misc.y), k = cos(a_misc.y);
    p = vec2(k * p.x - s * p.y, s * p.x + k * p.y) + a_dst.xy + 0.5 * a_dst.zw;
    gl_Position = vec4(p.x / u_canvas.x * 2.0 - 1.0, 1.0 - p.y / u_canvas.y * 2.0, 0.0, 1.0);
    v_uv = (a_src.xy + c * a_src.zw) / u_atlas;
    v_alpha = a_misc.x;
}`;
    const SPRITE_FS = `#version 300 es
precision highp float;
uniform sampler2D u_tex;
in vec2 v_uv;
in float v_alpha;
out vec4 o;
void main() { o = texture(u_tex, v_uv) * v_alpha; }`;
    const LINE_VS = `#version 300 es
layout(location = 0) in vec4 a_seg;
layout(location = 1) in float a_alpha;
uniform vec2 u_canvas;
uniform float u_width;
out float v_alpha;
void main() {
    vec2 c = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1) * 2.0 - 1.0);
    vec2 d = a_seg.zw - a_seg.xy;
    float len = length(d);
    vec2 t = len > 0.0 ? d / len : vec2(1.0, 0.0);
    vec2 p = mix(a_seg.xy, a_seg.zw, c.x) + (c.x - 0.5) * u_width * t + 0.5 * c.y * u_width * vec2(-t.y, t.x);
    gl_Position = vec4(p.x / u_canvas.x * 2.0 - 1.0, 1.0 - p.y / u_canvas.y * 2.0, 0.0, 1.0);
    v_alpha = a_alpha;
}`;
    const LINE_FS = `#version 300 es
precision highp float;
uniform vec4 u_color;
in float v_alpha;
out vec4 o;
void main() { o = u_color * v_alpha; }`;

    // CSS colour to premultiplied [r, g, b, a] in 0..1: hex and rgb() directly, anything else through a 1 px 2D canvas.
    function parseColor(css, makeCanvas) {
        let r, g, b, a = 1;
        const hex = /^#([0-9a-f]{3,8})$/i.exec(css);
        const rgb = /^rgba?\(\s*([\d.]+)[\s,]+([\d.]+)[\s,]+([\d.]+)(?:[\s,/]+([\d.]+%?))?\s*\)$/i.exec(css);
        if (hex && [3, 4, 6, 8].includes(hex[1].length)) {
            const h = hex[1], short = h.length < 6;
            const part = k => parseInt(short ? h[k] + h[k] : h.slice(2 * k, 2 * k + 2), 16) / 255;
            [r, g, b] = [part(0), part(1), part(2)];
            if (h.length === 4 || h.length === 8) a = part(3);
        } else if (rgb) {
            [r, g, b] = [rgb[1], rgb[2], rgb[3]].map(v => Number(v) / 255);
            if (rgb[4] !== undefined) a = rgb[4].endsWith('%') ? parseFloat(rgb[4]) / 100 : Number(rgb[4]);
        } else {
            const g2 = makeCanvas(1, 1).getContext('2d');
            g2.fillStyle = css;
            g2.fillRect(0, 0, 1, 1);
            const d = g2.getImageData(0, 0, 1, 1).data;
            [r, g, b, a] = [d[0] / 255, d[1] / 255, d[2] / 255, d[3] / 255];
        }
        return [r * a, g * a, b * a, a];
    }

    function createWebgl2(canvas, gl, { makeCanvas }) {
        let res = null, atlas = null, lost = false, cap = { sprites: 0, lines: 0 };
        const colors = new Map();
        const color = css => { let c = colors.get(css); if (!c) colors.set(css, c = parseColor(css, makeCanvas)); return c; };

        function program(vs, fs) {
            const p = gl.createProgram();
            for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
                const s = gl.createShader(type);
                gl.shaderSource(s, src);
                gl.compileShader(s);
                if (!gl.getShaderParameter(s, gl.COMPILE_STATUS) && !gl.isContextLost()) throw new Error('CanvasRenderer shader: ' + gl.getShaderInfoLog(s));
                gl.attachShader(p, s);
                gl.deleteShader(s);
            }
            gl.linkProgram(p);
            if (!gl.getProgramParameter(p, gl.LINK_STATUS) && !gl.isContextLost()) throw new Error('CanvasRenderer program: ' + gl.getProgramInfoLog(p));
            return p;
        }

        function init() {
            const sp = program(SPRITE_VS, SPRITE_FS), lp = program(LINE_VS, LINE_FS);
            res = {
                sp, lp, spriteBuf: gl.createBuffer(), lineBuf: gl.createBuffer(), spriteVao: gl.createVertexArray(), lineVao: gl.createVertexArray(),
                tex: gl.createTexture(), atlasW: 1, atlasH: 1,
                u: {
                    sCanvas: gl.getUniformLocation(sp, 'u_canvas'), sAtlas: gl.getUniformLocation(sp, 'u_atlas'), sTex: gl.getUniformLocation(sp, 'u_tex'),
                    lCanvas: gl.getUniformLocation(lp, 'u_canvas'), lWidth: gl.getUniformLocation(lp, 'u_width'), lColor: gl.getUniformLocation(lp, 'u_color'),
                },
            };
            cap = { sprites: 0, lines: 0 };
            gl.bindVertexArray(res.spriteVao);
            gl.bindBuffer(gl.ARRAY_BUFFER, res.spriteBuf);
            for (let k = 0; k < 3; k++) { gl.enableVertexAttribArray(k); gl.vertexAttribDivisor(k, 1); }
            gl.bindVertexArray(res.lineVao);
            gl.bindBuffer(gl.ARRAY_BUFFER, res.lineBuf);
            for (let k = 0; k < 2; k++) { gl.enableVertexAttribArray(k); gl.vertexAttribDivisor(k, 1); }
            gl.bindVertexArray(null);
            if (atlas) upload();
        }

        function upload() {
            gl.bindTexture(gl.TEXTURE_2D, res.tex);
            gl.pixelStorei(gl.UNPACK_PREMULTIPLY_ALPHA_WEBGL, true);
            gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, atlas);
            gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
            gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
            gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
            gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
            res.atlasW = atlas.width;
            res.atlasH = atlas.height;
        }

        // Grows the buffer by doubling and uploads the used part only.
        function fill(buf, which, data, used) {
            gl.bindBuffer(gl.ARRAY_BUFFER, buf);
            if (data.length > cap[which]) { gl.bufferData(gl.ARRAY_BUFFER, data.byteLength, gl.DYNAMIC_DRAW); cap[which] = data.length; }
            gl.bufferSubData(gl.ARRAY_BUFFER, 0, data, 0, used);
        }

        const onLost = e => { e.preventDefault(); lost = true; res = null; };
        const onRestored = () => { lost = false; colors.clear(); init(); };
        canvas.addEventListener?.('webglcontextlost', onLost);
        canvas.addEventListener?.('webglcontextrestored', onRestored);
        init();

        return {
            name: 'webgl2',
            get lost() { return lost || gl.isContextLost(); },
            setAtlas(c) { atlas = c; if (res && !this.lost) upload(); },
            draw(f, background) {
                if (!res || this.lost) return;
                const W = canvas.width, H = canvas.height;
                gl.viewport(0, 0, W, H);
                const bg = background === null ? [0, 0, 0, 0] : color(background);
                gl.clearColor(bg[0], bg[1], bg[2], bg[3]);
                gl.clear(gl.COLOR_BUFFER_BIT);
                gl.enable(gl.BLEND);
                gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
                if (f.nSprites) fill(res.spriteBuf, 'sprites', f.sprites, f.nSprites * SPRITE_FLOATS);
                if (f.nLines) fill(res.lineBuf, 'lines', f.lines, f.nLines * LINE_FLOATS);
                for (const b of f.batches) {
                    if (!b.count) continue;
                    if (b.kind === 'sprites') {
                        gl.useProgram(res.sp);
                        gl.bindVertexArray(res.spriteVao);
                        gl.bindBuffer(gl.ARRAY_BUFFER, res.spriteBuf);
                        const stride = SPRITE_FLOATS * 4, base = b.start * stride;
                        gl.vertexAttribPointer(0, 4, gl.FLOAT, false, stride, base);
                        gl.vertexAttribPointer(1, 4, gl.FLOAT, false, stride, base + 16);
                        gl.vertexAttribPointer(2, 2, gl.FLOAT, false, stride, base + 32);
                        gl.activeTexture(gl.TEXTURE0);
                        gl.bindTexture(gl.TEXTURE_2D, res.tex);
                        gl.uniform1i(res.u.sTex, 0);
                        gl.uniform2f(res.u.sCanvas, W, H);
                        gl.uniform2f(res.u.sAtlas, res.atlasW, res.atlasH);
                    } else {
                        gl.useProgram(res.lp);
                        gl.bindVertexArray(res.lineVao);
                        gl.bindBuffer(gl.ARRAY_BUFFER, res.lineBuf);
                        const stride = LINE_FLOATS * 4, base = b.start * stride;
                        gl.vertexAttribPointer(0, 4, gl.FLOAT, false, stride, base);
                        gl.vertexAttribPointer(1, 1, gl.FLOAT, false, stride, base + 16);
                        gl.uniform2f(res.u.lCanvas, W, H);
                        gl.uniform1f(res.u.lWidth, b.width);
                        gl.uniform4fv(res.u.lColor, color(b.color));
                    }
                    gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, b.count);
                }
                gl.bindVertexArray(null);
            },
            destroy() {
                canvas.removeEventListener?.('webglcontextlost', onLost);
                canvas.removeEventListener?.('webglcontextrestored', onRestored);
                if (!res || this.lost) return;
                for (const p of [res.sp, res.lp]) gl.deleteProgram(p);
                for (const b of [res.spriteBuf, res.lineBuf]) gl.deleteBuffer(b);
                for (const v of [res.spriteVao, res.lineVao]) gl.deleteVertexArray(v);
                gl.deleteTexture(res.tex);
                res = null;
            },
        };
    }

    const BACKENDS = ['auto', 'webgl2', 'canvas2d'];

    function checkView(where, { scale, dpr, origin }) {
        if (!(Number.isFinite(scale) && scale > 0)) throw new RangeError(`${where}: scale (px/Å) needs a number > 0, got ${scale}`);
        if (!(Number.isFinite(dpr) && dpr > 0)) throw new RangeError(`${where}: dpr needs a number > 0, got ${dpr}`);
        if (!(origin && Number.isFinite(origin.x) && Number.isFinite(origin.y))) throw new RangeError(`${where}: origin needs { x, y } in CSS px`);
    }

    const SOFTWARE_GL = /swiftshader|llvmpipe|softpipe|software|basic render/i;

    // WebGL2 drawn on the CPU is fill-bound and several times slower than the 2D canvas, so 'auto' asks a throwaway 1 px
    // context for its renderer first: a canvas that has handed out a WebGL context cannot give a 2D one. The answer is
    // kept per makeCanvas, so a page asks once.
    const probed = new WeakMap();
    function softwareGl(makeCanvas) {
        if (!probed.has(makeCanvas)) probed.set(makeCanvas, probeGl(makeCanvas));
        return probed.get(makeCanvas);
    }

    function probeGl(makeCanvas) {
        try {
            const gl = makeCanvas(1, 1).getContext('webgl2');
            if (!gl) return false;
            let name = String(gl.getParameter(gl.RENDERER) ?? '');
            // Chrome masks RENDERER and names the GPU only through the debug extension, which Firefox deprecates
            if (name === 'WebKit WebGL') {
                const info = gl.getExtension('WEBGL_debug_renderer_info');
                if (info) name = String(gl.getParameter(info.UNMASKED_RENDERER_WEBGL) ?? '');
            }
            return SOFTWARE_GL.test(name);
        } catch {
            return false;
        }
    }

    function openBackend(canvas, backend, opaque, makeCanvas) {
        if (backend === 'webgl2' || (backend === 'auto' && !softwareGl(makeCanvas))) {
            const gl = canvas.getContext('webgl2', { alpha: !opaque, antialias: false, premultipliedAlpha: true, depth: false, stencil: false });
            if (gl) return createWebgl2(canvas, gl, { makeCanvas });
            if (backend === 'webgl2') throw new Error('CanvasRenderer: WebGL2 is not available');
        }
        return createCanvas2d(canvas, { opaque });
    }

    // Draws a look description (see docs/reference.md#renderers) of a Simulation, or of any { store, width, height,
    // boundary }, on WebGL2 or the 2D canvas.
    class CanvasRenderer {
        constructor(canvas, options = {}) {
            rejectUnknown('CanvasRenderer', options, ['look', 'scale', 'dpr', 'origin', 'backend', 'makeCanvas']);
            const { look, scale, dpr = 1, origin = { x: 0, y: 0 }, backend = 'auto', makeCanvas = defaultMakeCanvas } = options;
            if (!BACKENDS.includes(backend)) throw new RangeError(`CanvasRenderer: unknown backend '${backend}'; accepted: ${BACKENDS.join(', ')}`);
            checkView('CanvasRenderer', { scale, dpr, origin });
            this.canvas = canvas;
            this._look = normalizeLook(look);
            this._raw = { ...look, marks: [...(look.marks ?? [])] };
            this._view = { scale, dpr, origin: { x: origin.x, y: origin.y } };
            this._makeCanvas = makeCanvas;
            this._sprites = new SpriteSet({ dpr, makeCanvas });
            this._compiled = null;
            this._stale = new Set();
            this._topology = -1;
            this._frame = createFrame();
            this._src = { store: null, width: 0, height: 0, periodicX: false, periodicY: false };
            this._gfx = openBackend(canvas, backend, this._look.background !== null, makeCanvas);
        }

        get backend() { return this._gfx.name; }

        render(source, { elapsedMs = 1000 / 60 } = {}) {
            if (this._gfx.lost) return;
            const src = this._src;
            src.store = source.store;
            src.width = source.width;
            src.height = source.height;
            src.periodicX = !!source.boundary?.periodicX;
            src.periodicY = !!source.boundary?.periodicY;
            const topology = source.topologyVersion ?? 0;
            // A new store or a new species list is a new topology even at the same count and version (a reset simulation).
            if (!this._compiled || this._compiled.count !== src.store.count || this._topology !== topology
                || this._store !== src.store || this._species !== src.store.species) {
                this._store = src.store;
                this._species = src.store.species;
                this._compiled = compileMarks(this._look, src, this._view, this._sprites);
                this._topology = topology;
                this._stale.clear();
            } else if (this._stale.size) {
                for (const k of this._stale) this._compiled.marks[k] = compileMark(this._look.marks[k], k, this._look, src, this._view, this._sprites);
                this._stale.clear();
            }
            if (this._sprites.dirty) this._gfx.setAtlas(this._sprites.pack(), this._sprites.list);
            buildFrame(this._compiled, src, this._view, elapsedMs, this._frame, this._sprites);
            this._gfx.draw(this._frame, this._look.background);
        }

        resize(next = {}) {
            rejectUnknown('CanvasRenderer resize', next, ['scale', 'dpr', 'origin']);
            const view = { ...this._view, ...next };
            checkView('CanvasRenderer resize', view);
            const restyle = view.scale !== this._view.scale || view.dpr !== this._view.dpr;
            this._view = { scale: view.scale, dpr: view.dpr, origin: { x: view.origin.x, y: view.origin.y } };
            if (restyle) this._restyle();
        }

        setLook(look) {
            const normalized = normalizeLook(look);
            this._look = normalized;
            this._raw = { ...look, marks: [...(look.marks ?? [])] };
            this._restyle();
        }

        // Changes channels of the mark with that id, such as { visible, glyph, fill }; sprites already drawn are kept.
        setMark(id, patch) {
            const k = this._raw.marks.findIndex(m => m.id === id);
            if (k < 0) throw new RangeError(`CanvasRenderer setMark: no mark with id '${id}'`);
            const raw = { ...this._raw.marks[k], ...patch, id };
            const mark = normalizeMark(raw, k);
            this._raw.marks[k] = raw;
            this._look.marks[k] = mark;
            this._stale.add(k);
        }

        destroy() {
            this._gfx.destroy();
            this._compiled = null;
        }

        _restyle() {
            this._sprites = new SpriteSet({ dpr: this._view.dpr, makeCanvas: this._makeCanvas });
            this._compiled = null;
        }
    }

    const WATER_SLAB_PALETTE = {
        background: '#1E2A44', line: '#111111', water: '#EE5D50', h: '#FFFFFF', Na: '#9B5DE0', Cl: '#3DBE5A', Au: '#F2C230',
        probe: '#FF7A45', chargePos: '#E5303C', chargeNeg: '#2F80ED',
    };

    const WATER_SLAB_SIZES = {
        line: 1.5, lineGlyph: 2, oScale: 0.6, clScale: 0.8, hRadius: 0.5, waterAlpha: 0.6, cursorScale: 0.6, haloScale: 2.8,
        shadow: 0, wobble: 0, hatch: 0, referenceScale: 0,
    };

    // The water slab's look: water O then H, Na and Cl with their charge glyphs, the gold's charge glow, the gold, and the
    // cursor (id 'cursor', hidden until the scene shows it). Radii are each species' sigma / 2, scaled as the sizes say;
    // line, lineGlyph, shadow, wobble and hatch are px at referenceScale px/Å (0: fixed px).
    function waterSlabLook({ palette = {}, sizes = {}, forceField, cursorSigma }) {
        rejectUnknown('waterSlabLook palette', palette, Object.keys(WATER_SLAB_PALETTE));
        rejectUnknown('waterSlabLook sizes', sizes, Object.keys(WATER_SLAB_SIZES));
        const P = { ...WATER_SLAB_PALETTE, ...palette }, S = { ...WATER_SLAB_SIZES, ...sizes };
        const r = sp => forceField[sp].sigma / 2;
        // The wobble seeds are the ones the hero was tuned with, so each species keeps its outlines.
        const ink = (seed, variants = 4) => ({
            stroke: P.line, strokeWidth: S.line, glyphWidth: S.lineGlyph, shadow: S.shadow,
            wobble: { amplitude: S.wobble, variants, seed },
        });
        return {
            background: P.background,
            referenceScale: S.referenceScale,
            marks: [
                { mark: 'disc', select: { species: 'O' }, fill: P.water, opacity: S.waterAlpha, radius: forceField.water.sigma / 2 * S.oScale, ...ink(3) },
                { mark: 'disc', select: { species: 'H' }, fill: P.h, radius: S.hRadius, ...ink(4) },
                { mark: 'disc', select: { species: 'Na' }, fill: P.Na, radius: r('Na'), glyph: '+', ...ink(1) },
                { mark: 'disc', select: { species: 'Cl' }, fill: P.Cl, radius: r('Cl') * S.clScale, glyph: '-', ...ink(2) },
                {
                    mark: 'glow', select: { species: 'Au' }, radius: r('Au') * S.haloScale,
                    color: { by: 'charge', values: { positive: P.chargePos, negative: P.chargeNeg } },
                    opacity: { by: 'charge', abs: true, normalize: { fraction: 0.35, smoothMs: 325, min: 0.005 }, cutoff: 0.02 },
                },
                { mark: 'disc', select: { species: 'Au' }, fill: P.Au, radius: r('Au'), inset: 0.5, hatch: S.hatch, ...ink(5) },
                { id: 'cursor', mark: 'disc', select: { species: 'P' }, fill: P.probe, radius: cursorSigma / 2 * S.cursorScale, visible: false, ...ink(0, 1) },
            ],
        };
    }

    const LATTICE_PALETTE = { background: '#141A26', states: ['#2E5E8C', '#F2C230'] };

    const hues = q => Array.from({ length: q }, (_, k) => `hsl(${Math.round(360 * k / q)}, 65%, 58%)`);

    // A lattice's look: square cells on 'sq', discs one spacing across otherwise, one colour per state value (states, in
    // the order of model.values, extended with generated hues when the model has more states).
    function latticeLook({ palette = {}, lattice, model }) {
        rejectUnknown('latticeLook palette', palette, Object.keys(LATTICE_PALETTE));
        const { background, states } = { ...LATTICE_PALETTE, ...palette };
        const n = model.values.length;
        const colours = states.length < n ? [...states, ...hues(n).slice(states.length)] : states;
        const values = Object.fromEntries(model.values.map((v, k) => [String(v), colours[k]]));
        return {
            background,
            marks: [{ mark: lattice.style === 'sq' ? 'square' : 'disc', radius: lattice.spacing / 2, fill: { by: 'property', name: 'state', values } }],
        };
    }

    const STALL_S = 0.25; // a frame after a longer gap runs at most this much real time of steps
    const STATS_MS = 250;
    const EXTRAS_MS = 100; // extra canvases (profile strips) are redrawn at most this often
    const STATIC_FS = 8000; // reduced motion: simulated time run before the single frame, unless the scene sets staticFs
    const STATIC_SLICE_MS = 12;
    const STATIC_STEPS = 12; // steps between budget checks in a static slice
    const RELAX_SLICE = 10;
    const RELAX_STEPS$1 = 500;

    const defaultFrame = () => (typeof requestAnimationFrame === 'function'
        ? [cb => requestAnimationFrame(cb), id => cancelAnimationFrame(id)]
        : [cb => setTimeout(() => cb(performance.now()), 16), id => clearTimeout(id)]);

    // Runs one scene on a canvas: fixed MD steps owed by the wall clock, capped by a compute budget, drawn once per frame.
    // The same engine runs in a worker (messages from mount through the host) and on the main thread (direct calls).
    function createEngine({
        canvas, extras = {}, post, loadScene, now = () => performance.now(),
        requestFrame, cancelFrame, reduced = false, debug = false, setTimer = (fn, ms) => setTimeout(fn, ms),
    }) {
        if (!requestFrame) [requestFrame, cancelFrame] = defaultFrame();
        const extraCtx = Object.fromEntries(Object.entries(extras).map(([k, c]) => [k, c.getContext('2d')]));
        const clock = new SimulationClock({ stepsPerSecond: 300, maxFrameSeconds: STALL_S });
        let scene = null, renderer = null, buildId = 0, staticId = 0, loopId = 0, active = true, failed = false;
        // The latest call per method and setting; while a build is pending, calls are only recorded here and the new scene gets them.
        let memory = { calls: {}, set: {} }, pending = false;
        const lateCalls = new Set();
        let speed = 600, budgetMs = 20, probePx = null, dirty = true, extrasReady = true, lateView = null, look = {};
        let everyFs = 0, nextObs = Infinity;
        let lastFrame = 0, lastExtras = -Infinity, sinceDraw = 0;
        const stats = { t0: 0, frames: 0, fs0: 0, physMs: 0, drawMs: 0 };

        function setSpeed(fsPerS) {
            speed = fsPerS;
            if (!scene) return;
            clock.stepsPerSecond = speed / scene.dt;
            clock.maxStepsPerFrame = Math.ceil(clock.stepsPerSecond * STALL_S) + 1;
        }

        const fail = err => {
            failed = true;
            stop();
            post({ type: 'error', message: String(err && err.stack || err) });
        };

        function observe() {
            if (scene.timeFs < nextObs - 1e-9) return null;
            nextObs += everyFs;
            return scene.observables();
        }

        function stepOnce(samples) {
            scene.step();
            scene.afterStep();
            if (everyFs) { const s = observe(); if (s) samples.push(s); }
        }

        function frame(t) {
            loopId = 0;
            try {
                const elapsedMs = lastFrame ? t - lastFrame : 0;
                lastFrame = t;
                const owed = clock.tick(t);
                const t0 = now(), samples = [];
                const { scale } = scene.layout;
                // Over the bands beside a box narrower than the canvas the cursor is over drawn gold, not the simulation
                const x = probePx && (probePx.x - (scene.layout.offsetPx ?? 0)) / scale;
                if (probePx && x >= 0 && x <= scene.layout.width) scene.setProbe({ x, y: probePx.y / scale }, Math.max(1, owed)); else scene.setProbe(null);
                let ran = 0;
                for (; ran < owed; ran++) {
                    if (ran > 0) { const used = now() - t0; if (used + used / ran > budgetMs) break; }
                    stepOnce(samples);
                }
                const t1 = now();
                sinceDraw += elapsedMs;
                if (ran || dirty) { renderer.draw({ elapsedMs: sinceDraw }); sinceDraw = 0; dirty = false; }
                if (t - lastExtras >= EXTRAS_MS) { renderer.drawExtras?.({ ready: true }); lastExtras = t; }
                const t2 = now();
                if (samples.length) post({ type: 'samples', list: samples });
                stats.frames++;
                stats.physMs += t1 - t0;
                stats.drawMs += t2 - t1;
                if (t - stats.t0 >= STATS_MS) postStats(t);
            } catch (err) {
                fail(err);
                return;
            }
            if (active && !failed) loopId = requestFrame(frame);
        }

        function postStats(t) {
            const span = t - stats.t0, n = Math.max(1, stats.frames);
            post({
                type: 'stats', fps: stats.frames * 1000 / span, physMs: stats.physMs / n, drawMs: stats.drawMs / n,
                simSpeed: (scene.timeFs - stats.fs0) / span, speed: speed / 1000, readout: scene.readout(),
                ...(debug ? { finite: scene.finite?.() } : {}),
            });
            Object.assign(stats, { t0: t, frames: 0, fs0: scene.timeFs, physMs: 0, drawMs: 0 });
        }

        function stop() {
            if (loopId) cancelFrame(loopId);
            loopId = 0;
        }

        function start() {
            if (reduced || failed || loopId || !scene || !active) return;
            clock.reset();
            lastFrame = 0;
            sinceDraw = 0;
            Object.assign(stats, { t0: now(), frames: 0, fs0: scene.timeFs, physMs: 0, drawMs: 0 });
            dirty = true;
            loopId = requestFrame(frame);
        }

        // Long work for reduced motion runs in short slices on timers, so the page stays responsive meanwhile.
        async function slices(alive, work) {
            for (let more = true; more;) {
                await new Promise(r => setTimer(r, 0));
                if (!alive()) return false;
                const t0 = now();
                while (more && now() - t0 < STATIC_SLICE_MS) more = work();
            }
            return true;
        }

        const redrawStatic = () => renderStatic().catch(fail);

        async function renderStatic() {
            const bid = buildId, sid = ++staticId;
            extrasReady = false;
            renderer.drawExtras?.({ ready: false });
            renderer.draw({ elapsedMs: 0 });
            let left = Math.round((scene.staticFs ?? STATIC_FS) / scene.dt);
            const samples = [];
            const ok = await slices(() => bid === buildId && sid === staticId, () => {
                for (let k = 0; k < STATIC_STEPS && left > 0; k++, left--) stepOnce(samples);
                return left > 0;
            });
            if (!ok) return;
            if (samples.length) post({ type: 'samples', list: samples });
            extrasReady = true;
            renderer.draw({ elapsedMs: 0 });
            renderer.drawExtras?.({ ready: extrasReady });
            post({ type: 'stats', readout: scene.readout(), speed: 0, simSpeed: 0 });
        }

        function size(view, box) {
            canvas.width = Math.round(view.cssWidth * view.dpr);
            canvas.height = Math.round(box.heightPx * view.dpr);
            for (const [k, c] of Object.entries(extras)) {
                const v = view.extras?.[k] ?? { cssWidth: view.cssWidth, cssHeight: 0 };
                c.width = Math.round(v.cssWidth * view.dpr);
                c.height = Math.round(v.cssHeight * view.dpr);
            }
        }

        async function build(msg) {
            stop();
            const id = ++buildId;
            failed = false;
            pending = true;
            lateCalls.clear();
            lateView = null;
            look = msg.renderer ?? {};
            const given = Object.fromEntries(Object.entries({ speed: msg.speed, budgetMs: msg.budgetMs }).filter(([, v]) => v !== undefined));
            memory = { calls: { ...msg.replay?.calls }, set: { ...given, ...msg.replay?.set } };
            try {
                const module = await loadScene(msg.scene);
                const next = await module.createScene(msg.options ?? {}, msg.view);
                if (id !== buildId) return;
                scene = next;
                if (scene.warning) post({ type: 'warning', message: scene.warning });
                replay(Object.keys(memory.calls));
                lateCalls.clear();
                budgetMs = memory.set.budgetMs ?? budgetMs;
                setSpeed(memory.set.speed ?? speed);
                size(msg.view, scene.layout);
                renderer?.destroy?.();
                renderer = scene.renderer(canvas, extraCtx, look);
                post({ type: 'layout', ...scene.layout });
                if (scene.fresh) {
                    if (reduced) {
                        let relaxed = 0;
                        if (!await slices(() => id === buildId, () => { scene.relax(RELAX_SLICE); relaxed += RELAX_SLICE; return relaxed < RELAX_STEPS$1; })) return;
                    } else scene.relax(RELAX_STEPS$1);
                }
                replay([...lateCalls]);
                if (lateView) applyView(lateView);
                pending = false;
                if (everyFs) restartObserve();
                post({ type: 'ready' });
                if (reduced) redrawStatic();
                else { renderer.draw({ elapsedMs: 0 }); renderer.drawExtras?.({ ready: true }); start(); }
            } catch (err) {
                if (id === buildId) fail(err);
            }
        }

        // A change of device pixel ratio alone keeps the scene: only the backing stores and the sprites change.
        function applyView(view) {
            size(view, scene.layout);
            renderer.resize?.({ dpr: view.dpr });
            renderer.draw({ elapsedMs: 0 });
            renderer.drawExtras?.({ ready: extrasReady });
        }

        function replay(methods) {
            for (const method of methods) scene.calls[method]?.(...memory.calls[method]);
        }

        function restartObserve() {
            nextObs = everyFs ? (Math.floor(scene.timeFs / everyFs + 1e-9) + 1) * everyFs : Infinity;
            post({ type: 'samples', reset: true, list: [] });
        }

        function handle(msg) {
            switch (msg.type) {
            case 'build':
                build(msg);
                break;
            case 'set':
                memory.set[msg.key] = msg.value;
                if (msg.key === 'speed') setSpeed(msg.value);
                else if (msg.key === 'budgetMs') budgetMs = msg.value;
                break;
            case 'call':
                memory.calls[msg.method] = msg.args ?? [];
                if (pending) { lateCalls.add(msg.method); break; }
                if (!scene) break;
                try { scene.calls[msg.method](...memory.calls[msg.method]); } catch (err) { post({ type: 'error', message: String(err && err.message || err) }); }
                if (reduced) redrawStatic();
                break;
            case 'probe':
                probePx = msg.x == null ? null : { x: msg.x, y: msg.y };
                dirty = true;
                break;
            case 'view':
                if (pending || !scene) lateView = msg.view;
                else applyView(msg.view);
                break;
            case 'look':
                look = msg.data ?? {};
                renderer?.setLook?.(look);
                if (!pending && scene) { renderer.draw({ elapsedMs: 0 }); renderer.drawExtras?.({ ready: extrasReady }); }
                break;
            case 'observe':
                everyFs = msg.everyFs || 0;
                if (scene) restartObserve();
                break;
            case 'run':
                active = msg.active;
                active ? start() : stop();
                break;
            case 'stop':
                buildId++;
                active = false;
                stop();
                renderer?.destroy?.();
                renderer = null;
                break;
            }
        }

        return { handle };
    }

    const LAYOUT = { boxWidth: 205, boxHeight: 74, minScale: 4, maxScale: Infinity, minHeightPx: 440, maxHeightPx: 640 };
    const RELAX_STEPS = 500;

    const rowCache = new Map();
    function goldRow(auLayers, ljCutoff, gold) {
        const key = `${auLayers}/${ljCutoff}/${gold.epsilon}/${gold.sigma}`;
        if (!rowCache.has(key)) rowCache.set(key, relaxGoldSlab({ auLayers: 2 * auLayers, ljCutoff, gold }).spacing);
        return rowCache.get(key);
    }

    // The box is at most boxWidth wide and drawn at no less than minScale px/Å; its height is a whole number of relaxed
    // gold rows, so the gold starts unstrained. Width and height are computed in Å directly: cssWidth / (cssWidth / boxWidth)
    // can round to just above boxWidth, larger than a stored start. Past maxScale the box stops growing and sits in the
    // middle of the canvas, offsetPx in from each side; a page may fill those bands (see createWaterSlabScene).
    function layout({ cssWidth }, limits = {}, { auLayers = 3, ljCutoff = 6, latticeA = null, forceField = {} } = {}) {
        const { boxWidth, boxHeight, minScale, maxScale, minHeightPx, maxHeightPx } = { ...LAYOUT, ...limits };
        const scale = Math.max(minScale, Math.min(maxScale, cssWidth / boxWidth));
        const width = cssWidth >= boxWidth * minScale ? boxWidth : cssWidth / minScale;
        const target = Math.min(maxHeightPx, Math.max(minHeightPx, boxHeight * scale));
        const row = latticeA ?? goldRow(auLayers, ljCutoff, forceField.Au ?? WATER_SLAB_FF.Au);
        const height = Math.round(target / scale / row) * row;
        const offsetPx = Math.max(0, (cssWidth - width * scale) / 2);
        return { width, height, scale, heightPx: height * scale, offsetPx };
    }

    async function loadStart(start) {
        if (typeof start !== 'string') return { state: start, warning: null };
        try {
            const r = await fetch(start);
            if (!r.ok) throw new Error(`HTTP ${r.status}`);
            return { state: await r.json(), warning: null };
        } catch (err) {
            return { state: null, warning: `Stored start ${start} could not be loaded: ${err.message}` };
        }
    }

    // The water slab mount scene. A page module can wrap it, as `export const createScene = (options, view) =>
    // createWaterSlabScene(options, view, hooks)`: extendLook(look, slab, layout) returns the look to draw (called again on
    // every setLook) and drawExtras(extras, slab, layout, { ready, dpr }) draws on the extra canvases.
    async function createWaterSlabScene(options = {}, view, hooks = {}) {
        rejectUnknown('createWaterSlabScene hooks', hooks, ['extendLook', 'drawExtras']);
        const { extendLook = null, drawExtras = null } = hooks;
        const { start, layout: limits, sampleEveryFs = 10, profileWindowFs = 10000, rampKPerPs = 50, ...slabOptions } = options;
        const box = layout(view, limits, slabOptions);
        const opts = { ...slabOptions, width: box.width, height: box.height, window: Math.round(profileWindowFs / sampleEveryFs) };
        const loaded = await loadStart(start ?? null), { state } = loaded;
        let slab = null, { warning } = loaded;
        if (state) {
            try { slab = createWaterSlab({ ...opts, start: state }); } catch (err) { warning = 'Stored start unusable: ' + err.message; }
        }
        const fresh = !slab;
        if (!slab) slab = createWaterSlab(opts);

        const dt = slab.sim.dt;
        let goal = slabOptions.temperature ?? 300, target = goal, nextSample = slab.timeFs + sampleEveryFs;
        const rampPerStep = rampKPerPs * dt / 1000;
        const temperature = () => slab.temperatures().waterTrans;

        return {
            slab, dt, layout: box, fresh, warning,
            get timeFs() { return slab.timeFs; },
            step() { slab.step(); },
            afterStep() {
                if (slab.timeFs >= nextSample - 1e-9) {
                    slab.sample();
                    nextSample += sampleEveryFs;
                }
                if (target !== goal) {
                    target = Math.abs(goal - target) <= rampPerStep ? goal : target + Math.sign(goal - target) * rampPerStep;
                    slab.setTemperature(target);
                }
            },
            setProbe(point, steps) {
                if (point) slab.setProbe(point, steps);
                else if (slab.cursor.active) slab.setProbe(null);
            },
            relax(steps = RELAX_STEPS) { slab.relax(steps); },
            finite() {
                const s = slab.store;
                for (let i = 0; i < s.count; i++) {
                    if (!Number.isFinite(s.x[i]) || !Number.isFinite(s.y[i]) || !Number.isFinite(s.vx[i]) || !Number.isFinite(s.vy[i])) return false;
                }
                return true;
            },
            readout: () => ({ temperature: temperature(), timeFs: slab.timeFs }),
            observables() {
                const n = slab.nAu + slab.nWater + slab.nIon;
                const e = slab.energy(), ke = e.kinetic / n, pe = e.potential / n;
                return { t: slab.timeFs, T: temperature(), target, ke, pe, total: ke + pe, conserved: e.conserved / n, epoch: e.epoch };
            },
            calls: {
                setPotential: v => slab.setPotential(v),
                setTemperature: T => { goal = T; },
                setCursorCharge: q => slab.setCursorCharge(q),
                setThermostat: (kind, options) => slab.setThermostat(kind, options),
                setChargeMode: mode => slab.setChargeMode(mode),
                setChargeScale: (k, options) => slab.setChargeScale(k, options),
            },
            renderer: (canvas, extras = {}, data = {}) => slabRenderer(slab, box, view, canvas, extras, data, extendLook, drawExtras),
        };
    }

    const createScene$1 = (options, view) => createWaterSlabScene(options, view);

    // The renderer option: { palette, sizes } for waterSlabLook, or { look } for a whole look; backend as CanvasRenderer's.
    function slabRenderer(slab, box, view, canvas, extras, data, extendLook, drawExtras) {
        const lookOf = d => {
            rejectUnknown('water slab renderer', d, ['palette', 'sizes', 'look', 'backend']);
            if (d.look && (d.palette || d.sizes)) throw new RangeError('water slab renderer: give a look or palette and sizes, not both');
            const look = d.look ?? waterSlabLook({ palette: d.palette, sizes: d.sizes, forceField: slab.forceField, cursorSigma: slab.cursor.sigma });
            return extendLook ? extendLook(look, slab, box) : look;
        };
        let look = lookOf(data);
        const r = new CanvasRenderer(canvas, { look, scale: box.scale, dpr: view.dpr, origin: { x: box.offsetPx, y: 0 }, backend: data.backend ?? 'auto' });
        let shown, dpr = view.dpr;
        const hasCursor = () => look.marks?.some(m => m.id === 'cursor');
        return {
            draw({ elapsedMs = 0 } = {}) {
                const { active, charge } = slab.cursor;
                const state = active ? (charge > 0 ? '+' : charge < 0 ? '-' : '0') : null;
                if (state !== shown && hasCursor()) r.setMark('cursor', { visible: state !== null, glyph: state === '+' || state === '-' ? state : null });
                shown = state;
                r.render(slab.sim, { elapsedMs });
            },
            drawExtras({ ready = true } = {}) { drawExtras?.(extras, slab, box, { ready, dpr }); },
            resize(next) { dpr = next.dpr; r.resize({ dpr }); },
            setLook(d = {}) {
                look = lookOf(d);
                r.setLook(look);
                shown = undefined;
            },
            destroy() { r.destroy(); },
        };
    }

    var waterSlab = /*#__PURE__*/Object.freeze({
        __proto__: null,
        LAYOUT: LAYOUT,
        createScene: createScene$1,
        createWaterSlabScene: createWaterSlabScene,
        layout: layout
    });

    // A lattice Monte Carlo scene for mount. Options are createLattice's (sweep defaults to metropolis) plus
    // cursor: { field, heat, radius } (field and radius in the units style), staticSweeps (run before the single frame
    // under reduced motion, default 100) and stepsPerSweep (default 1); the lattice fills the canvas width. One step is
    // 1/stepsPerSweep of a sweep and dt the same, so the engine's clock and speed count sweeps; more steps per sweep spread
    // a single-site sweep over frames, so a slow lattice changes a little every frame instead of all at once. The cursor
    // adds a Gaussian local field of that height and width to the Hamiltonian, so it acts through the model, and with heat
    // a Gaussian hot spot: the temperature under it rises to (1 + heat) times the lattice's, which melts the order there.
    // Field defaults to 1, or to 0 when heat is given.
    async function createScene(options = {}, view) {
        const { cursor = {}, sweep = { style: 'metropolis' }, staticSweeps = 100, stepsPerSweep = 1, ...input } = options;
        rejectUnknown('lattice scene cursor', cursor, ['field', 'heat', 'radius']);
        positiveInt('lattice scene stepsPerSweep', stepsPerSweep);
        const mc = createLattice({ ...input, sweep });
        if (stepsPerSweep > 1 && !mc._sweep.partial) throw new RangeError(`lattice scene stepsPerSweep: sweep '${sweep.style}' moves clusters and cannot be split; use metropolis, glauber or kawasaki`);
        const { lattice, units } = mc;
        const heat = cursor.heat ?? 0;
        if (!(heat >= 0) || !Number.isFinite(heat)) throw new RangeError(`lattice scene cursor heat: need a finite number >= 0, got ${cursor.heat}`);
        if (heat > 0 && !mc._sweep.partial) throw new RangeError(`lattice scene cursor heat: sweep '${sweep.style}' moves clusters, which have no local temperature; use metropolis, glauber or kawasaki`);
        const field = cursor.field ?? (heat > 0 ? 0 : 1);
        const radius = units.toInternal('length', cursor.radius ?? 3 * units.toUser('length', lattice.spacing));
        const scale = view.cssWidth / lattice.width;
        const box = { width: lattice.width, height: lattice.height, scale, heightPx: lattice.height * scale };
        const n = lattice.count;
        let probe = null, steps = 0;

        const applyProbe = point => {
            if (!point) { if (field) mc.setBias(null); if (heat) mc.setHeat(null); return; }
            const { x, y, width, height } = lattice;
            const bump = i => {
                let dx = Math.abs(x[i] - point.x), dy = Math.abs(y[i] - point.y);
                dx = Math.min(dx, width - dx); dy = Math.min(dy, height - dy);
                const r2 = (dx * dx + dy * dy) / (radius * radius);
                return r2 < 9 ? Math.exp(-r2 / 2) : 0;
            };
            if (field) mc.setBias(i => field * bump(i));
            if (heat) mc.setHeat(i => 1 + heat * bump(i));
        };

        return {
            mc, dt: 1 / stepsPerSweep, staticFs: staticSweeps, layout: box, fresh: false, warning: null,
            get timeFs() { return steps / stepsPerSweep; },
            step() {
                if (stepsPerSweep === 1) mc.run(1);
                else {
                    const k = steps % stepsPerSweep;
                    mc.runMoves(Math.floor((k + 1) * n / stepsPerSweep) - Math.floor(k * n / stepsPerSweep));
                }
                steps++;
            },
            afterStep() {},
            setProbe(point) {
                if (point ? probe && point.x === probe.x && point.y === probe.y : !probe) return;
                probe = point && { x: point.x, y: point.y };
                applyProbe(probe);
            },
            readout: () => ({ temperature: mc.temperature, timeFs: steps / stepsPerSweep }),
            observables: () => ({ t: steps / stepsPerSweep, T: mc.temperature, energy: mc.energy() / lattice.count, order: mc.order() }),
            calls: {
                setTemperature: T => { mc.temperature = T; },
            },
            renderer: (canvas, extras = {}, data = {}) => latticeRenderer(mc, canvas, data, view.dpr, scale),
        };
    }

    // The renderer option: { palette } for latticeLook, or { look } for a whole look; backend as CanvasRenderer's. The
    // lattice is drawn through a store of its sites, whose state property is the model's current state.
    function latticeRenderer(mc, canvas, data, dpr, scale) {
        const { lattice, model } = mc;
        const lookOf = d => {
            rejectUnknown('lattice renderer', d, ['palette', 'look', 'backend']);
            if (d.look && d.palette) throw new RangeError('lattice renderer: give a look or a palette, not both');
            return d.look ?? latticeLook({ palette: d.palette, lattice, model });
        };
        const source = {
            store: { count: lattice.count, x: lattice.x, y: lattice.y, properties: { get state() { return mc.state; } } },
            width: lattice.width, height: lattice.height, boundary: { periodicX: true, periodicY: true },
        };
        const r = new CanvasRenderer(canvas, { look: lookOf(data), scale, dpr, backend: data.backend ?? 'auto' });
        return {
            draw({ elapsedMs = 0 } = {}) { r.render(source, { elapsedMs }); },
            resize({ dpr: next }) { r.resize({ dpr: next }); },
            setLook(d = {}) { r.setLook(lookOf(d)); },
            destroy() { r.destroy(); },
        };
    }

    var lattice = /*#__PURE__*/Object.freeze({
        __proto__: null,
        createScene: createScene
    });

    const BUILT_IN = { waterSlab, lattice };

    // A built-in scene by name, or a scene module loaded from a URL.
    const loadScene = async scene => BUILT_IN[scene] ?? import(/* @vite-ignore */ /* webpackIgnore: true */ scene);
    const isBuiltInScene = scene => Object.hasOwn(BUILT_IN, scene);

    const HOST_MARK = 'jiggle-host';

    // True only in a dedicated worker, for the copy of jiggle that mount started it with (its own URL carries the marker):
    // importing jiggle anywhere else, including a user's own worker or a scene module inside the host worker, installs
    // nothing.
    function isHostScope(scope, url = (typeof document === 'undefined' && typeof location === 'undefined' ? require('u' + 'rl').pathToFileURL(__filename).href : typeof document === 'undefined' ? location.href : (_documentCurrentScript && _documentCurrentScript.tagName.toUpperCase() === 'SCRIPT' && _documentCurrentScript.src || new URL('jiggle.umd.js', document.baseURI).href))) {
        return !!scope && typeof scope.importScripts === 'function' && typeof scope.postMessage === 'function'
            && !('document' in scope) && new URL(url).hash === '#' + HOST_MARK;
    }

    function installHost(scope) {
        let engine = null, queue = Promise.resolve();
        const post = msg => scope.postMessage(msg);
        scope.onmessage = e => {
            const msg = e.data;
            queue = queue.then(() => {
                try {
                    if (msg.type === 'init') engine = createEngine({ canvas: msg.canvas, extras: msg.extras, post, loadScene, reduced: msg.reduced, debug: msg.debug });
                    else engine?.handle(msg);
                } catch (err) {
                    post({ type: 'error', message: String(err && err.stack || err) });
                }
            });
        };
        scope.onunhandledrejection = e => post({ type: 'error', message: String(e.reason && e.reason.stack || e.reason) });
        post({ type: 'hello' });
    }

    if (isHostScope(globalThis)) installHost(globalThis);

    const RESIZE_DEBOUNCE_MS = 200;

    // A module worker option getter fires only in browsers that know the option; the invalid URL makes the constructor throw
    // before any request.
    function supportsModuleWorker() {
        if (typeof Worker !== 'function') return false;
        let read = false;
        try { new Worker('http://', { get type() { read = true; return 'module'; } }); } catch { /* invalid URL on purpose */ }
        return read;
    }

    const canTransfer = c => typeof c.transferControlToOffscreen === 'function';

    // The UMD build defines JIGGLE_UMD in its intro; there import.meta.url points at a classic script, so no worker.
    const selfUrl = () => (typeof JIGGLE_UMD === 'undefined' ? (typeof document === 'undefined' && typeof location === 'undefined' ? require('u' + 'rl').pathToFileURL(__filename).href : typeof document === 'undefined' ? location.href : (_documentCurrentScript && _documentCurrentScript.tagName.toUpperCase() === 'SCRIPT' && _documentCurrentScript.src || new URL('jiggle.umd.js', document.baseURI).href)) : null);

    const errorText = err => String(err && err.message || err);

    function mount(canvas, {
        scene, options = {}, renderer = {}, speed = 600, budgetMs = 20, worker = 'auto', workerUrl = null,
        reducedMotion = 'auto', maxDpr = 2, pointer = true, canvases = {}, debug = false,
    } = {}) {
        const win = globalThis.window;
        const reduced = reducedMotion === 'auto' ? !!win?.matchMedia?.('(prefers-reduced-motion: reduce)').matches : !!reducedMotion;
        const listeners = {};
        const emit = (event, value) => { for (const fn of listeners[event] ?? []) fn(value); };
        const lastCalls = {}, lastSet = { speed, budgetMs };
        let extras = { ...canvases };
        let send = () => {}, host = null, ready = false, destroyed = false, paused = false, inView = true;
        let observer = null, observeFs = 0, lastWidth = -1, resizeTimer = 0, probeFrame = 0, probeNext = null, dprQuery = null;

        const base = () => globalThis.document?.baseURI;
        const resolve = url => (typeof url === 'string' && base() ? new URL(url, base()).href : url);
        const sceneRef = isBuiltInScene(scene) ? scene : resolve(String(scene));
        let opts = { ...options, ...(typeof options.start === 'string' ? { start: resolve(options.start) } : {}) };
        let rendererData = renderer;

        const view = () => ({
            cssWidth: canvas.clientWidth,
            cssHeight: canvas.clientHeight,
            dpr: Math.min(win?.devicePixelRatio || 1, maxDpr),
            extras: Object.fromEntries(Object.entries(extras).map(([k, c]) => [k, { cssWidth: c.clientWidth, cssHeight: c.clientHeight }])),
        });

        function onMessage(msg) {
            switch (msg.type) {
            case 'ready': ready = true; emit('ready'); break;
            case 'layout': {
                // The engine rounds the backing height to whole device pixels; the CSS height must match it, or the page rescales the canvas
                const { dpr } = view();
                canvas.style.height = Math.round(msg.heightPx * dpr) / dpr + 'px';
                emit('layout', msg);
                break;
            }
            case 'stats': emit('stats', msg); break;
            case 'samples': observer?.(msg); break;
            case 'warning': emit('warning', msg.message); break;
            case 'error': emit('error', msg.message); break;
            }
        }

        function startOnMain(pending = []) {
            const engine = createEngine({ canvas, extras, post: onMessage, loadScene, reduced, debug });
            send = msg => engine.handle(msg);
            for (const msg of pending) send(msg);
        }

        // A canvas handed to a worker can no longer be drawn on here; the fallback draws on a copy in its place.
        const fresh = c => { const n = c.cloneNode(); c.replaceWith(n); return n; };
        function replaceCanvases(names) {
            if (names.includes('main')) {
                detachPointer();
                io.unobserve(canvas);
                ro.unobserve(canvas);
                canvas = fresh(canvas);
                io.observe(canvas);
                ro.observe(canvas);
                attachPointer();
            }
            extras = Object.fromEntries(Object.entries(extras).map(([k, c]) => [k, names.includes(k) ? fresh(c) : c]));
        }

        // The canvases go to the worker only after its hello, so a worker that cannot start leaves the page's canvases as they were.
        function startWorker(w) {
            let queued = [], started = false;
            host = w;
            send = msg => queued.push(msg);
            const post = (msg, transfer) => {
                try { w.postMessage(msg, transfer); } catch (err) { emit('error', errorText(err)); }
            };
            const toMain = (reason, transferred = []) => {
                console.error('jiggle worker failed to start, running on the main thread:', reason);
                w.terminate();
                host = null;
                replaceCanvases(transferred);
                if (!started) { startOnMain(queued); return; }
                startOnMain();
                if (destroyed) return;
                build();
                if (observeFs) send({ type: 'observe', everyFs: observeFs });
            };
            function init() {
                const offscreen = {};
                try {
                    for (const [k, c] of Object.entries({ main: canvas, ...extras })) offscreen[k] = c.transferControlToOffscreen();
                } catch (err) {
                    toMain(errorText(err), Object.keys(offscreen));
                    return;
                }
                started = true;
                const { main, ...rest } = offscreen;
                post({ type: 'init', canvas: main, extras: rest, reduced, debug }, Object.values(offscreen));
                send = post;
                for (const msg of queued) post(msg);
                queued = [];
            }
            const failed = reason => (ready ? emit('error', reason) : toMain(reason, started ? ['main', ...Object.keys(extras)] : []));
            w.onmessage = e => {
                if (host !== w) return;
                if (e.data.type === 'hello') init();
                else if (e.data.type === 'error' && !ready) failed(e.data.message);
                else onMessage(e.data);
            };
            w.onerror = e => { e.preventDefault?.(); if (host === w) failed(e.message || 'the worker script did not load'); };
            w.onmessageerror = () => { if (host === w) failed('unreadable message from the worker'); };
        }

        function build() {
            if (destroyed || !canvas.clientWidth) return;
            lastWidth = canvas.clientWidth;
            send({ type: 'build', scene: sceneRef, options: opts, renderer: rendererData, view: view(), speed, budgetMs, replay: { calls: { ...lastCalls }, set: { ...lastSet } } });
            sendRun();
        }

        const sendRun = () => send({ type: 'run', active: inView && !paused && !globalThis.document?.hidden });

        function queueProbe(next) {
            probeNext = next;
            if (probeFrame) return;
            probeFrame = requestAnimationFrame(() => { probeFrame = 0; send({ type: 'probe', ...probeNext }); });
        }

        const filter = typeof pointer === 'object' && pointer.filter ? pointer.filter : () => true;
        const onMove = e => {
            if (e.pointerType !== 'mouse') return;
            if (!filter(e)) { queueProbe({ x: null }); return; }
            const r = canvas.getBoundingClientRect();
            queueProbe({ x: e.clientX - r.left, y: e.clientY - r.top });
        };
        const onLeave = () => queueProbe({ x: null });
        function attachPointer() {
            if (!pointer) return;
            canvas.addEventListener('pointermove', onMove);
            canvas.addEventListener('pointerleave', onLeave);
        }
        function detachPointer() {
            canvas.removeEventListener('pointermove', onMove);
            canvas.removeEventListener('pointerleave', onLeave);
        }

        // A resolution query matches only the current ratio, so it fires once when the ratio changes (zoom, another screen).
        function watchDpr() {
            dprQuery?.removeEventListener?.('change', onDpr);
            dprQuery = win?.matchMedia?.(`(resolution: ${win.devicePixelRatio || 1}dppx)`) ?? null;
            dprQuery?.addEventListener?.('change', onDpr);
        }
        function onDpr() {
            watchDpr();
            if (lastWidth > 0) send({ type: 'view', view: view() });
        }

        const io = new IntersectionObserver(entries => { inView = entries[entries.length - 1].isIntersecting; sendRun(); });
        const ro = new ResizeObserver(() => {
            const width = canvas.clientWidth;
            if (!width || width === lastWidth) return;
            clearTimeout(resizeTimer);
            resizeTimer = setTimeout(build, lastWidth < 0 ? 0 : RESIZE_DEBOUNCE_MS);
        });
        const onVisibility = () => sendRun();

        const url = workerUrl ?? (selfUrl() ? Object.assign(new URL(selfUrl()), { hash: HOST_MARK }).href : null);
        let w = null;
        if (worker !== false && [canvas, ...Object.values(extras)].every(canTransfer)) {
            try {
                if (typeof worker === 'function') w = worker();
                else if (url && supportsModuleWorker()) w = new Worker(url, { type: 'module' });
            } catch (err) {
                console.error('jiggle worker failed to start, running on the main thread:', errorText(err));
            }
        }
        if (w) startWorker(w); else startOnMain();
        attachPointer();
        watchDpr();
        globalThis.document?.addEventListener('visibilitychange', onVisibility);

        build();
        io.observe(canvas);
        ro.observe(canvas);

        const live = fn => (...args) => (destroyed ? undefined : fn(...args));
        return {
            get canvas() { return canvas; },
            set: live((key, value) => { lastSet[key] = value; send({ type: 'set', key, value }); }),
            call: live((method, ...args) => { lastCalls[method] = args; send({ type: 'call', method, args }); }),
            observe: live((everyFs, fn) => { observer = fn; observeFs = everyFs; send({ type: 'observe', everyFs }); }),
            unobserve: live(() => { observer = null; observeFs = 0; send({ type: 'observe', everyFs: 0 }); }),
            on(event, fn) { (listeners[event] ??= []).push(fn); return () => { listeners[event] = listeners[event].filter(f => f !== fn); }; },
            probe: live((x, y) => queueProbe(x == null ? { x: null } : { x, y })),
            pause: live(() => { paused = true; sendRun(); }),
            resume: live(() => { paused = false; sendRun(); }),
            setLook: live((data = {}) => {
                rendererData = data;
                send({ type: 'look', data });
            }),
            rebuild: live(({ options: o, renderer: r } = {}) => {
                if (o) opts = { ...opts, ...o, ...(typeof o.start === 'string' ? { start: resolve(o.start) } : {}) };
                if (r) rendererData = r;
                build();
            }),
            destroy() {
                if (destroyed) return;
                send({ type: 'stop' });
                destroyed = true;
                send = () => {};
                host?.terminate();
                host = null;
                clearTimeout(resizeTimer);
                if (probeFrame) cancelAnimationFrame(probeFrame);
                io.disconnect();
                ro.disconnect();
                dprQuery?.removeEventListener?.('change', onDpr);
                globalThis.document?.removeEventListener('visibilitychange', onVisibility);
                detachPointer();
            },
        };
    }

    exports.AU_ION_2D = AU_ION_2D;
    exports.AU_ION_3D = AU_ION_3D;
    exports.AbsorbingBoundary = AbsorbingBoundary;
    exports.AndersenThermostat = AndersenThermostat;
    exports.AtomSet = AtomSet;
    exports.AttractorForce = AttractorForce;
    exports.BAOABIntegrator = BAOABIntegrator;
    exports.BerendsenThermostat = BerendsenThermostat;
    exports.BondedForce = BondedForce;
    exports.BoundaryForce = BoundaryForce;
    exports.BuckinghamForce = BuckinghamForce;
    exports.COULOMB_K = COULOMB_K;
    exports.CSVRThermostat = CSVRThermostat;
    exports.CanvasRenderer = CanvasRenderer;
    exports.CellGrid = CellGrid;
    exports.Channel = Channel;
    exports.ConstantPotential = ConstantPotential;
    exports.Constraint = Constraint;
    exports.CoulombPairForce = CoulombPairForce;
    exports.DSFKernel = DSFKernel;
    exports.ELECTRODE_FF = ELECTRODE_FF;
    exports.EnergyLedger = EnergyLedger;
    exports.EwaldForce = EwaldForce;
    exports.EwaldKernel = EwaldKernel;
    exports.FENEBondForce = FENEBondForce;
    exports.FORCE_CONV = FORCE_CONV;
    exports.FiniteFieldForce = FiniteFieldForce;
    exports.FlockForce = FlockForce;
    exports.Force = Force;
    exports.GravityForce = GravityForce;
    exports.Group = Group;
    exports.GroupRecenter = GroupRecenter;
    exports.HarmonicAngleForce = HarmonicAngleForce;
    exports.HarmonicBondForce = HarmonicBondForce;
    exports.IntegrableSet = IntegrableSet;
    exports.Integrator = Integrator;
    exports.IsingModel = IsingModel;
    exports.KB = KB;
    exports.KCAL_PER_VOLT = KCAL_PER_VOLT;
    exports.KinematicSite = KinematicSite;
    exports.LATTICE_PALETTE = LATTICE_PALETTE;
    exports.LJForce = LJForce;
    exports.LangevinThermostat = LangevinThermostat;
    exports.Lattice = Lattice;
    exports.LatticeGasModel = LatticeGasModel;
    exports.LatticeModel = LatticeModel;
    exports.LatticeSimulation = LatticeSimulation;
    exports.MeanSquaredDisplacement = MeanSquaredDisplacement;
    exports.MorseForce = MorseForce;
    exports.MouseForce = MouseForce;
    exports.MouseLJForce = MouseLJForce;
    exports.NoseHooverChainThermostat = NoseHooverChainThermostat;
    exports.PPPMForce = PPPMForce;
    exports.PackedPairForce = PackedPairForce;
    exports.PairForce = PairForce;
    exports.ParticleStore = ParticleStore;
    exports.PeriodicBoundary = PeriodicBoundary;
    exports.PottsModel = PottsModel;
    exports.RadialDistribution = RadialDistribution;
    exports.RattleConstraint = RattleConstraint;
    exports.Reaction = Reaction;
    exports.ReflectiveBoundary = ReflectiveBoundary;
    exports.RegionalCSVRThermostat = RegionalCSVRThermostat;
    exports.RepulsionForce = RepulsionForce;
    exports.RestraintForce = RestraintForce;
    exports.RigidBodySet = RigidBodySet;
    exports.RollingProfile = RollingProfile;
    exports.ScreenedCoulomb2DForce = ScreenedCoulomb2DForce;
    exports.Simulation = Simulation;
    exports.SimulationClock = SimulationClock;
    exports.SlabBoundary = SlabBoundary;
    exports.SlabCorrection = SlabCorrection;
    exports.SoftForce = SoftForce;
    exports.SpecialPairs = SpecialPairs;
    exports.SpringForce = SpringForce;
    exports.Switch = Switch;
    exports.TIP3P = TIP3P;
    exports.TermTable = TermTable;
    exports.Thermostat = Thermostat;
    exports.Topology = Topology;
    exports.TrigonalForce = TrigonalForce;
    exports.UNIT_STYLES = UNIT_STYLES;
    exports.VelocityLimit = VelocityLimit;
    exports.VelocityVerletIntegrator = VelocityVerletIntegrator;
    exports.VortexForce = VortexForce;
    exports.WATER_SLAB_FF = WATER_SLAB_FF;
    exports.WATER_SLAB_PALETTE = WATER_SLAB_PALETTE;
    exports.WATER_SLAB_SIZES = WATER_SLAB_SIZES;
    exports.YukawaForce = YukawaForce;
    exports.bondBreak = bondBreak;
    exports.bondCreate = bondCreate;
    exports.createElectrodeSlab = createElectrodeSlab;
    exports.createLattice = createLattice;
    exports.createLatticeScene = createScene;
    exports.createRng = createRng;
    exports.createSystem = createSystem;
    exports.createUnits = createUnits;
    exports.createWaterSlab = createWaterSlab;
    exports.createWaterSlabScene = createWaterSlabScene;
    exports.glauber = glauber;
    exports.harmonicRestraint = harmonicRestraint;
    exports.honeycombLattice = honeycombLattice;
    exports.kawasaki = kawasaki;
    exports.latticeLook = latticeLook;
    exports.metropolis = metropolis;
    exports.mount = mount;
    exports.potentialProfile = potentialProfile;
    exports.registerAngleStyle = registerAngleStyle;
    exports.registerBondStyle = registerBondStyle;
    exports.registerFixStyle = registerFixStyle;
    exports.registerLatticeStyle = registerLatticeStyle;
    exports.registerModelStyle = registerModelStyle;
    exports.registerPairStyle = registerPairStyle;
    exports.registerSweepStyle = registerSweepStyle;
    exports.registerTrigonalStyle = registerTrigonalStyle;
    exports.relaxGoldSlab = relaxGoldSlab;
    exports.squareLattice = squareLattice;
    exports.swendsenWang = swendsenWang;
    exports.triangularLattice = triangularLattice;
    exports.waterSlabInput = waterSlabInput;
    exports.waterSlabLayout = layout;
    exports.waterSlabLook = waterSlabLook;
    exports.wham = wham;
    exports.wolff = wolff;
    exports.yAveragedKernel = yAveragedKernel;

}));
