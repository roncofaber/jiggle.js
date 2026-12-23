import { rejectUnknown } from '../utils/validate.js';
import { RestraintForce } from './RestraintForce.js';
import { runsLoopsOf } from '../force/BondedForce.js';
import { HarmonicBondForce } from '../bond/HarmonicBondForce.js';
import { FENEBondForce } from '../bond/FENEBondForce.js';
import { HarmonicAngleForce } from '../angle/HarmonicAngleForce.js';
import { TrigonalForce } from '../angle/TrigonalForce.js';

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
export class Switch {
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
