import { Group } from '../core/Group.js';
import { Thermostat } from '../thermostat/Thermostat.js';
import { VelocityLimit } from './VelocityLimit.js';
import { VelocityVerletIntegrator } from '../integrate/VelocityVerletIntegrator.js';
import { createRng } from '../utils/random.js';
import { rejectUnknown } from '../utils/validate.js';
import { KB } from '../utils/units.js';

const CHOICES = ['one', 'all'];
const EVENTS = ['react', 'reject'];
const positive = (where, v) => {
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
export class Reaction {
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
        return { temperature: positive('Reaction metropolis: temperature', temperature), offset };
    }

    static _stabilize(s) {
        if (!s || typeof s !== 'object') throw new TypeError('Reaction: stabilize must be { steps, maxDisplacement, thermostat }');
        rejectUnknown('Reaction stabilize', s, ['steps', 'maxDisplacement', 'thermostat']);
        const { steps, maxDisplacement, thermostat = null } = s;
        if (!Number.isInteger(steps) || steps <= 0) throw new RangeError(`Reaction stabilize: steps must be a positive integer, got ${steps}`);
        return { steps, maxDisplacement: positive('Reaction stabilize: maxDisplacement', maxDisplacement), thermostat: thermostat === null ? null : fn('Reaction stabilize: thermostat', thermostat) };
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
