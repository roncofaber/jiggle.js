import { KB, createUnits } from '../utils/units.js';
import { createRng } from '../utils/random.js';
import { positive, positiveInt0 } from '../utils/validate.js';

// A lattice model at a temperature, advanced in sweeps. Internally real units like Simulation: rawEnergy and the
// bias are in kcal/mol; energy(), temperature, setBias and averages() speak the units style.
export class LatticeSimulation {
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
        positive('LatticeSimulation temperature', T);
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
