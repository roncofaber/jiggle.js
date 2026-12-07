import { Thermostat } from './Thermostat.js';
import { KB, FORCE_CONV } from '../utils/units.js';

const W1 = 1 / (2 - 2 ** (1 / 3));
const YOSHIDA = [W1, 1 - 2 * W1, W1];

// Nose-Hoover chain (Martyna, Tuckerman and Klein, Mol. Phys. 87, 1117, 1996): `chain` heat-bath variables, the first
// coupled to the kinetic energy of its channels and each next one to the one below, which makes the dynamics ergodic
// where a single variable is not. Deterministic and canonical. Masses Q1 = Nf kBT tau^2 and Qj = kBT tau^2; tau (fs)
// sets the oscillation period, about 2 pi tau. The chain is propagated over the step in nRespa sub-steps (more when it is driven hard) with the
// third-order Suzuki-Yoshida weights, so the velocities are scaled once per step by the accumulated factor.
// The energy it exchanges is stored in the chain, reservoir(), rather than counted as heat.
export class NoseHooverChainThermostat extends Thermostat {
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
