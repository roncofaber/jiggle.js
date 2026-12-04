// Nosé-Hoover chain thermostat (Martyna, Tuckerman and Klein, Mol. Phys. 87, 1117, 1996): a chain of
// `chain` heat-bath variables, the first coupled to the kinetic energy and each next one to the one below,
// which makes the dynamics ergodic where a single Nosé-Hoover variable is not. Deterministic; samples the
// canonical ensemble. Masses Q1 = Nf kBT tau^2 and Qj = kBT tau^2, with Nf the simulation's degrees of
// freedom; tau (fs) sets the oscillation period, about 2 pi tau.
//
// The chain is propagated at the O slot of BAOAB over dt, split into nRespa sub-steps, each with the
// third-order Suzuki-Yoshida weights, so the velocities are scaled once per step by the accumulated factor.
// energy() is the chain's energy in kcal/mol: kinetic + potential + energy() is conserved.
import { KB, FORCE_CONV } from '../utils/units.js';

const W1 = 1 / (2 - 2 ** (1 / 3));
const YOSHIDA = [W1, 1 - 2 * W1, W1];

export class NoseHooverForce {
    constructor({ temperature = 300, tau = 100, chain = 3, nRespa = 4 } = {}) {
        if (!Number.isInteger(nRespa) || nRespa <= 0) throw new RangeError('nRespa must be a positive integer');
        if (!Number.isInteger(chain) || chain <= 0) throw new RangeError('chain must be a positive integer');
        this.temperature = temperature; // K
        this.tau         = tau;         // fs
        this.nRespa      = nRespa;
        this.eta         = new Float64Array(chain); // chain positions
        this.vEta        = new Float64Array(chain); // chain velocities, 1/fs
        this._G          = new Float64Array(chain);
        this._Q          = new Float64Array(chain);
        this._nf         = 0;
        this._kT         = 0;
        this.isLangevin  = true;
        this.enabled     = false;
    }

    energy() {
        const { eta, vEta, _Q: Q, _nf: nf, _kT: kT } = this;
        let e = nf * kT * eta[0];
        for (let j = 0; j < eta.length; j++) e += 0.5 * Q[j] * vEta[j] * vEta[j] + (j ? kT * eta[j] : 0);
        return e / FORCE_CONV;
    }

    apply(store, sim) {
        const { vx, vy, mass, fixed, count } = store;
        const dt = sim?.dt ?? 1;
        let nFree = 0, ke2 = 0;
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            nFree++;
            ke2 += mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
        }
        const nf = sim?.degreesOfFreedom ? sim.degreesOfFreedom() : 2 * nFree;
        const kT = KB * this.temperature * FORCE_CONV; // amu Å²/fs²
        if (nf === 0) return;
        const { eta, vEta: v, _G: G, _Q: Q } = this, M = eta.length;

        // T = 0 has no thermostat mass: freeze the particles and reset the chain.
        if (kT < 1e-30) {
            for (let i = 0; i < count; i++) if (!fixed[i]) { vx[i] = 0; vy[i] = 0; }
            eta.fill(0); v.fill(0);
            return;
        }

        const tau2 = this.tau * this.tau;
        Q[0] = nf * kT * tau2;
        for (let j = 1; j < M; j++) Q[j] = kT * tau2;
        this._nf = nf;
        this._kT = kT;
        G[0] = (ke2 - nf * kT) / Q[0];
        for (let j = 1; j < M; j++) G[j] = (Q[j - 1] * v[j - 1] * v[j - 1] - kT) / Q[j];

        let scale = 1;
        for (let r = 0; r < this.nRespa; r++) {
            for (const w of YOSHIDA) {
                const h = w * dt / this.nRespa;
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
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            vx[i] *= scale; vy[i] *= scale;
        }
    }
}
