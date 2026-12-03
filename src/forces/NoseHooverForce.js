// Nosé-Hoover thermostat - deterministic extended-system thermostat.
// Adds a heat-bath degree of freedom xi (friction, 1/fs) coupled to the kinetic
// energy. Produces the correct canonical ensemble while preserving deterministic
// dynamics. Parameterised by relaxation time tau (fs);
// thermostat mass Q = N_f · kBT · tau².
//
// Integration: v-NHVE at the O slot of BAOAB -
//   1. scale v by exp(-xi · dt/2)
//   2. recompute KE, then xi += dt · (2·KE − N_f·kBT_amu) / Q
//   3. scale v by exp(-xi · dt/2)
//
// Stability: xi is clamped to ±10/tau after each update.  In equilibrium
// |xi| ~ O(1/tau), so the clamp has a ≥10× margin and never activates;
// during transients (LJ blow-up, cold start) it bounds the velocity scaling
// per half-sub-step to exp(10·dts/(2·tau)) ≈ 1 + small, preventing the
// freeze cycle where xi → ±∞ zeros all velocities for thousands of steps.
//
// Parameters:
//   temperature  - target temperature in Kelvin
//   tau          - relaxation time in fs; characteristic oscillation period ≈ 2π·tau
//   nRespa       - number of NH sub-steps per O slot (default 4); more sub-steps keep
//                  each velocity scaling small and prevent runaway when xi is large.
import { KB, FORCE_CONV } from '../utils/units.js';

export class NoseHooverForce {
    constructor({ temperature = 300, tau = 100, nRespa = 4 } = {}) {
        if (!Number.isInteger(nRespa) || nRespa <= 0) {
            throw new RangeError('nRespa must be a positive integer');
        }
        this.temperature = temperature; // K
        this.tau         = tau;         // fs
        this.nRespa      = nRespa;
        this.xi          = 0;           // thermostat friction, 1/fs
        this.isLangevin  = true;
        this.enabled     = false;
    }

    apply(store, sim) {
        const { vx, vy, mass, fixed, count } = store;
        const dt = sim?.dt ?? 1;
        let nFree = 0;
        for (let i = 0; i < count; i++) if (!fixed[i]) nFree++;
        const Nf    = 2 * nFree;                           // DOF in 2D
        const kBT_a = KB * this.temperature * FORCE_CONV; // kBT in [amu·Å²/fs²]
        if (Nf === 0) return;

        // T = 0: freeze all velocities and reset xi; Q = 0 would cause NaN otherwise.
        if (kBT_a < 1e-30) {
            this.xi = 0;
            for (let i = 0; i < count; i++) {
                if (fixed[i]) continue;
                vx[i] = 0; vy[i] = 0;
            }
            return;
        }

        const Q      = Nf * kBT_a * this.tau * this.tau;  // thermostat mass [amu·Å²]
        const n      = this.nRespa;
        const dts    = dt / n;                             // sub-step size
        const xiMax  = 10 / this.tau;                      // runaway guard; equilibrium |xi| << xiMax

        // Clamp any xi that arrived in a bad state before the first sub-step.
        if (this.xi >  xiMax) this.xi =  xiMax;
        if (this.xi < -xiMax) this.xi = -xiMax;

        // v-NHVE with nRespa sub-steps: keeps each half-step scaling exp(±|xi|·dts/2)
        // small and prevents the single-step runaway that occurs when xi is large.
        for (let r = 0; r < n; r++) {
            const s1 = Math.exp(-this.xi * 0.5 * dts);
            for (let i = 0; i < count; i++) {
                if (fixed[i]) continue;
                vx[i] *= s1; vy[i] *= s1;
            }

            let KE = 0;
            for (let i = 0; i < count; i++) {
                if (fixed[i]) continue;
                KE += 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
            }
            this.xi += dts * (2 * KE - Nf * kBT_a) / Q;
            if (this.xi >  xiMax) this.xi =  xiMax;
            if (this.xi < -xiMax) this.xi = -xiMax;

            const s2 = Math.exp(-this.xi * 0.5 * dts);
            for (let i = 0; i < count; i++) {
                if (fixed[i]) continue;
                vx[i] *= s2; vy[i] *= s2;
            }
        }
    }
}
