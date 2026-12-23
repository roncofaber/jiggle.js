import { checkCutoff } from '../boundary/wrap.js';
import { besselK0, besselK1 } from '../utils/bessel.js';
import { tableSizeFor } from './DSFKernel.js';
import { VerletList } from './VerletList.js';
import { Force } from '../force/Force.js';

// 2D screened Coulomb: U = C qi qj K0(r/lambda), shifted-force at rc.
// Force/r is tabulated against r^2, so the pair loop has no sqrt or Bessel call; past a cutoff of 24 the default table
// grows with its square, so that the force stays the gradient of the energy.
export class ScreenedCoulomb2DForce extends Force {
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
