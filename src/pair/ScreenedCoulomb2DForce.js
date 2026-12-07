import { checkCutoff } from '../boundary/wrap.js';
import { besselK0, besselK1 } from '../utils/bessel.js';
import { Force } from '../force/Force.js';

// 2D screened Coulomb: U = C qi qj K0(r/lambda), shifted-force at rc.
// Force/r is tabulated against r^2, so the pair loop has no sqrt or Bessel call.
export class ScreenedCoulomb2DForce extends Force {
    constructor({ coupling, lambda, rcMult = 4, rMin = 1.5, tableSize = 4096 }) {
        super();
        this.C      = coupling;
        this.lambda = lambda;
        this.rc     = rcMult * lambda;
        this.rc2    = this.rc * this.rc;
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
        this.sites  = [];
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
        const { x, y, charge, count } = store;
        const sites = this.sites;
        sites.length = 0;
        for (let i = 0; i < count; i++) if (charge[i] !== 0) sites.push(i);

        const bc        = sim.boundary;
        const periodic  = bc?.isPeriodic ?? false;
        const periodicX = bc?.periodicX ?? periodic;
        const periodicY = bc?.periodicY ?? periodic;
        const nx        = Math.max(1, Math.floor(sim.width / this.rc));
        const ny        = Math.max(1, Math.floor(sim.height / this.rc));
        const cellW     = sim.width / nx;
        const cellH     = sim.height / ny;

        if ((periodicX && nx < 3) || (periodicY && ny < 3)) {
            for (let a = 0; a < sites.length; a++) {
                for (let b = a + 1; b < sites.length; b++) pair(sites[a], sites[b]);
            }
            return;
        }

        if (!this._head || this._head.length !== nx * ny) this._head = new Int32Array(nx * ny);
        if (!this._next || this._next.length < count) this._next = new Int32Array(count);
        const head = this._head.fill(-1), next = this._next;
        const cx = i => Math.min(nx - 1, Math.max(0, (x[i] / cellW) | 0));
        const cy = i => Math.min(ny - 1, Math.max(0, (y[i] / cellH) | 0));
        for (const i of sites) {
            const c = cx(i) * ny + cy(i);
            next[i] = head[c];
            head[c] = i;
        }

        for (const i of sites) {
            const ci = cx(i), cj = cy(i);
            for (let ox = -1; ox <= 1; ox++) {
                let ax = ci + ox;
                if (periodicX) ax = (ax + nx) % nx;
                else if (ax < 0 || ax >= nx) continue;
                for (let oy = -1; oy <= 1; oy++) {
                    let ay = cj + oy;
                    if (periodicY) ay = (ay + ny) % ny;
                    else if (ay < 0 || ay >= ny) continue;
                    for (let j = head[ax * ny + ay]; j !== -1; j = next[j]) {
                        if (j > i) pair(i, j);
                    }
                }
            }
        }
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
