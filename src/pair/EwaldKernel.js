import { erfc, tableSizeFor } from './DSFKernel.js';
import { COULOMB_K } from '../utils/units.js';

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
export class EwaldKernel {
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
