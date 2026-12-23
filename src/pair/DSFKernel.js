import { COULOMB_K } from '../utils/units.js';
export function erfc(x) {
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
export function tableSizeFor(cutoff, where, { size = 16384, rc2 = 400 } = {}) {
    const n = Math.max(size, Math.ceil(cutoff * cutoff / rc2 * size));
    if (n > MAX_SIZE) throw new RangeError(`${where}: a cutoff of ${cutoff} needs a table of ${n} entries for accurate forces, more than the ${MAX_SIZE} allowed; use a cutoff of at most ${Math.floor(Math.sqrt(MAX_SIZE / size * rc2))}, or give tableSize`);
    return n;
}

// Damped shifted force 1/r Coulomb (Fennell and Gezelter, J. Chem. Phys. 124, 234104, 2006):
// U(r) = C [erfc(a r)/r - erfc(a rc)/rc + F(rc) (r - rc)], zero energy and force at rc.
// Energy and force/r are tabulated against r^2 with zeroed tails, so a pair loop needs no sqrt or erfc and no cutoff branch.
export class DSFKernel {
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
