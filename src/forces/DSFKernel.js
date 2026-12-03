export function erfc(x) {
    if (x < 0) return 2 - erfc(-x);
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

export const COULOMB_K = 332.0637;

// Damped shifted force 1/r Coulomb (Fennell and Gezelter, J. Chem. Phys. 124, 234104, 2006):
// U(r) = C [erfc(a r)/r - erfc(a rc)/rc + F(rc) (r - rc)], zero energy and force at rc.
// Energy and force/r are tabulated against r^2 with zeroed tails, so a pair loop needs no sqrt or erfc and no cutoff branch.
export class DSFKernel {
    constructor({ cutoff = 6, alpha = 2 / cutoff, coupling = COULOMB_K, tableSize = 16384, rMin = 0.3 } = {}) {
        if (!Number.isFinite(cutoff) || cutoff <= 0) throw new RangeError('cutoff must be finite and positive');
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
        this.probeSkip = null;
        this.probeKernel = null;
        this.probeLiquidScale = 1;
        this.probeStiffness = 2;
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

    // probe = { x, y, q, sigma }: Coulomb on every charged site from probeKernel (this kernel when unset), soft repulsion on every site not in probeSkip (probeSkip sites, the gold, also keep the full probe charge when probeLiquidScale scales the rest).
    applyProbe(store, sim) {
        const p = this.probe;
        if (!p) return;
        const { x, y, fx, fy, charge, count } = store;
        const H = sim.height;
        const rep = Math.max(p.sigma, 0), skip = this.probeSkip;
        const pk = this.probeKernel ?? this, pc2 = pk.rc2;
        const reach = Math.max(pk.rc, rep);
        for (let i = 0; i < count; i++) {
            const dx = x[i] - p.x;
            if (dx > reach || dx < -reach) continue;
            let dy = y[i] - p.y;
            dy -= H * Math.round(dy / H);
            const d2 = dx * dx + dy * dy;
            if (charge[i] !== 0 && d2 < pc2) {
                const f = (skip && skip[i] ? 1 : this.probeLiquidScale) * charge[i] * p.q * pk.fOverR(d2);
                fx[i] += f * dx; fy[i] += f * dy;
            }
            if (d2 < rep * rep && !(skip && skip[i])) {
                const d = Math.sqrt(d2) || 0.1;
                const f = this.probeStiffness * (rep - d) / d;
                fx[i] += f * dx; fy[i] += f * dy;
            }
        }
    }
}
