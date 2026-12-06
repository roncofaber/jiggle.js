import { rejectUnknown, nonNegative, positive, finite } from '../utils/validate.js';
import { PairForce } from './PairForce.js';

// Screened Coulomb (Yukawa) pair potential, shifted so V(rc) = 0: V(r) = A exp(-kappa r) / r, with A mixed
// geometrically.
export class YukawaForce extends PairForce {
    constructor(options = {}) {
        rejectUnknown('YukawaForce', options, ['species', 'kappa', 'cutoff', 'overrides', 'skin']);
        const { species = {}, kappa, cutoff, overrides = {}, skin = 0 } = options;
        nonNegative('YukawaForce kappa', kappa);
        positive('YukawaForce cutoff', cutoff);
        for (const [name, sp] of Object.entries(species)) rejectUnknown(`YukawaForce species '${name}'`, sp, ['A', 'mass', 'q', 'radius']);
        super({
            species, overrides, skin, cutoff: () => cutoff,
            mix: (a, b) => ({ A: Math.sign(a.A * b.A) * Math.sqrt(Math.abs(a.A * b.A)) }),
            entry: (raw, rc, pair) => {
                rejectUnknown(`YukawaForce ${pair}`, raw, ['A', 'mass', 'q', 'radius']);
                finite(`YukawaForce ${pair} A`, raw.A);
                return { A: raw.A, shift: raw.A * Math.exp(-kappa * rc) / rc };
            },
        });
        this.kappa = kappa;
    }

    force(p, d2) {
        const r = Math.sqrt(d2);
        return p.A * Math.exp(-this.kappa * r) * (this.kappa * r + 1) / (d2 * r);
    }

    energy(p, d2) {
        const r = Math.sqrt(d2);
        return p.A * Math.exp(-this.kappa * r) / r - p.shift;
    }
}
