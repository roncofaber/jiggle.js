import { rejectUnknown, positive, nonNegative, finite } from '../utils/validate.js';
import { PairForce } from './PairForce.js';

// Buckingham pair potential, shifted so V(rc) = 0: V(r) = A exp(-r/rho) - C/r^6. It has no mixing rule, so every
// pair of different species must be given in overrides.
export class BuckinghamForce extends PairForce {
    constructor(options = {}) {
        rejectUnknown('BuckinghamForce', options, ['species', 'cutoff', 'overrides', 'skin']);
        const { species = {}, cutoff, overrides = {}, skin = 0 } = options;
        positive('BuckinghamForce cutoff', cutoff);
        for (const [name, sp] of Object.entries(species)) rejectUnknown(`BuckinghamForce species '${name}'`, sp, ['A', 'rho', 'C', 'mass', 'q', 'radius']);
        const U = (p, r) => p.A * Math.exp(-r / p.rho) - p.C / r ** 6;
        super({
            species, overrides, skin, cutoff: () => cutoff,
            mix: (a, b, na, nb) => {
                if (na === nb) return a;
                throw new RangeError(`BuckinghamForce: the '${na}-${nb}' pair has no mixing rule; give it explicitly`);
            },
            entry: (raw, rc, pair) => {
                const where = `BuckinghamForce ${pair}`;
                rejectUnknown(where, raw, ['A', 'rho', 'C', 'mass', 'q', 'radius']);
                finite(`${where} A`, raw.A); positive(`${where} rho`, raw.rho); nonNegative(`${where} C`, raw.C);
                return { A: raw.A, rho: raw.rho, C: raw.C, shift: U(raw, rc) };
            },
        });
        this._U = U;
    }

    force(p, d2) {
        const r = Math.sqrt(d2);
        return (p.A / p.rho * Math.exp(-r / p.rho) - 6 * p.C / (d2 * d2 * d2 * r)) / r;
    }

    energy(p, d2) { return this._U(p, Math.sqrt(d2)) - p.shift; }
}
