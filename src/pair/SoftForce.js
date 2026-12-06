import { rejectUnknown, positive, finite } from '../utils/validate.js';
import { PairForce } from './PairForce.js';

// Soft cosine repulsion, zero at the cutoff: V(r) = A (1 + cos(pi r / rc)), with A mixed geometrically. It stays
// finite at r = 0, so it can push overlapping atoms apart.
export class SoftForce extends PairForce {
    constructor(options = {}) {
        rejectUnknown('SoftForce', options, ['species', 'cutoff', 'overrides', 'skin']);
        const { species = {}, cutoff, overrides = {}, skin = 0 } = options;
        positive('SoftForce cutoff', cutoff);
        for (const [name, sp] of Object.entries(species)) rejectUnknown(`SoftForce species '${name}'`, sp, ['A', 'mass', 'q', 'radius']);
        super({
            species, overrides, skin, cutoff: () => cutoff,
            mix: (a, b) => ({ A: Math.sign(a.A * b.A) * Math.sqrt(Math.abs(a.A * b.A)) }),
            entry: (raw, rc, pair) => {
                rejectUnknown(`SoftForce ${pair}`, raw, ['A', 'mass', 'q', 'radius']);
                finite(`SoftForce ${pair} A`, raw.A);
                return { A: raw.A, k: Math.PI / rc };
            },
        });
    }

    force(p, d2) {
        const r = Math.sqrt(d2);
        return p.A * p.k * Math.sin(p.k * r) / r;
    }

    energy(p, d2) { return p.A * (1 + Math.cos(p.k * Math.sqrt(d2))); }
}
