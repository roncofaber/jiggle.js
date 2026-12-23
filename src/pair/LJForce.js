import { ljMix }         from '../utils/mixingRules.js';
import { rejectUnknown } from '../utils/validate.js';
import { PairForce }     from './PairForce.js';

// Lennard-Jones 12-6 pair potential with shifted potential (V(rc) = 0).
// f = 24ε/r² [2(σ/r)¹² − (σ/r)⁶], folding 1/r into the unit vector
export class LJForce extends PairForce {
    constructor(options = {}) {
        rejectUnknown('LJForce', options, ['species', 'cutoffMult', 'cutoff', 'minDistMult', 'overrides', 'skin']);
        const { species = {}, cutoffMult = 2.5, cutoff = null, minDistMult = 0.5, overrides = {}, skin = 0 } = options;
        for (const [name, sp] of Object.entries(species)) {
            rejectUnknown(`LJForce species '${name}'`, sp, ['epsilon', 'sigma', 'mass', 'q', 'radius']);
            if (!Number.isFinite(sp.epsilon) || sp.epsilon < 0) throw new RangeError(`LJForce species '${name}': epsilon must be finite and non-negative`);
            if (!Number.isFinite(sp.sigma) || sp.sigma <= 0) throw new RangeError(`LJForce species '${name}': sigma must be finite and positive`);
        }
        super({
            species, overrides, skin, mix: ljMix,
            cutoff: raw => cutoff ?? cutoffMult * raw.sigma,
            entry: (raw, rc) => {
                if (raw.epsilon === 0) return null;
                const minD = minDistMult * raw.sigma;
                // Shifted potential: subtract V(rc) so energy → 0 continuously at cutoff.
                const src  = raw.sigma / rc;
                const src6 = (src * src * src) * (src * src * src);
                return {
                    sigma2:  raw.sigma * raw.sigma,
                    f24:     24 * raw.epsilon,
                    minD2:   minD * minD,
                    V_shift: 4 * raw.epsilon * (src6 * src6 - src6),
                };
            },
        });
    }

    force(p, d2) {
        const d2eff = d2 < p.minD2 ? p.minD2 : d2;
        const sr    = p.sigma2 / d2eff;
        const sr3   = sr * sr * sr;
        const sr6   = sr3 * sr3;
        return p.f24 / d2eff * (2 * sr6 - sr3);
    }

    energy(p, d2) {
        const d2eff = d2 < p.minD2 ? p.minD2 : d2;
        const sr    = p.sigma2 / d2eff;
        const sr3   = sr * sr * sr;
        const sr6   = sr3 * sr3;
        return (p.f24 / 6) * (sr6 - sr3) - p.V_shift; // 4ε[(σ/r)¹²-(σ/r)⁶] - V(rc)
    }
}
