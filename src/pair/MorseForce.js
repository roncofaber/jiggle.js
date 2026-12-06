import { morseMix }      from '../utils/mixingRules.js';
import { rejectUnknown } from '../utils/validate.js';
import { PairForce }     from './PairForce.js';

// Morse pair potential: softer repulsion than LJ, asymmetric well, shifted so V(rc) = 0.
// V(r) = De[(1 - e^{-a(r-re)})² - 1],  F = -dV/dr projected along pair vector
export class MorseForce extends PairForce {
    constructor(options = {}) {
        rejectUnknown('MorseForce', options, ['species', 'cutoffMult', 'cutoff', 'minDistMult', 'overrides', 'skin']);
        const { species = {}, cutoffMult = 4.0, cutoff = null, minDistMult = 0.3, overrides = {}, skin = 0 } = options;
        for (const [name, sp] of Object.entries(species)) rejectUnknown(`MorseForce species '${name}'`, sp, ['De', 're', 'a', 'mass', 'q', 'radius']);
        const morse = (p, d) => { const t = 1 - Math.exp(-p.a * (d - p.re)); return p.De * (t * t - 1); };
        super({
            species, overrides, skin, mix: morseMix,
            cutoff: raw => cutoff ?? raw.re * cutoffMult,
            entry: (raw, rc) => {
                const minD = minDistMult * raw.re;
                return { De: raw.De, re: raw.re, a: raw.a, minD2: minD * minD, a2De: 2 * raw.a * raw.De, shift: morse(raw, rc) };
            },
        });
        this._morse = morse;
    }

    force(p, d2) {
        const d     = Math.sqrt(d2 < p.minD2 ? p.minD2 : d2);
        const eterm = Math.exp(-p.a * (d - p.re));
        return -p.a2De * (1 - eterm) * eterm / d;
    }

    energy(p, d2) {
        return this._morse(p, Math.sqrt(d2 < p.minD2 ? p.minD2 : d2)) - p.shift;
    }
}
