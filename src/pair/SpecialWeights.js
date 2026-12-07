import { SpecialPairs } from '../core/SpecialPairs.js';
import { Topology }     from '../core/Topology.js';

// The special pairs a pair force weights: a fixed SpecialPairs with its weights, or a Topology followed on every call
// (its special() snapshot and its weights). w[key] holds the weights by level, [1, w12, w13, w14, 0]; the first key
// decides whether anything is weighted.
export class SpecialWeights {
    constructor(keys) {
        this.keys = keys;
        this.special = null;
        this.topology = null;
        this.w = null;
    }

    set(where, special, weights) {
        this.topology = special instanceof Topology ? special : null;
        if (this.topology) weights = special.weights;
        this.special = this.topology ? null : special;
        this.w = special ? Object.fromEntries(this.keys.map(k => [k, [1, ...SpecialPairs.checkWeights(`${where} ${k}`, weights[k]), 0]])) : null;
    }

    // The snapshot for this call; none while the topology has nothing to weight, or (with every weight 1) nothing to
    // leave out, so the loops take the path without a lookup per pair.
    now() {
        const top = this.topology;
        if (!top) return this.special;
        const special = top.special(), weights = top.weights, first = weights[this.keys[0]];
        if (!special || (top.rigidAtoms === 0 && first[0] === 1 && first[1] === 1 && first[2] === 1)) return null;
        for (const k of this.keys) { const from = weights[k], to = this.w[k]; to[1] = from[0]; to[2] = from[1]; to[3] = from[2]; }
        return special;
    }
}
