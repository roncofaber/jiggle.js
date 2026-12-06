import { LatticeModel } from './LatticeModel.js';
import { finite } from '../utils/validate.js';

// E = -J sum_<ij> delta(s_i, s_j) - sum_i (h + bias_i) delta(s_i, 0), s = 0 .. q-1; the order is
// (q max_k N_k / N - 1)/(q - 1), 0 when disordered and 1 when every site shares one state.
export class PottsModel extends LatticeModel {
    constructor({ lattice, q, J, h = 0 }) {
        super(lattice);
        if (!Number.isInteger(q) || q < 2 || q > 127) throw new RangeError(`potts q must be an integer from 2 to 127, got ${q}`);
        finite('potts J', J);
        finite('potts h', h);
        this.q = q;
        this.J = J;
        this.h = h;
        this.values = Array.from({ length: q }, (_, k) => k);
        this.clusterMoves = true;
        this._counts = new Int32Array(q);
    }

    pair(a, b) { return a === b ? -this.J : 0; }
    site(i, v, bias) { return v === 0 ? -(this.h + bias[i]) : 0; }

    order(state) {
        const counts = this._counts.fill(0);
        for (let i = 0; i < state.length; i++) counts[state[i]]++;
        let max = 0;
        for (const c of counts) if (c > max) max = c;
        return (this.q * max / state.length - 1) / (this.q - 1);
    }
}
