import { LatticeModel } from './LatticeModel.js';
import { finite } from '../utils/validate.js';

// E = -J sum_<ij> s_i s_j - sum_i (h + bias_i) s_i, s = +-1; the order is the magnetisation per site.
export class IsingModel extends LatticeModel {
    constructor({ lattice, J, h = 0 }) {
        super(lattice);
        finite('ising J', J);
        finite('ising h', h);
        this.J = J;
        this.h = h;
        this.values = [-1, 1];
        this.clusterMoves = true;
    }

    pair(a, b) { return -this.J * a * b; }
    site(i, v, bias) { return -(this.h + bias[i]) * v; }
    propose(state, i) { return -state[i]; }

    order(state) {
        let m = 0;
        for (let i = 0; i < state.length; i++) m += state[i];
        return m / state.length;
    }
}
