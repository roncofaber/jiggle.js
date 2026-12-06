import { LatticeModel } from './LatticeModel.js';
import { finite } from '../utils/validate.js';

// E = -epsilon sum_<ij> n_i n_j - sum_i (mu + bias_i) n_i, n = 0 or 1 (grand canonical; kawasaki keeps N fixed);
// the order is the coverage.
export class LatticeGasModel extends LatticeModel {
    constructor({ lattice, epsilon, mu = 0 }) {
        super(lattice);
        finite('latticegas epsilon', epsilon);
        finite('latticegas mu', mu);
        this.epsilon = epsilon;
        this.mu = mu;
        this.values = [0, 1];
    }

    pair(a, b) { return -this.epsilon * a * b; }
    site(i, v, bias) { return -(this.mu + bias[i]) * v; }
    propose(state, i) { return 1 - state[i]; }

    order(state) {
        let n = 0;
        for (let i = 0; i < state.length; i++) n += state[i];
        return n / state.length;
    }
}
