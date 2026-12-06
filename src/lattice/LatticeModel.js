// A lattice Hamiltonian split into a bond energy pair(a, b) and a site energy site(i, v, bias), where bias is the
// per-site field array of the simulation. Subclasses define those two, values (the site states) and order(state);
// propose(state, i, random) defaults to a uniformly chosen other value.
export class LatticeModel {
    constructor(lattice) {
        this.lattice = lattice;
    }

    propose(state, i, random) {
        const { values } = this;
        const k = values.indexOf(state[i]);
        return values[(k + 1 + Math.floor(random() * (values.length - 1))) % values.length];
    }

    // Energy change when site i takes the value v.
    delta(state, i, v, bias) {
        const { offsets, neighbors } = this.lattice;
        const s = state[i];
        let d = this.site(i, v, bias) - this.site(i, s, bias);
        for (let k = offsets[i], end = offsets[i + 1]; k < end; k++) {
            const t = state[neighbors[k]];
            d += this.pair(v, t) - this.pair(s, t);
        }
        return d;
    }

    energy(state, bias) {
        const { offsets, neighbors, count } = this.lattice;
        let bonds = 0, sites = 0;
        for (let i = 0; i < count; i++) {
            sites += this.site(i, state[i], bias);
            for (let k = offsets[i], end = offsets[i + 1]; k < end; k++) bonds += this.pair(state[i], state[neighbors[k]]);
        }
        return sites + bonds / 2;
    }
}
