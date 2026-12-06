import { positiveInt } from '../utils/validate.js';

// Sweep styles: make(params, { model }) returns sweep(sim), which attempts as many moves as there are sites and
// adds the energy change of every accepted move to sim.rawEnergy. Single-site sweeps are marked partial and take a
// move count, so a sweep can be split into parts, and they honour sim.heat, a per-site temperature factor.

// One sweep of single-site moves accepted with accept(dE/kT, random).
const singleSite = accept => () => Object.assign((sim, moves = sim.state.length) => {
    const { state, bias, model, random, heat } = sim;
    const n = state.length, beta = 1 / sim.kT;
    let e = 0;
    for (let k = 0; k < moves; k++) {
        const i = Math.floor(random() * n);
        const v = model.propose(state, i, random);
        const d = model.delta(state, i, v, bias);
        if (accept((heat ? beta / heat[i] : beta) * d, random)) { state[i] = v; e += d; }
    }
    sim.rawEnergy += e;
}, { partial: true });

export const metropolis = singleSite((x, random) => x <= 0 || random() < Math.exp(-x));
export const glauber = singleSite((x, random) => random() < 1 / (1 + Math.exp(x)));

// Kawasaki exchange: a random site swaps its value with a random neighbour, with Metropolis acceptance (at the mean
// heat of the two sites), so the number of sites in each state stays fixed.
export function kawasaki() {
    return Object.assign((sim, moves = sim.state.length) => {
        const { state, bias, model, random, heat } = sim;
        const { offsets, neighbors } = model.lattice;
        const n = state.length, beta = 1 / sim.kT;
        let e = 0;
        for (let k = 0; k < moves; k++) {
            const i = Math.floor(random() * n);
            const j = neighbors[offsets[i] + Math.floor(random() * (offsets[i + 1] - offsets[i]))];
            const si = state[i], sj = state[j];
            if (si === sj) continue;
            const d1 = model.delta(state, i, sj, bias);
            state[i] = sj;
            const d = d1 + model.delta(state, j, si, bias);
            const b = heat ? 2 * beta / (heat[i] + heat[j]) : beta;
            if (d <= 0 || random() < Math.exp(-b * d)) { state[j] = si; e += d; }
            else state[i] = si;
        }
        sim.rawEnergy += e;
    }, { partial: true });
}

// Cluster moves need a bond energy that depends only on whether the two states match; returns the energy cost of
// breaking a matched bond, pair(a, b) - pair(a, a), which must be >= 0.
function bondGap(style, model) {
    const { values } = model, same = model.pair(values[0], values[0]), other = model.pair(values[0], values[1]);
    for (const a of values) for (const b of values) {
        if (model.pair(a, b) !== (a === b ? same : other)) throw new RangeError(`sweep '${style}' needs a bond energy that depends only on whether the two states match (ising, potts); ${model.constructor.name} has pair(${a}, ${b}) = ${model.pair(a, b)}`);
    }
    if (other < same) throw new RangeError(`sweep '${style}' needs a ferromagnetic coupling (J >= 0)`);
    return other - same;
}

// Wolff clusters grow over bonds alone (the model's pair must be Potts-like and its propose symmetric), with p = 1 - exp(-(pair(a, b) - pair(a, a))/kT); the flip is then accepted
// with the Metropolis probability of the site energies, which keeps fields and the bias exact. One sweep is a fixed
// number of clusters: stopping once the flipped sites reach N would sample size-biased states.
export function wolff({ clusters = 1 }, { model }) {
    positiveInt("sweep 'wolff' clusters", clusters);
    bondGap('wolff', model);
    const n = model.lattice.count;
    const mark = new Int32Array(n), members = new Int32Array(n);
    let stamp = 0;
    return sim => {
        const { state, bias, random } = sim;
        const { offsets, neighbors } = model.lattice;
        const kT = sim.kT;
        let e = 0;
        for (let c = 0; c < clusters; c++) {
            const seed = Math.floor(random() * n);
            const old = state[seed], nv = model.propose(state, seed, random);
            const p = 1 - Math.exp(-(model.pair(old, nv) - model.pair(old, old)) / kT);
            if (++stamp === 0x7fffffff) { mark.fill(0); stamp = 1; }
            mark[seed] = stamp; members[0] = seed;
            let size = 1, dField = 0;
            for (let q = 0; q < size; q++) {
                const i = members[q];
                dField += model.site(i, nv, bias) - model.site(i, old, bias);
                for (let k = offsets[i], end = offsets[i + 1]; k < end; k++) {
                    const j = neighbors[k];
                    if (mark[j] !== stamp && state[j] === old && random() < p) { mark[j] = stamp; members[size++] = j; }
                }
            }
            if (dField > 0 && random() >= Math.exp(-dField / kT)) continue;
            for (let q = 0; q < size; q++) {
                const i = members[q];
                e += model.delta(state, i, nv, bias);
                state[i] = nv;
            }
        }
        sim.rawEnergy += e;
    };
}

// Swendsen-Wang: bonds between matching neighbours are kept with p = 1 - exp(-gap/kT), and every cluster they join
// takes a new value drawn with weights exp(-(sum of its site energies)/kT), so fields and the bias are exact and one
// sweep resamples all N sites at any temperature.
export function swendsenWang(params, { model }) {
    const gap = bondGap('swendsen-wang', model);
    const n = model.lattice.count, q = model.values.length;
    const parent = new Int32Array(n), weight = new Float64Array(n * q), choice = new Int32Array(n);
    const find = i => {
        while (parent[i] !== i) { parent[i] = parent[parent[i]]; i = parent[i]; }
        return i;
    };
    return sim => {
        const { state, bias, random } = sim;
        const { offsets, neighbors } = model.lattice;
        const { values } = model;
        const kT = sim.kT, p = 1 - Math.exp(-gap / kT);
        for (let i = 0; i < n; i++) parent[i] = i;
        for (let i = 0; i < n; i++) {
            for (let k = offsets[i], end = offsets[i + 1]; k < end; k++) {
                const j = neighbors[k];
                if (j > i && state[j] === state[i] && random() < p) {
                    const a = find(i), b = find(j);
                    if (a !== b) parent[a] = b;
                }
            }
        }
        weight.fill(0);
        for (let i = 0; i < n; i++) {
            const r = find(i) * q;
            for (let v = 0; v < q; v++) weight[r + v] += model.site(i, values[v], bias);
        }
        for (let i = 0; i < n; i++) {
            if (parent[i] !== i) continue;
            const r = i * q;
            let min = Infinity, total = 0;
            for (let v = 0; v < q; v++) min = Math.min(min, weight[r + v]);
            for (let v = 0; v < q; v++) total += (weight[r + v] = Math.exp(-(weight[r + v] - min) / kT));
            let u = random() * total, v = 0;
            while (v < q - 1 && (u -= weight[r + v]) >= 0) v++;
            choice[i] = values[v];
        }
        let e = 0;
        for (let i = 0; i < n; i++) {
            const v = choice[find(i)];
            if (v !== state[i]) { e += model.delta(state, i, v, bias); state[i] = v; }
        }
        sim.rawEnergy += e;
    };
}
