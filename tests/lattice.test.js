import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createLattice, IsingModel, LatticeModel, LatticeSimulation, squareLattice, wolff } from '../src/index.js';

const ONSAGER_T2 = { order: 0.9113, energyPerSite: -1.7455 };

for (const style of ['metropolis', 'wolff']) {
    test(`square Ising at T = 2 with ${style} matches Onsager`, () => {
        const mc = createLattice({
            units: 'lj', lattice: { style: 'sq', nx: 32, ny: 32 }, model: { style: 'ising', J: 1 },
            sweep: { style }, temperature: 2, init: { style: 'uniform', value: 1 }, seed: 3,
        });
        mc.run(300);
        for (let k = 0; k < 3000; k++) { mc.run(1); mc.sample(); }
        const a = mc.averages();
        assert.ok(Math.abs(a.order - ONSAGER_T2.order) < 0.02, `<|m|> = ${a.order}`);
        assert.ok(Math.abs(a.energy / mc.lattice.count - ONSAGER_T2.energyPerSite) < 0.02, `<E>/N = ${a.energy / mc.lattice.count}`);
    });
}

// Boltzmann averages of E/N and |order| by enumerating every state of a small lattice.
function exactAverages(mc) {
    const n = mc.lattice.count, { values } = mc.model, q = values.length, s = new Int8Array(n), kT = mc.temperature;
    let z = 0, e = 0, m = 0;
    for (let c = 0; c < q ** n; c++) {
        for (let i = 0, r = c; i < n; i++, r = Math.floor(r / q)) s[i] = values[r % q];
        const E = mc.model.energy(s, mc.bias), w = Math.exp(-E / kT);
        z += w; e += w * E / n; m += w * Math.abs(mc.model.order(s));
    }
    return { energy: e / z, order: m / z };
}

const SMALL = [
    [{ style: 'ising', J: 1, h: 0.1 }, { style: 'sq', nx: 4, ny: 4 }, 2.6, ['metropolis', 'glauber', 'wolff', 'swendsen-wang']],
    [{ style: 'potts', q: 3, J: 1, h: 0.2 }, { style: 'sq', nx: 3, ny: 3 }, 1.2, ['metropolis', 'wolff', 'swendsen-wang']],
    [{ style: 'latticegas', epsilon: 1, mu: -1.5 }, { style: 'tri', nx: 3, ny: 4 }, 1, ['metropolis']],
];
for (const [model, lattice, temperature, styles] of SMALL) for (const style of styles) {
    test(`${style} samples the exact distribution of a small ${model.style} lattice in a field`, () => {
        const mc = createLattice({ units: 'lj', lattice, model, sweep: { style }, temperature, seed: 5 });
        const exact = exactAverages(mc);
        mc.run(100);
        for (let k = 0; k < 50000; k++) { mc.run(1); mc.sample(); }
        const a = mc.averages(), n = mc.lattice.count;
        assert.ok(Math.abs(a.energy / n - exact.energy) < 0.02, `E/N ${a.energy / n} vs ${exact.energy}`);
        assert.ok(Math.abs(a.order - exact.order) < 0.01, `|order| ${a.order} vs ${exact.order}`);
    });
}

const MODELS = { ising: { J: 1, h: 0.2 }, potts: { q: 4, J: 1, h: 0.3 }, latticegas: { epsilon: 1, mu: -2 } };
const SWEEPS = { ising: ['metropolis', 'glauber', 'wolff', 'swendsen-wang', 'kawasaki'], potts: ['metropolis', 'glauber', 'wolff', 'swendsen-wang', 'kawasaki'], latticegas: ['metropolis', 'glauber', 'kawasaki'] };
test('the energy kept by the moves equals the recomputed energy for every model, lattice and sweep', () => {
    for (const [name, coeffs] of Object.entries(MODELS)) for (const lattice of ['sq', 'tri', 'hex']) for (const style of SWEEPS[name]) {
        const mc = createLattice({ units: 'lj', lattice: { style: lattice, nx: 8, ny: 8 }, model: { style: name, ...coeffs }, sweep: { style }, temperature: 1.5, seed: 2 });
        mc.run(20);
        mc.setBias(i => Math.sin(i));
        mc.temperature = 0.8;
        mc.run(20);
        const exact = mc.model.energy(mc.state, mc.bias);
        assert.ok(Math.abs(mc.energy() - exact) < 1e-9 * Math.max(1, Math.abs(exact)), `${name} ${lattice} ${style}: ${mc.energy()} vs ${exact}`);
    }
});

test('kawasaki conserves the order exactly', () => {
    for (const [name, coeffs] of Object.entries(MODELS)) {
        const mc = createLattice({ units: 'lj', lattice: { style: 'tri', nx: 8, ny: 8 }, model: { style: name, ...coeffs }, sweep: { style: 'kawasaki' }, temperature: 1, init: name === 'potts' ? { style: 'random' } : { style: 'random', fraction: 0.3 }, seed: 4 });
        const counts = () => mc.model.values.map(v => mc.state.filter(s => s === v).length).join();
        const before = counts();
        mc.run(50);
        assert.equal(counts(), before, name);
    }
});

for (const [style, z] of [['sq', 4], ['tri', 6], ['hex', 3]]) {
    test(`${style} lattice has ${z} distinct, mutual neighbours one spacing away, across the periodic edges`, () => {
        const { lattice: L } = createLattice({ units: 'lj', lattice: { style, nx: 4, ny: 4, spacing: 1.5 }, model: { style: 'ising', J: 1 }, sweep: { style: 'metropolis' }, temperature: 1, seed: 1 });
        const nbrs = i => [...L.neighbors.subarray(L.offsets[i], L.offsets[i + 1])];
        for (let i = 0; i < L.count; i++) {
            const n = nbrs(i);
            assert.equal(new Set(n).size, z, `site ${i}: ${n}`);
            for (const j of n) {
                assert.notEqual(j, i);
                assert.ok(nbrs(j).includes(i), `${j} does not list ${i}`);
                let dx = Math.abs(L.x[i] - L.x[j]); dx = Math.min(dx, L.width - dx);
                let dy = Math.abs(L.y[i] - L.y[j]); dy = Math.min(dy, L.height - dy);
                assert.ok(Math.abs(Math.hypot(dx, dy) - 1.5) < 1e-9, `${i}-${j} at ${Math.hypot(dx, dy)}`);
            }
        }
    });
}

test('wolff refuses a model whose bond energy is not Potts-like', () => {
    class Spin1 extends LatticeModel {
        constructor(lattice) { super(lattice); this.values = [-1, 0, 1]; }
        pair(a, b) { return -a * b; }
        site() { return 0; }
        order() { return 0; }
    }
    assert.throws(() => wolff({}, { model: new Spin1(squareLattice({ nx: 4, ny: 4 })) }), /wolff/);
});

test('a model whose values do not fit the int8 state throws', () => {
    const model = new IsingModel({ lattice: squareLattice({ nx: 4, ny: 4 }), J: 1 });
    model.values = [-0.5, 0.5];
    assert.throws(() => new LatticeSimulation({ model, sweep: () => {}, temperature: 1, state: new Array(16).fill(0.5) }), /integers/);
});

test('wolff refuses an antiferromagnetic coupling', () => {
    assert.throws(() => createLattice({ units: 'lj', lattice: { style: 'sq', nx: 8, ny: 8 }, model: { style: 'ising', J: -1 }, sweep: { style: 'wolff' }, temperature: 1 }), /wolff/);
});
