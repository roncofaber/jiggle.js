import test from 'node:test';
import assert from 'node:assert/strict';
import { ParticleStore, DSFKernel, createRng, RadialDistribution, MeanSquaredDisplacement, yAveragedKernel, potentialProfile, wham, harmonicRestraint } from '../src/index.js';

test('the y-averaged kernel matches a direct quadrature over the two bins and y', () => {
    const kernel = new DSFKernel({ cutoff: 6, alpha: 0.2 }), bin = 0.5, height = 30;
    const table = yAveragedKernel(kernel, { bin, height });
    assert.equal(table.length, 13);
    const direct = m => {
        const n = 40, ny = 6000, dy = 12 / ny;
        let sum = 0;
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
            const dx = (m + (i + 0.5) / n - (j + 0.5) / n) * bin;
            for (let k = 0; k < ny; k++) { const y = -6 + (k + 0.5) * dy; sum += kernel.energyR2(dx * dx + y * y) * dy; }
        }
        return sum / (n * n * height);
    };
    for (const m of [0, 1, 3, 8]) {
        const tol = m < 2 ? 0.02 : 1e-3;
        assert.ok(Math.abs(table[m] / direct(m) - 1) < tol, `m ${m}: ${table[m]} against ${direct(m)}`);
    }
    const phi = potentialProfile(Float64Array.of(0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0), table);
    assert.deepEqual([phi[0], phi[2], phi[15]], [table[2], table[0], table[13] ?? 0]);
});

test('the radial distribution of uniform points is one, inside a slab region', () => {
    const rng = createRng(5), store = new ParticleStore(3000), width = 80, height = 50;
    for (let i = 0; i < 3000; i++) store.add({ x: rng.random() * width, y: rng.random() * height });
    const all = Int32Array.from({ length: 3000 }, (_, i) => i);
    const rdf = new RadialDistribution({ rMax: 6, bin: 0.5, height, region: [10, 70] });
    rdf.sample(store, all, all);
    const g = rdf.g;
    assert.equal(rdf.r.length, 12);
    for (let k = 2; k < g.length; k++) assert.ok(Math.abs(g[k] - 1) < 0.1, `g(${rdf.r[k]}) = ${g[k]}`);
    const mean = g.slice(4).reduce((a, b) => a + b) / (g.length - 4);
    assert.ok(Math.abs(mean - 1) < 0.02, `mean g ${mean}`);
});

test('the mean squared displacement of ballistic particles is v^2 t^2 across a periodic y', () => {
    const store = new ParticleStore(2), height = 10;
    store.add({ x: 1, y: 9 }); store.add({ x: 5, y: 1 });
    const msd = new MeanSquaredDisplacement({ maxLag: 6, height });
    const v = [[0.5, 1.5], [-0.2, -2.5]];
    for (let t = 0; t < 20; t++) {
        msd.sample(store, [0, 1]);
        for (let i = 0; i < 2; i++) { store.x[i] += v[i][0]; store.y[i] = ((store.y[i] + v[i][1]) % height + height) % height; }
    }
    const v2 = (0.5 ** 2 + 1.5 ** 2 + 0.2 ** 2 + 2.5 ** 2) / 2;
    for (let lag = 1; lag <= 6; lag++) assert.ok(Math.abs(msd.msd[lag] - v2 * lag * lag) < 1e-6, `lag ${lag}: ${msd.msd[lag]}`);
    assert.equal(msd.msd[0], 0);
});

test('WHAM recovers a double well from umbrella windows sampled on it', () => {
    const kT = 0.6, k = 8, rng = createRng(21);
    const U = x => 2 * (x * x - 1) ** 2;
    const grid = Float64Array.from({ length: 4001 }, (_, i) => -2 + i * 0.001);
    const windows = [];
    for (let c = -1.6; c <= 1.61; c += 0.2) {
        const w = Array.from(grid, x => Math.exp(-(U(x) + 0.5 * k * (x - c) ** 2) / kT));
        for (let i = 1; i < w.length; i++) w[i] += w[i - 1];
        const samples = new Float64Array(4000);
        for (let n = 0; n < samples.length; n++) {
            const r = rng.random() * w[w.length - 1];
            let lo = 0, hi = w.length - 1;
            while (lo < hi) { const mid = (lo + hi) >> 1; if (w[mid] < r) lo = mid + 1; else hi = mid; }
            samples[n] = grid[lo];
        }
        windows.push({ samples, center: c, k });
    }
    const { x, F } = wham(windows, { min: -1.5, max: 1.5, bin: 0.05, kT });
    const ref = F[x.findIndex(v => Math.abs(v) < 0.03)];
    for (let b = 0; b < x.length; b++) {
        const expected = U(x[b]) - U(0);
        assert.ok(Math.abs(F[b] - ref - expected) < 0.15, `F(${x[b].toFixed(3)}) = ${F[b] - ref} against ${expected}`);
    }
});

test('a harmonic restraint pulls one particle toward its center and reports its energy', () => {
    const store = new ParticleStore(2);
    store.add({ x: 3, y: 1 }); store.add({ x: 7, y: 2 });
    const bias = harmonicRestraint({ index: 1, center: 5, k: 4 });
    bias(store);
    assert.deepEqual([store.fx[0], store.fx[1], store.fy[1]], [0, -8, 0]);
    assert.equal(bias.energy(store), 8);
    bias.center = 8;
    store.fx[1] = 0;
    bias(store);
    assert.equal(store.fx[1], 4);
});

test('a radial distribution past half the periodic height is refused', () => {
    assert.throws(() => new RadialDistribution({ rMax: 11, bin: 1, height: 20, region: [0, 50] }), /half the periodic height/);
});
