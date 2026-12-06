import { test } from 'node:test';
import assert from 'node:assert/strict';
import { createLattice } from '../src/index.js';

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

// Boltzmann averages of E/N and |m| by enumerating all 2^16 states of a 4 x 4 lattice.
function exactAverages(mc) {
    const n = mc.lattice.count, s = new Int8Array(n), kT = mc.temperature;
    let z = 0, e = 0, m = 0;
    for (let c = 0; c < 2 ** n; c++) {
        for (let i = 0; i < n; i++) s[i] = (c >> i) & 1 ? 1 : -1;
        const E = mc.model.energy(s, mc.bias), w = Math.exp(-E / kT);
        z += w; e += w * E / n; m += w * Math.abs(mc.model.order(s));
    }
    return { energy: e / z, order: m / z };
}

for (const style of ['metropolis', 'wolff']) {
    test(`${style} samples the exact distribution of a small Ising lattice in a field`, () => {
        const mc = createLattice({ units: 'lj', lattice: { style: 'sq', nx: 4, ny: 4 }, model: { style: 'ising', J: 1, h: 0.1 }, sweep: { style }, temperature: 2.6, seed: 5 });
        const exact = exactAverages(mc);
        mc.run(100);
        for (let k = 0; k < 50000; k++) { mc.run(1); mc.sample(); }
        const a = mc.averages();
        assert.ok(Math.abs(a.energy / 16 - exact.energy) < 0.02, `E/N ${a.energy / 16} vs ${exact.energy}`);
        assert.ok(Math.abs(a.order - exact.order) < 0.01, `|m| ${a.order} vs ${exact.order}`);
    });
}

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

test('wolff refuses an antiferromagnetic coupling', () => {
    assert.throws(() => createLattice({ units: 'lj', lattice: { style: 'sq', nx: 8, ny: 8 }, model: { style: 'ising', J: -1 }, sweep: { style: 'wolff' }, temperature: 1 }), /wolff/);
});
