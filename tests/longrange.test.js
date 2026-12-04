import test from 'node:test';
import assert from 'node:assert/strict';
import { EwaldKernel } from '../src/forces/EwaldKernel.js';
import { erfc, COULOMB_K } from '../src/forces/DSFKernel.js';

const rel = (a, b) => Math.abs(a - b) / Math.abs(b);

test('EwaldKernel energy is the unshifted erfc pair energy', () => {
    const k = new EwaldKernel({ cutoff: 6 });
    for (const r of [1, 2.5, 5.9]) {
        assert.ok(rel(k.energy(r), COULOMB_K * erfc(k.alpha * r) / r) < 1e-12, `r = ${r}`);
        assert.ok(rel(k.energyR2(r * r), k.energy(r)) < 1e-6, `table at r = ${r}`);
    }
    assert.equal(k.energy(6.1), 0);
});

test('EwaldKernel force is minus the energy derivative', () => {
    const k = new EwaldKernel({ cutoff: 6 }), h = 1e-5;
    for (const r of [1.5, 4]) {
        const dE = (k.energy(r + h) - k.energy(r - h)) / (2 * h);
        assert.ok(rel(k.fOverR(r * r) * r, -dE) < 1e-5, `pair r = ${r}`);
        const hx = 0.003, dX = (k.exclusionEnergyR2((r + hx) ** 2) - k.exclusionEnergyR2((r - hx) ** 2)) / (2 * hx);
        assert.ok(rel(k.exclusionFOverR(r * r) * r, -dX) < 1e-5, `exclusion r = ${r}`);
    }
});

test('EwaldKernel alpha meets the accuracy', () => {
    const alpha = EwaldKernel.alphaFor(6, 1e-5);
    assert.ok(Math.abs(erfc(alpha * 6) - 1e-5) < 1e-9);
    const k = new EwaldKernel({ cutoff: 6, accuracy: 1e-5 });
    assert.ok(rel(k.exclusionEnergyR2(0), -2 * k.C * k.alpha / Math.sqrt(Math.PI)) < 1e-9);
});
