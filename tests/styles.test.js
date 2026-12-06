import test from 'node:test';
import assert from 'node:assert/strict';
import { createSystem } from '../src/index.js';

const close = (a, b, tol, what) => assert.ok(Math.abs(a - b) <= tol * Math.max(1, Math.abs(b)), `${what}: ${a} vs ${b}`);

// Two atoms of species X at distance r along x; returns the potential energy and the pair force on the second atom.
function dimer(pair, coeffs, r) {
    const sim = createSystem({
        box: { width: 60, height: 60 }, forceField: { X: { mass: 10, ...coeffs } },
        atoms: [{ species: 'X', x: 20, y: 30 }, { species: 'X', x: 20 + r, y: 30 }], pair,
    });
    const { store } = sim;
    store.fx.fill(0); store.fy.fill(0);
    for (const f of sim.forces) f.apply(store, sim);
    return { energy: sim.energy().potential, fx: store.fx[1], sim };
}

test('pair styles: each gives its shifted energy and a force that is minus its derivative', () => {
    const cases = [
        { pair: { style: 'buck', cutoff: 8 }, coeffs: { A: 1000, rho: 0.3, C: 10 }, r: 2.5, rc: 8, U: r => 1000 * Math.exp(-r / 0.3) - 10 / r ** 6 },
        { pair: { style: 'yukawa', kappa: 0.5, cutoff: 8 }, coeffs: { A: 50 }, r: 3, rc: 8, U: r => 50 * Math.exp(-0.5 * r) / r },
        { pair: { style: 'soft', cutoff: 4 }, coeffs: { A: 2 }, r: 2, rc: 4, U: r => 2 * (1 + Math.cos(Math.PI * r / 4)) },
        { pair: { style: 'wca' }, coeffs: { epsilon: 0.3, sigma: 3 }, r: 3.1, rc: 2 ** (1 / 6) * 3, U: r => 4 * 0.3 * ((3 / r) ** 12 - (3 / r) ** 6) },
        { pair: { style: 'morse', cutoff: 8 }, coeffs: { D0: 0.5, alpha: 1.2, r0: 3 }, r: 3.4, rc: 8, U: r => 0.5 * (Math.exp(-2.4 * (r - 3)) - 2 * Math.exp(-1.2 * (r - 3))) },
    ];
    const h = 1e-5;
    for (const { pair, coeffs, r, rc, U } of cases) {
        const { energy, fx } = dimer(pair, coeffs, r);
        close(energy, U(r) - U(rc), 1e-12, `${pair.style} energy`);
        close(fx, -(dimer(pair, coeffs, r + h).energy - dimer(pair, coeffs, r - h).energy) / (2 * h), 1e-6, `${pair.style} force`);
        assert.equal(dimer(pair, coeffs, rc + 0.01).energy, 0, `${pair.style} beyond the cutoff`);
    }
});

test('pair styles: buck has no mixing rule, so a cross pair must be given', () => {
    const input = pairs => ({
        box: { width: 40, height: 40 }, forceField: { X: { mass: 10, A: 1000, rho: 0.3, C: 10 }, Y: { mass: 10, A: 500, rho: 0.3, C: 5 }, ...(pairs && { pairs }) },
        atoms: { X: 2, Y: 2 }, pair: { style: 'buck', cutoff: 8 },
    });
    assert.throws(() => createSystem(input()), /X-Y/);
    assert.doesNotThrow(() => createSystem(input({ 'Y-X': { A: 700, rho: 0.3, C: 7 } })));
});
