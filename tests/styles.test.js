import test from 'node:test';
import assert from 'node:assert/strict';
import { createSystem, AbsorbingBoundary, GroupRecenter, HarmonicBondForce, createUnits, DSFKernel, COULOMB_K } from '../src/index.js';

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

// Atoms without a pair style, with bonded terms; returns the potential energy and the forces after one force pass.
function bonded(atoms, extra) {
    const sim = createSystem({ box: { width: 60, height: 60 }, forceField: { X: { mass: 10 }, ...extra.forceField }, atoms: atoms.map(([x, y]) => ({ species: 'X', x, y })), pair: null, ...extra.input });
    const { store } = sim;
    store.fx.fill(0); store.fy.fill(0);
    for (const f of sim.forces) f.apply(store, sim);
    return { energy: sim.energy().potential, fx: [...store.fx.subarray(0, atoms.length)], fy: [...store.fy.subarray(0, atoms.length)], sim };
}

test('bonded styles: harmonic and fene bonds and the harmonic angle give their energies and minus-derivative forces', () => {
    const h = 1e-6;
    const check = (atoms, extra, E, what) => {
        const base = bonded(atoms, extra);
        close(base.energy, E, 1e-12, `${what} energy`);
        atoms.forEach((_, a) => ['x', 'y'].forEach((axis, d) => {
            const moved = s => atoms.map((p, b) => (b === a ? p.map((v, e) => (e === d ? v + s : v)) : p));
            const fd = -(bonded(moved(h), extra).energy - bonded(moved(-h), extra).energy) / (2 * h);
            close(base[`f${axis}`][a], fd, 1e-6, `${what} f${axis}[${a}]`);
        }));
    };
    // The bond crosses the periodic edge: 0.5 and 59 are 1.5 apart.
    check([[0.5, 30], [59, 30.2]], { forceField: { bonds: { b: { K: 50, r0: 1.2 } } }, input: { bond: { style: 'harmonic' }, bonds: [['b', 0, 1]] } },
        50 * (Math.hypot(1.5, 0.2) - 1.2) ** 2, 'harmonic bond');
    const r = 0.97;
    check([[30, 30], [30 + r, 30]], { forceField: { bonds: { b: { K: 30, R0: 1.5, epsilon: 1, sigma: 1 } } }, input: { bond: { style: 'fene' }, bonds: [['b', 0, 1]] } },
        -0.5 * 30 * 1.5 ** 2 * Math.log(1 - (r / 1.5) ** 2) + 4 * (r ** -12 - r ** -6) + 1, 'fene bond');
    check([[31.5, 30], [30, 30], [30, 31.2]], { forceField: { angles: { a: { K: 10, theta0: 120 } } }, input: { angle: { style: 'harmonic' }, angles: [['a', 0, 1, 2]] } },
        10 * (Math.PI / 6) ** 2, 'harmonic angle');
});

test('special pairs: bonded atoms feel no pair force by default, the weights bring it back, and removing an atom takes its bonds', () => {
    const lj = { epsilon: 0.2, sigma: 3 };
    const chain = (special, ff = { X: { mass: 10, ...lj } }, pair = { style: 'lj/cut', cutoff: 9 }) => createSystem({
        box: { width: 40, height: 40 }, forceField: { ...ff, bonds: { b: { K: 0, r0: 3.4 } } },
        atoms: [0, 1, 2].map(k => ({ species: 'X', x: 10 + 3.4 * k, y: 20 })), pair,
        bond: { style: 'harmonic' }, bonds: [['b', 0, 1], ['b', 1, 2]], ...(special && { special }),
    });
    const U = r => 4 * 0.2 * ((3 / r) ** 12 - (3 / r) ** 6) - 4 * 0.2 * ((3 / 9) ** 12 - (3 / 9) ** 6);
    assert.equal(chain().energy().potential, 0);
    close(chain({ lj: [1, 0, 0] }).energy().potential, 2 * U(3.4), 1e-12, '1-2 pairs');
    close(chain({ lj: [0, 0.5, 0] }).energy().potential, 0.5 * U(6.8), 1e-12, '1-3 pair at half weight');
    const ions = { X: { mass: 10, q: 1, ...lj } }, coul = { style: 'lj/cut/coul/dsf', cutoff: 9 };
    assert.equal(chain(undefined, ions, coul).energy().potential, 0);
    assert.ok(chain({ coul: [1, 1, 0] }, ions, coul).energy().potential > 0);
    const cut = chain();
    cut.removeParticle(1);
    close(cut.energy().potential, U(6.8), 1e-12, 'the ends, no longer 1-3, after removing the middle atom');
    const recentered = chain(), recenter = new GroupRecenter({ indices: [0, 2] });
    recentered.addConstraint(recenter).addForce(new HarmonicBondForce({ bonds: [{ i: 0, j: 2, K: 0, r0: 6.8 }] }));
    assert.throws(() => recentered.removeParticle(0), /cannot remove/);
    assert.deepEqual([...recenter.indices], [0, 2]);
    const absorbing = createSystem({
        box: { width: 40, height: 40 }, boundary: new AbsorbingBoundary(), forceField: { X: { mass: 10 }, bonds: { b: { K: 1, r0: 1 } } },
        atoms: [{ species: 'X', x: 39.9, y: 20, vx: 1 }, { species: 'X', x: 39, y: 20 }], pair: null, bond: { style: 'harmonic' }, bonds: [['b', 0, 1]],
    });
    absorbing.step();
    assert.deepEqual([absorbing.store.count, absorbing.topology.tables.bond.count], [1, 0]);
});

test('topology inputs: coefficients without a style, or types as an array, throw', () => {
    const base = { box: { width: 30, height: 30 }, atoms: [{ species: 'X', x: 5, y: 5 }, { species: 'X', x: 6, y: 5 }], pair: null };
    assert.throws(() => createSystem({ ...base, forceField: { X: { mass: 1 }, bonds: { b: { K: 1, r0: 1 } } } }), /bond style/);
    assert.throws(() => createSystem({ ...base, forceField: { X: { mass: 1 }, bonds: [{ K: 1, r0: 1 }] }, bond: { style: 'harmonic' }, bonds: [[0, 0, 1]] }), /object/);
    assert.throws(() => createSystem({ ...base, forceField: { X: { mass: 1 }, bonds: { b: { K: 1, r0: 1 } } }, bond: { style: 'harmonic' }, bonds: [['b', 0, 1], ['b', 1, 0]] }), /^RangeError: createSystem: bonds\[1\] \["b",1,0\] repeats bonds\[0\]/);
    assert.throws(() => createUnits('real').toInternal('constructor', 1), /unknown dimension/);
});

test('special Coulomb weights follow LAMMPS coul/dsf: the damped term less (1 - w) of the bare one, left out only when lj is 0 too', () => {
    const r = 3.4;
    const pair = special => createSystem({
        box: { width: 40, height: 40 }, forceField: { P: { mass: 10, q: 1, epsilon: 0, sigma: 3 }, M: { mass: 10, q: -1, epsilon: 0, sigma: 3 }, bonds: { b: { K: 0, r0: r } } },
        atoms: [{ species: 'P', x: 10, y: 20 }, { species: 'M', x: 10 + r, y: 20 }], pair: { style: 'lj/cut/coul/dsf', cutoff: 9 },
        bond: { style: 'harmonic' }, bonds: [['b', 0, 1]], special,
    }).energy().potential;
    const dsf = -new DSFKernel({ cutoff: 9 }).energy(r), bare = -COULOMB_K / r;
    assert.equal(pair(), 0);
    close(pair({ lj: [1, 0, 0] }), dsf - bare, 1e-7, 'coul 0 with lj 1');
    close(pair({ coul: [0.5, 0, 0] }), dsf - 0.5 * bare, 1e-7, 'coul 0.5');
    close(pair({ coul: [1, 0, 0] }), dsf, 1e-7, 'coul 1');
});

// A centre at (cx, cy) and three ligands at the given distances and angles (degrees), folded into the 60 Å box.
const star = ([cx, cy], ligands) => [[cx, cy], ...ligands.map(([r, deg]) => [cx + r * Math.cos(deg * Math.PI / 180), cy + r * Math.sin(deg * Math.PI / 180)])]
    .map(([x, y]) => [((x % 60) + 60) % 60, ((y % 60) + 60) % 60]);
const TRIGONAL = { forceField: { trigonals: { t: { K: 50 } } }, input: { trigonal: { style: 'cosine' }, trigonals: [['t', 0, 1, 2, 3]] } };
// K |u1 + u2 + u3|^2 for ligands at these angles (degrees) around the centre, K = 50.
const trigonalEnergy = degs => 50 * (degs.reduce((s, d) => s + Math.cos(d * Math.PI / 180), 0) ** 2 + degs.reduce((s, d) => s + Math.sin(d * Math.PI / 180), 0) ** 2);

test('trigonal forces are minus the energy gradient', () => {
    const h = 1e-6;
    let seed = 7;
    const random = () => ((seed = (seed * 16807) % 2147483647) / 2147483647);
    const configs = [
        star([30, 30], [[0.9, 160], [1, 0], [1.1, 80]]),
        star([0.4, 30], [[1, 170], [1.2, -100], [0.95, 20]]),
        star([30, 59.7], [[1, 10], [1, 10.06], [1.1, 250]]),
        star([30, 30], [[1, 179.97], [1.05, -179.97], [0.9, 60]]),
        ...Array.from({ length: 6 }, () => star([10 + 40 * random(), 10 + 40 * random()], Array.from({ length: 3 }, () => [0.8 + 0.5 * random(), 360 * random()]))),
    ];
    close(bonded(configs[0], TRIGONAL).energy, trigonalEnergy([160, 0, 80]), 1e-12, 'trigonal energy');
    for (const [n, atoms] of configs.entries()) {
        const base = bonded(atoms, TRIGONAL);
        atoms.forEach((_, a) => ['x', 'y'].forEach((axis, d) => {
            const moved = s => atoms.map((p, b) => (b === a ? p.map((v, e) => (e === d ? v + s : v)) : p));
            const fd = -(bonded(moved(h), TRIGONAL).energy - bonded(moved(-h), TRIGONAL).energy) / (2 * h);
            close(base[`f${axis}`][a], fd, 1e-6, `config ${n} f${axis}[${a}]`);
        }));
    }
});

test('the trigonal energy and force are continuous when two ligands swap angular order', () => {
    const at = deg => bonded(star([30, 30], [[1, 0], [1, 60], [1, deg]]), TRIGONAL);
    const [before, on, after] = [60 - 1e-4, 60, 60 + 1e-4].map(at);
    for (const [what, a, b] of [['before', before, on], ['after', on, after]]) {
        close(a.energy, b.energy, 1e-4, `energy ${what}`);
        for (const axis of ['fx', 'fy']) a[axis].forEach((f, n) => close(f, b[axis][n], 1e-4, `${axis}[${n}] ${what}`));
    }
});

test('the trigonal term has its minimum at 120° gaps and none with the ligands on one side', () => {
    const atoms = star([30, 30], [[1, 0], [1, 80], [1, 160]]);
    const sim = createSystem({
        box: { width: 60, height: 60 }, forceField: { O: { mass: 16 }, H: { mass: 1 }, ...TRIGONAL.forceField },
        atoms: atoms.map(([x, y], n) => ({ species: n ? 'H' : 'O', x, y })), pair: null, ...TRIGONAL.input,
    });
    sim.relax({ steps: 4000, temperature: 0 });
    const { x, y } = sim.store, phi = [1, 2, 3].map(l => Math.atan2(y[l] - y[0], x[l] - x[0]) * 180 / Math.PI).sort((a, b) => a - b);
    const gaps = [phi[1] - phi[0], phi[2] - phi[1], 360 - phi[2] + phi[0]];
    for (const g of gaps) close(g, 120, 1e-3, `gap ${gaps.map(v => v.toFixed(3)).join(', ')}`);
    assert.ok(sim.energy().potential < 1e-8);
    const near = bonded(star([30, 30], [[1, 0], [1, 121], [1, 240]]), TRIGONAL).energy, harmonic = 25 * [1, -1, 0].reduce((s, d) => s + (d * Math.PI / 180) ** 2, 0);
    assert.ok(Math.abs(near / harmonic - 1) < 0.01, `near the minimum ${near} vs (K/2) sum (gap - 120°)^2 = ${harmonic}`);
});

test('trigonal terms match on the centre and the unordered ligands, and a rollback of addTerm is exact', () => {
    const atoms = [...star([20, 30], [[1, 0], [1, 100], [1, 230]]), ...star([40, 30], [[1, 30], [1, 140], [1, 260]])];
    const { sim } = bonded(atoms, { forceField: TRIGONAL.forceField, input: { trigonal: { style: 'cosine' }, trigonals: [['t', 0, 1, 2, 3], ['t', 4, 5, 6, 7]] } });
    const top = sim.topology, table = top.tables.trigonal;
    assert.ok(top.has('trigonal', 0, 3, 1, 2));
    assert.ok(!top.has('trigonal', 1, 0, 2, 3));
    assert.throws(() => top.addTerm('trigonal', [4, 7, 6, 5], 't'), /^RangeError: topology\.addTerm: trigonal 4-7-6-5 already exists/);
    const before = { atoms: Array.from(table.atoms.subarray(0, 8)), type: Array.from(table.type.subarray(0, 2)), energy: sim.energy().potential };
    const tx = top.begin({ energy: true });
    tx.removeTerm('trigonal', [0, 2, 3, 1]);
    tx.addTerm('trigonal', [0, 3, 1, 2], 't');
    tx.removeTerm('trigonal', [4, 5, 6, 7]);
    close(tx.dU(), -trigonalEnergy([30, 140, 260]), 1e-12, 'dU');
    tx.rollback();
    assert.deepEqual({ atoms: Array.from(table.atoms.subarray(0, 8)), type: Array.from(table.type.subarray(0, 2)), energy: sim.energy().potential }, before);
});
