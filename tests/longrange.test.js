import test from 'node:test';
import assert from 'node:assert/strict';
import { EwaldKernel } from '../src/pair/EwaldKernel.js';
import { erfc } from '../src/pair/DSFKernel.js';
import { COULOMB_K } from '../src/utils/units.js';
import { EwaldForce } from '../src/kspace/EwaldForce.js';
import { CoulombPairForce } from '../src/pair/CoulombPairForce.js';
import { SlabCorrection } from '../src/kspace/SlabCorrection.js';
import { PPPMForce } from '../src/kspace/PPPMForce.js';
import { PackedPairForce } from '../src/pair/PackedPairForce.js';
import { FiniteFieldForce } from '../src/fix/FiniteFieldForce.js';
import { ConstantPotential } from '../src/fix/ConstantPotential.js';
import { KB } from '../src/utils/units.js';
import { reciprocalPairTable } from '../src/kspace/ewald2d.js';
import { fft2d } from '../src/utils/fft.js';
import { Simulation, PeriodicBoundary, SpecialPairs, createRng } from '../src/index.js';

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

function chargedBox({ width, height, n, seed, extra = 0 }) {
    const sim = new Simulation({ count: 0, width, height, boundary: new PeriodicBoundary() });
    const store = sim.store, rng = createRng(seed), q = [];
    for (let i = 0; i < n; i++) q.push(rng.random() * 2 - 1);
    const mean = q.reduce((a, b) => a + b, 0) / n;
    for (let i = 0; i < n; i++) store.add({ x: rng.random() * width, y: rng.random() * height, charge: q[i] - mean });
    if (extra) store.add({ x: rng.random() * width, y: rng.random() * height, charge: extra });
    for (const k of ['x', 'y', 'fx', 'fy', 'charge']) { const w = new Float64Array(store._cap); w.set(store[k]); store[k] = w; }
    return { sim, store };
}

// Direct sum over complete image cells whose centre lies within R.
function imageSum(store, W, H, R) {
    const { x, y, charge: q, count: n } = store, C = COULOMB_K;
    let e = 0;
    const fx = new Float64Array(n), fy = new Float64Array(n);
    const M = Math.ceil(R / W), N = Math.ceil(R / H);
    for (let m = -M; m <= M; m++) for (let k = -N; k <= N; k++) {
        const ox = m * W, oy = k * H;
        if (Math.hypot(ox, oy) > R) continue;
        for (let i = 0; i < n; i++) for (let j = 0; j < n; j++) {
            if (m === 0 && k === 0 && i === j) continue;
            const dx = x[i] - x[j] - ox, dy = y[i] - y[j] - oy, r = Math.hypot(dx, dy), u = C * q[i] * q[j] / r;
            e += 0.5 * u;
            fx[i] += u * dx / (r * r); fy[i] += u * dy / (r * r);
        }
    }
    return { e, fx, fy };
}

const ewaldTotal = (pair, kspace, store, sim) => {
    const r = kspace.potentialEnergy(store, sim);
    return pair.potentialEnergy(store, sim) + r.reciprocal + r.self + r.background;
};

test('Ewald matches the brute-force image sum', () => {
    const W = 23, H = 31, { sim, store } = chargedBox({ width: W, height: H, n: 12, seed: 3 });
    const a = imageSum(store, W, H, 3000), b = imageSum(store, W, H, 6000);
    const ref = { e: 2 * b.e - a.e, fx: b.fx.map((v, i) => 2 * v - a.fx[i]), fy: b.fy.map((v, i) => 2 * v - a.fy[i]) };
    const kernel = new EwaldKernel({ cutoff: 10, accuracy: 1e-8, tableSize: 65536 });
    const pair = new CoulombPairForce({ kernel }), kspace = new EwaldForce({ kernel });
    assert.ok(rel(ewaldTotal(pair, kspace, store, sim), ref.e) < 1e-6, `energy ${ewaldTotal(pair, kspace, store, sim)} vs ${ref.e}`);
    store.resetForces();
    pair.apply(store, sim);
    kspace.apply(store, sim);
    const fmax = Math.max(...ref.fx.map(Math.abs), ...ref.fy.map(Math.abs));
    for (let i = 0; i < store.count; i++) {
        assert.ok(Math.abs(store.fx[i] - ref.fx[i]) < 1e-6 * fmax && Math.abs(store.fy[i] - ref.fy[i]) < 1e-6 * fmax, `force ${i}`);
    }
});

test('Ewald background term handles a net charge', () => {
    const { sim, store } = chargedBox({ width: 23, height: 31, n: 12, seed: 3, extra: 1 });
    const k1 = new EwaldKernel({ cutoff: 10, accuracy: 1e-8 });
    const k2 = new EwaldKernel({ cutoff: 10, accuracy: 1e-8, alpha: 1.3 * k1.alpha });
    const e1 = ewaldTotal(new CoulombPairForce({ kernel: k1 }), new EwaldForce({ kernel: k1 }), store, sim);
    const e2 = ewaldTotal(new CoulombPairForce({ kernel: k2 }), new EwaldForce({ kernel: k2 }), store, sim);
    assert.ok(rel(e2, e1) < 1e-6, `${e1} vs ${e2}`);
});

test('reciprocalPairTable matches the direct sum', () => {
    const { sim, store } = chargedBox({ width: 23, height: 31, n: 2, seed: 1 });
    const kernel = new EwaldKernel({ cutoff: 6 }), kspace = new EwaldForce({ kernel });
    kspace.potentialEnergy(store, sim);
    const table = reciprocalPairTable({ alpha: kernel.alpha, width: 23, height: 31, coupling: kernel.C });
    const rng = createRng(5);
    for (let t = 0; t < 20; t++) {
        const dx = (rng.random() - 0.5) * 46, dy = (rng.random() - 0.5) * 62;
        assert.ok(Math.abs(table.at(dx, dy) - kspace.pairPotential(dx, dy)) < 1e-7 * kernel.C, `(${dx}, ${dy})`);
    }
});

test('fft2d round trip and known transform', () => {
    const nx = 8, ny = 16, re = new Float64Array(nx * ny), im = new Float64Array(nx * ny);
    re[0] = 1;
    fft2d(re, im, nx, ny);
    for (let k = 0; k < nx * ny; k++) assert.ok(Math.abs(re[k] - 1) < 1e-12 && Math.abs(im[k]) < 1e-12);
    const rng = createRng(2), a = Float64Array.from({ length: nx * ny }, rng.random), b = Float64Array.from({ length: nx * ny }, rng.random);
    const ar = a.slice(), br = b.slice();
    fft2d(ar, br, nx, ny);
    fft2d(ar, br, nx, ny, true);
    for (let k = 0; k < nx * ny; k++) assert.ok(Math.abs(ar[k] - a[k]) < 1e-12 && Math.abs(br[k] - b[k]) < 1e-12);
});

test('EwaldForce rejects a box smaller than twice the cutoff', () => {
    const { sim, store } = chargedBox({ width: 11, height: 31, n: 4, seed: 1 });
    assert.throws(() => new EwaldForce({ kernel: new EwaldKernel({ cutoff: 6 }) }).apply(store, sim), RangeError);
});

// Accuracy as in LAMMPS: RMS force error relative to the force between two unit charges 1 A apart.
function kspaceForces(force, store, sim) {
    store.resetForces();
    force.apply(store, sim);
    return { fx: Float64Array.from(store.fx.subarray(0, store.count)), fy: Float64Array.from(store.fy.subarray(0, store.count)) };
}

test('PPPM forces match Ewald within the accuracy', () => {
    const { sim, store } = chargedBox({ width: 40, height: 48, n: 200, seed: 7 });
    const kernel = new EwaldKernel({ cutoff: 6, accuracy: 1e-5 });
    const ewald = new EwaldForce({ kernel, accuracy: 1e-10 }), pppm = new PPPMForce({ kernel, accuracy: 1e-5 });
    const a = kspaceForces(ewald, store, sim), b = kspaceForces(pppm, store, sim);
    let d2 = 0;
    for (let i = 0; i < store.count; i++) d2 += (a.fx[i] - b.fx[i]) ** 2 + (a.fy[i] - b.fy[i]) ** 2;
    assert.ok(Math.sqrt(d2 / store.count) < 1e-5 * kernel.C, `rms error ${Math.sqrt(d2 / store.count) / kernel.C}`);
    const ea = ewald.potentialEnergy(store, sim).reciprocal, eb = pppm.potentialEnergy(store, sim).reciprocal;
    assert.ok(Math.abs(ea - eb) < 1e-5 * Math.abs(ea), `energy ${ea} vs ${eb}`);
});

test('PPPM at a looser accuracy picks a coarser mesh that still meets it', () => {
    const { sim, store } = chargedBox({ width: 40, height: 48, n: 200, seed: 7 });
    const kernel = new EwaldKernel({ cutoff: 6, accuracy: 1e-4 });
    const ewald = new EwaldForce({ kernel, accuracy: 1e-10 }), pppm = new PPPMForce({ kernel, accuracy: 1e-4 });
    const a = kspaceForces(ewald, store, sim), b = kspaceForces(pppm, store, sim);
    let d2 = 0;
    for (let i = 0; i < store.count; i++) d2 += (a.fx[i] - b.fx[i]) ** 2 + (a.fy[i] - b.fy[i]) ** 2;
    assert.ok(Math.sqrt(d2 / store.count) < 1e-4 * kernel.C, `rms error ${Math.sqrt(d2 / store.count) / kernel.C}`);
    assert.ok(pppm.mx * pppm.my < 64 * 64, `mesh ${pppm.mx}x${pppm.my}`);
});

test('PPPM throws when no mesh within the size limit meets the accuracy', () => {
    const { sim, store } = chargedBox({ width: 40, height: 48, n: 20, seed: 7 });
    const pppm = new PPPMForce({ kernel: new EwaldKernel({ cutoff: 6 }), accuracy: 1e-8, order: 2 });
    assert.throws(() => pppm.setup(sim, store), RangeError);
});

test('PPPM potentialAt matches Ewald', () => {
    const { sim, store } = chargedBox({ width: 40, height: 48, n: 60, seed: 8 });
    const kernel = new EwaldKernel({ cutoff: 6, accuracy: 1e-5 });
    const ewald = new EwaldForce({ kernel, accuracy: 1e-10 }), pppm = new PPPMForce({ kernel, accuracy: 1e-5 });
    const sites = Int32Array.from([0, 1, 2, 3, 4]), skip = new Uint8Array(store.count);
    for (let i = 0; i < 15; i++) skip[i] = 1;
    const a = new Float64Array(5), b = new Float64Array(5);
    ewald.potentialAt(store, sim, sites, a, skip);
    pppm.potentialAt(store, sim, sites, b, skip);
    for (let k = 0; k < 5; k++) assert.ok(Math.abs(a[k] - b[k]) < 1e-4 * kernel.C, `site ${k}: ${a[k]} vs ${b[k]}`);
});

test('PPPM conserves momentum', () => {
    const { sim, store } = chargedBox({ width: 40, height: 48, n: 200, seed: 9 });
    const f = kspaceForces(new PPPMForce({ kernel: new EwaldKernel({ cutoff: 6 }) }), store, sim);
    let sx = 0, sy = 0, fmax = 0;
    for (let i = 0; i < store.count; i++) { sx += f.fx[i]; sy += f.fy[i]; fmax = Math.max(fmax, Math.abs(f.fx[i]), Math.abs(f.fy[i])); }
    assert.ok(Math.abs(sx) < 1e-10 * fmax * store.count && Math.abs(sy) < 1e-10 * fmax * store.count, `${sx}, ${sy}`);
});

test('PackedPairForce matches CoulombPairForce with periodic x and exclusions', () => {
    const W = 36, H = 36, sim = new Simulation({ count: 0, width: W, height: H, boundary: new PeriodicBoundary() });
    const store = sim.store, rng = createRng(11), molId = [];
    for (let m = 0; m < 20; m++) {
        // Half the molecules sit on a box edge so their sites and pairs straddle the boundaries.
        const cx = m % 2 ? rng.random() * W : (m % 4 ? 0.3 : W - 0.3), cy = m % 3 ? rng.random() * H : 0.2, t = rng.random() * 2 * Math.PI, body = [];
        for (const [r, a, q] of [[0, 0, -0.8], [0.96, 0.9, 0.4], [0.96, -0.9, 0.4]]) {
            body.push(store.add({ x: ((cx + r * Math.cos(t + a)) % W + W) % W, y: ((cy + r * Math.sin(t + a)) % H + H) % H, charge: q }));
            molId.push(m);
        }
        sim.topology._setRigid(body, body);
    }
    for (const k of ['x', 'y', 'fx', 'fy', 'charge']) { const w = new Float64Array(store._cap); w.set(store[k]); store[k] = w; }
    const n = store.count, kernel = new EwaldKernel({ cutoff: 6 });
    const packed = new PackedPairForce({ kernel, ljCutoff: 6, skin: 2, topology: sim.topology });
    const ref = new CoulombPairForce({ kernel, exclude: (i, j) => molId[i] === molId[j] });
    const e1 = packed.potentialEnergy(store, sim).coulomb, e2 = ref.potentialEnergy(store, sim);
    assert.ok(rel(e1, e2) < 1e-9, `energy ${e1} vs ${e2}`);
    const f1 = kspaceForces(packed, store, sim), f2 = kspaceForces(ref, store, sim);
    const fmax = Math.max(...f2.fx.map(Math.abs), ...f2.fy.map(Math.abs));
    for (let i = 0; i < n; i++) assert.ok(Math.abs(f1.fx[i] - f2.fx[i]) < 1e-9 * fmax && Math.abs(f1.fy[i] - f2.fy[i]) < 1e-9 * fmax, `force ${i}`);
});

test('CoulombPairForce corrects a special pair of coul weight 0 as an exclusion, whatever its lj weight', () => {
    const { sim, store } = chargedBox({ width: 23, height: 31, n: 12, seed: 3 });
    const kernel = new EwaldKernel({ cutoff: 10 }), special = new SpecialPairs(store.count, [[0, 1], [2, 3], [4, 5]]);
    const energy = lj => new CoulombPairForce({ kernel }).setSpecial(special, { coul: [0, 0, 0], lj }).potentialEnergy(store, sim);
    assert.equal(energy([1, 1, 1]), energy([0, 0, 0]));
    assert.throws(() => new CoulombPairForce({ kernel }).setSpecial(special, { coul: [0, 0, 0] }).assertRemovable(0), /special pairs are set/);
});

test('PackedPairForce rejects a periodic box too narrow for its cells', () => {
    const sim = new Simulation({ count: 0, width: 15, height: 40, boundary: new PeriodicBoundary() });
    sim.store.add({ x: 1, y: 1, charge: 1 });
    const packed = new PackedPairForce({ kernel: new EwaldKernel({ cutoff: 6 }), ljCutoff: 6, skin: 2 });
    assert.throws(() => packed.apply(sim.store, sim), RangeError);
});

test('FiniteFieldForce force is minus the energy gradient', () => {
    const { sim, store } = chargedBox({ width: 30, height: 30, n: 5, seed: 4 });
    store.imageX[1] = 1; store.imageX[3] = 1;
    const probe = { x: 12, y: 7, q: -0.6 }, field = new FiniteFieldForce({ field: 0.7, probe });
    store.resetForces();
    field.apply(store, sim);
    const h = 1e-4;
    for (let i = 0; i < store.count; i++) {
        const x0 = store.x[i];
        store.x[i] = x0 + h; const ep = field.potentialEnergy(store, sim);
        store.x[i] = x0 - h; const em = field.potentialEnergy(store, sim);
        store.x[i] = x0;
        assert.ok(Math.abs(-(ep - em) / (2 * h) - store.fx[i]) < 1e-9 && store.fy[i] === 0, `particle ${i}`);
    }
    const e0 = field.potentialEnergy(store, sim);
    probe.x += h;
    assert.ok(Math.abs(-(field.potentialEnergy(store, sim) - e0) / h - probe.fx) < 1e-9, 'probe');
});

// One gold slab of 2 x 3 layers continuing through the x boundary of a periodic box, no electrolyte.
function goldSlab({ W = 40, rows = 8, spacing = 2.88, layers = [1.2, 3.6, 6.0] } = {}) {
    const H = rows * spacing, sim = new Simulation({ count: 0, width: W, height: H, boundary: new PeriodicBoundary() });
    const store = sim.store, left = [], right = [];
    layers.forEach((lx, l) => {
        for (let r = 0; r < rows; r++) left.push(store.add({ x: lx, y: (r + (l % 2) / 2) * spacing, charge: 0 }));
        for (let r = 0; r < rows; r++) right.push(store.add({ x: W - lx, y: (r + ((l + 1) % 2) / 2) * spacing, charge: 0 }));
    });
    for (const k of ['x', 'y', 'fx', 'fy', 'charge']) { const w = new Float64Array(store._cap); w.set(store[k]); store[k] = w; }
    for (const i of left) store.imageX[i] = 1;
    return { sim, store, left, right };
}

function fieldSolver(slab, extra = {}) {
    const kernel = new EwaldKernel({ cutoff: 6 });
    const field = new FiniteFieldForce();
    const cpm = new ConstantPotential({
        coulomb: kernel, kspace: new EwaldForce({ kernel }), field, left: slab.left, right: slab.right,
        sites: 'all', planeLeft: 0, planeRight: 0, ...extra,
    });
    return { cpm, field };
}

const sideCharges = (slab) => ({
    left: slab.left.reduce((a, i) => a + slab.store.charge[i], 0),
    right: slab.right.reduce((a, i) => a + slab.store.charge[i], 0),
});

test('Finite field gives equal and opposite face charges linear in the voltage', () => {
    const slab = goldSlab(), { cpm } = fieldSolver(slab, { potential: 15 });
    cpm.update(slab.store, slab.sim);
    const a = sideCharges(slab);
    assert.ok(a.left > 0 && Math.abs(a.left + a.right) < 1e-9, `${a.left} ${a.right}`);
    cpm.setPotential(30);
    cpm.update(slab.store, slab.sim);
    assert.ok(Math.abs(sideCharges(slab).left - 2 * a.left) < 1e-9 * a.left);
    assert.ok(Math.abs(cpm.potentialDifference - 30) < 1e-9);
});

test('Finite field rejects charge mode', () => {
    const slab = goldSlab();
    assert.throws(() => fieldSolver(slab, { mode: 'charge', charge: 0.5 }), RangeError);
    assert.throws(() => fieldSolver(slab).cpm.setCharge(0.5), RangeError);
});

test('Finite field thermo mode samples kT C0', () => {
    const slab = goldSlab(), dV = 20, T = 300;
    const { cpm } = fieldSolver(slab, { mode: 'thermo', potential: dV, temperature: T, thermoTau: 50, invertEvery: 1000000, rng: createRng(11) });
    slab.sim.dt = 2;
    const qs = [];
    for (let k = 0; k < 40000; k++) { cpm.apply(slab.store, slab.sim); if (k > 1000 && k % 10 === 0) qs.push(cpm.charge); }
    const C0 = cpm.vacuumCapacitance, kT = KB * T;
    const mean = qs.reduce((a, b) => a + b) / qs.length, variance = qs.reduce((a, q) => a + (q - mean) ** 2, 0) / qs.length;
    assert.ok(Math.abs(mean - C0 * dV) < 0.1 * C0 * dV, `mean ${mean} against ${C0 * dV}`);
    assert.ok(Math.abs(variance / (kT * C0) - 1) < 0.2, `variance ${variance} against ${kT * C0}`);
});

test('Dense matrix rebuilds on surface site changes', () => {
    const slab = goldSlab(), extra = { potential: 15, sites: 'surface', planeLeft: 1.2, planeRight: -1.2, invertEvery: 10 };
    const { cpm } = fieldSolver(slab, extra);
    cpm.update(slab.store, slab.sim);
    assert.equal(cpm.nActive, 16);
    slab.store.x[slab.left[slab.left.length - 1]] = 4.5;
    cpm.update(slab.store, slab.sim);
    assert.equal(cpm.siteChanges, 1);
    const q = Float64Array.from(slab.store.charge.subarray(0, slab.store.count));
    fieldSolver(slab, extra).cpm.update(slab.store, slab.sim);
    for (let i = 0; i < slab.store.count; i++) assert.ok(Math.abs(slab.store.charge[i] - q[i]) < 1e-9, `charge ${i}`);
});

test('PackedPairForce energy keeps matching its force inside the close-contact clamp', () => {
    const sim = new Simulation({ count: 0, width: 40, height: 40, boundary: new PeriodicBoundary() });
    const store = sim.store;
    store.add({ x: 10, y: 10 }); store.add({ x: 11.4, y: 10 });
    const packed = new PackedPairForce({ kernel: new EwaldKernel({ cutoff: 6 }), ljCutoff: 6, skin: 2, ljTypes: { default: { epsilon: 0.1, sigma: 3 } } });
    const h = 1e-4, at = x => { store.x[1] = x; return packed.potentialEnergy(store, sim).lj; };
    const dE = (at(11.4 + h) - at(11.4 - h)) / (2 * h);
    store.x[1] = 11.4;
    const f = kspaceForces(packed, store, sim);
    assert.ok(rel(-dE, f.fx[1]) < 1e-4, `-dE/dx ${-dE} vs force ${f.fx[1]}`);
});

test('sim.energy includes the finite field', async () => {
    const { Simulation, PeriodicBoundary } = await import('../src/index.js');
    const sim = new Simulation({ width: 30, height: 30, boundary: new PeriodicBoundary() });
    sim.addParticle({ x: 5, y: 5, mass: 10, charge: 0.6 });
    sim.addParticle({ x: 20, y: 9, mass: 10, charge: -0.6 });
    sim.store.imageX[1] = 1;
    sim.addForce(new FiniteFieldForce({ field: 0.1 }));
    assert.ok(Math.abs(sim.energy().potential - -0.1 * (0.6 * 5 - 0.6 * (20 + 30))) < 1e-12);
});

test('PPPM set up before the charges grow still meets the accuracy, and refuses a mesh its FFT cannot take', () => {
    const { sim, store } = chargedBox({ width: 40, height: 48, n: 200, seed: 7 });
    const kernel = new EwaldKernel({ cutoff: 6, accuracy: 1e-5 }), q = Float64Array.from(store.charge);
    const ewald = new EwaldForce({ kernel, accuracy: 1e-10 }), pppm = new PPPMForce({ kernel, accuracy: 1e-5 });
    for (const scale of [0, 0.001, 1]) {
        for (let i = 0; i < store.count; i++) store.charge[i] = scale * q[i];
        kspaceForces(pppm, store, sim);
    }
    const a = kspaceForces(ewald, store, sim), b = kspaceForces(pppm, store, sim);
    let d2 = 0;
    for (let i = 0; i < store.count; i++) d2 += (a.fx[i] - b.fx[i]) ** 2 + (a.fy[i] - b.fy[i]) ** 2;
    assert.ok(Math.sqrt(d2 / store.count) < 1e-5 * kernel.C, `rms error ${Math.sqrt(d2 / store.count) / kernel.C}`);
    assert.throws(() => new PPPMForce({ kernel, mesh: [48, 64] }), /powers of two/);
});

// Gold with charges near it: the electrode charges as Gaussians, whatever the Ewald splitting.
function gaussianCell({ cutoff, eta = 0.8, gap = 12, ...mode }) {
    const W = 48 + gap, slab = goldSlab({ W, rows: 10, layers: [gap / 2, gap / 2 + 2.4] }), { sim, store } = slab;
    for (const [x, y, q] of [[gap / 2 + 4.2, 3.1, 0.8], [W / 2, 15, -0.5], [W - gap / 2 - 4.4, 22, -0.3]]) sim.addParticle({ x, y, charge: q });
    for (const i of slab.left) store.imageX[i] = 0;
    const kernel = new EwaldKernel({ cutoff, accuracy: 1e-9, tableSize: 2 ** 20 }), kspace = new EwaldForce({ kernel, accuracy: 1e-10 }), correction = new SlabCorrection({ kernel });
    const cpm = new ConstantPotential({ coulomb: kernel, kspace, slab: correction, left: slab.left, right: slab.right, sites: 'all', planeLeft: 0, planeRight: 0, eta, ...mode });
    const pairs = new CoulombPairForce({ kernel });
    for (const f of [cpm, pairs, kspace, correction]) sim.addForce(f);
    return { ...slab, cpm };
}

test('Gaussian electrode charges and their energy do not depend on the Ewald splitting', () => {
    const [a, b] = [9, 13].map(cutoff => {
        const cell = gaussianCell({ cutoff, mode: 'charge', charge: 0.4 });
        cell.sim.computeForces();
        return { energy: cell.sim.energy().potential, volt: cell.cpm.potentialDifference, q: cell.store.charge.slice(0, cell.store.count) };
    });
    assert.ok(Math.abs(a.energy - b.energy) < 1e-4, `${a.energy} ${b.energy}`);
    assert.ok(Math.abs(a.volt - b.volt) < 1e-3, `${a.volt} ${b.volt}`);
    a.q.forEach((q, i) => assert.ok(Math.abs(q - b.q[i]) < 1e-5, `charge ${i}: ${q} ${b.q[i]}`));
});

test('with electrodes apart in a periodic box the forces are the gradient of the energy at constant charge and at constant potential', () => {
    for (const mode of [{ mode: 'charge', charge: 0.4 }, { mode: 'potential', potential: 20 }]) {
        const { sim, store, left, right, cpm } = gaussianCell({ cutoff: 9, ...mode }), h = 1e-3;
        for (const i of [left[12], right[3], store.count - 3]) {
            const at = d => { store.x[i] = x0 + d; sim.computeForces(); return sim.energy().potential; }, x0 = store.x[i];
            const slope = (at(h) - at(-h)) / (2 * h);
            at(0);
            assert.ok(Math.abs(store.fx[i] + slope) < 1e-3 * Math.max(1, Math.abs(slope)), `${mode.mode}, atom ${i}: ${store.fx[i]} against ${-slope}`);
        }
        const q = left.reduce((s, i) => s + store.charge[i], 0);
        if (mode.mode === 'charge') assert.ok(Math.abs(q - 0.4) < 1e-9);
        else assert.ok(Math.abs(cpm.potentialDifference - 20) < 1e-9);
    }
});

test('the slab correction makes energy, forces and voltage independent of the vacuum gap', () => {
    const [a, b] = [40, 160].map(gap => {
        const cell = gaussianCell({ cutoff: 9, gap, mode: 'charge', charge: 0.4 });
        cell.sim.computeForces();
        return { energy: cell.sim.energy().potential, volt: cell.cpm.potentialDifference, fx: cell.store.fx.slice(0, cell.store.count) };
    });
    assert.ok(Math.abs(a.energy - b.energy) < 1e-3, `${a.energy} ${b.energy}`);
    assert.ok(Math.abs(a.volt - b.volt) < 1e-3, `${a.volt} ${b.volt}`);
    a.fx.forEach((f, i) => assert.ok(Math.abs(f - b.fx[i]) < 1e-3, `force ${i}: ${f} ${b.fx[i]}`));
});

test('eta excludes selfRadius and refuses a width the cutoff cannot hold', () => {
    const slab = goldSlab(), kernel = new EwaldKernel({ cutoff: 6 }), given = { coulomb: kernel, left: slab.left, right: slab.right, planeLeft: 0, planeRight: 0 };
    assert.throws(() => new ConstantPotential({ ...given, eta: 2, selfRadius: 1 }), /not both/);
    assert.throws(() => new ConstantPotential({ ...given, eta: 0.5 }), /at least 0.737/);
});
