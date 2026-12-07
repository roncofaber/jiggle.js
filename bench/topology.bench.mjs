// µs per topology operation, and ms of the first step after a commit or a rollback against the step after it:
// `node bench/topology.bench.mjs` prints a table. Flexible waters (bonds, angles, lj/sf/coul/dsf, CSVR) at three sizes,
// and the water slab (rigid waters, gold electrodes) at its small and hero sizes, with and without a ConstantPotential.
// `--only water|slab` runs one family, `--sizes a,b` limits the flexible waters to those molecule counts.
import { createSystem, createWaterSlab, createRng } from '../src/index.js';
import { layout } from '../src/mount/scenes/waterSlab.js';

const arg = name => { const a = process.argv.find(s => s.startsWith(`--${name}=`)); return a ? a.split('=')[1] : null; };
const only = arg('only'), sizes = (arg('sizes') ?? '100,400,1200').split(',').map(Number);
const RUNS = 3;

function waters(n) {
    const side = Math.ceil(Math.sqrt(n)), a = 3.6, L = side * a, rng = createRng(3);
    const atoms = [], bonds = [], angles = [];
    for (let m = 0; m < n; m++) {
        const x = (m % side + 0.5) * a, y = (Math.floor(m / side) + 0.5) * a, t = rng.random() * 2 * Math.PI, o = atoms.length;
        atoms.push({ species: 'O', x, y });
        for (const s of [-1, 1]) atoms.push({ species: 'H', x: x + 0.9572 * Math.cos(t + s * 0.912), y: y + 0.9572 * Math.sin(t + s * 0.912) });
        bonds.push(['OH', o, o + 1], ['OH', o, o + 2]);
        angles.push(['HOH', o + 1, o, o + 2]);
    }
    const sim = createSystem({
        box: { width: L, height: L }, timestep: 0.5, seed: 1,
        forceField: {
            O: { mass: 15.999, q: -0.834, epsilon: 0.152, sigma: 3.151 }, H: { mass: 1.008, q: 0.417, epsilon: 0, sigma: 1 },
            bonds: { OH: { K: 450, r0: 0.9572 } }, angles: { HOH: { K: 55, theta0: 104.52 } },
        },
        atoms, pair: { style: 'lj/sf/coul/dsf', cutoff: 8, coulCutoff: 8, alpha: 0.2 },
        bond: { style: 'harmonic' }, bonds, angle: { style: 'harmonic' }, angles,
        fixes: [{ style: 'temp/csvr', temperature: 300, damp: 100, every: 6 }],
        velocity: { temperature: 300, seed: 1 },
    });
    sim.topology.defineSpecies('Ox', { mass: 15.999, q: -0.9, epsilon: 0.152, sigma: 3.151 });
    sim.relax({ steps: 200, temperature: 300 });
    for (let k = 0; k < 100; k++) sim.step();
    return { sim };
}

// Median over RUNS of the mean µs per call of op(k), k counting calls.
function time(reps, op) {
    for (let k = 0; k < Math.min(reps, 50); k++) op(k);
    const runs = [];
    let k = 0;
    for (let r = 0; r < RUNS; r++) {
        const t0 = performance.now();
        for (let e = 0; e < reps; e++) op(k++);
        runs.push((performance.now() - t0) * 1000 / reps);
    }
    return runs.sort((a, b) => a - b)[RUNS >> 1];
}

// ms of the step right after prep(k), and of the step after that.
function firstStep(sim, reps, prep) {
    let first = 0, next = 0;
    for (let k = 0; k < reps + 6; k++) {
        prep(k);
        const t0 = performance.now(); sim.step();
        const t1 = performance.now(); sim.step();
        const t2 = performance.now();
        if (k >= 6) { first += t1 - t0; next += t2 - t1; }
    }
    return { first: first / reps, next: next / reps };
}

const rows = [];
const row = (system, op, value, unit = 'µs') => rows.push({ system, op, value, unit });

function benchWaters(n) {
    const { sim } = waters(n), top = sim.topology, name = `water ${sim.store.count}`;
    const O = m => 3 * m, H = m => 3 * m + 1, pick = k => (k * 7919) % n, near = m => (m + 1) % n;
    row(name, 'setSpecies', time(2000, k => { const i = O(pick(k >> 1)); top.setSpecies(i, k & 1 ? 'O' : 'Ox'); }));
    row(name, 'setCharge', time(2000, k => { const i = O(pick(k >> 1)); top.setCharge(i, k & 1 ? -0.834 : -0.9); }));
    row(name, 'addBond/removeBond', time(2000, k => { const m = pick(k >> 1); k & 1 ? top.removeBond(H(m), O(near(m))) : top.addBond('OH', H(m), O(near(m))); }));
    row(name, 'addAngle/removeAngle', time(2000, k => { const m = pick(k >> 1); k & 1 ? top.removeAngle(H(m), O(m), H(near(m))) : top.addAngle('HOH', H(m), O(m), H(near(m))); }));
    // A proton hop: H(m) leaves O(m) for O(m'), with the angles and charges that follow.
    const hop = (tx, m, back) => {
        const h = H(m), [from, to] = back ? [O(near(m)), O(m)] : [O(m), O(near(m))], [was, now] = back ? [H(near(m)), 3 * m + 2] : [3 * m + 2, H(near(m))];
        tx.removeAngle(h, from, was);
        tx.removeBond(from, h);
        tx.addBond('OH', to, h);
        tx.addAngle('HOH', h, to, now);
        tx.setCharge(from, back ? -0.834 : -1.417);
        tx.setCharge(to, back ? -0.834 : -0.251);
    };
    row(name, 'begin/commit (hop)', time(500, k => { const tx = top.begin(); hop(tx, pick(k >> 1), k & 1); tx.commit(); }));
    row(name, 'begin/rollback (hop)', time(500, k => { const tx = top.begin(); hop(tx, pick(k), false); tx.rollback(); }));
    row(name, 'energy dU+rollback (hop)', time(50, k => { const tx = top.begin({ energy: true }); hop(tx, pick(k), false); tx.dU(); tx.rollback(); }));
    const c = firstStep(sim, 30, k => { const tx = top.begin(); hop(tx, pick(k >> 1), k & 1); tx.commit(); });
    const r = firstStep(sim, 30, k => { const tx = top.begin({ energy: true }); hop(tx, pick(k), false); tx.dU(); tx.rollback(); });
    const p = firstStep(sim, 30, () => {});
    row(name, 'step (plain)', p.first, 'ms');
    row(name, 'first step after commit', c.first, 'ms');
    row(name, 'first step after dU+rollback', r.first, 'ms');
}

function benchSlab(label, options) {
    const scene = createWaterSlab(options), sim = scene.sim, top = sim.topology, store = sim.store;
    scene.relax(100);
    for (let k = 0; k < 50; k++) scene.step();
    const name = `${label} ${store.count}`;
    const ions = [];
    for (let i = 0; i < store.count; i++) if (store.species[i] === 'Na') ions.push(i);
    const ion = k => ions[k % ions.length];
    const set = sim._userSets[0], t = set.template.length;
    row(name, 'setCharge', time(1000, k => { top.setCharge(ion(k >> 1), k & 1 ? 1 : 0.9); }));
    row(name, 'begin/rollback (setCharge)', time(1000, k => { const tx = top.begin(); tx.setCharge(ion(k), 0.9); tx.rollback(); }));
    row(name, 'energy dU+rollback (setCharge)', time(20, k => { const tx = top.begin({ energy: true }); tx.setCharge(ion(k), 0.9); tx.dU(); tx.rollback(); }));
    let freed = null;
    row(name, 'dissolve/adopt', time(200, k => {
        if (k & 1) { top.adopt(set, freed); return; }
        const b = (k * 31) % set.count;
        freed = Array.from(set.members.subarray(b * t, b * t + t));
        top.dissolve(set, b);
    }));
    const p = firstStep(sim, 20, () => {});
    const c = firstStep(sim, 20, k => { top.setCharge(ion(k >> 1), k & 1 ? 1 : 0.9); });
    const r = firstStep(sim, 20, k => { const tx = top.begin({ energy: true }); tx.setCharge(ion(k), 0.9); tx.dU(); tx.rollback(); });
    row(name, 'step (plain)', p.first, 'ms');
    row(name, 'first step after commit', c.first, 'ms');
    row(name, 'first step after dU+rollback', r.first, 'ms');
}

if (!only || only === 'water') for (const n of sizes) benchWaters(n);
if (!only || only === 'slab') {
    const hero = layout({ cssWidth: 1440 });
    for (const [label, size] of [['slab', { width: 70, height: 34 }], ['hero', { width: hero.width, height: hero.height }]]) {
        benchSlab(`${label} cpm`, { ...size, seed: 1 });
        benchSlab(`${label} uniform`, { ...size, seed: 1, chargeMode: 'uniform' });
    }
}
const w = Math.max(...rows.map(r => r.system.length)), o = Math.max(...rows.map(r => r.op.length));
for (const r of rows) console.log(`${r.system.padEnd(w)}  ${r.op.padEnd(o)}  ${r.value.toFixed(r.unit === 'ms' ? 3 : 1).padStart(9)} ${r.unit}`);
