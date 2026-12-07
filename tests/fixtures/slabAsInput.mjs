import { TIP3P } from '../../src/index.js';

// A uniform-charge water slab as a createSystem input with lj/sf/coul/dsf, and the map from scene to input indices
// (the input stores each water's O, H, H together after the gold, ions and cursor).
export function slabAsInput(scene, { shellEvery = 2 } = {}) {
    const { store, forceField: ff } = scene, nPoint = scene.nAu + scene.nIon + 1;
    const { rOH, angle, mO, mH } = TIP3P, qO = ff.water.qO;
    const hx = rOH * Math.cos(angle / 2), hy = rOH * Math.sin(angle / 2);
    const atoms = [];
    for (let i = 0; i < nPoint; i++) atoms.push({ species: store.species[i], x: store.x[i], y: store.y[i], q: store.charge[i] });
    const perSide = scene.electrodes.left.length / 3;
    const back = [...scene.electrodes.left.slice(0, perSide), ...scene.electrodes.right.slice(0, perSide)];
    const w = scene.water, molecules = [];
    for (let b = 0; b < w.count; b++) molecules.push({ template: 'water', x: w.x[b], y: w.y[b], theta: w.theta[b] });
    const input = {
        box: { width: scene.sim.width, height: scene.sim.height }, boundary: 'f p', seed: 1,
        forceField: {
            Au: { ...ff.Au }, Na: { ...ff.Na }, Cl: { ...ff.Cl },
            O: { mass: mO, q: qO, epsilon: ff.water.epsilon, sigma: ff.water.sigma }, H: { mass: mH, q: -qO / 2 }, P: { mass: 1 },
            pairs: { 'Au-Na': ff.pairs['Au-Na'], 'Au-Cl': ff.pairs['Au-Cl'] },
        },
        atoms, groups: { back }, fixes: [{ style: 'freeze', group: 'back' }], neighbor: { skin: 2.5 },
        pair: { style: 'lj/sf/coul/dsf', cutoff: 6, coulCutoff: 6, alpha: 0.2, shellEvery, clamp: Math.sqrt(3) },
        rigid: { templates: { water: [{ species: 'O', dx: 0, dy: 0 }, { species: 'H', dx: hx, dy: hy }, { species: 'H', dx: hx, dy: -hy }] }, molecules },
    };
    const toInput = new Int32Array(store.count).fill(-1);
    for (let i = 0; i < nPoint; i++) toInput[i] = i;
    for (let b = 0; b < w.count; b++) {
        toInput[w.o[b]] = nPoint + 3 * b;
        toInput[w.h[2 * b]] = nPoint + 3 * b + 1;
        toInput[w.h[2 * b + 1]] = nPoint + 3 * b + 2;
    }
    return { input, toInput };
}
