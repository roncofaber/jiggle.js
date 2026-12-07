import { Simulation }            from '../core/Simulation.js';
import { LJForce }               from '../pair/LJForce.js';
import { ScreenedCoulomb2DForce } from '../pair/ScreenedCoulomb2DForce.js';
import { ConstantPotential }     from '../fix/ConstantPotential.js';
import { LangevinThermostat }    from '../thermostat/LangevinThermostat.js';
import { SlabBoundary }          from '../boundary/SlabBoundary.js';
import { RollingProfile }        from '../compute/RollingProfile.js';
import { createRng }             from '../utils/random.js';
import { ELECTRODE_FF }          from './forcefields.js';
import { rejectUnknown, positive, nonNegative } from '../utils/validate.js';
import {
    checkElectrodeOptions, resolveSlabForceField, addElectrodes, fluidSlots, electrodeModes, electrodeCharges, relaxWith,
} from './slab.js';

const ELECTRODE_OPTIONS = [
    'width', 'height', 'dt', 'temperature', 'gamma', 'waterDensity', 'pairsPerWater', 'coupling', 'lambda', 'ljCutoff', 'ljSkin',
    'forceField', 'auLayers', 'latticeA', 'electrodeMode', 'charge', 'chargeMode', 'potential', 'cpmEvery', 'cpmSites', 'ionBin', 'waterBin',
    'window', 'seed',
];

export function createElectrodeSlab(options = {}) {
    rejectUnknown('createElectrodeSlab', options, ELECTRODE_OPTIONS);
    const {
        width, height, forceField,
        dt = 0.75,
        temperature = 300, gamma = 0.01,
        waterDensity = 0.060,
        pairsPerWater = 1 / 22,
        coupling = 2.0, lambda = 6.0, ljCutoff = 10, ljSkin = 1.5,
        auLayers = 3, latticeA = 2.94,
        electrodeMode = 'anchored', charge = 0.5,
        chargeMode = 'uniform', potential = 0, cpmEvery = 1, cpmSites = 'surface',
        ionBin = 1.0, waterBin = 0.5, window = 900, seed,
    } = options;
    const sites = Object.keys(ELECTRODE_FF).filter(k => k !== 'pairs');
    const ff = resolveSlabForceField(ELECTRODE_FF, forceField, {
        fields: Object.fromEntries(sites.map(k => [k, ['epsilon', 'sigma', 'mass', 'q']])), pairSpecies: sites,
    });
    const rng = createRng(seed);
    for (const [name, value] of Object.entries({ width, height, latticeA, lambda, ljCutoff })) positive(name, value);
    nonNegative('ljSkin', ljSkin);
    nonNegative('coupling', coupling);
    checkElectrodeOptions({ auLayers, electrodeMode, charge, chargeMode, chargeModes: ['uniform', 'potential'], potential, cpmEvery, cpmSites });
    const nRows = Math.max(3, Math.round(height / latticeA));
    const ySp = height / nRows;
    const rowGap = ySp * Math.sqrt(3) / 2;
    const surfXL = 1.2 + (auLayers - 1) * rowGap, surfXR = width - surfXL;
    if (surfXR - surfXL - 5.2 <= 0) {
        throw new RangeError('Electrode geometry leaves no positive fluid extent');
    }

    const sim = new Simulation({ count: 0, width, height, boundary: new SlabBoundary(), dt, maxSpeed: 0.25, rng });
    const store = sim.store;
    const x0 = 1.2;
    const { electrodes, surfL, surfR, backL, backR } = addElectrodes(store, {
        auLayers, nRows, ySp, gold: ff.Au, charge: ff.Au.q,
        layerX: (layer, side) => side === 'left' ? x0 + layer * rowGap : width - x0 - layer * rowGap,
        staggered: layer => layer % 2 === 1,
    });

    for (const { kind, x, y } of fluidSlots({ xMin: surfXL + 2.6, xMax: surfXR - 2.6, height, waterDensity, pairsPerWater, rng })) {
        store.add({ x, y, mass: ff[kind].mass, species: kind, radius: ff[kind].sigma / 2, charge: ff[kind].q, fixed: false });
    }

    const { pairs: _pairs, ...speciesOnly } = ff;
    const lj = new LJForce({ species: speciesOnly, overrides: ff.pairs, cutoff: ljCutoff, skin: ljSkin });
    const coulomb = new ScreenedCoulomb2DForce({ coupling, lambda });
    coulomb.probeRepulsionSkip = new Set([...electrodes.left, ...electrodes.right]);
    const thermostat = new LangevinThermostat({ temperature, gamma, rng });
    const meanX = list => list.reduce((t, i) => t + store.x[i], 0) / list.length;
    const cpm = chargeMode === 'potential'
        ? new ConstantPotential({
            coulomb, left: electrodes.left, right: electrodes.right, potential, every: cpmEvery, sites: cpmSites,
            planeLeft: surfXL - rowGap / 2 - meanX(electrodes.left),
            planeRight: surfXR + rowGap / 2 - meanX(electrodes.right),
        })
        : null;
    sim.addForce(lj);
    if (cpm) sim.addForce(cpm);
    sim.addForce(coulomb).addThermostat(thermostat);

    const profiles = {
        ions: new RollingProfile({
            width, bin: ionBin, window, groups: ['Na', 'Cl'],
            classify: (s, i) => s.species[i] === 'Na' || s.species[i] === 'Cl' ? s.species[i] : null,
        }),
        water: new RollingProfile({
            width, bin: waterBin, window, groups: ['W'],
            classify: (s, i) => s.species[i] === 'W' ? 'W' : null,
        }),
    };

    const { set: setElectrodeMode } = electrodeModes({ sim, store, electrodes, back: [...backL, ...backR] });
    const { setCharge, setPotential, setCpmSites } = electrodeCharges({ sim, store, cpm, surfL, surfR });
    setElectrodeMode(electrodeMode);
    if (cpm) cpm.update(store, sim);
    else setCharge(charge);

    return {
        sim, store, forceField: ff, coulomb, cpm, thermostat, profiles, surfXL, surfXR, electrodes,
        setCharge,
        setPotential,
        setCpmSites,
        setElectrodeMode,
        setProbe(p) { coulomb.probe = p; },
        relax(steps = 500) {
            const timeFs = sim.timeFs;
            sim.ledger.bump();
            try {
                relaxWith([[sim, 'dt', 0.5], [thermostat, 'gamma', 0.2], [sim, 'maxSpeed', 0.05]], steps, () => sim.step());
            } finally {
                sim.timeFs = timeFs;
            }
        },
        sample() {
            profiles.ions.sample(store);
            profiles.water.sample(store);
        },
        get timeFs() { return sim.timeFs; },
    };
}
