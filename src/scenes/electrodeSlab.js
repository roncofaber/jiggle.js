import { Simulation }            from '../core/Simulation.js';
import { LJForce }               from '../forces/LJForce.js';
import { ScreenedCoulomb2DForce } from '../forces/ScreenedCoulomb2DForce.js';
import { ConstantPotential }     from '../forces/ConstantPotential.js';
import { ThermalForce }          from '../forces/ThermalForce.js';
import { GroupRecenter }         from '../constraints/GroupRecenter.js';
import { SlabBoundary }          from '../boundaries/SlabBoundary.js';
import { RollingProfile }        from '../analysis/RollingProfile.js';
import { createRng }             from '../utils/random.js';
import { ELECTRODE_FF }          from '../forcefields.js';
import { rejectUnknown }         from '../utils/validate.js';

const ELECTRODE_OPTIONS = [
    'width', 'height', 'dt', 'temperature', 'gamma', 'waterDensity', 'pairsPerWater', 'coupling', 'lambda', 'ljCutoff', 'ljSkin',
    'auLayers', 'latticeA', 'electrodeMode', 'charge', 'chargeMode', 'potential', 'cpmEvery', 'cpmSites', 'ionBin', 'waterBin',
    'window', 'seed',
];

export function createElectrodeSlab(options = {}) {
    rejectUnknown('createElectrodeSlab', options, ELECTRODE_OPTIONS);
    const {
        width, height,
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
    const rng = createRng(seed);
    for (const [name, value] of Object.entries({ width, height, latticeA, lambda, ljCutoff })) {
        if (!Number.isFinite(value) || value <= 0) {
            throw new RangeError(`${name} must be finite and positive`);
        }
    }
    if (!Number.isInteger(auLayers) || auLayers <= 0) {
        throw new RangeError('auLayers must be a positive integer');
    }
    if (!Number.isFinite(ljSkin) || ljSkin < 0) {
        throw new RangeError('ljSkin must be finite and non-negative');
    }
    if (!Number.isFinite(coupling) || coupling < 0) {
        throw new RangeError('coupling must be finite and non-negative');
    }
    if (!['uniform', 'potential'].includes(chargeMode)) {
        throw new RangeError(`Unknown charge mode: ${chargeMode}`);
    }
    if (!['surface', 'all'].includes(cpmSites)) {
        throw new RangeError(`Unknown cpmSites: ${cpmSites}`);
    }
    if (!Number.isFinite(potential)) {
        throw new RangeError('potential must be finite');
    }
    if (!Number.isInteger(cpmEvery) || cpmEvery <= 0) {
        throw new RangeError('cpmEvery must be a positive integer');
    }
    const nRows = Math.max(3, Math.round(height / latticeA));
    const ySp = height / nRows;
    const rowGap = ySp * Math.sqrt(3) / 2;
    const surfXL = 1.2 + (auLayers - 1) * rowGap, surfXR = width - surfXL;
    if (surfXR - surfXL - 5.2 <= 0) {
        throw new RangeError('Electrode geometry leaves no positive fluid extent');
    }

    const sim = new Simulation({ count: 0, width, height, boundary: new SlabBoundary(), dt, maxSpeed: 0.25, rng });
    const store = sim.store;
    const electrodes = { left: [], right: [] };
    const surfL = [], surfR = [], backL = [], backR = [];

    const addAu = (xpos, layer, side) => {
        for (let row = 0; row < nRows; row++) {
            const i = store.add({
                x: xpos,
                y: (row + (layer % 2 ? 0.5 : 0)) * ySp,
                mass: ELECTRODE_FF.Au.mass,
                species: 'Au',
                radius: ELECTRODE_FF.Au.sigma / 2,
                charge: ELECTRODE_FF.Au.q,
                fixed: false,
            });
            electrodes[side].push(i);
            if (layer === 0) (side === 'left' ? backL : backR).push(i);
            if (layer === auLayers - 1) (side === 'left' ? surfL : surfR).push(i);
        }
    };
    const x0 = 1.2;
    for (let layer = 0; layer < auLayers; layer++) addAu(x0 + layer * rowGap, layer, 'left');
    for (let layer = 0; layer < auLayers; layer++) addAu(width - x0 - layer * rowGap, layer, 'right');

    const fx0 = surfXL + 2.6, fx1 = surfXR - 2.6;
    const area = (fx1 - fx0) * height;
    const nW = Math.round(area * waterDensity), nPair = Math.round(nW * pairsPerWater);
    const kinds = [];
    for (let i = 0; i < nPair; i++) kinds.push('Na', 'Cl');
    for (let i = 0; i < nW; i++) kinds.push('W');
    for (let i = kinds.length - 1; i > 0; i--) {
        const j = (rng.random() * (i + 1)) | 0;
        [kinds[i], kinds[j]] = [kinds[j], kinds[i]];
    }
    const cols = Math.ceil(Math.sqrt(kinds.length * (fx1 - fx0) / height));
    const rows = Math.ceil(kinds.length / cols);
    kinds.forEach((kind, n) => {
        const col = n % cols, row = (n / cols) | 0;
        store.add({
            x: fx0 + (col + 0.5 + (rng.random() - 0.5) * 0.3) * (fx1 - fx0) / cols,
            y: (row + 0.5 + (rng.random() - 0.5) * 0.3) * height / rows,
            mass: ELECTRODE_FF[kind].mass,
            species: kind,
            radius: ELECTRODE_FF[kind].sigma / 2,
            charge: ELECTRODE_FF[kind].q,
            fixed: false,
        });
    });

    const lj = new LJForce({ species: ELECTRODE_FF, cutoff: ljCutoff, skin: ljSkin });
    const coulomb = new ScreenedCoulomb2DForce({ coupling, lambda });
    coulomb.probeRepulsionSkip = new Set([...electrodes.left, ...electrodes.right]);
    const thermostat = new ThermalForce({ temperature, gamma, rng });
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
    sim.addForce(coulomb).addForce(thermostat);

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

    let recenterConstraints = [];
    const setElectrodeMode = mode => {
        if (!['anchored', 'frozen', 'recenter'].includes(mode)) throw new RangeError(`Unknown electrode mode: ${mode}`);
        for (const constraint of recenterConstraints) sim.removeConstraint(constraint);
        recenterConstraints = [];
        const gold = [...electrodes.left, ...electrodes.right];
        for (const i of gold) store.fixed[i] = 0;
        if (mode === 'recenter') {
            for (const indices of [electrodes.left, electrodes.right]) {
                const constraint = new GroupRecenter({ indices });
                recenterConstraints.push(constraint);
                sim.addConstraint(constraint);
            }
            return;
        }
        const fixed = mode === 'frozen' ? gold : [...backL, ...backR];
        for (const i of fixed) {
            store.fixed[i] = 1;
            store.vx[i] = 0;
            store.vy[i] = 0;
        }
    };
    const setCharge = q => {
        if (cpm) throw new Error("setCharge needs chargeMode 'uniform'; use setPotential");
        for (const i of surfL) store.charge[i] = q;
        for (const i of surfR) store.charge[i] = -q;
    };
    const setPotential = dV => {
        if (!cpm) throw new Error("setPotential needs chargeMode 'potential'; use setCharge");
        cpm.setPotential(dV);
        cpm.update(store, sim);
    };
    const setCpmSites = mode => {
        if (!cpm) throw new Error("setCpmSites needs chargeMode 'potential'");
        cpm.setSites(mode);
        cpm.update(store, sim);
    };
    setElectrodeMode(electrodeMode);
    if (cpm) cpm.update(store, sim);
    else setCharge(charge);

    let timeFs = 0;
    const advance = sim.step.bind(sim);
    sim.step = (context = {}) => {
        advance(context);
        timeFs += sim.dt;
    };

    return {
        sim, store, coulomb, cpm, thermostat, profiles, surfXL, surfXR, electrodes,
        setCharge,
        setPotential,
        setCpmSites,
        setElectrodeMode,
        setProbe(p) { coulomb.probe = p; },
        relax(steps = 500) {
            const dt0 = sim.dt, gamma0 = thermostat.gamma, maxSpeed0 = sim.maxSpeed;
            sim.dt = 0.5;
            thermostat.gamma = 0.2;
            sim.maxSpeed = 0.05;
            try {
                for (let k = 0; k < steps; k++) advance();
            } finally {
                sim.dt = dt0;
                thermostat.gamma = gamma0;
                sim.maxSpeed = maxSpeed0;
            }
        },
        sample() {
            profiles.ions.sample(store);
            profiles.water.sample(store);
        },
        get timeFs() { return timeFs; },
    };
}
