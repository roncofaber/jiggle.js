import { LatticeSimulation } from '../lattice/LatticeSimulation.js';
import { createRng } from '../utils/random.js';
import { createUnits } from '../utils/units.js';
import { rejectUnknown } from '../utils/validate.js';
import { latticeStyle, modelStyle, sweepStyle, latticeStyleNames, modelStyleNames, sweepStyleNames } from './registry.js';
import './builtinLatticeStyles.js';

const TOP = ['units', 'lattice', 'model', 'sweep', 'temperature', 'init', 'seed'];

function styled(what, block, lookup, names, u) {
    if (!block || typeof block !== 'object') throw new RangeError(`createLattice: ${what} must be { style, ... }; styles: ${names().join(', ')}`);
    const { style, ...params } = block;
    const spec = lookup(style);
    if (!spec) throw new RangeError(`createLattice: unknown ${what} style '${style}'; known: ${names().join(', ')}`);
    rejectUnknown(`createLattice ${what} '${style}'`, params, Object.keys(spec.keys));
    const internal = Object.fromEntries(Object.entries(params).map(([k, v]) => [k, spec.keys[k] && typeof v === 'number' ? u.toInternal(spec.keys[k], v) : v]));
    return { spec, params: internal };
}

function initialState(init, model, count, rng) {
    if (!init || typeof init !== 'object') throw new RangeError("createLattice: init must be { style: 'random' | 'uniform', ... }");
    const { values } = model;
    if (init.style === 'uniform') {
        rejectUnknown("createLattice init 'uniform'", init, ['style', 'value']);
        if (!values.includes(init.value)) throw new RangeError(`createLattice: init value must be one of ${values.join(', ')}, got ${init.value}`);
        return new Array(count).fill(init.value);
    }
    if (init.style === 'random') {
        rejectUnknown("createLattice init 'random'", init, ['style', 'fraction']);
        if (init.fraction === undefined) return Array.from({ length: count }, () => values[Math.floor(rng.random() * values.length)]);
        if (values.length !== 2) throw new RangeError(`createLattice: init fraction needs a two-state model; this one has ${values.length} states`);
        if (!(init.fraction >= 0 && init.fraction <= 1)) throw new RangeError(`createLattice: init fraction must be in [0, 1], got ${init.fraction}`);
        return Array.from({ length: count }, () => values[rng.random() < init.fraction ? 1 : 0]);
    }
    throw new RangeError(`createLattice: unknown init style '${init.style}'; known: random, uniform`);
}

// A lattice Monte Carlo simulation from a SPPARKS-like description: lattice, model and sweep styles, a temperature,
// an initial state and a seed, in any units style.
export function createLattice(input) {
    if (!input || typeof input !== 'object') throw new RangeError('createLattice: input must be an object');
    rejectUnknown('createLattice', input, TOP);
    const { units = 'real', lattice, model, sweep, temperature, init = { style: 'random' }, seed } = input;
    if (temperature === undefined) throw new RangeError('createLattice: temperature is required');
    const u = createUnits(units);
    const L = styled('lattice', lattice, latticeStyle, latticeStyleNames, u);
    const lat = L.spec.make(L.params);
    const M = styled('model', model, modelStyle, modelStyleNames, u);
    const mod = M.spec.make(M.params, { lattice: lat });
    const S = styled('sweep', sweep, sweepStyle, sweepStyleNames, u);
    const sw = S.spec.make(S.params, { model: mod });
    const rng = createRng(seed);
    return new LatticeSimulation({ model: mod, sweep: sw, temperature, state: initialState(init, mod, lat.count, rng), rng, units: u });
}
