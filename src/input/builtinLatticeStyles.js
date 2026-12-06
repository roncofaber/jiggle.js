import { squareLattice, triangularLattice, honeycombLattice } from '../lattice/lattices.js';
import { IsingModel } from '../lattice/IsingModel.js';
import { metropolis, wolff } from '../lattice/sweeps.js';
import { registerLatticeStyle, registerModelStyle, registerSweepStyle } from './registry.js';

const SIZE = { nx: null, ny: null, spacing: 'length' };
registerLatticeStyle('sq', { keys: SIZE, make: squareLattice });
registerLatticeStyle('tri', { keys: SIZE, make: triangularLattice });
registerLatticeStyle('hex', { keys: SIZE, make: honeycombLattice });

registerModelStyle('ising', { keys: { J: 'energy', h: 'energy' }, make: (p, { lattice }) => new IsingModel({ lattice, ...p }) });

registerSweepStyle('metropolis', { make: metropolis });
registerSweepStyle('wolff', { keys: { clusters: null }, make: wolff });
