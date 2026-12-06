import { squareLattice, triangularLattice, honeycombLattice } from '../lattice/lattices.js';
import { IsingModel } from '../lattice/IsingModel.js';
import { PottsModel } from '../lattice/PottsModel.js';
import { LatticeGasModel } from '../lattice/LatticeGasModel.js';
import { metropolis, glauber, wolff, swendsenWang, kawasaki } from '../lattice/sweeps.js';
import { registerLatticeStyle, registerModelStyle, registerSweepStyle } from './registry.js';

const SIZE = { nx: null, ny: null, spacing: 'length' };
registerLatticeStyle('sq', { keys: SIZE, make: squareLattice });
registerLatticeStyle('tri', { keys: SIZE, make: triangularLattice });
registerLatticeStyle('hex', { keys: SIZE, make: honeycombLattice });

const model = Model => (p, { lattice }) => new Model({ lattice, ...p });
registerModelStyle('ising', { keys: { J: 'energy', h: 'energy' }, make: model(IsingModel) });
registerModelStyle('potts', { keys: { q: null, J: 'energy', h: 'energy' }, make: model(PottsModel) });
registerModelStyle('latticegas', { keys: { epsilon: 'energy', mu: 'energy' }, make: model(LatticeGasModel) });

registerSweepStyle('metropolis', { make: metropolis });
registerSweepStyle('glauber', { make: glauber });
registerSweepStyle('wolff', { keys: { clusters: null }, make: wolff });
registerSweepStyle('swendsen-wang', { make: swendsenWang });
registerSweepStyle('kawasaki', { make: kawasaki });
