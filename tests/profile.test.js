import test from 'node:test';
import assert from 'node:assert/strict';
import { RollingProfile, ParticleStore } from '../src/index.js';

test('mean is exact over the last N samples', () => {
    const profile = new RollingProfile({
        width: 2, bin: 1, window: 3, groups: ['A', 'B'],
        classify: () => null,
    });
    profile.push({ A: Float64Array.of(100, 100), B: Float64Array.of(0, 0) });
    profile.push({ A: Float64Array.of(1, 2),     B: Float64Array.of(2, 4) });
    profile.push({ A: Float64Array.of(2, 4),     B: Float64Array.of(4, 8) });
    profile.push({ A: Float64Array.of(4, 8),     B: Float64Array.of(8, 16) });
    profile.push({ A: Float64Array.of(8, 16),    B: Float64Array.of(16, 32) });

    assert.deepEqual(profile.mean('A'), Float64Array.of(14 / 3, 28 / 3));
    assert.deepEqual(profile.mean('B'), Float64Array.of(28 / 3, 56 / 3));
});

test('mean while filling averages only what was pushed', () => {
    const profile = new RollingProfile({
        width: 2, bin: 1, window: 4, groups: ['A'],
        classify: () => null,
    });
    assert.deepEqual(profile.mean('A'), Float64Array.of(0, 0));

    profile.push({ A: Float64Array.of(2, 4) });
    profile.push({ A: Float64Array.of(4, 8) });
    assert.deepEqual(profile.mean('A'), Float64Array.of(3, 6));
});

test('setWindow resets the buffer', () => {
    const profile = new RollingProfile({
        width: 2, bin: 1, window: 3, groups: ['A'],
        classify: () => null,
    });
    profile.push({ A: Float64Array.of(100, 100) });
    profile.setWindow(2);

    assert.deepEqual(profile.mean('A'), Float64Array.of(0, 0));
    profile.push({ A: Float64Array.of(6, 10) });
    assert.deepEqual(profile.mean('A'), Float64Array.of(6, 10));
    profile.push({ A: Float64Array.of(2, 4) });
    assert.deepEqual(profile.mean('A'), Float64Array.of(4, 7));
});

test('sample bins classified particles and ignores positions outside the domain', () => {
    const store = new ParticleStore(8);
    store.add({ x: 0,     y: 0, species: 'A' });
    store.add({ x: 1.9,   y: 0, species: 'A' });
    store.add({ x: 2,     y: 0, species: 'A' });
    store.add({ x: 4.999, y: 0, species: 'B' });
    store.add({ x: -0.1,  y: 0, species: 'A' });
    store.add({ x: 5,     y: 0, species: 'A' });
    store.add({ x: 2.5,   y: 0, species: 'C' });
    const profile = new RollingProfile({
        width: 5, bin: 2, window: 2, groups: ['A', 'B'],
        classify: (s, i) => s.species[i] === 'C' ? null : s.species[i],
    });

    assert.equal(profile.bins, 3);
    profile.sample(store);
    assert.deepEqual(profile.mean('A'), Float64Array.of(2, 1, 0));
    assert.deepEqual(profile.mean('B'), Float64Array.of(0, 0, 1));
});

test('sample uses y positions when axis is y', () => {
    const store = new ParticleStore(4);
    store.add({ x: 0, y: 5,   species: 'A' });
    store.add({ x: 0, y: 2.5, species: 'A' });
    const profile = new RollingProfile({
        width: 6, bin: 2, window: 1, groups: ['A'], axis: 'y',
        classify: (s, i) => s.species[i],
    });

    profile.sample(store);
    assert.deepEqual(profile.mean('A'), Float64Array.of(0, 1, 1));
});

test('a weight bins each particle with its value, and density divides by the bin area', () => {
    const store = new ParticleStore(4);
    store.add({ x: 0.5, y: 0, species: 'A', charge: 0.5 });
    store.add({ x: 0.7, y: 0, species: 'A', charge: -1 });
    store.add({ x: 2.5, y: 0, species: 'A', charge: 2 });
    const profile = new RollingProfile({
        width: 4, bin: 2, window: 1, groups: ['q'],
        classify: () => 'q', weight: (s, i) => s.charge[i],
    });
    profile.sample(store);
    assert.deepEqual(profile.mean('q'), Float64Array.of(-0.5, 2));
    assert.deepEqual(profile.density('q', 10), Float64Array.of(-0.025, 0.1));
});

test('density divides the partial last bin by its own width', () => {
    const p = new RollingProfile({ width: 10, bin: 4, window: 1, groups: ['a'], classify: () => 'a' });
    p.sample({ x: Float64Array.of(1, 9), count: 2 });
    assert.deepEqual([...p.density('a', 1)], [0.25, 0, 0.5]);
});
