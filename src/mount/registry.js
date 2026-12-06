import * as waterSlab from './scenes/waterSlab.js';
import * as lattice from './scenes/lattice.js';

const BUILT_IN = { waterSlab, lattice };

// A built-in scene by name, or a scene module loaded from a URL.
export const loadScene = async scene => BUILT_IN[scene] ?? import(/* @vite-ignore */ /* webpackIgnore: true */ scene);
export const isBuiltInScene = scene => Object.hasOwn(BUILT_IN, scene);
