// Worker entry for bundled apps: a bundler that inlines jiggle into an app chunk cannot start the worker from jiggle's own
// file, so the app starts this one, e.g. mount(canvas, { worker: () => new Worker(new URL('jiggle.js/worker', import.meta.url), { type: 'module' }) }).
import { installHost } from './mount/host.js';

installHost(globalThis);
