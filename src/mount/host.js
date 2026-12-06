import { createEngine } from './engine.js';
import { loadScene } from './registry.js';

export const HOST_MARK = 'jiggle-host';

// True only in a dedicated worker, for the copy of jiggle that mount started it with (its own URL carries the marker):
// importing jiggle anywhere else, including a user's own worker or a scene module inside the host worker, installs
// nothing.
export function isHostScope(scope, url = import.meta.url) {
    return !!scope && typeof scope.importScripts === 'function' && typeof scope.postMessage === 'function'
        && !('document' in scope) && new URL(url).hash === '#' + HOST_MARK;
}

export function installHost(scope) {
    let engine = null, queue = Promise.resolve();
    const post = msg => scope.postMessage(msg);
    scope.onmessage = e => {
        const msg = e.data;
        queue = queue.then(() => {
            try {
                if (msg.type === 'init') engine = createEngine({ canvas: msg.canvas, extras: msg.extras, post, loadScene, reduced: msg.reduced, debug: msg.debug });
                else engine?.handle(msg);
            } catch (err) {
                post({ type: 'error', message: String(err && err.stack || err) });
            }
        });
    };
    scope.onunhandledrejection = e => post({ type: 'error', message: String(e.reason && e.reason.stack || e.reason) });
    post({ type: 'hello' });
}

if (isHostScope(globalThis)) installHost(globalThis);
