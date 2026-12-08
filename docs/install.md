# Installation

[README](../README.md) · Installation · [Scenes](scenes.md) · [Building a system](building-a-system.md) · [Reactions](reactions.md) · [Lattice Monte Carlo](lattice.md) · [Reference](reference.md) · [Units](units.md)

jiggle is not on npm yet. Use one of the builds in `dist/`, or install the package from GitHub.

## Copying a build

| File | Use |
|------|-----|
| `jiggle.esm.js` | The whole library as one ES module; it starts its own worker |
| `jiggle.esm.min.js` | The same, minified, with `jiggle.esm.min.js.map` beside it |
| `jiggle.umd.js` | A script tag; defines the global `Jiggle` and runs scenes on the main thread |
| `jiggle.worker.js` | The worker entry, for a bundled app or `workerUrl` (see [Worker](scenes.md#worker)) |
| `jiggle.d.ts` | Type declarations for the whole API |

Copy the file into your site and import it by path:

```js
import { mount } from './jiggle.esm.js';
```

A scene module must import the same file as the page. Note the version you copied (`package.json`, `CHANGELOG.md`); each [release](https://github.com/roncofaber/jiggle.js/releases) carries the same files.

## Installing from GitHub

```sh
npm install github:roncofaber/jiggle.js            # latest main
npm install github:roncofaber/jiggle.js#v0.30.1    # a tag or commit
```

```js
import { createSystem } from 'jiggle.js';
```

The package is ESM only. A browser without a bundler needs an import map for the bare `'jiggle.js'` specifier. A bundled app starts the worker from the `jiggle.js/worker` entry (see [Worker](scenes.md#worker)).
