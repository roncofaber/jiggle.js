import test from 'node:test';
import assert from 'node:assert/strict';
import { readFileSync } from 'node:fs';
import { CASES, run, file } from './fixtures/golden/record.mjs';

// Exact, or to 1e-9 relative where a reordered floating-point sum makes exact equality impossible.
const close = (a, b) => a === b || Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(b));

for (const name of Object.keys(CASES)) {
    test(`golden trajectory: ${name}`, () => {
        const want = JSON.parse(readFileSync(file(name), 'utf8')), got = run(name);
        for (const key of ['x', 'y', 'vx', 'vy']) {
            assert.equal(got[key].length, want[key].length, `${key} count`);
            const bad = got[key].findIndex((v, i) => !close(v, want[key][i]));
            assert.equal(bad, -1, bad < 0 ? '' : `${key}[${bad}]: ${got[key][bad]} != ${want[key][bad]}`);
        }
    });
}
