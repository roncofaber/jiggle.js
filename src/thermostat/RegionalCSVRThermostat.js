import { Thermostat } from './Thermostat.js';
import { rescaleFactor } from './csvr.js';
import { KB, FORCE_CONV } from '../utils/units.js';

// CSVR in slabs of width `region` (Å) along `axis`: each channel's entries are binned by position (a body's centre for
// its channels), adjacent bins are merged left to right until each holds at least minDof degrees of freedom, and each
// merged bin gets its own factor, with the degrees of freedom of its atoms less the holonomic constraints inside it. Heat made in one slab is removed there, not from the whole box, while each slab
// still samples the canonical distribution. A slab with no entries is skipped.
export class RegionalCSVRThermostat extends Thermostat {
    constructor({ tau = 100, region = 20, axis = 'x', minDof = 10, ...options } = {}) {
        super(options);
        if (!(tau > 0)) throw new RangeError('RegionalCSVRThermostat: tau must be positive');
        if (!(region > 0)) throw new RangeError('RegionalCSVRThermostat: region must be positive');
        if (axis !== 'x' && axis !== 'y') throw new RangeError(`RegionalCSVRThermostat: axis must be 'x' or 'y', got ${axis}`);
        if (!Number.isInteger(minDof) || minDof <= 0) throw new RangeError('RegionalCSVRThermostat: minDof must be a positive integer');
        this.tau = tau;
        this.region = region;
        this.axis = axis;
        this.minDof = minDof;
    }

    apply(channels, dt, sim) {
        const kBT = KB * this.temperature * FORCE_CONV, c = Math.exp(-dt / this.tau);
        const length = this.axis === 'x' ? sim.width : sim.height;
        const nBins = Math.max(1, Math.ceil(length / this.region));
        for (const ch of channels) {
            const { slot, v, mass } = ch, pos = this.axis === 'x' ? ch.x : ch.y, nc = v.length;
            const bin = new Int32Array(slot.length), K = new Float64Array(nBins), n = new Int32Array(nBins);
            for (let e = 0; e < slot.length; e++) {
                const j = slot[e], b = Math.min(nBins - 1, Math.max(0, Math.floor(pos[j] / this.region)));
                bin[e] = b;
                n[b]++;
                let s = 0;
                for (let k = 0; k < nc; k++) s += v[k][j] * v[k][j];
                K[b] += 0.5 * mass[j] * s;
            }
            // merged[b] is the first bin of the group bin b belongs to
            const merged = new Int32Array(nBins), factor = new Float64Array(nBins).fill(1);
            let start = 0, dof = 0, last = -1;
            for (let b = 0; b < nBins; b++) {
                dof += n[b] * nc;
                merged[b] = start;
                if (dof >= this.minDof) { last = start; start = b + 1; dof = 0; }
            }
            if (start < nBins && last >= 0) for (let b = start; b < nBins; b++) merged[b] = last;
            const groupK = new Float64Array(nBins), groupDof = new Int32Array(nBins);
            for (let b = 0; b < nBins; b++) { groupK[merged[b]] += K[b]; groupDof[merged[b]] += n[b] * nc; }
            const holonomic = ch.name === 'atoms' ? sim.constraints.filter(c => c.holonomic) : [];
            if (holonomic.length) {
                const binOf = new Map();
                for (let e = 0; e < slot.length; e++) binOf.set(ch.atom[e], merged[bin[e]]);
                for (let b = 0; b < nBins; b++) {
                    if (merged[b] !== b || !groupDof[b]) continue;
                    const inside = { has: i => binOf.get(i) === b };
                    for (const c of holonomic) groupDof[b] -= c.dof(inside);
                    groupDof[b] = Math.max(1, groupDof[b]);
                }
            }
            for (let b = 0; b < nBins; b++) {
                if (merged[b] === b && groupDof[b] > 0) factor[b] = rescaleFactor(this.rng, groupK[b], groupDof[b], kBT, c);
            }
            for (let e = 0; e < slot.length; e++) {
                const f = factor[merged[bin[e]]];
                if (f !== 1) for (let k = 0; k < nc; k++) v[k][slot[e]] *= f;
            }
        }
    }
}
