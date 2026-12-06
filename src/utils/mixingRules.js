import { rejectUnknown } from './validate.js';

export function pairKey(a, b) {
    return a <= b ? `${a}-${b}` : `${b}-${a}`;
}

// Cross terms keyed 'A-B' in either order, re-keyed by pairKey; a key naming an unknown species, or a pair given twice, throws.
export function normalizePairs(overrides, names) {
    const known = new Set(names), out = {};
    for (const [key, value] of Object.entries(overrides)) {
        const parts = key.split('-');
        if (parts.length !== 2 || !known.has(parts[0]) || !known.has(parts[1])) {
            throw new RangeError(`cross term '${key}' must be 'A-B' with A and B among ${[...known].join(', ')}`);
        }
        const k = pairKey(parts[0], parts[1]);
        if (k in out) throw new RangeError(`cross term ${k} is given twice`);
        out[k] = value;
    }
    return out;
}

// Cross terms of a model: the given ones merged key by key over the defaults, either key order; 'mix' removes a
// default so the pair mixes. Returns explicit pairs only, keyed by pairKey.
function checkLJPair(key, p) {
    if (p && typeof p === 'object') rejectUnknown(`forceField.pairs ${key}`, p, ['epsilon', 'sigma']);
    if (!p || typeof p !== 'object' || !(Number.isFinite(p.sigma) && p.sigma > 0) || !(Number.isFinite(p.epsilon) && p.epsilon >= 0)) {
        throw new RangeError(`forceField.pairs ${key} needs a finite positive sigma and a non-negative epsilon, or 'mix'`);
    }
}

export function resolvePairs(defaults, given, sites, checkEntry = checkLJPair) {
    if (!given || typeof given !== 'object') throw new RangeError('forceField.pairs must be an object');
    const out = normalizePairs(defaults ?? {}, sites);
    for (const [key, p] of Object.entries(normalizePairs(given, sites))) {
        if (p === 'mix') { delete out[key]; continue; }
        checkEntry(key, p);
        out[key] = p;
    }
    return out;
}

// Lorentz-Berthelot: sigma arithmetic, epsilon geometric
export function ljMix(pA, pB) {
    return {
        sigma:   (pA.sigma + pB.sigma) / 2,
        epsilon: Math.sqrt(pA.epsilon * pB.epsilon),
    };
}

// Morse: De geometric, re arithmetic, a geometric
export function morseMix(pA, pB) {
    return {
        De: Math.sqrt(pA.De * pB.De),
        re: (pA.re + pB.re) / 2,
        a:  Math.sqrt(pA.a * pB.a),
    };
}

// Build full pair lookup table; overrides replace computed cross-pair values
export function buildPairTable(speciesParams, mixFn, overrides = {}) {
    const keys = Object.keys(speciesParams);
    overrides = normalizePairs(overrides, keys);
    const table = {};
    for (let i = 0; i < keys.length; i++) {
        for (let j = i; j < keys.length; j++) {
            const k = pairKey(keys[i], keys[j]);
            table[k] = k in overrides
                ? overrides[k]
                : mixFn(speciesParams[keys[i]], speciesParams[keys[j]]);
        }
    }
    return table;
}
