import { TIP3P } from './forcefields.js';

export const STATE_VERSION = 3;
const OVERLAP = 0.7;

function firstDifference(a, b, path) {
    if (a && b && typeof a === 'object' && typeof b === 'object') {
        for (const k of new Set([...Object.keys(a), ...Object.keys(b)])) {
            const d = firstDifference(a[k], b[k], `${path}.${k}`);
            if (d) return d;
        }
        return null;
    }
    return a === b ? null : path;
}

export function validateStart(start, p) {
    if (!start || typeof start !== 'object') throw new TypeError('start must be an object from exportState()');
    if (start.version !== 2 && start.version !== STATE_VERSION) throw new RangeError(`Unsupported start version: ${start.version}`);
    if (start.version === STATE_VERSION) {
        const path = firstDifference(start.forceField, p.forceField, 'forceField');
        if (path) throw new RangeError(`start was built with a different ${path}`);
    }
    for (const k of ['latticeA', 'auLayers']) {
        if (start[k] !== p[k]) throw new RangeError(`start was built with ${k} ${start[k]}, not ${p[k]}`);
    }
    if ((start.vacuum ?? 0) !== p.vacuum) throw new RangeError(`start was built with vacuum ${start.vacuum ?? 0}, not ${p.vacuum}`);
    for (const k of ['Na', 'Cl', 'O']) {
        if (start.charges?.[k] !== p.charges[k]) throw new RangeError(`start was built with ${k} charge ${start.charges?.[k]}, not ${p.charges[k]}`);
    }
    if (!(start.width > 0 && start.height > 0)) throw new RangeError('start has no box');
    if (p.width > start.width || p.height > start.height) {
        throw new RangeError(`Box ${p.width} x ${p.height} is larger than the start ${start.width} x ${start.height}`);
    }
    const { water, ions, ionSpecies } = start;
    if (!Array.isArray(water) || water.length % 3 || !Array.isArray(ions) || !Array.isArray(ionSpecies) || ions.length !== 2 * ionSpecies.length) {
        throw new RangeError('start has malformed water or ion lists');
    }
    if (ionSpecies.some(k => k !== 'Na' && k !== 'Cl')) throw new RangeError('start has an unknown ion species');
    if (![...water, ...ions].every(Number.isFinite)) throw new RangeError('start has non-finite coordinates');
}

export function cropStart(start, { width, height, xMin, xMax, gold, pairSigma, ljIndex }) {
    const half = width / 2, shift = width - start.width;
    const mapX = x => x < half ? x : x >= start.width - half ? x + shift : null;
    const items = [];
    for (let m = 0; m < start.water.length; m += 3) {
        const x = mapX(start.water[m]), y = start.water[m + 1];
        if (x !== null && y >= 0 && y < height) items.push({ kind: 'W', x, y, theta: start.water[m + 2] });
    }
    start.ionSpecies.forEach((kind, n) => {
        const x = mapX(start.ions[2 * n]), y = start.ions[2 * n + 1];
        if (x !== null && y >= 0 && y < height) items.push({ kind, x, y });
    });
    const typeOf = it => ljIndex[it.kind === 'W' ? 'O' : it.kind];
    const oCom = 2 * TIP3P.mH * TIP3P.rOH * Math.cos(TIP3P.angle / 2) / (TIP3P.mO + 2 * TIP3P.mH);
    for (const it of items) {
        it.hx = it.kind === 'W' ? it.x - oCom * Math.cos(it.theta) : it.x;
        it.hy = it.kind === 'W' ? it.y - oCom * Math.sin(it.theta) : it.y;
    }
    const alive = new Uint8Array(items.length).fill(1);
    const close = (a, b, dx, dy) => {
        dy -= height * Math.round(dy / height);
        const r = OVERLAP * pairSigma(a, b);
        return dx * dx + dy * dy < r * r;
    };
    items.forEach((it, i) => {
        const t = typeOf(it);
        if (it.x < xMin || it.x > xMax) { alive[i] = 0; return; }
        for (const g of gold) if (close(t, 0, it.hx - g.x, it.hy - g.y)) { alive[i] = 0; break; }
    });
    for (let i = 0; i < items.length; i++) {
        if (!alive[i]) continue;
        for (let j = i + 1; j < items.length; j++) {
            if (!alive[j] || !alive[i]) continue;
            const a = items[i], b = items[j];
            if (!close(typeOf(a), typeOf(b), a.hx - b.hx, a.hy - b.hy)) continue;
            if (a.kind !== 'W' && b.kind === 'W') alive[j] = 0; else alive[i] = 0;
        }
    }
    const waterPos = [], ionList = [];
    items.forEach((it, i) => { if (alive[i]) (it.kind === 'W' ? waterPos : ionList).push(it); });
    const excess = ionList.filter(it => it.kind === 'Na').length - ionList.filter(it => it.kind === 'Cl').length;
    if (excess !== 0) {
        const species = excess > 0 ? 'Na' : 'Cl';
        const drop = new Set(ionList.filter(it => it.kind === species)
            .sort((p, q) => Math.abs(p.x - half) - Math.abs(q.x - half)).slice(0, Math.abs(excess)));
        return { waterPos, ionList: ionList.filter(it => !drop.has(it)) };
    }
    return { waterPos, ionList };
}

export function exportStart({ width, height, latticeA, auLayers, vacuum, charges, forceField, electrodeMode, water, store, ionFrom, ionCount }) {
    const round = v => Math.round(v * 1000) / 1000;
    const { x: bx, y: by, theta: th, count: nW } = water;
    const { x, y } = store;
    const waterList = [], ions = [], ionSpecies = [];
    const roundY = v => { const r = round(v); return r < height ? r : r - height; };
    for (let b = 0; b < nW; b++) {
        waterList.push(round(bx[b]), roundY(by[b]), round(((th[b] % (2 * Math.PI)) + 2 * Math.PI) % (2 * Math.PI)));
    }
    for (let i = ionFrom; i < ionFrom + ionCount; i++) { ionSpecies.push(store.species[i]); ions.push(round(x[i]), roundY(y[i])); }
    return { version: STATE_VERSION, width, height, latticeA, auLayers, ...(vacuum && { vacuum }), charges, forceField: structuredClone(forceField), electrodeMode, water: waterList, ions, ionSpecies };
}
