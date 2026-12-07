// Validates a look description and fills in the defaults; see docs/reference.md#renderers for the format.
const SPRITE = ['fill', 'stroke', 'strokeWidth', 'radius', 'inset', 'opacity', 'glyph', 'glyphWidth', 'hatch', 'wobble', 'shadow', 'angle'];
const SPRITE_DEFAULTS = {
    fill: '#ffffff', stroke: null, strokeWidth: 1, radius: 1, inset: 0, opacity: 1, glyph: null, glyphWidth: null,
    hatch: 0, wobble: null, shadow: 0, angle: 0,
};
const MARKS = {
    disc: { channels: SPRITE, defaults: SPRITE_DEFAULTS, select: true, points: true },
    square: { channels: SPRITE, defaults: SPRITE_DEFAULTS, select: true, points: true },
    triangle: { channels: SPRITE, defaults: SPRITE_DEFAULTS, select: true, points: true },
    glow: { channels: ['color', 'radius', 'opacity'], defaults: { color: '#ffffff', radius: 1, opacity: 1 }, select: true, points: true },
    links: { channels: ['within', 'color', 'width', 'opacity'], defaults: { within: null, color: '#ffffff', width: 1, opacity: 1 }, select: true },
    box: { channels: ['color', 'width'], defaults: { color: '#ffffff', width: 1 } },
};
export const SPRITE_MARKS = ['disc', 'square', 'triangle', 'glow'];

// The encodings each channel takes; a channel not listed takes constants only.
const ENCODABLE = {
    fill: ['species', 'property', 'charge'], stroke: ['species', 'property', 'charge'], color: ['species', 'property', 'charge'],
    radius: ['species', 'property', 'radius'], opacity: ['species', 'property', 'charge'], glyph: ['species', 'property', 'charge'],
    angle: ['velocity'],
};

const fail = (where, msg) => { throw new RangeError(`${where}: ${msg}`); };
const reject = (where, given, allowed, what = 'key') => {
    for (const k of Object.keys(given)) if (!allowed.includes(k)) fail(where, `unknown ${what} '${k}'; accepted: ${allowed.join(', ')}`);
};
const isObject = v => v !== null && typeof v === 'object' && !Array.isArray(v);

function checkConstant(where, name, v) {
    const num = (ok, need) => { if (typeof v !== 'number' || !Number.isFinite(v) || !ok(v)) fail(where, `${name} needs ${need}, got ${v}`); };
    switch (name) {
        case 'fill': case 'stroke':
            if (v !== null && typeof v !== 'string') fail(where, `${name} needs a CSS colour or null, got ${v}`); break;
        case 'color':
            if (typeof v !== 'string') fail(where, `color needs a CSS colour, got ${v}`); break;
        case 'radius': case 'within': num(x => x > 0, 'a number > 0'); break;
        case 'opacity': num(x => x >= 0 && x <= 1, 'a number in [0, 1]'); break;
        case 'angle': num(() => true, 'a finite number'); break;
        case 'glyphWidth': if (v !== null) num(x => x >= 0, 'a number >= 0 or null'); break;
        case 'glyph': if (v !== null && v !== '+' && v !== '-') fail(where, `glyph needs '+', '-' or null, got ${v}`); break;
        case 'wobble':
            if (v === null) break;
            if (!isObject(v)) fail(where, `wobble needs { amplitude, variants, seed } or null, got ${v}`);
            reject(`${where} wobble`, v, ['amplitude', 'variants', 'seed']);
            if (!(Number.isFinite(v.amplitude) && v.amplitude >= 0)) fail(where, `wobble amplitude needs a number >= 0, got ${v.amplitude}`);
            if (v.variants !== undefined && !(Number.isInteger(v.variants) && v.variants > 0)) fail(where, `wobble variants needs a positive integer, got ${v.variants}`);
            if (v.seed !== undefined && !(Number.isInteger(v.seed) && v.seed >= 0)) fail(where, `wobble seed needs an integer >= 0, got ${v.seed}`);
            break;
        default: num(x => x >= 0, 'a number >= 0');
    }
}

function checkEncoding(where, name, enc) {
    const allowed = ENCODABLE[name];
    if (!allowed) fail(where, `${name} takes a constant, not an encoding`);
    if (!allowed.includes(enc.by)) fail(where, `${name}: unknown by '${enc.by}'; accepted: ${allowed.join(', ')}`);
    const w = `${where} ${name}`;
    const values = (keys = null) => {
        if (!isObject(enc.values)) fail(w, 'values needs an object');
        if (keys) reject(w + ' values', enc.values, keys);
        for (const v of Object.values(enc.values)) checkConstant(w, name, v);
    };
    if (enc.by === 'species' || enc.by === 'property') {
        reject(w, enc, enc.by === 'species' ? ['by', 'values', 'default'] : ['by', 'name', 'values', 'default']);
        if (enc.by === 'property' && typeof enc.name !== 'string') fail(w, 'property encoding needs a name');
        values();
        if (enc.default !== undefined) checkConstant(w, name, enc.default);
        return { ...enc };
    }
    if (enc.by === 'charge') {
        if (name === 'glyph') { reject(w, enc, ['by']); return { by: 'charge' }; }
        if (name === 'opacity') {
            reject(w, enc, ['by', 'abs', 'normalize', 'cutoff']);
            const { abs = true, normalize = null, cutoff = 0 } = enc;
            if (typeof abs !== 'boolean') fail(w, 'abs needs a boolean');
            checkConstant(w, 'cutoff', cutoff);
            let norm = null;
            if (normalize !== null) {
                if (!isObject(normalize)) fail(w, 'normalize needs { fraction, smoothMs, min } or null');
                reject(w + ' normalize', normalize, ['fraction', 'smoothMs', 'min']);
                norm = { fraction: 0.35, smoothMs: 325, min: 0.005, ...normalize };
                for (const k of ['fraction', 'smoothMs', 'min']) checkConstant(w + ' normalize', k, norm[k]);
            }
            return { by: 'charge', abs, normalize: norm, cutoff };
        }
        reject(w, enc, ['by', 'values']);
        values(['positive', 'negative', 'zero']);
        return { by: 'charge', values: { ...enc.values } };
    }
    reject(w, enc, ['by']);
    return { by: enc.by };
}

function checkSelect(where, select) {
    if (!isObject(select)) fail(where, 'select needs an object');
    reject(where + ' select', select, ['species', 'kinematic', 'fixed', 'indices']);
    const out = {};
    if (select.species !== undefined) {
        const sp = typeof select.species === 'string' ? [select.species] : select.species;
        if (!Array.isArray(sp) || !sp.every(s => typeof s === 'string')) fail(where, 'select species needs a name or an array of names');
        out.species = sp;
    }
    for (const k of ['kinematic', 'fixed']) {
        if (select[k] === undefined) continue;
        if (typeof select[k] !== 'boolean') fail(where, `select ${k} needs a boolean`);
        out[k] = select[k];
    }
    if (select.indices !== undefined) {
        const idx = Array.from(select.indices ?? []);
        if (!idx.every(i => Number.isInteger(i) && i >= 0)) fail(where, 'select indices needs non-negative integers');
        out.indices = idx;
    }
    return out;
}

export function normalizeMark(raw, k) {
    const where = `look marks[${k}]`;
    if (!isObject(raw)) fail(where, 'needs an object');
    const def = MARKS[raw.mark];
    if (!def) fail(where, `unknown mark '${raw.mark}'; accepted: ${Object.keys(MARKS).join(', ')}`);
    const at = `${where} (${raw.mark})`;
    reject(at, raw, ['id', 'mark', 'visible', ...(def.select ? ['select'] : []), ...(def.points ? ['points'] : []), ...def.channels]);
    if (raw.id !== undefined && typeof raw.id !== 'string') fail(at, 'id needs a string');
    if (raw.visible !== undefined && typeof raw.visible !== 'boolean') fail(at, 'visible needs a boolean');
    if (raw.select !== undefined && raw.points !== undefined) fail(at, 'give select or points, not both');
    const mark = { id: raw.id ?? null, mark: raw.mark, visible: raw.visible ?? true, select: null, points: null, channels: {} };
    if (raw.select !== undefined) mark.select = checkSelect(at, raw.select);
    if (raw.points !== undefined) {
        if (!Array.isArray(raw.points) || !raw.points.every(p => Array.isArray(p) && p.length === 2 && p.every(Number.isFinite))) fail(at, 'points needs an array of [x, y] in Å');
        mark.points = raw.points.map(([x, y]) => [x, y]);
    }
    for (const name of def.channels) {
        const v = raw[name] === undefined ? def.defaults[name] : raw[name];
        if (isObject(v) && 'by' in v) {
            if (mark.points) fail(at, `${name}: a points mark takes constants only`);
            mark.channels[name] = checkEncoding(at, name, v);
        } else {
            if (name === 'within' && v === null) fail(at, 'within (Å) is required');
            checkConstant(at, name, v);
            mark.channels[name] = name === 'wobble' && v ? { amplitude: v.amplitude, variants: v.variants ?? 4, seed: v.seed ?? k } : v;
        }
    }
    return mark;
}

export function normalizeLook(look) {
    if (!isObject(look)) fail('look', 'needs an object');
    reject('look', look, ['background', 'referenceScale', 'marks']);
    const { background = null, referenceScale = 0, marks = [] } = look;
    if (background !== null && typeof background !== 'string') fail('look', `background needs a CSS colour or null, got ${background}`);
    if (!(Number.isFinite(referenceScale) && referenceScale >= 0)) fail('look', `referenceScale needs a number >= 0, got ${referenceScale}`);
    if (!Array.isArray(marks)) fail('look', 'marks needs an array');
    const out = marks.map(normalizeMark);
    const ids = out.map(m => m.id).filter(Boolean);
    const dup = ids.find((id, k) => ids.indexOf(id) !== k);
    if (dup) fail('look', `mark id '${dup}' is used twice`);
    return { background, referenceScale, marks: out };
}
