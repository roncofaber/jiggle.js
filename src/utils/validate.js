export function rejectUnknown(where, given, allowed) {
    for (const key of Object.keys(given)) {
        if (!allowed.includes(key)) throw new RangeError(`${where}: unknown option '${key}'; accepted: ${allowed.join(', ')}`);
    }
}

export const positive = (name, v) => {
    if (!Number.isFinite(v) || v <= 0) throw new RangeError(`${name} must be finite and positive`);
};
export const nonNegative = (name, v) => {
    if (!Number.isFinite(v) || v < 0) throw new RangeError(`${name} must be finite and non-negative`);
};
export const positiveInt0 = (name, v) => {
    if (!Number.isInteger(v) || v < 0) throw new RangeError(`${name} must be a non-negative integer`);
};
export const positiveInt = (name, v) => {
    if (!Number.isInteger(v) || v <= 0) throw new RangeError(`${name} must be a positive integer`);
};
export const finite = (name, v) => {
    if (!Number.isFinite(v)) throw new RangeError(`${name} must be finite`);
};
export const oneOf = (what, v, allowed) => {
    if (!allowed.includes(v)) throw new RangeError(`Unknown ${what}: ${v}`);
};
