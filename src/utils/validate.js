export function rejectUnknown(where, given, allowed) {
    for (const key of Object.keys(given)) {
        if (!allowed.includes(key)) throw new RangeError(`${where}: unknown option '${key}'; accepted: ${allowed.join(', ')}`);
    }
}
