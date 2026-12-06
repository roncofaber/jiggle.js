// Physical constants for LAMMPS "real" unit system, the engine's only internal units.
// Distance: Å  |  Time: fs  |  Energy: kcal/mol  |  Mass: amu  |  Charge: e  |  Force: kcal/(mol·Å)
export const KB         = 0.0019872067; // kcal / (mol·K) - Boltzmann constant, as LAMMPS real units
export const FORCE_CONV = 4.184e-4;   // (Å/fs)² per (kcal/mol) per amu  (= 1/mvv2e, LAMMPS real)
export const KCAL_PER_VOLT = 23.0605; // kcal/(mol e) per volt, as the constant-potential scenes' potential
export const COULOMB_K  = 332.0637;   // kcal Å / (mol e²)

// Internal value of one user unit, per base dimension. lj takes sigma = 1 Å, epsilon = 1 kcal/mol and m = 1 amu,
// so its lengths, masses and energies are the internal numbers and only time, temperature and charge scale.
export const UNIT_STYLES = {
    real:  { length: 1, time: 1,                         mass: 1, energy: 1,             charge: 1,                       temperature: 1,      labels: { length: 'Å', time: 'fs', mass: 'amu', energy: 'kcal/mol', charge: 'e', temperature: 'K' } },
    metal: { length: 1, time: 1000,                      mass: 1, energy: KCAL_PER_VOLT, charge: 1,                       temperature: 1,      labels: { length: 'Å', time: 'ps', mass: 'amu', energy: 'eV', charge: 'e', temperature: 'K' } },
    lj:    { length: 1, time: 1 / Math.sqrt(FORCE_CONV), mass: 1, energy: 1,             charge: 1 / Math.sqrt(COULOMB_K), temperature: 1 / KB, labels: { length: 'σ', time: 'τ', mass: 'm', energy: 'ε', charge: 'q*', temperature: 'T*' } },
};

const DERIVED = {
    velocity:      [['length', 1], ['time', -1]],
    force:         [['energy', 1], ['length', -1]],
    inverseLength: [['length', -1]],
    frequency:     [['time', -1]],
};

export function createUnits(style = 'real') {
    const base = UNIT_STYLES[style];
    if (!base) throw new RangeError(`units: unknown style '${style}'; known: ${Object.keys(UNIT_STYLES).join(', ')}`);
    const factors = { length: base.length, time: base.time, mass: base.mass, energy: base.energy, charge: base.charge, temperature: base.temperature };
    const labels = { ...base.labels };
    for (const [dim, parts] of Object.entries(DERIVED)) {
        factors[dim] = parts.reduce((f, [d, p]) => f * base[d] ** p, 1);
        labels[dim] = parts.map(([d, p]) => p === 1 ? base.labels[d] : `${base.labels[d]}${p === -1 ? '⁻¹' : `^${p}`}`).join(' ');
    }
    const known = name => {
        if (!Object.hasOwn(factors, name)) throw new RangeError(`units: unknown dimension '${name}'; known: ${Object.keys(factors).join(', ')}, combined with * and / and integer powers such as 'energy/length^2'`);
        return factors[name];
    };
    // A dimension is a name or a product of names with integer powers, such as 'energy*length^6' or 'energy/length^2'.
    const parse = dim => {
        if (typeof dim !== 'string') return known(dim);
        let f = 1, label = '';
        for (const [, op, name, pow] of dim.matchAll(/(^|[*/])\s*([A-Za-z]+)\s*(?:\^\s*(-?\d+))?\s*/g)) {
            const p = (op === '/' ? -1 : 1) * (pow === undefined ? 1 : Number(pow));
            f *= known(name) ** p;
            label += `${label ? ' ' : ''}${labels[name]}${p === 1 ? '' : `^${p}`}`;
        }
        if (!/^\s*[A-Za-z]+\s*(\^\s*-?\d+\s*)?(\s*[*/]\s*[A-Za-z]+\s*(\^\s*-?\d+\s*)?)*$/.test(dim)) throw new RangeError(`units: cannot read dimension '${dim}'`);
        factors[dim] = f; labels[dim] = label;
        return f;
    };
    const factor = dim => (Object.hasOwn(factors, dim) ? factors[dim] : parse(dim));
    return {
        style,
        toInternal: (dim, v) => v * factor(dim),
        toUser: (dim, v) => v / factor(dim),
        label: dim => (factor(dim), labels[dim]),
    };
}
