import { rejectUnknown } from '../utils/validate.js';

export const LATTICE_PALETTE = { background: '#141A26', states: ['#2E5E8C', '#F2C230'] };

const hues = q => Array.from({ length: q }, (_, k) => `hsl(${Math.round(360 * k / q)}, 65%, 58%)`);

// A lattice's look: square cells on 'sq', discs one spacing across otherwise, one colour per state value (states, in
// the order of model.values, extended with generated hues when the model has more states).
export function latticeLook({ palette = {}, lattice, model }) {
    rejectUnknown('latticeLook palette', palette, Object.keys(LATTICE_PALETTE));
    const { background, states } = { ...LATTICE_PALETTE, ...palette };
    const n = model.values.length;
    const colours = states.length < n ? [...states, ...hues(n).slice(states.length)] : states;
    const values = Object.fromEntries(model.values.map((v, k) => [String(v), colours[k]]));
    return {
        background,
        marks: [{ mark: lattice.style === 'sq' ? 'square' : 'disc', radius: lattice.spacing / 2, fill: { by: 'property', name: 'state', values } }],
    };
}
