// Force-field parameters shared by the scenes and their renderer: Lennard-Jones epsilon in kcal/mol,
// sigma in Å, masses in amu, charges in e.

export const ELECTRODE_FF = {
    Na: { epsilon: 0.08744, sigma: 2.4393, mass: 22.99,  q: +1 },
    Cl: { epsilon: 0.03559, sigma: 4.4777, mass: 35.45,  q: -1 },
    W:  { epsilon: 0.102,   sigma: 3.188,  mass: 18.015, q: 0 },
    Au: { epsilon: 5.29,    sigma: 2.629,  mass: 196.97, q: 0 },
    pairs: {},
};

export const TIP3P = {
    rOH: 0.9572, angle: 104.52 * Math.PI / 180, qO: -0.830, qH: 0.415, mO: 15.9994, mH: 1.008,
    O: { epsilon: 0.102, sigma: 3.188 },
};

// Explicit gold-ion Lennard-Jones terms of Roncoroni et al. (J. Chem. Phys. 2026) for Joung-Cheatham ions,
// fitted in 3D to MLIP adsorption free energies.
export const AU_ION_3D = { Na: { epsilon: 0.010, sigma: 3.735 }, Cl: { epsilon: 3.152, sigma: 2.750 } };
// The same terms refitted for the 2D water slab (charge scale 0.6, relaxed 2D slab, no constant potential) so
// that umbrella-sampled ion-gold free energies match the 3D profiles of AU_ION_3D, by the paper's first-order
// Lennard-Jones correction; Na already matches with the 3D terms.
export const AU_ION_2D = { Na: { epsilon: 0.010, sigma: 3.735 }, Cl: { epsilon: 5.50, sigma: 2.612 } };

// The water slab's default model (createWaterSlab forceField): Joung-Cheatham ions and TIP3P water in 2D. The water
// charges are 0.6 of TIP3P, which keeps the 2D liquid mobile; the ions carry 0.8 of the water's scale, as scaled-charge
// models do in 3D (ions scaled, water kept), which holds ion pairing at 2.5 mol/kg near that of real NaCl solutions.
// qH is -qO / 2; the water geometry and masses are TIP3P's. pairs are explicit cross terms between sites Au, Na, Cl
// and O; the others mix by Lorentz-Berthelot.
export const WATER_SLAB_FF = {
    Au: { epsilon: ELECTRODE_FF.Au.epsilon, sigma: ELECTRODE_FF.Au.sigma, mass: ELECTRODE_FF.Au.mass },
    Na: { epsilon: ELECTRODE_FF.Na.epsilon, sigma: ELECTRODE_FF.Na.sigma, mass: ELECTRODE_FF.Na.mass, q: 0.48 },
    Cl: { epsilon: ELECTRODE_FF.Cl.epsilon, sigma: ELECTRODE_FF.Cl.sigma, mass: ELECTRODE_FF.Cl.mass, q: -0.48 },
    water: { qO: -0.498, epsilon: TIP3P.O.epsilon, sigma: TIP3P.O.sigma },
    pairs: { 'Au-Na': AU_ION_2D.Na, 'Au-Cl': AU_ION_2D.Cl },
};
