// Physical constants for LAMMPS "real" unit system.
// Distance: Å  |  Time: fs  |  Energy: kcal/mol  |  Mass: amu  |  Force: kcal/(mol·Å)
export const KB         = 0.0019872067; // kcal / (mol·K) - Boltzmann constant, as LAMMPS real units
export const FORCE_CONV = 4.184e-4;   // (Å/fs)² per (kcal/mol) per amu  (= 1/mvv2e, LAMMPS real)
export const KCAL_PER_VOLT = 23.0605; // kcal/(mol e) per volt, as the constant-potential scenes' potential
