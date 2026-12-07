// What every constraint shares. A holonomic constraint fixes a function of positions: the integrator calls
// positions(sim, reference, h) after each drift of length h, with the positions before the drift, and velocities(sim)
// after each kick and each thermostat. A non-holonomic one (holonomic = false) is applied once a step by adjust(sim),
// after the drifts and before the forces. dof(group) is the number of degrees of freedom it removes among the atoms
// of group (all atoms when group is null). project(sim) puts the positions and then the velocities on the constraint at
// once, as at setup, for constraints that appeared between steps.
export class Constraint {
    holonomic = true;

    positions(sim, reference, h) {}

    velocities(sim) {}

    project(sim) {}

    adjust(sim) {}

    dof(group = null) { return 0; }

    assertRemovable(index) {}

    onRemove(index, last, store) {}
}
