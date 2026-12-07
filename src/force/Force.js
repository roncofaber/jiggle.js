// What every force shares. A force adds to store.fx and store.fy in kcal/(mol Å) when the integrator calls apply, and
// may report its energy in kcal/mol; enabled = false skips it.
export class Force {
    enabled = true;

    apply(store, sim) {}

    potentialEnergy(store, sim) { return 0; }

    // Throws if atom index cannot be removed; checked on every part before any is renumbered.
    assertRemovable(index) {}

    onRemove(index, last, store) {}
}
