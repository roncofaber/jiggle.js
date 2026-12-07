import { BondedForce } from '../force/BondedForce.js';

// FENE bonds as LAMMPS bond_style fene: E = -K R0^2 / 2 ln(1 - (r/R0)^2) plus a WCA repulsion
// 4 epsilon [(sigma/r)^12 - (sigma/r)^6] + epsilon for r < 2^(1/6) sigma. bonds: [{ i, j, K, R0, epsilon, sigma }].
// As in LAMMPS, a bond stretched to where 1 - (r/R0)^2 < 0.1 is held at 0.1, and one past -3 throws.
export class FENEBondForce extends BondedForce {
    constructor({ bonds = [] } = {}) {
        super();
        this.bonds = bonds.map(b => ({ ...b }));
    }

    _each(store, sim, visit) {
        const { x, y } = store, bc = sim.boundary;
        for (const b of this.bonds) {
            const [dx, dy] = bc.minImage(x[b.i] - x[b.j], y[b.i] - y[b.j], sim);
            const r2 = dx * dx + dy * dy;
            let arg = 1 - r2 / (b.R0 * b.R0);
            if (arg < 0.1) {
                if (arg <= -3) throw new RangeError(`FENEBondForce: bond ${b.i}-${b.j} stretched to ${Math.sqrt(r2)}, far past R0 = ${b.R0}`);
                arg = 0.1;
            }
            let fWCA = 0, eWCA = 0;
            if (r2 < 2 ** (1 / 3) * b.sigma * b.sigma) {
                const sr6 = (b.sigma * b.sigma / r2) ** 3;
                fWCA = 24 * b.epsilon * (2 * sr6 * sr6 - sr6) / r2;
                eWCA = 4 * b.epsilon * (sr6 * sr6 - sr6) + b.epsilon;
            }
            visit(b.i, b.j, dx, dy, -b.K / arg + fWCA, -0.5 * b.K * b.R0 * b.R0 * Math.log(arg) + eWCA);
        }
    }

    apply(store, sim) {
        const { fx, fy } = store;
        this._each(store, sim, (i, j, dx, dy, f) => {
            fx[i] += f * dx; fy[i] += f * dy;
            fx[j] -= f * dx; fy[j] -= f * dy;
        });
    }

    potentialEnergy(store, sim) {
        let e = 0;
        this._each(store, sim, (i, j, dx, dy, f, u) => { e += u; });
        return e;
    }
}
