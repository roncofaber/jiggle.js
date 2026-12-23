import { checkCutoff } from '../boundary/wrap.js';
import { SpecialPairs } from '../core/SpecialPairs.js';
import { SpecialWeights } from './SpecialWeights.js';
import { VerletList } from './VerletList.js';
import { Force } from '../force/Force.js';

// Real-space Coulomb pairs within kernel.rc for any Simulation, through a neighbour list (kept between steps
// with skin > 0) and the minimum image (needs rc below half of each periodic box length). exclude(i, j) marks pairs left out of the real-space
// sum; with a kernel that has exclusion tables (EwaldKernel) they get its correction instead, which assumes
// excluded pairs lie within rc of each other, as atoms of one molecule do.
export class CoulombPairForce extends Force {
    constructor({ kernel, exclude = null, skin = 0 }) {
        super();
        if (!Number.isFinite(skin) || skin < 0) throw new RangeError('skin must be finite and non-negative');
        this.kernel = kernel;
        this.exclude = exclude;
        this.skin = skin;
        this._list = new VerletList();
        this._charged = null;
        this._special = new SpecialWeights(['coul', 'lj']);
    }

    // special: a SpecialPairs; coul and lj: the weights of its 1-2, 1-3 and 1-4 levels. As LAMMPS coul/dsf and
    // coul/long, a special pair gets the kernel's term less (1 - coul) times the bare Coulomb; with coul 0 it is left
    // out when its lj weight is 0 too, and with exclusion tables (EwaldKernel) corrected as an exclusion whatever its lj
    // weight, as PackedPairForce does. Or a Topology alone, followed on every call: its special() snapshot and its
    // weights.
    setSpecial(special, { coul, lj = coul } = {}) {
        this._special.set('CoulombPairForce.setSpecial', special, { coul, lj });
        return this;
    }

    // Charges are read per atom, so a species defined later changes nothing here.
    adoptTypes() {}

    // Pair blends leave the charges alone (a Switch interpolates them with setCharge), so there is nothing to correct,
    // and a simulation with no other pair force refuses setBlend.
    blendsSpecies = false;

    blendCorrection() { return 0; }

    assertRemovable() { if (this._special.special) SpecialPairs.refuseRemoval(this); }

    get rebuilds() { return this._list.rebuilds; }

    onRemove() { this._list.invalidate(); }

    _transactionClosed(id, rolledBack) { this._list.closed(id, rolledBack); }

    // Which atoms are charged.
    _mask({ charge, count }) {
        if (!this._charged || this._charged.length < count) this._charged = new Uint8Array(charge.length);
        for (let i = 0; i < count; i++) this._charged[i] = charge[i] !== 0 ? 1 : 0;
        return this._charged;
    }

    // Adds the forces to fx and fy when given, and returns the energy otherwise.
    _sum(store, sim, rows, fx, fy) {
        const { x, y, charge } = store, { kernel: k, exclude } = this, { rc2, C } = k, corrected = !!k.exclusionFOverR;
        const special = this._special.now(), wc = this._special.w?.coul, wl = this._special.w?.lj, plain = !special && !exclude;
        const W = sim.width, H = sim.height, hW = W / 2, hH = H / 2, px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
        const { n, order, start, partner } = rows;
        let e = 0;
        for (let a = 0; a < n; a++) {
            const i = order[a], xi = x[i], yi = y[i], qi = charge[i];
            let fxi = 0, fyi = 0;
            for (let p = start[a], end = start[a + 1]; p < end; p++) {
                const j = partner[p];
                let dx = xi - x[j], dy = yi - y[j];
                if (px && (dx > hW || dx < -hW)) dx -= W * Math.round(dx / W);
                if (py && (dy > hH || dy < -hH)) dy -= H * Math.round(dy / H);
                const r2 = dx * dx + dy * dy;
                let excluded = false, s = 1;
                if (!plain) {
                    const level = special ? special.level(i, j) : 0;
                    if ((level && wc[level] === 0 && (corrected || wl[level] === 0)) || (exclude && exclude(i, j))) {
                        if (!corrected) continue;
                        excluded = true;
                    } else if (level) s = wc[level];
                }
                if (!excluded && r2 >= rc2) continue;
                const qq = qi * charge[j];
                if (!fx) {
                    e += qq * (excluded ? k.exclusionEnergyR2(r2) : k.energyR2(r2) - (s === 1 ? 0 : (1 - s) * C / Math.sqrt(r2)));
                    continue;
                }
                const f = qq * (excluded ? k.exclusionFOverR(r2) : k.fOverR(r2) - (s === 1 ? 0 : (1 - s) * C / (r2 * Math.sqrt(r2))));
                const gx = f * dx, gy = f * dy;
                fxi += gx; fyi += gy; fx[j] -= gx; fy[j] -= gy;
            }
            if (fx) { fx[i] += fxi; fy[i] += fyi; }
        }
        return e;
    }

    apply(store, sim) {
        checkCutoff(sim, this.kernel.rc, 'CoulombPairForce');
        this._sum(store, sim, this._list.update(store, sim, this.kernel.rc, this.skin, this._mask(store)), store.fx, store.fy);
    }

    potentialEnergy(store, sim) {
        checkCutoff(sim, this.kernel.rc, 'CoulombPairForce');
        return this._sum(store, sim, this._list.read(store, sim, this.kernel.rc, this.skin, this._mask(store)), null, null);
    }
}
