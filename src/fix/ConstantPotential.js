import { checkCutoff, cellIndex } from '../boundary/wrap.js';
import { erfc } from '../pair/DSFKernel.js';
import { VerletList } from '../pair/VerletList.js';
import { KB } from '../utils/units.js';
import { createRng } from '../utils/random.js';
import { reciprocalPairTable } from '../kspace/ewald2d.js';
import { Force } from '../force/Force.js';

const MODES = ['potential', 'charge', 'thermo'];
// The arrays a solve leaves for the next one; the others are filled before each use.
const STATE = ['volt', 'x', 'yL', 'yR', 'active', '_actA', '_mask', '_cholL', '_cholR'];

// A_ii = e(selfRadius = 1 A) keeps A positive definite and sets the capacitance. With eta instead, the electrode charges
// are Gaussians (eta^2/pi)^(3/2) exp(-eta^2 r^2), as LAMMPS fix electrode: A_ii gets their self energy sqrt(2/pi) eta C, and
// the terms -C erfc(eta r)/r of an electrode charge with a point charge and -C erfc(eta r/sqrt(2))/r of two electrode charges
// are added here (matrix, potential, forces and energy), so the Coulomb force keeps treating every charge as a point. The probe
// sees the electrode charges as points.
// Add before the Coulomb force: the charges it solves make that force the exact derivative of E = U_coul - sum q V.
// Each solve finds the charges the electrolyte induces at zero potential (s = -A^-1 phi) and each electrode's response to
// a unit potential (A^-1 1_L, A^-1 1_R); their sums form the 2 x 2 macro capacitance (as LAMMPS fix electrode), from which
// mode 'potential' fixes the potential difference, 'charge' the charge Q on the left electrode (-Q on the right), and
// 'thermo' moves Q as the thermo-potentiostat of Deissenbeck et al. (PRL 126, 136803, 2021), as LAMMPS fix electrode/thermo.
// With a k-space solver (EwaldForce or PPPMForce, box periodic in x and y) the matrix is dense: A_ij is the full periodic
// pair potential, its reciprocal part read from a table, and the electrolyte potential comes from the solver; a
// SlabCorrection takes the images along x off both, which makes left and right two conductors as in a walled box. With a
// FiniteFieldForce as well, the gold is one conductor (the halves meet through the x boundary): every site obeys
// phi_i - E x_i = psi with x unwrapped by the image flags, the field E takes the place of psi_L - psi_R as the macro
// variable (LAMMPS fix electrode ffield), and the potential difference is E times the box width. Mode 'charge' is
// not offered under the field: solving E for a fixed left charge lets the field source do work E dM (in this planar
// geometry the total dipole M does not follow W Q), and holding M instead does not hold the electrode charge.
export class ConstantPotential extends Force {
    constructor({ coulomb, left, right, potential = 0, every = 1, tolerance = 1e-6,
                  maxIterations = 200, selfRadius = null, eta = null, sites = 'surface', planeLeft, planeRight, invertEvery = 0,
                  mode = 'potential', charge = 0, temperature = 300, thermoTau = 100, rng = createRng(), kspace = null, slab = null, field = null }) {
        super();
        if (!MODES.includes(mode)) throw new RangeError(`Unknown constant-potential mode: ${mode}`);
        if (!Number.isFinite(charge)) throw new RangeError('charge must be finite');
        if (!Number.isFinite(thermoTau) || thermoTau <= 0) throw new RangeError('thermoTau must be finite and positive');
        if (!Number.isInteger(every) || every <= 0) throw new RangeError('every must be a positive integer');
        if (!Number.isInteger(invertEvery) || invertEvery < 0) throw new RangeError('invertEvery must be a non-negative integer');
        if (!Number.isFinite(tolerance) || tolerance <= 0) throw new RangeError('tolerance must be finite and positive');
        if (!Number.isInteger(maxIterations) || maxIterations <= 0) throw new RangeError('maxIterations must be a positive integer');
        if (eta !== null) {
            if (selfRadius !== null) throw new RangeError('give eta or selfRadius, not both: each sets the self energy of the electrode charges');
            if (!Number.isFinite(eta) || eta <= 0) throw new RangeError('eta must be finite and positive');
            if (coulomb.selfLimit === undefined) throw new RangeError('eta needs a 1/r Coulomb kernel (DSFKernel or EwaldKernel)');
            if (erfc(eta * coulomb.rc / Math.SQRT2) > 1e-5) throw new RangeError(`eta ${eta} makes the electrode charges too wide for the Coulomb cutoff ${coulomb.rc}: eta must be at least ${(4.42 / coulomb.rc).toPrecision(3)}`);
        } else selfRadius ??= 1;
        if (eta === null && (!Number.isFinite(selfRadius) || selfRadius <= 0)) throw new RangeError('selfRadius must be finite and positive');
        if (!['surface', 'all'].includes(sites)) throw new RangeError(`Unknown cpmSites: ${sites}`);
        if (!Number.isFinite(planeLeft) || !Number.isFinite(planeRight)) throw new RangeError('planeLeft and planeRight must be finite');
        if (field && !kspace) throw new RangeError('a finite field needs a k-space solver');
        if (kspace && kspace.kernel !== coulomb) throw new RangeError('kspace must use the same kernel as coulomb, or the solved charges do not match the forces');
        if (slab && (!kspace || field)) throw new RangeError('slab needs a k-space solver and no finite field');
        if (field && mode === 'charge') throw new RangeError("mode 'charge' is not available under a finite field; use 'potential' or 'thermo'");
        this.coulomb       = coulomb;
        this.kspace        = kspace;
        this.slab          = slab;
        this.field         = field;
        this.selfRadius    = selfRadius;
        this.eta           = eta;
        this._selfGauss    = eta === null ? 0 : Math.sqrt(2 / Math.PI) * eta * coulomb.C;
        this._near         = eta === null ? null : new VerletList();
        this._slot         = null;
        this._nearMask     = null;
        this._diagLR       = 0;
        this._table        = null;
        this.mode          = mode;
        this.targetCharge  = charge;
        this.temperature   = temperature;
        this.thermoTau     = thermoTau;
        this.rng           = rng;
        this.charge        = 0;
        this.potentialDifference = 0;
        this.vacuumCapacitance   = 0;
        this._steps        = 0;
        this.sites         = sites;
        this.planeLeft     = planeLeft;
        this.planeRight    = planeRight;
        this.every         = every;
        this.invertEvery   = invertEvery;
        this.tolerance     = tolerance;
        this.maxIterations = maxIterations;
        this.diag          = eta === null ? coulomb.energy(selfRadius) : this._selfGauss + coulomb.selfLimit;
        if (eta !== null && !kspace && !(this.diag > 0)) throw new RangeError(`eta ${eta} is too small for this kernel: the self term of an electrode charge would be negative`);
        this.gold          = Int32Array.from([...left, ...right]);
        this.nLeft         = left.length;
        const n = this.gold.length;
        this.n    = n;
        this.volt = new Float64Array(n);
        this.phi  = new Float64Array(n);
        this.x    = new Float64Array(n);
        this.yL   = new Float64Array(n);
        this.yR   = new Float64Array(n);
        this.active  = new Int32Array(n);
        this.nActive = 0;
        this.siteChanges = 0;
        this._actA = new Int32Array(n);
        this._mask = new Uint8Array(n);
        this._cx = new Float64Array(n);
        this._cl = new Float64Array(n);
        this._cr = new Float64Array(n);
        this._onesL = new Float64Array(n);
        this._onesR = new Float64Array(n);
        this._xt = new Float64Array(n);
        this._cw = new Float64Array(n);
        this._phiK = new Float64Array(n);
        this._r   = new Float64Array(n);
        this._p   = new Float64Array(n);
        this._Ap  = new Float64Array(n);
        this._b   = new Float64Array(n);
        this._rowStart = new Int32Array(n + 1);
        this._cols = new Int32Array(n * 64);
        this._vals = new Float64Array(n * 64);
        this._since = 0;
        this._stale = true;
        this.solves = 0;
        this.iterations = 0;
        this.failures = 0;
        this._ys = new Int32Array(3);
        this._chol = null;
        this._cholN = 0;
        this._cholL = null;
        this._cholR = null;
        this._cholKept = false;
        this._factorAge = 0;
        this._needFactor = true;
        this.factorizations = 0;
        this.setPotential(potential);
    }

    setPotential(dV) {
        if (!Number.isFinite(dV)) throw new RangeError('potential must be finite');
        this.potential = dV;
        this.volt.fill(dV / 2, 0, this.nLeft);
        this.volt.fill(-dV / 2, this.nLeft);
        this._stale = true;
    }

    setCharge(Q) {
        if (!Number.isFinite(Q)) throw new RangeError('charge must be finite');
        if (this.field) throw new RangeError("mode 'charge' is not available under a finite field; use 'potential' or 'thermo'");
        this.mode = 'charge';
        this.targetCharge = Q;
        this._stale = true;
    }

    // Electrostatic energy of the electrode charges beyond the pair terms: self energy, and the work of the potentiostat
    // (-sum q V) at constant potential. Pair energy plus this is conserved when the charges are solved every step.
    potentialEnergy(store, sim) {
        const { charge } = store;
        // The solver's energy already holds each charge's interaction with its own images, (1/2) madelung q^2.
        const diag = this.kspace ? this._diagLR - this.kspace.madelung : this.diag, volt = this.mode === 'potential' && !this.field;
        let e = 0;
        for (let a = 0; a < this.n; a++) {
            const q = charge[this.gold[a]];
            e += 0.5 * diag * q * q;
            if (volt) e -= q * this.volt[a];
        }
        if (this.eta !== null) {
            const C = this.coulomb.C;
            this._eachSmeared(store, sim, (i, j, a, b, dx, dy, r2, w) => { const r = Math.sqrt(r2); e -= C * charge[i] * charge[j] * erfc(w * r) / r; });
        }
        return e;
    }

    setSites(mode) {
        if (!['surface', 'all'].includes(mode)) throw new RangeError(`Unknown cpmSites: ${mode}`);
        this.sites = mode;
        this._stale = true;
        this._needFactor = true;
    }

    invalidate() { this._stale = true; }

    // Its whole state (warm starts, site selection, factorization, schedule and counters), so that a rolled-back
    // topology transaction that re-solved it leaves the next steps as they would have been. The factorization is kept
    // rather than copied: a refactorization while it is kept writes a new array.
    saveState() {
        const own = {};
        for (const [key, v] of Object.entries(this)) if (v === null || (typeof v !== 'object' && typeof v !== 'function')) own[key] = v;
        for (const key of STATE) own[key] = this[key]?.slice() ?? null;
        this._cholKept = true;
        return { own, chol: this._chol, field: this.field?.field };
    }

    restoreState({ own, chol, field }) {
        Object.assign(this, own);
        this._chol = chol;
        if (this.field) this.field.field = field;
    }

    // Re-solves the charges now, for the current positions, charges and topology. Mode 'thermo' keeps its dynamical
    // state: the sites share the present electrode charge Q, without a thermostat step or using up the elapsed time.
    resolve(store, sim) { this.update(store, sim, true); }

    apply(store, sim) {
        this._factorAge++;
        this._steps++;
        if (this._stale || ++this._since >= this.every) this.update(store, sim);
        if (this.eta !== null) this._smearedForces(store, sim);
    }

    // Calls visit(i, j, a, b, dx, dy, r2, w) for each pair within the range of the Gaussian terms that has an active electrode
    // atom; a and b are the atoms' places in active, -1 for others, and the pair's term is -C q_i q_j erfc(w r)/r.
    _eachSmeared(store, sim, visit) {
        const { x, y, charge, count } = store, { active, nActive, nLeft, eta, coulomb } = this, W = sim.width, H = sim.height;
        const px = !!sim.boundary?.periodicX, py = !!sim.boundary?.periodicY;
        if (!this._slot || this._slot.length < count) { this._slot = new Int32Array(charge.length); this._nearMask = new Uint8Array(charge.length); }
        const slot = this._slot.fill(-1, 0, count), mask = this._nearMask.fill(0, 0, count);
        // erfc(5) is 1.5e-12
        const mixed = Math.min(coulomb.rc, 5 / eta), both = Math.min(coulomb.rc, 5 * Math.SQRT2 / eta);
        const bands = [[Infinity, -Infinity], [Infinity, -Infinity]];
        for (let a = 0; a < nActive; a++) {
            const i = active[a], band = bands[this._actA[a] < nLeft ? 0 : 1];
            slot[i] = a; mask[i] = 1;
            band[0] = Math.min(band[0], x[i]); band[1] = Math.max(band[1], x[i]);
        }
        for (const [lo, hi] of bands) {
            const mid = (lo + hi) / 2, reach = (hi - lo) / 2 + mixed;
            if (!(reach > 0)) continue;
            for (let j = 0; j < count; j++) {
                if (charge[j] === 0) continue;
                let d = x[j] - mid;
                if (px) d -= W * Math.round(d / W);
                if (Math.abs(d) < reach) mask[j] = 1;
            }
        }
        const { n, order, start, partner } = this._near.update(store, sim, both, 0, mask), m2 = mixed * mixed;
        for (let p = 0; p < n; p++) {
            const i = order[p], a = slot[i];
            for (let k = start[p]; k < start[p + 1]; k++) {
                const j = partner[k], b = slot[j], pair = a >= 0 && b >= 0;
                if (a < 0 && b < 0) continue;
                let dx = x[i] - x[j], dy = y[i] - y[j];
                if (px) dx -= W * Math.round(dx / W);
                if (py) dy -= H * Math.round(dy / H);
                const r2 = dx * dx + dy * dy;
                if (r2 > 0 && (pair || r2 < m2)) visit(i, j, a, b, dx, dy, r2, pair ? eta / Math.SQRT2 : eta);
            }
        }
    }

    _smearedForces(store, sim) {
        const { charge, fx, fy } = store, C = this.coulomb.C;
        this._eachSmeared(store, sim, (i, j, a, b, dx, dy, r2, w) => {
            const r = Math.sqrt(r2);
            const f = -C * charge[i] * charge[j] * (erfc(w * r) / r + 2 * w / Math.sqrt(Math.PI) * Math.exp(-w * w * r2)) / r2;
            fx[i] += f * dx; fy[i] += f * dy; fx[j] -= f * dx; fy[j] -= f * dy;
        });
    }

    // The matrix term of two electrode charges at squared distance r2, beyond the kernel.
    _smearedPair(r2) {
        const r = Math.sqrt(r2);
        return this.eta === null || r >= this.coulomb.rc ? 0 : -this.coulomb.C * erfc(this.eta * r / Math.SQRT2) / r;
    }

    update(store, sim, hold = false) {
        const bc = sim.boundary, lr = !!this.kspace;
        if (!lr && (bc?.periodicX ?? bc?.isPeriodic)) {
            throw new Error('ConstantPotential needs a boundary that is not periodic in x');
        }
        if (lr) this._setupLR(store, sim);
        const m = this._selectSites(store, sim);
        const { charge } = store;
        for (let a = 0; a < this.n; a++) if (!this._mask[a]) charge[this.gold[a]] = 0;
        if (m === 0) {
            for (let a = 0; a < this.n; a++) charge[this.gold[a]] = 0;
            this._stale = false;
            this._since = 0;
            return;
        }
        const direct = (lr || this.invertEvery > 0) && this._refactor(store, sim, m);
        if (lr && !direct) { this.failures++; return; }
        if (!direct) this._assemble(store, sim);
        if (lr) this._electrolytePotentialLR(store, sim); else this._electrolytePotential(store, sim);
        if (this.eta !== null) {
            const { phi } = this, C = this.coulomb.C;
            this._eachSmeared(store, sim, (i, j, a, b, dx, dy, r2, w) => {
                if (a >= 0 && b >= 0) return;
                const r = Math.sqrt(r2);
                phi[a >= 0 ? a : b] -= C * charge[a >= 0 ? j : i] * erfc(w * r) / r;
            });
        }
        const { nLeft, _cx: cs, _cl: cl, _cr: cr, _b, _onesL, _onesR, phi, volt, _actA: actA } = this;
        let q0 = 0;
        for (let c = 0; c < m; c++) {
            const a = actA[c], left = a < nLeft;
            if (left) q0 += charge[this.gold[a]];
            _b[c] = -phi[c];
            _onesL[c] = left ? 1 : 0;
            _onesR[c] = left ? 0 : 1;
            cs[c] = this.x[a];
            cl[c] = this.yL[a];
            cr[c] = this.yR[a];
        }
        const elapsed = this._steps * sim.dt;
        if (!hold) this._steps = 0;
        this._since = 0;
        if (direct) {
            this._cholSolve(_b, cs);
            cl.set(this._cholL.subarray(0, m));
            cr.set(this._cholR.subarray(0, m));
        } else {
            const is = this._solve(cs, _b), il = this._solve(cl, _onesL), ir = this._solve(cr, _onesR);
            if (is < 0 || il < 0 || ir < 0) {
                this.failures++;
                this.x.fill(0); this.yL.fill(0); this.yR.fill(0);
                return;
            }
            this.iterations += is + il + ir;
        }
        if (this.field) { this._solveField(store, sim, m, q0, elapsed, hold); return; }
        let sL = 0, sR = 0, LL = 0, LR = 0, RL = 0, RR = 0;
        for (let c = 0; c < m; c++) {
            if (actA[c] < nLeft) { sL += cs[c]; LL += cl[c]; LR += cr[c]; } else { sR += cs[c]; RL += cl[c]; RR += cr[c]; }
        }
        if (!Number.isFinite(sL + sR + LL + LR + RL + RR)) { this.failures++; return; }
        const CLR = 0.5 * (LR + RL), det = LL * RR - CLR * CLR;
        this.vacuumCapacitance = det > 0 ? det / (LL + RR + 2 * CLR) : 0;
        let psiL, psiR;
        const atCharge = Q => {
            psiL = ((Q - sL) * RR - CLR * (-Q - sR)) / det;
            psiR = (LL * (-Q - sR) - CLR * (Q - sL)) / det;
        };
        if (this.mode === 'potential' || !(det > 0)) {
            const vL = volt[0], vR = volt[this.n - 1];
            const mu = (sL + sR + vL * (LL + RL) + vR * (LR + RR)) / (LL + LR + RL + RR);
            psiL = vL - mu;
            psiR = vR - mu;
        } else if (this.mode === 'charge') {
            atCharge(this.targetCharge);
        } else if (hold) {
            atCharge(q0);
        } else {
            atCharge(q0);
            const C0 = this.vacuumCapacitance, c = Math.exp(-elapsed / this.thermoTau);
            const kT = KB * this.temperature;
            const Q = q0 - C0 * (psiL - psiR - this.potential) * (1 - c) + Math.sqrt(Math.max(0, kT * C0 * (1 - c * c))) * this.rng.gaussian();
            atCharge(Q);
        }
        this.solves++;
        let qL = 0;
        for (let a = 0; a < this.n; a++) charge[this.gold[a]] = 0;
        for (let c = 0; c < m; c++) {
            const a = actA[c], q = cs[c] + psiL * cl[c] + psiR * cr[c];
            this.x[a] = cs[c];
            this.yL[a] = cl[c];
            this.yR[a] = cr[c];
            charge[this.active[c]] = q;
            if (a < nLeft) qL += q;
        }
        this.charge = qL;
        this.potentialDifference = psiL - psiR;
        this._stale = false;
    }

    _selectSites(store, sim) {
        const { n, gold, nLeft, _mask: mask, _actA: actA, active } = this;
        const { x, imageX } = store, W = this.field ? sim.width : 0;
        const xt = this._xt;
        for (let a = 0; a < n; a++) xt[a] = this.field ? x[gold[a]] + imageX[gold[a]] * W : x[gold[a]];
        let comL = 0, comR = 0;
        if (this.sites === 'surface') {
            for (let a = 0; a < nLeft; a++) comL += xt[a];
            for (let a = nLeft; a < n; a++) comR += xt[a];
            comL = comL / nLeft + this.planeLeft;
            comR = comR / (n - nLeft) + this.planeRight;
        }
        const all = this.sites === 'all';
        let m = 0, changed = false;
        for (let a = 0; a < n; a++) {
            const xi = xt[a];
            const on = (all || (a < nLeft ? xi > comL : xi < comR)) ? 1 : 0;
            if (on !== mask[a]) {
                changed = true;
                mask[a] = on;
                this.x[a] = 0;
                this.yL[a] = 0;
                this.yR[a] = 0;
            }
            if (on) { actA[m] = a; active[m++] = gold[a]; }
        }
        if (changed) this._needFactor = true;
        if (changed && this._selected) this.siteChanges++;
        this._selected = true;
        this.nActive = m;
        return m;
    }

    onResize() { this._stale = true; this._needFactor = true; }

    assertRemovable(index) {
        if (this.gold.includes(index)) throw new RangeError(`ConstantPotential: cannot remove atom ${index}, which belongs to an electrode`);
    }

    onRemove(index, last) {
        const a = this.gold.indexOf(last);
        if (a >= 0) this.gold[a] = index;
        for (let c = 0; c < this.nActive; c++) if (this.active[c] === last) this.active[c] = index;
        this._stale = true;
    }

    _solve(q, b) {
        const it = this._cg(q, b);
        if (it >= 0) return it;
        q.fill(0);
        return this._cg(q, b);
    }

    // Between factorizations the inverse is that of the gold positions at the last one, so the charges lag the gold motion slightly.
    _refactor(store, sim, m) {
        if (!this._needFactor && this._factorAge < this.invertEvery && this._cholN === m) return true;
        if (!this._chol || this._chol.length < m * m) { this._chol = new Float64Array(m * m); this._cholL = new Float64Array(m); this._cholR = new Float64Array(m); }
        else if (this._cholKept) this._chol = new Float64Array(this._chol.length);
        this._cholKept = false;
        const L = this._chol.fill(0, 0, m * m);
        if (this.kspace) this._fillDense(L, store, sim, m);
        else {
            this._assemble(store, sim);
            const { diag, _rowStart, _cols, _vals } = this;
            for (let a = 0; a < m; a++) {
                L[a * m + a] = diag;
                for (let k = _rowStart[a], e = _rowStart[a + 1]; k < e; k++) L[_cols[k] * m + a] = _vals[k];
            }
        }
        for (let j = 0; j < m; j++) {
            const rj = j * m;
            let d = L[rj + j];
            for (let k = 0; k < j; k++) d -= L[rj + k] * L[rj + k];
            if (!(d > 0)) { this._cholN = 0; this._needFactor = true; return false; }
            const ljj = Math.sqrt(d);
            L[rj + j] = ljj;
            for (let i = j + 1; i < m; i++) {
                const ri = i * m;
                let v = L[ri + j];
                for (let k = 0; k < j; k++) v -= L[ri + k] * L[rj + k];
                L[ri + j] = v / ljj;
            }
        }
        this._cholN = m;
        this._factorAge = 0;
        this._needFactor = false;
        this.factorizations++;
        const { _onesL, _onesR, _actA, nLeft } = this;
        for (let c = 0; c < m; c++) { _onesL[c] = _actA[c] < nLeft ? 1 : 0; _onesR[c] = 1 - _onesL[c]; }
        this._cholSolve(_onesL, this._cholL);
        this._cholSolve(_onesR, this._cholR);
        return true;
    }

    _setupLR(store, sim) {
        const W = sim.width, H = sim.height, k = this.coulomb;
        if (!this._table || this._tableW !== W || this._tableH !== H) {
            this._table = reciprocalPairTable({ alpha: k.alpha, width: W, height: H, coupling: k.C });
            this._tableW = W; this._tableH = H;
            this._needFactor = true;
        }
        this.kspace.setup(sim, store);
        this._diagLR = this.eta === null ? k.energy(this.selfRadius) + this._table.at(this.selfRadius, 0) : this._selfGauss + this.kspace.madelung;
    }

    // Lower triangle of the dense matrix: real space at the minimum image plus the tabulated reciprocal part.
    _fillDense(L, store, sim, m) {
        const { x, y } = store, { active, coulomb, slab, _table: table, _diagLR: diag } = this;
        const W = sim.width, H = sim.height, rc2 = coulomb.rc2;
        for (let a = 0; a < m; a++) {
            const i = active[a], xi = x[i], yi = y[i];
            L[a * m + a] = diag;
            for (let b = a + 1; b < m; b++) {
                const j = active[b];
                let dx = xi - x[j], dy = yi - y[j];
                dx -= W * Math.round(dx / W); dy -= H * Math.round(dy / H);
                const r2 = dx * dx + dy * dy;
                L[b * m + a] = (r2 < rc2 ? coulomb.energy(Math.sqrt(r2)) + this._smearedPair(r2) : 0) + table.at(dx, dy) + (slab ? slab.pair(xi - x[j], sim) : 0);
            }
        }
    }

    // Real-space potential of the non-gold charges and the probe at the active sites (minimum image in x and y),
    // plus the solver's reciprocal and background part.
    _electrolytePotentialLR(store, sim) {
        const { x, y, charge, count } = store;
        const { n, gold, active, nActive, coulomb, phi, _phiK: phiK } = this;
        const rc = coulomb.rc, rc2 = coulomb.rc2, W = sim.width, H = sim.height;
        if (!this._isGold || this._isGold.length < count) this._isGold = new Uint8Array(count);
        const isGold = this._isGold.fill(0);
        for (let a = 0; a < n; a++) isGold[gold[a]] = 1;
        const nx = Math.max(1, Math.floor(W / rc)), ny = Math.max(1, Math.floor(H / rc));
        if (!this._head || this._head.length !== nx * ny) this._head = new Int32Array(nx * ny);
        if (!this._next || this._next.length < count) this._next = new Int32Array(count);
        const head = this._head.fill(-1), next = this._next;
        const cx = v => cellIndex(v, W, nx, true), cy = v => cellIndex(v, H, ny, true);
        for (let j = 0; j < count; j++) {
            if (isGold[j] || charge[j] === 0) continue;
            const c = cx(x[j]) * ny + cy(y[j]);
            next[j] = head[c]; head[c] = j;
        }
        const cols = [], rows = [];
        for (let a = 0; a < nActive; a++) {
            const i = active[a], xi = x[i], yi = y[i], ci = cx(xi), cj = cy(yi);
            cols.length = 0; rows.length = 0;
            for (let o = -1; o <= 1; o++) {
                const ax = (ci + o + nx) % nx, ay = (cj + o + ny) % ny;
                if (!cols.includes(ax)) cols.push(ax);
                if (!rows.includes(ay)) rows.push(ay);
            }
            let v = 0;
            for (const ax of cols) for (const ay of rows) {
                for (let j = head[ax * ny + ay]; j !== -1; j = next[j]) {
                    let dx = xi - x[j], dy = yi - y[j];
                    dx -= W * Math.round(dx / W); dy -= H * Math.round(dy / H);
                    const d2 = dx * dx + dy * dy;
                    if (d2 < rc2) v += charge[j] * coulomb.energyR2(d2);
                }
            }
            const p = coulomb.probe;
            if (p && p.q) {
                const pk = coulomb.probeKernel ?? coulomb;
                let dx = xi - p.x, dy = yi - p.y;
                dx -= W * Math.round(dx / W); dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 < pk.rc2) v += p.q * pk.energyR2(d2);
            }
            phi[a] = v;
        }
        this.kspace.potentialAt(store, sim, active.subarray(0, nActive), phiK, isGold);
        if (this.slab) this.slab.addPotentialAt(store, sim, active.subarray(0, nActive), phiK, isGold);
        for (let a = 0; a < nActive; a++) phi[a] += phiK[a];
    }

    // One conductor under a field E: q = s + psi u + E w with u = A^-1 1 and w = A^-1 x (unwrapped); neutrality fixes psi,
    // so the left charge is Q0 + K E. The modes pick E: from the potential, from the charge, or by the thermo-potentiostat.
    _solveField(store, sim, m, q0, elapsed, hold) {
        const { nLeft, _cx: cs, _cl: cl, _cr: cr, _cw: cw, _b: b, _xt: xt, _actA: actA } = this, Wd = sim.width;
        for (let c = 0; c < m; c++) b[c] = xt[actA[c]];
        this._cholSolve(b, cw);
        let S = 0, U = 0, Wt = 0, SL = 0, UL = 0, WL = 0;
        for (let c = 0; c < m; c++) {
            const u = cl[c] + cr[c];
            S += cs[c]; U += u; Wt += cw[c];
            if (actA[c] < nLeft) { SL += cs[c]; UL += u; WL += cw[c]; }
        }
        const K = WL - Wt * UL / U, Q0 = SL - S * UL / U;
        if (!Number.isFinite(K + Q0) || !(K > 0)) { this.failures++; return; }
        const C0 = K / Wd;
        this.vacuumCapacitance = C0;
        let E;
        if (this.mode === 'potential') E = this.potential / Wd;
        else if (hold) E = (q0 - Q0) / K;
        else {
            const c = Math.exp(-elapsed / this.thermoTau), kT = KB * this.temperature, dPsi = Wd * (q0 - Q0) / K;
            const Q = q0 - C0 * (dPsi - this.potential) * (1 - c) + Math.sqrt(Math.max(0, kT * C0 * (1 - c * c))) * this.rng.gaussian();
            E = (Q - Q0) / K;
        }
        const psi = -(S + E * Wt) / U, { charge } = store;
        this.solves++;
        let qL = 0;
        for (let a = 0; a < this.n; a++) charge[this.gold[a]] = 0;
        for (let c = 0; c < m; c++) {
            const a = actA[c], q = cs[c] + psi * (cl[c] + cr[c]) + E * cw[c];
            this.x[a] = cs[c]; this.yL[a] = cl[c]; this.yR[a] = cr[c];
            charge[this.active[c]] = q;
            if (a < nLeft) qL += q;
        }
        this.field.field = E;
        this.charge = qL;
        this.potentialDifference = E * Wd;
        this._stale = false;
    }

    _cholSolve(b, out) {
        const L = this._chol, m = this._cholN;
        for (let i = 0; i < m; i++) {
            const ri = i * m;
            let v = b[i];
            for (let k = 0; k < i; k++) v -= L[ri + k] * out[k];
            out[i] = v / L[ri + i];
        }
        for (let i = m - 1; i >= 0; i--) {
            let v = out[i];
            for (let k = i + 1; k < m; k++) v -= L[k * m + i] * out[k];
            out[i] = v / L[i * m + i];
        }
    }

    _assemble(store, sim) {
        const { x, y } = store;
        const { nActive: n, active: gold, coulomb, _rowStart } = this;
        const rc2 = coulomb.rc2, H = sim.height;
        const bc = sim.boundary, wrap = bc?.isPeriodic ?? false;
        checkCutoff(sim, coulomb.rc, 'ConstantPotential');
        let cols = this._cols, vals = this._vals, nnz = 0;
        for (let a = 0; a < n; a++) {
            _rowStart[a] = nnz;
            const i = gold[a], xi = x[i], yi = y[i];
            if (nnz + n > cols.length) {
                const grown = new Int32Array(cols.length * 2), grownV = new Float64Array(cols.length * 2);
                grown.set(cols); grownV.set(vals);
                this._cols = cols = grown; this._vals = vals = grownV;
            }
            for (let b = a + 1; b < n; b++) {
                const j = gold[b];
                const dx = xi - x[j];
                if (dx * dx >= rc2) continue;
                let dy = yi - y[j];
                if (wrap) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 < rc2) { cols[nnz] = b; vals[nnz++] = coulomb.energyR2(d2) + this._smearedPair(d2); }
            }
        }
        _rowStart[n] = nnz;
    }

    _electrolytePotential(store, sim) {
        const { x, y, charge, count } = store;
        const { n, gold, active, nActive, coulomb, phi } = this;
        const rc = coulomb.rc, rc2 = coulomb.rc2, H = sim.height;
        const bc = sim.boundary, wrap = bc?.isPeriodic ?? false;

        if (!this._isGold || this._isGold.length < count) this._isGold = new Uint8Array(count);
        const isGold = this._isGold.fill(0);
        for (let a = 0; a < n; a++) isGold[gold[a]] = 1;

        const nx = Math.max(1, Math.floor(sim.width / rc));
        const ny = Math.max(1, Math.floor(sim.height / rc));
        if (!this._head || this._head.length !== nx * ny) this._head = new Int32Array(nx * ny);
        if (!this._next || this._next.length < count) this._next = new Int32Array(count);
        const head = this._head.fill(-1), next = this._next;
        const cx = v => cellIndex(v, sim.width, nx, false);
        const cy = v => cellIndex(v, H, ny, wrap);
        // Only sites within rc of an active gold atom contribute: skip the band between the electrodes.
        const mid = 0.5 * sim.width;
        let reachL = -Infinity, reachR = Infinity;
        for (let a = 0; a < nActive; a++) {
            const xa = x[active[a]];
            if (xa < mid) reachL = Math.max(reachL, xa + rc); else reachR = Math.min(reachR, xa - rc);
        }
        for (let j = 0; j < count; j++) {
            if (isGold[j] || charge[j] === 0) continue;
            if (x[j] > reachL && x[j] < reachR) continue;
            const c = cx(x[j]) * ny + cy(y[j]);
            next[j] = head[c];
            head[c] = j;
        }

        const ys = this._ys;
        for (let a = 0; a < nActive; a++) {
            const i = active[a], xi = x[i], yi = y[i];
            const ci = cx(xi), cj = cy(yi);
            let nys = 0;
            if (wrap && ny < 3) for (let k = 0; k < ny; k++) ys[nys++] = k;
            else for (let o = -1; o <= 1; o++) {
                const ay = wrap ? (cj + o + ny) % ny : cj + o;
                if (ay >= 0 && ay < ny) ys[nys++] = ay;
            }
            let v = 0;
            for (let ox = -1; ox <= 1; ox++) {
                const ax = ci + ox;
                if (ax < 0 || ax >= nx) continue;
                for (let m = 0; m < nys; m++) {
                    const ay = ys[m];
                    for (let j = head[ax * ny + ay]; j !== -1; j = next[j]) {
                        const dx = xi - x[j];
                        let dy = yi - y[j];
                        if (wrap) dy -= H * Math.round(dy / H);
                        const d2 = dx * dx + dy * dy;
                        if (d2 < rc2) v += charge[j] * coulomb.energyR2(d2);
                    }
                }
            }
            const p = coulomb.probe;
            if (p) {
                const pk = coulomb.probeKernel ?? coulomb;
                const dx = xi - p.x;
                let dy = yi - p.y;
                if (wrap) dy -= H * Math.round(dy / H);
                const d2 = dx * dx + dy * dy;
                if (d2 < pk.rc2) v += p.q * pk.energyR2(d2);
            }
            phi[a] = v;
        }
    }

    _matvec(v, out) {
        const { nActive: n, diag, _rowStart, _cols, _vals } = this;
        for (let a = 0; a < n; a++) out[a] = diag * v[a];
        for (let a = 0; a < n; a++) {
            const va = v[a];
            let s = 0;
            for (let k = _rowStart[a], e = _rowStart[a + 1]; k < e; k++) {
                const b = _cols[k], w = _vals[k];
                s += w * v[b];
                out[b] += w * va;
            }
            out[a] += s;
        }
    }

    _cg(q, b) {
        const { nActive: n, _r: r, _p: p, _Ap: Ap } = this;
        this._matvec(q, Ap);
        let rr = 0, bb = 0;
        for (let a = 0; a < n; a++) {
            r[a] = b[a] - Ap[a];
            p[a] = r[a];
            rr += r[a] * r[a];
            bb += b[a] * b[a];
        }
        if (!Number.isFinite(rr + bb)) return -1;
        const target = this.tolerance * this.tolerance * bb;
        let it = 0;
        while (rr > target && rr > 1e-300 && it < this.maxIterations) {
            this._matvec(p, Ap);
            let pAp = 0;
            for (let a = 0; a < n; a++) pAp += p[a] * Ap[a];
            if (!(pAp > 0) || !Number.isFinite(pAp)) return -1;
            const alpha = rr / pAp;
            let rn = 0;
            for (let a = 0; a < n; a++) {
                q[a] += alpha * p[a];
                r[a] -= alpha * Ap[a];
                rn += r[a] * r[a];
            }
            const beta = rn / rr;
            for (let a = 0; a < n; a++) p[a] = r[a] + beta * p[a];
            if (!Number.isFinite(rn)) return -1;
            rr = rn;
            it++;
        }
        return rr > target && rr > 1e-300 ? -1 : it;
    }
}
