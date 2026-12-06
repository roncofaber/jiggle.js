import { ParticleStore }     from './ParticleStore.js';
import { PeriodicBoundary }  from '../boundary/PeriodicBoundary.js';
import { FORCE_CONV, KB, createUnits } from '../utils/units.js';
import { createRng }         from '../utils/random.js';
import { rejectUnknown }     from '../utils/validate.js';
import { jitteredGrid }      from '../utils/placement.js';

const SIM_OPTIONS = ['count', 'width', 'height', 'boundary', 'maxSpeed', 'dt', 'rng', 'units'];
const MIXTURE_OPTIONS = ['width', 'height', 'boundary', 'dt', 'maxSpeed', 'rng'];
const MIXTURE_GROUP = ['species', 'count', 'radius', 'radiusMin', 'radiusMax', 'radiusSampler', 'mass'];


export class Simulation {
    constructor(options = {}) {
        rejectUnknown('Simulation', options, SIM_OPTIONS);
        const { count = 0, width = 800, height = 600, boundary = new PeriodicBoundary(), maxSpeed = 50, dt = 1, rng = createRng(), units = 'real' } = options;
        this.units           = createUnits(units); // the style energy() and temperature() report in; everything else is internal real
        this.rng             = rng;
        this.width           = width;
        this.height          = height;
        this.boundary        = boundary;
        this.maxSpeed        = maxSpeed;
        this.dt              = dt;
        this._fconv          = FORCE_CONV;
        this.forces          = [];
        this.constraints     = [];
        this.zeroCOMVelocity = false; // subtract COM drift every step (only meaningful without periodic boundaries)
        this._forcesStale    = true;
        this.store           = new ParticleStore(Math.max(count, 32));
        for (let i = 0; i < count; i++) this.store.add(this._mkDesc());
    }

    _mkDesc(species = 'default') {
        return {
            x:  this.rng.random() * this.width,
            y:  this.rng.random() * this.height,
            vx: 0,
            vy: 0,
            radius: 1.7,
            species,
        };
    }

    // ── Structured initialisers ───────────────────────────────────────

    static fromMixture(groups, options = {}) {
        rejectUnknown('Simulation.fromMixture', options, MIXTURE_OPTIONS);
        groups.forEach(g => rejectUnknown(`Simulation.fromMixture group '${g.species}'`, g, MIXTURE_GROUP));
        const { width = 800, height = 600, boundary, dt, maxSpeed, rng } = options;
        const sim   = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }), ...(rng && { rng }) });
        const random = sim.rng.random;
        const total = groups.reduce((s, g) => s + g.count, 0);

        const positions = jitteredGrid(total, width, height, random);

        let idx = 0;
        for (const { species, count, radius, radiusMin, radiusMax, radiusSampler, mass = 1.0 } of groups) {
            for (let i = 0; i < count; i++) {
                const r = radiusSampler
                    ? radiusSampler()
                    : (radius
                        ?? (radiusMin !== undefined
                            ? radiusMin + random() * ((radiusMax ?? radiusMin) - radiusMin)
                            : 1.7));
                const [x, y] = positions[idx++] ?? [random() * width, random() * height];
                sim.store.add({ x, y, vx: 0, vy: 0, radius: r, mass, species });
            }
        }
        return sim;
    }

    // Particles evenly spaced on a circle.
    static fromRing(count, {
        radius = 200, cx, cy, species = 'default',
        particleRadius = 2, width = 800, height = 600, boundary, dt, maxSpeed,
    } = {}) {
        const sim = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }) });
        const ox  = cx ?? width  / 2;
        const oy  = cy ?? height / 2;
        for (let i = 0; i < count; i++) {
            const angle = (2 * Math.PI * i) / count;
            sim.store.add({
                x: ox + radius * Math.cos(angle),
                y: oy + radius * Math.sin(angle),
                species,
                radius: particleRadius,
            });
        }
        return sim;
    }

    // Particles on a regular lattice.
    static fromGrid(cols, rows, {
        spacing = 30, ox, oy, species = 'default',
        particleRadius = 2, width = 800, height = 600, boundary, dt, maxSpeed,
    } = {}) {
        const sim = new Simulation({ count: 0, width, height, ...(boundary && { boundary }), ...(dt !== undefined && { dt }), ...(maxSpeed !== undefined && { maxSpeed }) });
        const x0  = ox ?? (width  - (cols - 1) * spacing) / 2;
        const y0  = oy ?? (height - (rows - 1) * spacing) / 2;
        for (let r = 0; r < rows; r++) {
            for (let c = 0; c < cols; c++) {
                sim.store.add({
                    x: x0 + c * spacing,
                    y: y0 + r * spacing,
                    species,
                    radius: particleRadius,
                });
            }
        }
        return sim;
    }

    // ── Particle management ───────────────────────────────────────────

    addParticle(descriptor) {
        this.store.add(descriptor);
        this._forcesStale = true;
        return this;
    }

    // Remove by index (O(1) swap-with-last).
    removeParticle(index) {
        const last = this.store.count - 1;
        // Forces first: a bonded force refuses by throwing, before any constraint has renumbered its indices.
        for (const f of this.forces) f.onRemove?.(index, last, this.store);
        for (const c of this.constraints) c.onRemove?.(index, last, this.store);
        this.store.remove(index);
        this._forcesStale = true;
        return this;
    }

    // ── Force management ──────────────────────────────────────────────

    addForce(force) {
        this.forces.push(force);
        this._forcesStale = true;
        return this;
    }

    removeForce(force) {
        this.forces = this.forces.filter(f => f !== force);
        this._forcesStale = true;
        return this;
    }

    // ── Constraint management ─────────────────────────────────────────

    addConstraint(constraint) {
        this.constraints.push(constraint);
        return this;
    }

    removeConstraint(constraint) {
        this.constraints = this.constraints.filter(c => c !== constraint);
        return this;
    }

    // ── Queries ───────────────────────────────────────────────────────

    get particleCount() { return this.store.count; }

    // In amu Å²/fs², the integrator's internal units; energy() gives kcal/mol.
    kineticEnergy() {
        const { vx, vy, mass, fixed, count } = this.store;
        let ke = 0;
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            ke += 0.5 * mass[i] * (vx[i] * vx[i] + vy[i] * vy[i]);
        }
        return ke;
    }

    // Kinetic, potential and total energy in the units style (kcal/mol for real). The potential sums every enabled
    // force that has a potentialEnergy(store, sim); thermostat reservoirs are not included.
    energy() {
        const kinetic = this.kineticEnergy() / FORCE_CONV;
        let potential = 0;
        for (const force of this.forces) {
            if (force.enabled === false || typeof force.potentialEnergy !== 'function') continue;
            const u = force.potentialEnergy(this.store, this);
            if (typeof u === 'number') potential += u;
            else for (const v of Object.values(u)) if (typeof v === 'number') potential += v;
        }
        const e = v => this.units.toUser('energy', v);
        return { kinetic: e(kinetic), potential: e(potential), total: e(kinetic + potential) };
    }

    // Two per free particle, less the two of the total momentum, which is conserved only in a fully periodic
    // box with nothing pinned (forces that break it, such as a Langevin bath, are not detected).
    degreesOfFreedom() {
        const { fixed, count } = this.store;
        let n = 0;
        for (let i = 0; i < count; i++) if (!fixed[i]) n++;
        const bc = this.boundary, momentum = !!(bc?.periodicX && bc?.periodicY) && n === count && n > 1;
        return 2 * n - (momentum ? 2 : 0);
    }

    // Instantaneous temperature from 2D equipartition, KE = dof kBT / 2, in the units style (K for real).
    // KE is in amu·(Å/fs)²; kB in those units = KB * FORCE_CONV.
    temperature() {
        const dof = this.degreesOfFreedom();
        return dof ? this.units.toUser('temperature', 2 * this.kineticEnergy() / (dof * KB * FORCE_CONV)) : 0;
    }

    // Assign velocities from the Maxwell-Boltzmann distribution at `temperature` K.
    // Each component drawn from N(0, √(kBT/m)).  COM velocity is zeroed afterward
    // so the system starts with no bulk drift.
    initVelocities(temperature, rng = this.rng) {
        const { vx, vy, mass, fixed, count } = this.store;
        const kBT = KB * temperature * FORCE_CONV; // amu·(Å/fs)²
        for (let i = 0; i < count; i++) {
            if (fixed[i]) { vx[i] = 0; vy[i] = 0; continue; }
            const sig = Math.sqrt(kBT / mass[i]);
            vx[i] = sig * rng.gaussian();
            vy[i] = sig * rng.gaussian();
        }
        // subtract COM velocity
        let px = 0, py = 0, M = 0;
        for (let i = 0; i < count; i++) {
            if (fixed[i]) continue;
            px += mass[i] * vx[i]; py += mass[i] * vy[i]; M += mass[i];
        }
        if (M > 0) {
            const vcx = px / M, vcy = py / M;
            for (let i = 0; i < count; i++) {
                if (fixed[i]) continue;
                vx[i] -= vcx; vy[i] -= vcy;
            }
        }
        return this;
    }

    // ── Resize ────────────────────────────────────────────────────────

    resize(width, height) {
        const sx = width  / this.width;
        const sy = height / this.height;
        this.width  = width;
        this.height = height;
        const { x, y, count } = this.store;
        for (let i = 0; i < count; i++) { x[i] *= sx; y[i] *= sy; }
        for (const c of this.constraints) c.onResize?.(sx, sy);
    }

    // ── Step (BAOAB Langevin integrator) ─────────────────────────────
    //
    // B  v += ½ F/m            (half-kick, forces carried from previous step)
    // A  x += ½ v              (half-drift)
    // O  Ornstein-Uhlenbeck    (ThermalForce; isLangevin = true)
    // A  x += ½ v  + boundary  (half-drift)
    // [recompute conservative forces at new positions]
    // B  v += ½ F/m            (half-kick)
    //
    // The first step, and the first after particles or forces change, evaluates the forces before the first B.

    _computeForces(context) {
        this.store.resetForces();
        for (const force of this.forces) {
            if (force.enabled === false || force.isLangevin) continue;
            force.apply(this.store, this, context);
        }
        this._forcesStale = false;
    }

    step(context = {}) {
        const store = this.store;
        const { x, y, vx, vy, fx, fy, mass, fixed } = store;
        const n     = store.count;
        const dt    = this.dt;
        const fconv = this._fconv;

        if (this._forcesStale) this._computeForces(context);

        // ── B: first half-kick ───────────────────────────────────────
        for (let i = 0; i < n; i++) {
            if (fixed[i]) { vx[i] = 0; vy[i] = 0; continue; }
            vx[i] += 0.5 * dt * fconv * fx[i] / mass[i];
            vy[i] += 0.5 * dt * fconv * fy[i] / mass[i];
        }

        // ── A: first half-drift ──────────────────────────────────────
        for (let i = 0; i < n; i++) {
            if (fixed[i]) continue;
            x[i] += 0.5 * dt * vx[i];
            y[i] += 0.5 * dt * vy[i];
        }

        // ── O: Langevin thermostat ───────────────────────────────────
        for (const force of this.forces) {
            if (force.enabled === false || !force.isLangevin) continue;
            force.apply(store, this, context);
        }

        // ── A: second half-drift + boundary ──────────────────────────
        for (let i = 0; i < n; i++) {
            if (fixed[i]) continue;
            x[i] += 0.5 * dt * vx[i];
            y[i] += 0.5 * dt * vy[i];
            this.boundary.applyPosition(store, i, this);
        }

        if (this.boundary.filterParticles) {
            this.boundary.filterParticles(store, this);
        }

        // ── Recompute conservative forces at new positions ────────────
        this._computeForces(context);

        // ── B: second half-kick + guards ─────────────────────────────
        const maxSpeed2 = this.maxSpeed * this.maxSpeed;
        const n2 = store.count; // may differ after filterParticles
        let nFree = 0;
        for (let i = 0; i < n2; i++) {
            if (fixed[i]) { vx[i] = 0; vy[i] = 0; continue; }
            nFree++;
            vx[i] += 0.5 * dt * fconv * fx[i] / mass[i];
            vy[i] += 0.5 * dt * fconv * fy[i] / mass[i];

            if (!isFinite(vx[i]) || !isFinite(vy[i])) { vx[i] = 0; vy[i] = 0; }

            const s2 = vx[i] * vx[i] + vy[i] * vy[i];
            if (s2 > maxSpeed2) {
                const inv = this.maxSpeed / Math.sqrt(s2);
                vx[i] *= inv; vy[i] *= inv;
            }
        }

        // ── COM velocity + angular momentum removal ───────────────────
        if (this.zeroCOMVelocity && nFree > 0) {
            // 1. Linear momentum: subtract COM velocity
            let px = 0, py = 0, M = 0;
            for (let i = 0; i < n2; i++) {
                if (fixed[i]) continue;
                px += mass[i] * vx[i]; py += mass[i] * vy[i]; M += mass[i];
            }
            const vcx = px / M, vcy = py / M;
            for (let i = 0; i < n2; i++) {
                if (fixed[i]) continue;
                vx[i] -= vcx; vy[i] -= vcy;
            }

            // 2. Angular momentum: subtract rigid-body rotation about COM
            let comX = 0, comY = 0;
            for (let i = 0; i < n2; i++) {
                if (fixed[i]) continue;
                comX += mass[i] * x[i]; comY += mass[i] * y[i];
            }
            comX /= M; comY /= M;
            let L = 0, I = 0;
            for (let i = 0; i < n2; i++) {
                if (fixed[i]) continue;
                const rx = x[i] - comX, ry = y[i] - comY;
                L += mass[i] * (rx * vy[i] - ry * vx[i]);
                I += mass[i] * (rx * rx   + ry * ry);
            }
            if (I > 1e-12) {
                const omega = L / I;
                for (let i = 0; i < n2; i++) {
                    if (fixed[i]) continue;
                    const rx = x[i] - comX, ry = y[i] - comY;
                    vx[i] += omega * ry;
                    vy[i] -= omega * rx;
                }
            }
        }

        for (const c of this.constraints) c.apply(this.store, this);
    }
}
