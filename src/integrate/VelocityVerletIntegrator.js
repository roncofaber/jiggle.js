import { BAOABIntegrator } from './BAOABIntegrator.js';

// Velocity Verlet: BAOAB without the thermostat slot, so microcanonical (NVE) dynamics have an honest name.
export class VelocityVerletIntegrator extends BAOABIntegrator {
    thermostats() {}
}
