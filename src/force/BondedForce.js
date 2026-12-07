import { Force } from './Force.js';

// What the bonded forces share: atoms are referenced by index, so removing a particle (which swap-removes and
// renumbers) would silently bond the wrong atoms.
export class BondedForce extends Force {
    assertRemovable() {
        throw new RangeError(`${this.constructor.name}: cannot remove a particle from a simulation with bonded terms, which refer to atoms by index`);
    }
}
