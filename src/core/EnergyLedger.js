// The energy that crosses the system's boundary, so that kinetic + potential - heat - work + reservoir - topology stays
// constant up to integration error: heat the thermostats exchanged, work done by sites moved by code, the energy stored
// in deterministic thermostat reservoirs (Nose-Hoover chains), and the energy topology edits committed with
// { energy: true } added. epoch counts discrete external changes (settings, a site appearing or growing, topology edits
// committed without energy), across which the conserved energy jumps. All in kcal/mol.
export class EnergyLedger {
    constructor() {
        this.work = 0;
        this.topology = 0;
        this.epoch = 0;
        this._retiredHeat = 0;
    }

    bump() { this.epoch++; }

    retire(thermostat) { this._retiredHeat += thermostat.heat; }

    heat(thermostats) {
        let h = this._retiredHeat;
        for (const t of thermostats) h += t.heat;
        return h;
    }

    reservoir(thermostats) {
        let r = 0;
        for (const t of thermostats) r += t.reservoir();
        return r;
    }
}
