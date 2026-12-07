// A minimal scene module for mount tests: it records every call it receives in globalThis.__sceneCalls.
export async function createScene(options, view) {
    const calls = globalThis.__sceneCalls ??= [];
    calls.push(['build', view.cssWidth]);
    let timeFs = 0;
    return {
        dt: 2, fresh: false, warning: null,
        layout: { width: 50, height: 30, scale: view.cssWidth / 50, heightPx: options.heightPx ?? 120 },
        get timeFs() { return timeFs; },
        step() { timeFs += 2; },
        afterStep() {},
        setProbe() {},
        readout: () => ({ temperature: 300, timeFs }),
        observables: () => ({ t: timeFs }),
        calls: { setPotential: v => calls.push(['setPotential', v]) },
        renderer: (canvas, extras, data = {}) => {
            globalThis.__looks?.push(['new', data.palette?.background]);
            return { draw() {}, drawExtras() {}, setLook: d => globalThis.__looks?.push(['set', d.palette?.background]) };
        },
    };
}
