// Recording stand-ins for 2D canvases and their contexts.
export function fakeContext(canvas = null) {
    const calls = [];
    const state = { globalAlpha: 1, fillStyle: null, strokeStyle: null, lineWidth: 1, canvas };
    return new Proxy(state, {
        get(target, key) {
            if (key in target) return target[key];
            if (key === 'calls') return calls;
            if (key === 'createRadialGradient' || key === 'createLinearGradient') return () => ({ addColorStop() {} });
            if (key === 'getImageData') return () => ({ data: new Uint8ClampedArray(4) });
            return (...args) => calls.push({ name: key, args, alpha: target.globalAlpha, fill: target.fillStyle, stroke: target.strokeStyle, lineWidth: target.lineWidth });
        },
        set(target, key, value) { target[key] = value; return true; },
    });
}

export const makeCanvas = (w, h = w) => {
    const c = { width: w, height: h, contexts: [] };
    c.getContext = () => { const g = fakeContext(c); c.contexts.push(g); return g; };
    return c;
};
