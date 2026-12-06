export const LATTICE_THEME = { bg: '#141A26', states: ['#2E5E8C', '#F2C230'] };

const hues = q => Array.from({ length: q }, (_, k) => `hsl(${Math.round(360 * k / q)}, 65%, 58%)`);

// Draws a LatticeSimulation: square cells for 'sq', discs one spacing across otherwise, one colour per state value
// (theme.states, in the order of model.values, extended with generated hues when the model has more states). Sites
// near an edge are drawn again across it, as the lattice is periodic.
export function createLatticeRenderer(ctx, mc, { theme = {}, dpr = 1, scale } = {}) {
    const { lattice, model } = mc;
    const { x, y, count, spacing, width, height } = lattice;
    const index = new Map(model.values.map((v, k) => [v, k]));
    let col, px;
    const setLook = look => {
        col = { ...LATTICE_THEME, ...look.theme };
        const n = model.values.length;
        if (col.states.length < n) col = { ...col, states: [...col.states, ...hues(n).slice(col.states.length)] };
    };
    setLook({ theme });
    const setScale = () => { px = scale * dpr; };
    setScale();

    function draw() {
        const W = ctx.canvas?.width ?? width * px, H = ctx.canvas?.height ?? height * px;
        ctx.fillStyle = col.bg;
        ctx.fillRect(0, 0, W, H);
        const half = spacing / 2, r = half * px, square = lattice.style === 'sq';
        const { state } = mc;
        for (let k = 0; k < model.values.length; k++) {
            ctx.beginPath();
            const shape = (cx, cy) => {
                if (square) {
                    const x0 = Math.round((cx - half) * px), y0 = Math.round((cy - half) * px);
                    ctx.rect(x0, y0, Math.round((cx + half) * px) - x0, Math.round((cy + half) * px) - y0);
                } else {
                    ctx.moveTo(cx * px + r, cy * px);
                    ctx.arc(cx * px, cy * px, r, 0, 2 * Math.PI);
                }
            };
            for (let i = 0; i < count; i++) {
                if (index.get(state[i]) !== k) continue;
                const cx = x[i], cy = y[i];
                shape(cx, cy);
                const sx = cx < half ? width : cx > width - half ? -width : 0;
                const sy = cy < half ? height : cy > height - half ? -height : 0;
                if (sx) shape(cx + sx, cy);
                if (sy) shape(cx, cy + sy);
                if (sx && sy) shape(cx + sx, cy + sy);
            }
            ctx.fillStyle = col.states[k];
            ctx.fill();
        }
    }

    return {
        draw,
        resize(next) {
            ({ dpr = dpr, scale = scale } = next);
            setScale();
        },
        setTheme(look = {}) { setLook(look); },
    };
}
