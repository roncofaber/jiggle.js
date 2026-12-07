import { SPRITE_FLOATS, LINE_FLOATS } from '../frame.js';

const LINE_BUCKETS = 8; // line opacities are drawn in this many steps, one path each

// The fallback backend: drawImage per sprite instance, from the sprite's own canvas (in Chrome's software 2D canvas a
// blit from a rect of the atlas costs about a third more), lines batched by opacity.
export function createCanvas2d(canvas, { opaque }) {
    const ctx = canvas.getContext('2d', { alpha: !opaque });
    let images = [];

    function sprites(f, b) {
        const d = f.sprites;
        let alpha = 1;
        for (let k = b.start, end = b.start + b.count; k < end; k++) {
            const o = k * SPRITE_FLOATS, a = d[o + 8], ang = d[o + 9], img = images[d[o + 10]].canvas;
            if (a !== alpha) ctx.globalAlpha = alpha = a;
            if (ang) {
                const c = Math.cos(ang), s = Math.sin(ang), w = d[o + 2], h = d[o + 3];
                ctx.setTransform(c, s, -s, c, d[o] + w / 2, d[o + 1] + h / 2);
                ctx.drawImage(img, -w / 2, -h / 2, w, h);
                ctx.setTransform(1, 0, 0, 1, 0, 0);
            } else if (d[o + 2] === img.width && d[o + 3] === img.height) ctx.drawImage(img, d[o], d[o + 1]);
            else ctx.drawImage(img, d[o], d[o + 1], d[o + 2], d[o + 3]);
        }
        ctx.globalAlpha = 1;
    }

    function lines(f, b) {
        const d = f.lines;
        ctx.strokeStyle = b.color;
        ctx.lineWidth = b.width;
        ctx.lineCap = 'square';
        for (let bucket = 0; bucket < LINE_BUCKETS; bucket++) {
            let any = false;
            for (let k = b.start, end = b.start + b.count; k < end; k++) {
                const o = k * LINE_FLOATS;
                if (Math.min(LINE_BUCKETS - 1, Math.floor(d[o + 4] * LINE_BUCKETS)) !== bucket) continue;
                if (!any) { ctx.beginPath(); any = true; }
                ctx.moveTo(d[o], d[o + 1]);
                ctx.lineTo(d[o + 2], d[o + 3]);
            }
            if (!any) continue;
            ctx.globalAlpha = (bucket + 1) / LINE_BUCKETS;
            ctx.stroke();
        }
        ctx.globalAlpha = 1;
    }

    return {
        name: 'canvas2d',
        lost: false,
        setAtlas(atlas, list) { images = list; },
        draw(f, background) {
            ctx.setTransform(1, 0, 0, 1, 0, 0);
            ctx.globalAlpha = 1;
            if (background !== null) { ctx.fillStyle = background; ctx.fillRect(0, 0, canvas.width, canvas.height); }
            else ctx.clearRect(0, 0, canvas.width, canvas.height);
            for (const b of f.batches) {
                if (!b.count) continue;
                if (b.kind === 'sprites') sprites(f, b); else lines(f, b);
            }
        },
        destroy() { images = []; },
    };
}
