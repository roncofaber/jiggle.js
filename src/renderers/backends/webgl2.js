import { SPRITE_FLOATS, LINE_FLOATS } from '../frame.js';

// Sprites are instanced quads textured from the atlas, lines instanced quads of the batch's width; both in device px,
// with premultiplied alpha. The quad corners come from gl_VertexID, so there is no vertex buffer.
const SPRITE_VS = `#version 300 es
layout(location = 0) in vec4 a_dst;
layout(location = 1) in vec4 a_src;
layout(location = 2) in vec2 a_misc;
uniform vec2 u_canvas;
uniform vec2 u_atlas;
out vec2 v_uv;
out float v_alpha;
void main() {
    vec2 c = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1));
    vec2 p = (c - 0.5) * a_dst.zw;
    float s = sin(a_misc.y), k = cos(a_misc.y);
    p = vec2(k * p.x - s * p.y, s * p.x + k * p.y) + a_dst.xy + 0.5 * a_dst.zw;
    gl_Position = vec4(p.x / u_canvas.x * 2.0 - 1.0, 1.0 - p.y / u_canvas.y * 2.0, 0.0, 1.0);
    v_uv = (a_src.xy + c * a_src.zw) / u_atlas;
    v_alpha = a_misc.x;
}`;
const SPRITE_FS = `#version 300 es
precision highp float;
uniform sampler2D u_tex;
in vec2 v_uv;
in float v_alpha;
out vec4 o;
void main() { o = texture(u_tex, v_uv) * v_alpha; }`;
const LINE_VS = `#version 300 es
layout(location = 0) in vec4 a_seg;
layout(location = 1) in float a_alpha;
uniform vec2 u_canvas;
uniform float u_width;
out float v_alpha;
void main() {
    vec2 c = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1) * 2.0 - 1.0);
    vec2 d = a_seg.zw - a_seg.xy;
    float len = length(d);
    vec2 t = len > 0.0 ? d / len : vec2(1.0, 0.0);
    vec2 p = mix(a_seg.xy, a_seg.zw, c.x) + (c.x - 0.5) * u_width * t + 0.5 * c.y * u_width * vec2(-t.y, t.x);
    gl_Position = vec4(p.x / u_canvas.x * 2.0 - 1.0, 1.0 - p.y / u_canvas.y * 2.0, 0.0, 1.0);
    v_alpha = a_alpha;
}`;
const LINE_FS = `#version 300 es
precision highp float;
uniform vec4 u_color;
in float v_alpha;
out vec4 o;
void main() { o = u_color * v_alpha; }`;

// CSS colour to premultiplied [r, g, b, a] in 0..1: hex and rgb() directly, anything else through a 1 px 2D canvas.
export function parseColor(css, makeCanvas) {
    let r, g, b, a = 1;
    const hex = /^#([0-9a-f]{3,8})$/i.exec(css);
    const rgb = /^rgba?\(\s*([\d.]+)[\s,]+([\d.]+)[\s,]+([\d.]+)(?:[\s,/]+([\d.]+%?))?\s*\)$/i.exec(css);
    if (hex && [3, 4, 6, 8].includes(hex[1].length)) {
        const h = hex[1], short = h.length < 6;
        const part = k => parseInt(short ? h[k] + h[k] : h.slice(2 * k, 2 * k + 2), 16) / 255;
        [r, g, b] = [part(0), part(1), part(2)];
        if (h.length === 4 || h.length === 8) a = part(3);
    } else if (rgb) {
        [r, g, b] = [rgb[1], rgb[2], rgb[3]].map(v => Number(v) / 255);
        if (rgb[4] !== undefined) a = rgb[4].endsWith('%') ? parseFloat(rgb[4]) / 100 : Number(rgb[4]);
    } else {
        const g2 = makeCanvas(1, 1).getContext('2d');
        g2.fillStyle = css;
        g2.fillRect(0, 0, 1, 1);
        const d = g2.getImageData(0, 0, 1, 1).data;
        [r, g, b, a] = [d[0] / 255, d[1] / 255, d[2] / 255, d[3] / 255];
    }
    return [r * a, g * a, b * a, a];
}

export function createWebgl2(canvas, gl, { makeCanvas }) {
    let res = null, atlas = null, lost = false, cap = { sprites: 0, lines: 0 };
    const colors = new Map();
    const color = css => { let c = colors.get(css); if (!c) colors.set(css, c = parseColor(css, makeCanvas)); return c; };

    function program(vs, fs) {
        const p = gl.createProgram();
        for (const [type, src] of [[gl.VERTEX_SHADER, vs], [gl.FRAGMENT_SHADER, fs]]) {
            const s = gl.createShader(type);
            gl.shaderSource(s, src);
            gl.compileShader(s);
            if (!gl.getShaderParameter(s, gl.COMPILE_STATUS) && !gl.isContextLost()) throw new Error('CanvasRenderer shader: ' + gl.getShaderInfoLog(s));
            gl.attachShader(p, s);
            gl.deleteShader(s);
        }
        gl.linkProgram(p);
        if (!gl.getProgramParameter(p, gl.LINK_STATUS) && !gl.isContextLost()) throw new Error('CanvasRenderer program: ' + gl.getProgramInfoLog(p));
        return p;
    }

    function init() {
        const sp = program(SPRITE_VS, SPRITE_FS), lp = program(LINE_VS, LINE_FS);
        res = {
            sp, lp, spriteBuf: gl.createBuffer(), lineBuf: gl.createBuffer(), spriteVao: gl.createVertexArray(), lineVao: gl.createVertexArray(),
            tex: gl.createTexture(), atlasW: 1, atlasH: 1,
            u: {
                sCanvas: gl.getUniformLocation(sp, 'u_canvas'), sAtlas: gl.getUniformLocation(sp, 'u_atlas'), sTex: gl.getUniformLocation(sp, 'u_tex'),
                lCanvas: gl.getUniformLocation(lp, 'u_canvas'), lWidth: gl.getUniformLocation(lp, 'u_width'), lColor: gl.getUniformLocation(lp, 'u_color'),
            },
        };
        cap = { sprites: 0, lines: 0 };
        gl.bindVertexArray(res.spriteVao);
        gl.bindBuffer(gl.ARRAY_BUFFER, res.spriteBuf);
        for (let k = 0; k < 3; k++) { gl.enableVertexAttribArray(k); gl.vertexAttribDivisor(k, 1); }
        gl.bindVertexArray(res.lineVao);
        gl.bindBuffer(gl.ARRAY_BUFFER, res.lineBuf);
        for (let k = 0; k < 2; k++) { gl.enableVertexAttribArray(k); gl.vertexAttribDivisor(k, 1); }
        gl.bindVertexArray(null);
        if (atlas) upload();
    }

    function upload() {
        gl.bindTexture(gl.TEXTURE_2D, res.tex);
        gl.pixelStorei(gl.UNPACK_PREMULTIPLY_ALPHA_WEBGL, true);
        gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA, gl.RGBA, gl.UNSIGNED_BYTE, atlas);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.LINEAR);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.LINEAR);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE);
        gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE);
        res.atlasW = atlas.width;
        res.atlasH = atlas.height;
    }

    // Grows the buffer by doubling and uploads the used part only.
    function fill(buf, which, data, used) {
        gl.bindBuffer(gl.ARRAY_BUFFER, buf);
        if (data.length > cap[which]) { gl.bufferData(gl.ARRAY_BUFFER, data.byteLength, gl.DYNAMIC_DRAW); cap[which] = data.length; }
        gl.bufferSubData(gl.ARRAY_BUFFER, 0, data, 0, used);
    }

    const onLost = e => { e.preventDefault(); lost = true; res = null; };
    const onRestored = () => { lost = false; colors.clear(); init(); };
    canvas.addEventListener?.('webglcontextlost', onLost);
    canvas.addEventListener?.('webglcontextrestored', onRestored);
    init();

    return {
        name: 'webgl2',
        get lost() { return lost || gl.isContextLost(); },
        setAtlas(c) { atlas = c; if (res && !this.lost) upload(); },
        draw(f, background) {
            if (!res || this.lost) return;
            const W = canvas.width, H = canvas.height;
            gl.viewport(0, 0, W, H);
            const bg = background === null ? [0, 0, 0, 0] : color(background);
            gl.clearColor(bg[0], bg[1], bg[2], bg[3]);
            gl.clear(gl.COLOR_BUFFER_BIT);
            gl.enable(gl.BLEND);
            gl.blendFunc(gl.ONE, gl.ONE_MINUS_SRC_ALPHA);
            if (f.nSprites) fill(res.spriteBuf, 'sprites', f.sprites, f.nSprites * SPRITE_FLOATS);
            if (f.nLines) fill(res.lineBuf, 'lines', f.lines, f.nLines * LINE_FLOATS);
            for (const b of f.batches) {
                if (!b.count) continue;
                if (b.kind === 'sprites') {
                    gl.useProgram(res.sp);
                    gl.bindVertexArray(res.spriteVao);
                    gl.bindBuffer(gl.ARRAY_BUFFER, res.spriteBuf);
                    const stride = SPRITE_FLOATS * 4, base = b.start * stride;
                    gl.vertexAttribPointer(0, 4, gl.FLOAT, false, stride, base);
                    gl.vertexAttribPointer(1, 4, gl.FLOAT, false, stride, base + 16);
                    gl.vertexAttribPointer(2, 2, gl.FLOAT, false, stride, base + 32);
                    gl.activeTexture(gl.TEXTURE0);
                    gl.bindTexture(gl.TEXTURE_2D, res.tex);
                    gl.uniform1i(res.u.sTex, 0);
                    gl.uniform2f(res.u.sCanvas, W, H);
                    gl.uniform2f(res.u.sAtlas, res.atlasW, res.atlasH);
                } else {
                    gl.useProgram(res.lp);
                    gl.bindVertexArray(res.lineVao);
                    gl.bindBuffer(gl.ARRAY_BUFFER, res.lineBuf);
                    const stride = LINE_FLOATS * 4, base = b.start * stride;
                    gl.vertexAttribPointer(0, 4, gl.FLOAT, false, stride, base);
                    gl.vertexAttribPointer(1, 1, gl.FLOAT, false, stride, base + 16);
                    gl.uniform2f(res.u.lCanvas, W, H);
                    gl.uniform1f(res.u.lWidth, b.width);
                    gl.uniform4fv(res.u.lColor, color(b.color));
                }
                gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, b.count);
            }
            gl.bindVertexArray(null);
        },
        destroy() {
            canvas.removeEventListener?.('webglcontextlost', onLost);
            canvas.removeEventListener?.('webglcontextrestored', onRestored);
            if (!res || this.lost) return;
            for (const p of [res.sp, res.lp]) gl.deleteProgram(p);
            for (const b of [res.spriteBuf, res.lineBuf]) gl.deleteBuffer(b);
            for (const v of [res.spriteVao, res.lineVao]) gl.deleteVertexArray(v);
            gl.deleteTexture(res.tex);
            res = null;
        },
    };
}
