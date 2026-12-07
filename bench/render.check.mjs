// Browser check of the renderers, not run in CI: draws fixed water slab and lattice frames in headless Chromium,
// writes them as PNGs, and times the hero-size water slab per backend.
//   node bench/render.check.mjs --out DIR [--compare REFDIR] [--gpu]
// With --compare, each frame is compared with the same-named frame in REFDIR (a capture of an older renderer, whose
// only backend is named 'old'): the mean absolute difference per channel and the share of pixels off by more than 64.
// playwright-core is taken from PLAYWRIGHT_CORE (a path) or the installed package; CHROME names the browser binary.
import http from 'node:http';
import { readFile, writeFile, mkdir, readdir } from 'node:fs/promises';
import { existsSync } from 'node:fs';
import { join, extname } from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';

const ROOT = fileURLToPath(new URL('..', import.meta.url));
const arg = name => { const k = process.argv.indexOf(name); return k > 0 ? process.argv[k + 1] : null; };
const out = arg('--out'), ref = arg('--compare'), gpu = process.argv.includes('--gpu');
if (!out) { console.error('usage: node bench/render.check.mjs --out DIR [--compare REFDIR] [--gpu]'); process.exit(2); }

const pw = process.env.PLAYWRIGHT_CORE ? await import(pathToFileURL(join(process.env.PLAYWRIGHT_CORE, 'index.js')).href) : await import('playwright-core');
const { chromium } = pw.default ?? pw;

const TYPES = { '.js': 'text/javascript', '.mjs': 'text/javascript', '.html': 'text/html', '.json': 'application/json' };
const server = http.createServer(async (req, res) => {
    const path = join(ROOT, decodeURIComponent(new URL(req.url, 'http://x').pathname));
    if (req.url === '/') { res.setHeader('content-type', 'text/html'); res.end('<!doctype html><title>check</title>'); return; }
    try { const body = await readFile(path); res.setHeader('content-type', TYPES[extname(path)] ?? 'application/octet-stream'); res.end(body); }
    catch { res.statusCode = 404; res.end(); }
});
await new Promise(r => server.listen(0, '127.0.0.1', r));
const origin = `http://127.0.0.1:${server.address().port}`;

const browser = await chromium.launch({
    headless: true, executablePath: process.env.CHROME || undefined,
    args: gpu ? ['--enable-gpu', '--use-angle=vulkan', '--enable-features=Vulkan', '--ignore-gpu-blocklist'] : ['--enable-unsafe-swiftshader'],
});
const page = await browser.newPage();
page.on('console', m => { if (m.type() === 'error') console.error('page:', m.text()); });
page.on('pageerror', e => console.error('page error:', e.message));
await page.goto(origin + '/');

const result = await page.evaluate(async () => {
    const J = await import('/src/index.js');
    const WS = await import('/src/mount/scenes/waterSlab.js');
    const LS = await import('/src/mount/scenes/lattice.js');
    const old = 'createWaterSlabRenderer' in J;
    const backends = old ? ['old'] : ['canvas2d', 'webgl2'];
    const png = async c => {
        const blob = await c.convertToBlob({ type: 'image/png' });
        const bytes = new Uint8Array(await blob.arrayBuffer());
        let s = '';
        for (let k = 0; k < bytes.length; k += 0x8000) s += String.fromCharCode(...bytes.subarray(k, k + 0x8000));
        return btoa(s);
    };
    // The old scene renderers take a 2D context, the new ones the canvas.
    const sceneRenderer = (scene, canvas, data, backend) => old
        ? scene.renderer(canvas.getContext('2d', { alpha: false }), {}, data)
        : scene.renderer(canvas, {}, { ...data, backend });

    const frames = {}, timings = {};
    const small = { layout: { boxWidth: 70, boxHeight: 34, minHeightPx: 0, maxHeightPx: 1e9 }, seed: 7 };
    const slab = await WS.createScene(small, { cssWidth: 490, dpr: 1 });
    slab.relax(200);
    slab.calls.setPotential(1.5);
    for (let k = 0; k < 150; k++) slab.step();
    slab.setProbe({ x: 30, y: 16 }, 40);
    for (let k = 0; k < 60; k++) slab.step();
    const variants = { slab: {}, slabSketch: { sizes: { wobble: 0.8, shadow: 1.5, hatch: 3, referenceScale: 7 } } };
    for (const backend of backends) {
        for (const [name, data] of Object.entries(variants)) {
            const c = new OffscreenCanvas(490, Math.round(slab.layout.heightPx));
            const r = sceneRenderer(slab, c, data, backend);
            r.draw({ elapsedMs: 1000 / 60 });
            frames[`${name}.${backend}`] = await png(c);
        }
    }

    for (const style of ['sq', 'tri']) {
        const lat = await LS.createScene({ lattice: { style, nx: 32, ny: 16 }, model: { style: 'ising', J: 1, h: 0 }, temperature: 2.2, seed: 1 }, { cssWidth: 480, dpr: 1 });
        for (let k = 0; k < 20; k++) lat.step();
        for (const backend of backends) {
            const c = new OffscreenCanvas(480, Math.ceil(lat.layout.heightPx));
            sceneRenderer(lat, c, {}, backend).draw({ elapsedMs: 1000 / 60 });
            frames[`lattice-${style}.${backend}`] = await png(c);
        }
    }

    const hero = await WS.createScene({ seed: 1 }, { cssWidth: 1440, dpr: 1 });
    for (const backend of backends) {
        const c = new OffscreenCanvas(1440, Math.round(hero.layout.heightPx));
        const r = sceneRenderer(hero, c, {}, backend);
        for (let k = 0; k < 30; k++) r.draw({ elapsedMs: 1000 / 60 });
        const times = [];
        for (let run = 0; run < 5; run++) {
            const t0 = performance.now();
            for (let k = 0; k < 100; k++) r.draw({ elapsedMs: 1000 / 60 });
            await png(c);
            times.push((performance.now() - t0) / 100);
        }
        timings[backend] = times.sort((a, b) => a - b)[2];
    }
    const g = new OffscreenCanvas(1, 1).getContext('webgl2'), info = g?.getExtension('WEBGL_debug_renderer_info');
    return { frames, timings, atoms: hero.slab.store.count, gl: info ? g.getParameter(info.UNMASKED_RENDERER_WEBGL) : String(!!g) };
});

await mkdir(out, { recursive: true });
for (const [name, b64] of Object.entries(result.frames)) await writeFile(join(out, name + '.png'), Buffer.from(b64, 'base64'));
console.log(`WebGL: ${result.gl}`);
console.log(`hero, ${result.atoms} atoms, 1440 px: ` + Object.entries(result.timings).map(([b, ms]) => `${b} ${ms.toFixed(3)} ms/frame`).join(', '));

if (ref) {
    const refs = (await readdir(ref)).filter(f => f.endsWith('.old.png'));
    const pairs = [];
    for (const f of refs) {
        const base = f.replace('.old.png', '');
        for (const b of ['canvas2d', 'webgl2', 'old']) {
            const mine = join(out, `${base}.${b}.png`);
            if (existsSync(mine)) pairs.push([`${base}.${b}`, (await readFile(join(ref, f))).toString('base64'), (await readFile(mine)).toString('base64')]);
        }
    }
    const diffs = await page.evaluate(async list => {
        const pixels = async b64 => {
            const bmp = await createImageBitmap(await (await fetch('data:image/png;base64,' + b64)).blob());
            const c = new OffscreenCanvas(bmp.width, bmp.height), g = c.getContext('2d');
            g.drawImage(bmp, 0, 0);
            return g.getImageData(0, 0, bmp.width, bmp.height);
        };
        const res = [];
        for (const [name, a64, b64] of list) {
            const a = await pixels(a64), b = await pixels(b64);
            if (a.width !== b.width || a.height !== b.height) { res.push({ name, size: `${a.width}x${a.height} vs ${b.width}x${b.height}` }); continue; }
            let sum = 0, off = 0;
            for (let k = 0; k < a.data.length; k += 4) {
                let m = 0;
                for (let c = 0; c < 3; c++) { const d = Math.abs(a.data[k + c] - b.data[k + c]); sum += d; m = Math.max(m, d); }
                if (m > 64) off++;
            }
            const n = a.data.length / 4;
            res.push({ name, mean: sum / (3 * n), off: off / n });
        }
        return res;
    }, pairs);
    for (const d of diffs) console.log(d.size ? `${d.name}: size differs, ${d.size}` : `${d.name}: mean |diff| ${d.mean.toFixed(2)}, ${(100 * d.off).toFixed(2)}% of pixels off by > 64`);
}

await browser.close();
server.close();
