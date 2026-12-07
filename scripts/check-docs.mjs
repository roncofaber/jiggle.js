// Runs every headless js example in the given Markdown files and checks every relative link, anchor and em dash.
// node scripts/check-docs.mjs [files...]   (default: README.md CONTRIBUTING.md docs/*.md)
import { readFileSync, existsSync, readdirSync, writeFileSync, mkdtempSync } from 'node:fs';
import { dirname, join, resolve, relative } from 'node:path';
import { tmpdir } from 'node:os';
import { spawnSync } from 'node:child_process';
import { pathToFileURL, fileURLToPath } from 'node:url';

const ROOT = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const INDEX = pathToFileURL(join(ROOT, 'src/index.js')).href;
const BROWSER = /\bdocument\b|\bwindow\b|\bcanvas\b|\bmount\(|requestAnimationFrame|new Worker|import\.meta/;
const tmp = mkdtempSync(join(process.env.TMPDIR ?? tmpdir(), 'check-docs-'));

let files = process.argv.slice(2);
if (!files.length) {
    files = ['README.md', 'CONTRIBUTING.md'].filter(f => existsSync(join(ROOT, f)));
    if (existsSync(join(ROOT, 'docs'))) files.push(...readdirSync(join(ROOT, 'docs')).filter(f => f.endsWith('.md')).map(f => `docs/${f}`));
}

const failures = [];
let examples = 0, links = 0;
const fail = (file, line, reason) => failures.push(`${file}:${line}: ${reason}`);

function slugs(text) {
    const seen = new Map(), out = new Set();
    let fence = false;
    for (const line of text.split('\n')) {
        if (/^\s*```/.test(line)) fence = !fence;
        const m = !fence && line.match(/^#{1,6}\s+(.*)$/);
        if (!m) continue;
        let s = m[1].trim().toLowerCase().replace(/<[^>]+>/g, '').replace(/[^\p{L}\p{N}\s_-]/gu, '').replace(/\s/g, '-');
        const n = seen.get(s) ?? 0;
        seen.set(s, n + 1);
        out.add(n ? `${s}-${n}` : s);
    }
    return out;
}

const slugCache = new Map();
const slugsOf = path => {
    if (!slugCache.has(path)) slugCache.set(path, slugs(readFileSync(path, 'utf8')));
    return slugCache.get(path);
};

for (const file of files) {
    const path = join(ROOT, file);
    if (!existsSync(path)) { fail(file, 0, 'file missing'); continue; }
    const text = readFileSync(path, 'utf8'), lines = text.split('\n');

    // em dashes and links outside code fences
    let fence = false;
    lines.forEach((line, k) => {
        if (/^\s*```/.test(line)) { fence = !fence; }
        if (line.includes('—')) fail(file, k + 1, 'em dash');
        if (fence) return;
        for (const m of line.replace(/`[^`]*`/g, '').matchAll(/\]\(([^)\s]+)\)/g)) {
            const target = m[1];
            if (/^(https?:|mailto:)/.test(target)) continue;
            links++;
            const [p, anchor] = target.split('#');
            const dest = p ? resolve(dirname(path), p) : path;
            if (!existsSync(dest)) { fail(file, k + 1, `broken link ${target}`); continue; }
            if (anchor && dest.endsWith('.md') && !slugsOf(dest).has(anchor)) fail(file, k + 1, `missing anchor ${target}`);
        }
    });

    // js examples: run headless ones; a block starting "// continues" runs after the previous one
    const blocks = [];
    for (let k = 0; k < lines.length; k++) {
        if (!/^\s*```js\s*$/.test(lines[k])) continue;
        const start = k + 1;
        let end = start;
        while (end < lines.length && !/^\s*```\s*$/.test(lines[end])) end++;
        blocks.push({ line: start, code: lines.slice(start, end).join('\n') });
        k = end;
    }
    let prev = '';
    for (const b of blocks) {
        const continues = b.code.startsWith('// continues');
        if (b.code.startsWith('// browser') || BROWSER.test(b.code)) { prev = ''; continue; }
        if (/^\s*(\.\.\.|…)/m.test(b.code)) { prev = ''; continue; }
        const code = ((continues ? prev + '\n' : '') + b.code)
            .replace(/from\s+'(jiggle\.js(\/worker)?|\.\/jiggle\.esm\.js)'/g, `from '${INDEX}'`);
        prev = code;
        if (!/\bfrom\s+'/.test(code)) { prev = ''; continue; } // fragments without imports are not runnable on their own
        examples++;
        const f = join(tmp, `ex-${examples}.mjs`);
        writeFileSync(f, code);
        const r = spawnSync(process.execPath, [f], { encoding: 'utf8', timeout: 60000 });
        if (r.status !== 0) fail(file, b.line, `example failed: ${(r.stderr || r.error?.message || '').trim().split('\n').find(l => /^\w*Error\b/.test(l)) ?? r.stderr.trim().split('\n')[0]}`);
    }
}

if (failures.length) {
    for (const f of failures) console.log(f);
    console.log(`FAIL: ${failures.length} problems (${examples} examples run, ${links} links checked)`);
    process.exit(1);
}
console.log(`ok: ${examples} examples run, ${links} links checked (${files.map(f => relative(ROOT, join(ROOT, f))).join(', ')})`);
