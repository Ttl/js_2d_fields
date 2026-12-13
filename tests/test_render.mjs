// The render module: file formats (SVG, PNG, Plotly JSON, HTML) and the plot calls on
// both backends. Checks structure and a few pixel values, not the look of the plots.
import assert from 'assert';
import zlib from 'zlib';
import fs from 'fs';
import os from 'os';
import path from 'path';
import { createLine, linkPreset } from 'js-2d-fields';
import { Figure, plotGeometry, plotMesh, plotField, plotCurrent, plotMode, plotEye, plotStatEye, contourSegments, encodePng, colorAt, geometryBounds, signalView } from 'js-2d-fields/render';

let failed = 0;
async function test(name, fn) {
    try { await fn(); console.log(`ok   ${name}`); }
    catch (e) { failed++; console.log(`FAIL ${name}\n     ${String(e && e.stack || e).split('\n').slice(0, 4).join('\n     ')}`); }
}

// Decodes a PNG of 8-bit RGB or RGBA, any row filter. Checks every chunk CRC.
function decodePng(bytes) {
    const b = Buffer.from(bytes);
    assert.deepStrictEqual([...b.subarray(0, 8)], [137, 80, 78, 71, 13, 10, 26, 10]);
    let o = 8, head = null;
    const idat = [];
    while (o < b.length) {
        const len = b.readUInt32BE(o), type = b.toString('latin1', o + 4, o + 8);
        assert.strictEqual(zlib.crc32(b.subarray(o + 4, o + 8 + len)), b.readUInt32BE(o + 8 + len), `CRC of ${type}`);
        if (type === 'IHDR') head = b.subarray(o + 8, o + 8 + len);
        if (type === 'IDAT') idat.push(b.subarray(o + 8, o + 8 + len));
        o += len + 12;
    }
    const w = head.readUInt32BE(0), h = head.readUInt32BE(4), ch = head[9] === 6 ? 4 : 3;
    assert.strictEqual(head[8], 8);
    const raw = zlib.inflateSync(Buffer.concat(idat));
    assert.strictEqual(raw.length, (ch * w + 1) * h);
    const n = ch * w, px = new Uint8Array(n * h);
    for (let j = 0; j < h; j++) {
        const filter = raw[(n + 1) * j], row = raw.subarray((n + 1) * j + 1, (n + 1) * (j + 1));
        assert(filter <= 4, `row filter ${filter}`);
        for (let i = 0; i < n; i++) {
            const a = i >= ch ? px[n * j + i - ch] : 0, b = j ? px[n * (j - 1) + i] : 0, c = j && i >= ch ? px[n * (j - 1) + i - ch] : 0;
            let pred = 0;
            if (filter === 1) pred = a;
            else if (filter === 2) pred = b;
            else if (filter === 3) pred = (a + b) >> 1;
            else if (filter === 4) {
                const p = a + b - c, pa = Math.abs(p - a), pb = Math.abs(p - b), pc = Math.abs(p - c);
                pred = pa <= pb && pa <= pc ? a : pb <= pc ? b : c;
            }
            px[n * j + i] = (row[i] + pred) & 255;
        }
    }
    return { w, h, ch, px };
}

// Every tag closed in order, one root, attributes quoted.
function checkSvg(text) {
    assert(/^<svg [^>]*xmlns="http:\/\/www\.w3\.org\/2000\/svg"/.test(text), 'svg root');
    const stack = [];
    let n = 0;
    for (const m of text.matchAll(/<(\/?)([a-zA-Z][\w:-]*)((?:\s+[\w:-]+="[^"<]*")*)\s*(\/?)>/g)) {
        n++;
        if (m[1]) assert.strictEqual(stack.pop(), m[2], `closing ${m[2]}`);
        else if (!m[4]) stack.push(m[2]);
    }
    assert.strictEqual(stack.length, 0, 'unclosed ' + stack.join(','));
    // No tag the pattern above did not accept.
    assert.strictEqual((text.match(/</g) || []).length, n, 'malformed tag');
    // Outside the embedded images, whose base64 text can spell anything.
    assert(!/NaN|undefined|Infinity/.test(text.replace(/base64,[^"]*/g, '')), 'bad number in svg');
    return n;
}

const ms = { type: 'microstrip', w: 0.35e-3, h: 0.21e-3, t: 35e-6, er: 4.4, tand: 0.02 };
const pair = { type: 'diff_microstrip', w: 0.15e-3, h: 0.1e-3, t: 35e-6, er: 4.1, trace_spacing: 0.15e-3 };
const quiet = { log: 'silent' };

await test('png encoder: compressed and stored', () => {
    const w = 300, h = 250, px = new Uint8Array(3 * w * h);
    for (let i = 0; i < px.length; i++) px[i] = (i * 7919) & 255;
    for (const stored of [false, true]) {
        const d = decodePng(encodePng(px, w, h, 3, { stored }));
        assert(d.w === w && d.h === h && d.ch === 3);
        assert.deepStrictEqual(d.px, px);
    }
    // More than one stored block (65535 bytes each).
    assert(encodePng(px, w, h, 3, { stored: true }).length > px.length);
    const a = new Uint8Array(4 * 5 * 3).fill(128);
    assert.strictEqual(decodePng(encodePng(a, 5, 3, 4)).ch, 4);
});

await test('color maps', () => {
    for (const map of ['inferno', 'viridis', 'turbo']) {
        for (const u of [-1, 0, 0.3, 1, 2, NaN]) {
            const c = colorAt(map, u);
            assert(c.length === 3 && c.every(v => v >= 0 && v <= 255 && Number.isFinite(v)), `${map} at ${u}`);
        }
    }
    const lum = (c) => 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2];
    assert(lum(colorAt('inferno', 1)) > lum(colorAt('inferno', 0.5)) && lum(colorAt('inferno', 0.5)) > lum(colorAt('inferno', 0)));
});

await test('geometry plots of every line type', () => {
    const types = ['microstrip', 'diff_microstrip', 'stripline', 'diff_stripline', 'gcpw', 'diff_gcpw', 'broadside_stripline', 'coax', 'rect_waveguide'];
    for (const type of types) {
        const g = createLine({ type, ...(type.startsWith('diff') ? { trace_spacing: 0.2e-3 } : {}) }, quiet).geometry();
        const b = geometryBounds(g), v = signalView(g);
        assert(b.x1 > b.x0 && b.y1 > b.y0 && v.x1 > v.x0 && v.y1 > v.y0, type);
        for (const view of ['signal', 'all']) {
            const fig = plotGeometry(g, { view, theme: view === 'all' ? 'dark' : 'light' });
            assert(checkSvg(fig.svg()) > 10, type);
            const d = decodePng(fig.png());
            assert(d.w === 900 && d.h > 100, type);
        }
    }
});

await test('figure output is deterministic and scales', () => {
    const g = createLine(ms, quiet).geometry();
    const a = plotGeometry(g).png(), b = plotGeometry(g).png();
    assert.deepStrictEqual(a, b);
    assert.strictEqual(plotGeometry(g).svg(), plotGeometry(g).svg());
    const d1 = decodePng(plotGeometry(g, { width: 400 }).png()), d2 = decodePng(plotGeometry(g, { width: 400 }).png({ scale: 2 }));
    assert(d1.w === 400 && d2.w === 800 && d2.h === 2 * d1.h);
    // Text is drawn with the bundled font: the title changes pixels of the title band
    // only, by an amount that a missing font would not give.
    const t0 = decodePng(plotGeometry(g, { width: 400, title: ' ' }).png()), t1 = decodePng(plotGeometry(g, { width: 400, title: 'Zdiff 100 ohm' }).png());
    let ink = 0, below = 0;
    for (let i = 0; i < t0.px.length; i += t0.ch) {
        if (t0.px[i] === t1.px[i]) continue;
        if (Math.floor(i / t0.ch / t0.w) < 34) ink++; else below++;
    }
    assert(ink > 300 && ink < 3000 && below === 0, `title pixels ${ink}, other ${below}`);
    const win = { x0: -1e-3, x1: 1e-3, y0: 0, y1: 0.5e-3 };
    assert.deepStrictEqual(plotGeometry(g, { view: win }).view, win);
});

let fw = null, qs = null;
await test('field plots, quasi-static', async () => {
    qs = await createLine(pair, quiet).fields(5e9, { currents: true });
    for (const mode of [0, 1]) {
        for (const o of [{}, { quantity: 'V' }, { scale: 'linear' }, { range: 60, colormap: 'viridis' }]) {
            const fig = plotField(qs, { mode, ...o });
            assert(fig.scaleMax > 0 && Number.isFinite(fig.scaleMax));
            checkSvg(fig.svg());
        }
    }
    const d = decodePng(plotField(qs).png());
    // The field image is not a flat colour.
    const seen = new Set();
    for (let i = 0; i < d.px.length; i += d.ch * 97) seen.add(d.px[i] << 16 | d.px[i + 1] << 8 | d.px[i + 2]);
    assert(seen.size > 50, `only ${seen.size} colours`);
    assert.throws(() => plotField(qs, { mode: 5 }));
});

await test('field, mesh and current plots, full-wave', async () => {
    const line = createLine({ ...ms, backend: 'fullwave' }, quiet);
    fw = await line.fields(5e9, { currents: true });
    checkSvg(plotMesh(fw.geometry, fw.mesh).svg());
    checkSvg(plotField(fw, { mesh: true }).svg());
    const j = plotCurrent(fw, { mesh: true });
    assert(j.scaleMax > 0);
    decodePng(j.png());
    // Peak current density of 1 A in a 0.35 mm x 35 um trace at 5 GHz: above the
    // uniform value, below 100 times it.
    const uniform = 1 / (0.35e-3 * 35e-6);
    assert(j.scaleMax > uniform && j.scaleMax < 100 * uniform, `J max ${j.scaleMax}`);
});

await test('surface current plots', async () => {
    for (const f of [qs, fw]) {
        const k = f.modes[0].K;
        assert(k && k.K.length > 10 && k.x0.length === k.K.length);
        const fig = plotCurrent(f, { quantity: 'K', range: 30 });
        // 1 A over the trace perimeter is the scale of |K|.
        assert(fig.scaleMax > 100 && fig.scaleMax < 1e6, `K max ${fig.scaleMax}`);
        const svg = fig.svg();
        checkSvg(svg);
        assert(/\|K\|/.test(svg));
    }
    const none = { ...fw, modes: [{ ...fw.modes[0], K: null }] };
    assert.throws(() => plotCurrent(none, { quantity: 'K' }), /currents: true/);
});

await test('mode plots', async () => {
    const m = await createLine({ ...ms, backend: 'fullwave' }, quiet).modes(40e9, { count: 3 });
    assert(m.modes.length >= 1 && m.geometry && m.freq === 40e9);
    const fig = plotMode(m, m.modes[0].idx);
    assert(/mode 0, eps_eff \d\.\d+ at 40 GHz/.test(fig.title), fig.title);
    // The default view is the solved domain.
    assert(Math.abs(fig.view.x0 - m.domain.x_min) < 1e-9 && Math.abs(fig.view.x1 - m.domain.x_max) < 1e-9);
    checkSvg(fig.svg());
    decodePng(fig.png());
    assert.throws(() => plotMode(m, 999), /No mode/);
});

await test('plotly figure, html page and save', () => {
    const fig = plotField(fw, { mesh: true });
    const p = fig.plotly();
    assert(Array.isArray(p.data) && p.data.length >= 1 && p.layout && p.layout.xaxis && p.layout.yaxis);
    // Plain JSON: survives a round trip unchanged.
    assert.deepStrictEqual(JSON.parse(JSON.stringify(p)), p);
    assert.strictEqual(p.layout.yaxis.scaleanchor, 'x');
    assert(p.layout.images.length === 1 && /^data:image\/png;base64,/.test(p.layout.images[0].source));
    decodePng(Buffer.from(p.layout.images[0].source.split(',')[1], 'base64'));
    const html = fig.html();
    assert(/^<!DOCTYPE html>/i.test(html) && /cdn\.plot\.ly\/plotly-[\d.]+\.min\.js/.test(html) && /Plotly\.newPlot/.test(html));
    assert(/src="\.\/plotly\.js"/.test(fig.html({ plotlySrc: './plotly.js' })));
    // The figure is embedded as JSON that cannot close the script element.
    assert(!/<\/script>[\s\S]*<\/script>[\s\S]*<\/script>/.test(html));

    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'js2dfields-render-'));
    try {
        for (const ext of ['svg', 'png', 'html', 'json']) {
            const file = fig.save(path.join(dir, 'sub', `plot.${ext}`));
            assert(fs.statSync(file).size > 500, ext);
        }
        JSON.parse(fs.readFileSync(path.join(dir, 'sub', 'plot.json'), 'utf8'));
        assert.throws(() => fig.save(path.join(dir, 'plot.gif')));
    } finally { fs.rmSync(dir, { recursive: true, force: true }); }
});

await test('contour segments', () => {
    // A circle of radius 1 on a grid: every piece ends on the circle, total length 2 pi.
    const n = 81, x = Array.from({ length: n }, (_, i) => -2 + 4 * i / (n - 1));
    const z = x.map(yy => x.map(xx => Math.hypot(xx, yy)));
    const seg = contourSegments(x, x, z, 1);
    let len = 0;
    for (let k = 0; k < seg.length; k += 4) {
        assert(Math.abs(Math.hypot(seg[k], seg[k + 1]) - 1) < 2e-3 && Math.abs(Math.hypot(seg[k + 2], seg[k + 3]) - 1) < 2e-3);
        len += Math.hypot(seg[k + 2] - seg[k], seg[k + 3] - seg[k + 1]);
    }
    assert(Math.abs(len - 2 * Math.PI) < 0.01, `length ${len}`);
    // Cells with a missing corner are skipped, a level outside the data gives nothing.
    z[40][40] = null;
    assert(contourSegments(x, x, z, 0.02).length === 0 && contourSegments(x, x, z, 9).length === 0);
});

await test('eye plots', async () => {
    const preset = linkPreset('pcie3');
    const r = await createLine(pair, quiet).link({ length: 0.2, ...preset.network }).pattern({ ...preset.pattern, nbits: 511 });
    assert(r.eyeHist && r.statEye && r.statEye.plot);
    for (const fig of [plotEye(r), plotStatEye(r), plotStatEye(r.statEye, { contours: false, theme: 'light' })]) {
        const svg = fig.svg();
        checkSvg(svg);
        assert(/Time \(UI = [\d.]+ ps\)/.test(svg) && /Voltage \(m?V\)/.test(svg));
        const d = decodePng(fig.png());
        // Named axes: the plot keeps its aspect, not the equal scale of a cross-section.
        assert(d.w === 900 && d.h > 400 && d.h < 700, `height ${d.h}`);
        const p = fig.plotly();
        assert(p.layout.yaxis.scaleanchor === undefined && p.layout.xaxis.range[1] === 2 && p.layout.images.length === 1);
    }
    // The target BER contour and the markers are there.
    const s = plotStatEye(r).svg();
    assert(/stroke="rgb\(255,255,255\)" stroke-width="2"/.test(s) && />EH</.test(s));
    assert.throws(() => plotEye({}), /pattern/);
    assert.throws(() => plotStatEye({ eyeHist: r.eyeHist }), /statEye/);
});

await test('custom figure', () => {
    const fig = new Figure({ x0: 0, x1: 1e-3, y0: 0, y1: 0.5e-3 }, { title: 'a <b> & c', width: 500 });
    fig.polygon([[0, 0, 1e-3, 0, 1e-3, 1e-4, 0, 1e-4]], { fill: [200, 100, 0, 0.5], stroke: [0, 0, 0] });
    fig.line([0, 0, 1e-3, 5e-4], { stroke: [255, 0, 0], width: 2 });
    const svg = fig.svg();
    checkSvg(svg);
    assert(/a &lt;b&gt; &amp; c/.test(svg), 'title escaped');
    assert.strictEqual(decodePng(fig.png()).w, 500);
});

console.log(failed ? `\n${failed} test(s) failed` : '\nAll tests passed');
process.exit(failed ? 1 : 0);
