// Plots without a browser: the cross-section of a line, fields on triangles or grids,
// current densities and meshes, as SVG or PNG.
//
// A Figure is a list of layers over a window of the cross-section (m, equal scale on
// both axes): raster images (fields), filled polygons (conductors, dielectrics), lines
// (mesh edges, outlines), with axes, a title and a color bar. The SVG output keeps the
// shapes and text as vectors and embeds field images; the PNG output is that SVG
// rendered by resvg (Node). The same figure also exports as a Plotly
// figure ({ data, layout }) and as a standalone HTML page that shows it with Plotly,
// for an interactive plot (zoom, pan) in a browser.
//
//   plotGeometry(geometry).save('line.svg')
//   plotField(fields).save('e.html')
//   plotField(fields, { quantity: 'E' }).save('e.png')
//   plotCurrent(fields).save('j.png')
//   plotMesh(geometry, mesh).save('mesh.svg')
//   plotMode(modes, modes.modes[0].idx).save('mode.png')
//   plotEye(patternResult).save('eye.png'), plotStatEye(patternResult).save('stat_eye.png')

import { CONDUCTOR_COLOR, dielectricRGB, hexToRGB } from './body_colors.js';
import { isPolyShape, visibleLoops } from './shapes.js';

// Node only: zlib (elsewhere embedded images are written with stored blocks), file
// output, and the SVG renderer with the fonts of the PNG output.
let zlib = null, fs = null, Resvg = null, FONT_FILES = [];
try {
    zlib = await import('node:zlib');
    fs = await import('node:fs');
    const { fileURLToPath } = await import('node:url');
    FONT_FILES = ['DejaVuSans.ttf', 'DejaVuSans-Bold.ttf'].map(f => fileURLToPath(new URL(`./fonts/${f}`, import.meta.url)));
    ({ Resvg } = await import('@resvg/resvg-js'));
} catch { /* browser */ }

// ---------------------------------------------------------------- color maps

const stops = (hex) => hex.map(c => hexToRGB(c));
const MAPS = {
    viridis: stops(['#440154', '#482878', '#3e4989', '#31688e', '#26828e', '#1f9e89', '#35b779', '#6ece58', '#b5de2b', '#fde725']),
    inferno: stops(['#000004', '#280b54', '#65156e', '#9f2a63', '#d44842', '#f57d15', '#fac127', '#fcffa4']),
    turbo: stops(['#30123b', '#4662d7', '#36aaf9', '#1ae4b6', '#72fe5e', '#c7ef34', '#faba39', '#f66b19', '#cb2a04', '#7a0403']),
    eye: stops(['#1d2f6f', '#2c7fb8', '#f2c14e', '#ffffff']),
};

// Color [r, g, b] of u (clamped to 0..1) on a named map (or an array of '#rrggbb' stops).
export function colorAt(map, u) {
    const s = Array.isArray(map) ? (map._rgb ??= stops(map)) : MAPS[map] || MAPS.viridis;
    // A value that is not a number takes the bottom of the map.
    const t = (u > 0 ? Math.min(1, u) : 0) * (s.length - 1);
    const i = Math.min(s.length - 2, Math.floor(t)), f = t - i;
    return [0, 1, 2].map(k => Math.round(s[i][k] + f * (s[i + 1][k] - s[i][k])));
}

const THEMES = {
    light: { bg: [255, 255, 255], plot: [246, 247, 249], fg: [30, 30, 30], grid: [120, 120, 120], air: [255, 255, 255], edge: [0, 0, 0, 0.55] },
    dark: { bg: [26, 26, 26], plot: [16, 16, 24], fg: [225, 225, 225], grid: [150, 150, 150], air: [208, 208, 208], edge: [0, 0, 0, 0.6] },
};

// ---------------------------------------------------------------- raster layer

// RGBA pixels over a window, for field data. Unpainted pixels stay transparent.
class Raster {
    constructor(view, w, h) {
        this.w = w; this.h = h; this.view = view;
        this.px = new Uint8Array(4 * w * h);
    }
    col(x) { return (x - this.view.x0) / (this.view.x1 - this.view.x0) * this.w - 0.5; }
    row(y) { return (this.view.y1 - y) / (this.view.y1 - this.view.y0) * this.h - 0.5; }
    xAt(i) { return this.view.x0 + (i + 0.5) / this.w * (this.view.x1 - this.view.x0); }
    yAt(j) { return this.view.y1 - (j + 0.5) / this.h * (this.view.y1 - this.view.y0); }
    set(i, j, c) {
        const k = 4 * (j * this.w + i);
        this.px[k] = c[0]; this.px[k + 1] = c[1]; this.px[k + 2] = c[2]; this.px[k + 3] = 255;
    }

    // Triangles [x0, y0, x1, y1, x2, y2, ...] with a value at each vertex [v0, v1, v2, ...],
    // linear inside each triangle. color(v) gives [r, g, b].
    triangles(tris, vals, color) {
        const n = Math.floor(vals.length / 3);
        for (let t = 0; t < n; t++) {
            const ax = this.col(tris[6 * t]), ay = this.row(tris[6 * t + 1]);
            const bx = this.col(tris[6 * t + 2]), by = this.row(tris[6 * t + 3]);
            const cx = this.col(tris[6 * t + 4]), cy = this.row(tris[6 * t + 5]);
            const i0 = Math.max(0, Math.ceil(Math.min(ax, bx, cx))), i1 = Math.min(this.w - 1, Math.floor(Math.max(ax, bx, cx)));
            const j0 = Math.max(0, Math.ceil(Math.min(ay, by, cy))), j1 = Math.min(this.h - 1, Math.floor(Math.max(ay, by, cy)));
            if (i0 > i1 || j0 > j1) continue;
            const det = (bx - ax) * (cy - ay) - (cx - ax) * (by - ay);
            if (det === 0) continue;
            const va = vals[3 * t], vb = vals[3 * t + 1], vc = vals[3 * t + 2];
            for (let j = j0; j <= j1; j++) {
                for (let i = i0; i <= i1; i++) {
                    const u = ((i - ax) * (cy - ay) - (cx - ax) * (j - ay)) / det;
                    const v = ((bx - ax) * (j - ay) - (i - ax) * (by - ay)) / det;
                    if (u < -1e-9 || v < -1e-9 || u + v > 1 + 1e-9) continue;
                    this.set(i, j, color(va * (1 - u - v) + vb * u + vc * v));
                }
            }
        }
    }

    // z[row][column] at the nodes x[column], y[row] of a rectilinear grid (either may be
    // non-uniform), bilinear between the nodes. null and NaN stay unpainted.
    grid(x, y, z, color) {
        const locate = (a, v) => {
            if (!(v >= a[0] && v <= a[a.length - 1])) return -1;
            let lo = 0, hi = a.length - 1;
            while (hi - lo > 1) { const m = (lo + hi) >> 1; if (a[m] <= v) lo = m; else hi = m; }
            return lo;
        };
        const ok = (v) => v !== null && v === v;
        const cols = new Int32Array(this.w), fxs = new Float64Array(this.w);
        for (let i = 0; i < this.w; i++) {
            const xx = this.xAt(i), k = locate(x, xx);
            cols[i] = k;
            if (k >= 0) fxs[i] = (xx - x[k]) / (x[k + 1] - x[k]);
        }
        for (let j = 0; j < this.h; j++) {
            const yy = this.yAt(j), r = locate(y, yy);
            if (r < 0) continue;
            const fy = (yy - y[r]) / (y[r + 1] - y[r]);
            for (let i = 0; i < this.w; i++) {
                const k = cols[i];
                if (k < 0) continue;
                const a = z[r][k], b = z[r][k + 1], d = z[r + 1][k], e = z[r + 1][k + 1];
                if (!ok(a) || !ok(b) || !ok(d) || !ok(e)) continue;
                const fx = fxs[i];
                this.set(i, j, color((a * (1 - fx) + b * fx) * (1 - fy) + (d * (1 - fx) + e * fx) * fy));
            }
        }
    }
}

// ---------------------------------------------------------------- PNG

const CRC = (() => {
    const t = new Uint32Array(256);
    for (let n = 0; n < 256; n++) {
        let v = n;
        for (let k = 0; k < 8; k++) v = v & 1 ? 0xedb88320 ^ (v >>> 1) : v >>> 1;
        t[n] = v >>> 0;
    }
    return t;
})();

function deflate(raw, stored = false) {
    if (zlib && !stored) return new Uint8Array(zlib.deflateSync(raw));
    // Stored blocks of at most 65535 bytes in a zlib stream.
    const nb = Math.ceil(raw.length / 65535) || 1;
    const out = new Uint8Array(2 + raw.length + 5 * nb + 4);
    out[0] = 0x78; out[1] = 0x01;
    let o = 2, a = 1, b = 0;
    for (let k = 0; k < nb; k++) {
        const part = raw.subarray(65535 * k, 65535 * (k + 1)), len = part.length;
        out[o++] = k === nb - 1 ? 1 : 0;
        out[o++] = len & 255; out[o++] = len >> 8; out[o++] = ~len & 255; out[o++] = (~len >> 8) & 255;
        out.set(part, o); o += len;
    }
    for (const v of raw) { a = (a + v) % 65521; b = (b + a) % 65521; }
    out[o++] = b >> 8; out[o++] = b & 255; out[o++] = a >> 8; out[o++] = a & 255;
    return out;
}

// PNG file bytes of w x h pixels with `channels` (3: RGB, 4: RGBA) bytes each.
// stored: write uncompressed blocks, as is done where zlib is missing.
export function encodePng(px, w, h, channels = 3, { stored = false } = {}) {
    const raw = new Uint8Array((channels * w + 1) * h);
    for (let j = 0; j < h; j++) raw.set(px.subarray(channels * w * j, channels * w * (j + 1)), (channels * w + 1) * j + 1);
    const chunk = (type, data) => {
        const out = new Uint8Array(data.length + 12), dv = new DataView(out.buffer);
        dv.setUint32(0, data.length);
        for (let i = 0; i < 4; i++) out[4 + i] = type.charCodeAt(i);
        out.set(data, 8);
        let crc = 0xffffffff;
        for (let i = 4; i < data.length + 8; i++) crc = CRC[(crc ^ out[i]) & 0xff] ^ (crc >>> 8);
        dv.setUint32(data.length + 8, (crc ^ 0xffffffff) >>> 0);
        return out;
    };
    const head = new Uint8Array(13), dv = new DataView(head.buffer);
    dv.setUint32(0, w); dv.setUint32(4, h);
    head.set([8, channels === 4 ? 6 : 2, 0, 0, 0], 8);
    const parts = [Uint8Array.of(137, 80, 78, 71, 13, 10, 26, 10), chunk('IHDR', head), chunk('IDAT', deflate(raw, stored)), chunk('IEND', new Uint8Array(0))];
    const out = new Uint8Array(parts.reduce((s, p) => s + p.length, 0));
    let o = 0;
    for (const p of parts) { out.set(p, o); o += p.length; }
    return out;
}

function base64(bytes) {
    if (typeof Buffer !== 'undefined') return Buffer.from(bytes).toString('base64');
    let s = '';
    for (let i = 0; i < bytes.length; i += 0x8000) s += String.fromCharCode(...bytes.subarray(i, i + 0x8000));
    return btoa(s);
}

// ---------------------------------------------------------------- figure

// Tick values over [a, b], about `count` of them at 1, 2 or 5 times a power of ten.
function ticks(a, b, count = 6) {
    const raw = (b - a) / count, p = Math.pow(10, Math.floor(Math.log10(raw)));
    const step = [1, 2, 5, 10].map(m => m * p).find(s => s >= raw);
    const out = [];
    for (let v = Math.ceil(a / step - 1e-9) * step; v <= b + 1e-9 * step; v += step) out.push(Math.abs(v) < 1e-9 * step ? 0 : v);
    const dec = Math.max(0, -Math.floor(Math.log10(step) + 1e-9));
    return { values: out, label: (v) => v.toFixed(dec) };
}

const rgbStr = (c) => `rgb(${c[0]},${c[1]},${c[2]})`;
// SVG paint attributes of a color with optional alpha: rgba() is not valid in SVG 1.1.
const paint = (name, c) => `${name}="${rgbStr(c)}"` + ((c[3] ?? 1) < 1 ? ` ${name}-opacity="${c[3]}"` : '');
// The Plotly version the app uses.
const PLOTLY_CDN = 'https://cdn.plot.ly/plotly-3.3.0.min.js';
const esc = (s) => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');

export class Figure {
    /**
     * view: { x0, x1, y0, y1 } in metres. width: of the whole figure in pixels; the
     * height follows from the equal axis scale. opts: { title, theme: 'light' | 'dark',
     * units: 'mm' | 'um' | 'auto', axes (false: no frame, ticks or labels), maxHeight }.
     * A plot that is not a cross-section names its axes instead of units: xAxis, yAxis
     * { label, scale (data to tick value, 1) } and aspect (plot height / width); the
     * view is then in the data's own units.
     */
    constructor(view, { width = 900, title = '', theme = 'light', units = 'auto', axes = true, maxHeight = null,
        xAxis = null, yAxis = null, aspect = null } = {}) {
        this.theme = THEMES[theme] || THEMES.light;
        this.title = title;
        this.axes = axes;
        this.width = width;
        this.layers = [];
        this.colorbar = null;
        this.legend = [];
        this.maxHeight = maxHeight ?? Math.round(0.9 * width);
        const span = Math.max(view.x1 - view.x0, view.y1 - view.y0);
        this.unit = units === 'auto' ? (span < 2e-3 ? 'um' : 'mm') : units;
        this.unitScale = this.unit === 'um' ? 1e6 : 1e3;
        const u = this.unit === 'um' ? '\u00b5m' : 'mm';
        this.xAxis = { label: `x (${u})`, scale: this.unitScale, ...xAxis };
        this.yAxis = { label: `y (${u})`, scale: this.unitScale, ...yAxis };
        this.aspect = aspect;
        this.view = { ...view };
    }

    // Plot area and margins for the current layers. A window too tall for maxHeight is
    // widened, so the axis scale stays equal.
    layout() {
        const a = this.axes;
        const L = a ? 70 : 8, R = this.colorbar ? 96 : (a ? 20 : 8), T = this.title ? 36 : (a ? 14 : 8);
        const B = (a ? 52 : 8) + (this.legend.length ? 26 : 0);
        const W = this.width - L - R;
        const v = this.view;
        let H = Math.round(this.aspect ? W * this.aspect : W * (v.y1 - v.y0) / (v.x1 - v.x0));
        const hMax = this.maxHeight - T - B;
        if (!this.aspect && H > hMax) {
            H = hMax;
            const w = (v.y1 - v.y0) * W / H, c = 0.5 * (v.x0 + v.x1);
            this.view = { ...v, x0: c - w / 2, x1: c + w / 2 };
        }
        H = Math.max(H, 40);
        return { L, R, T, B, W, H, width: this.width, height: T + H + B };
    }

    // Field image: draw(raster) paints an RGBA raster covering the plot area.
    image(draw) { this.layers.push({ type: 'image', draw }); return this; }

    // Filled polygon with holes (even-odd): loops [[x, y, ...], ...] in metres.
    // fill, stroke: [r, g, b] or [r, g, b, alpha], null for none.
    polygon(loops, { fill = null, stroke = null, width = 1 } = {}) {
        this.layers.push({ type: 'poly', loops, fill, stroke, width });
        return this;
    }

    // Polyline [x, y, x, y, ...] in metres. segments: the points are separate pieces
    // [x0, y0, x1, y1] instead. dash: dash and gap lengths in px, as 'd g'.
    line(pts, { stroke = [0, 0, 0], width = 1, segments = false, dash = null } = {}) {
        this.layers.push({ type: 'line', pts, stroke, width, segments, dash });
        return this;
    }

    // Text at a point. anchor: 'start' | 'middle' | 'end'; dx, dy: offset in px.
    text(x, y, str, { fill = null, anchor = 'start', size = 11, dx = 0, dy = 0 } = {}) {
        this.layers.push({ type: 'text', x, y, str, fill, anchor, size, dx, dy });
        return this;
    }

    // Edges of triangles: nodes [x, y, ...] with tris [a, b, c, ...] indices, or without
    // tris a flat list [x0, y0, x1, y1, x2, y2, ...] of triangle corners.
    // mirror: also draw the image about x = 0 (the mesh of a half-domain solve).
    mesh(nodes, tris = null, { stroke = [0, 0, 0, 0.35], mirror = false } = {}) {
        this.layers.push({ type: 'mesh', nodes, tris, stroke, mirror });
        return this;
    }

    // Color bar: map name, tick list [{ u (0..1), label }], title.
    setColorbar(map, tickList, title) { this.colorbar = { map, ticks: tickList, title }; return this; }

    // Legend entry under the plot: a color swatch and a label.
    addLegend(color, label) { this.legend.push({ color, label }); return this; }

    _frame(lay) {
        const v = this.view, sx = this.xAxis.scale, sy = this.yAxis.scale;
        const tx = ticks(v.x0 * sx, v.x1 * sx, Math.max(3, Math.round(lay.W / 110)));
        const ty = ticks(v.y0 * sy, v.y1 * sy, Math.max(4, Math.round(lay.H / 45)));
        const X = (x) => lay.L + (x - v.x0) / (v.x1 - v.x0) * lay.W;
        const Y = (y) => lay.T + (v.y1 - y) / (v.y1 - v.y0) * lay.H;
        return { tx, ty, X, Y, sx, sy };
    }

    // Rasters of the image layers at `ss` pixels per plot pixel.
    _rasters(lay, ss) {
        return this.layers.filter(l => l.type === 'image').map(l => {
            const r = new Raster(this.view, Math.round(lay.W * ss), Math.round(lay.H * ss));
            l.draw(r);
            return r;
        });
    }

    _meshSegments(l, emit) {
        const { nodes, tris } = l;
        const each = !l.mirror ? emit : (ax, ay, bx, by) => { emit(ax, ay, bx, by); emit(-ax, ay, -bx, by); };
        if (tris) {
            for (let t = 0; t < tris.length; t += 3) {
                for (let e = 0; e < 3; e++) {
                    const a = tris[t + e], b = tris[t + (e + 1) % 3];
                    each(nodes[2 * a], nodes[2 * a + 1], nodes[2 * b], nodes[2 * b + 1]);
                }
            }
        } else {
            for (let t = 0; t + 5 < nodes.length; t += 6) {
                for (let e = 0; e < 3; e++) {
                    const a = t + 2 * e, b = t + 2 * ((e + 1) % 3);
                    each(nodes[a], nodes[a + 1], nodes[b], nodes[b + 1]);
                }
            }
        }
    }

    /** The figure as an SVG document. Field images are embedded at `imageScale` times the plot resolution. */
    svg({ imageScale = 2 } = {}) {
        const lay = this.layout(), th = this.theme, { tx, ty, X, Y, sx, sy } = this._frame(lay);
        const f = (v) => +v.toFixed(2);
        const out = [];
        out.push(`<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="${lay.width}" height="${lay.height}" viewBox="0 0 ${lay.width} ${lay.height}" font-family="DejaVu Sans, Helvetica, Arial, sans-serif" font-size="12">`);
        out.push(`<rect width="100%" height="100%" fill="${rgbStr(th.bg)}"/>`);
        out.push(`<defs><clipPath id="plot"><rect x="${lay.L}" y="${lay.T}" width="${lay.W}" height="${lay.H}"/></clipPath></defs>`);
        out.push(`<rect x="${lay.L}" y="${lay.T}" width="${lay.W}" height="${lay.H}" fill="${rgbStr(th.plot)}"/>`);
        out.push('<g clip-path="url(#plot)">');
        const rasters = this._rasters(lay, imageScale);
        let ri = 0;
        const path = (loops) => loops.map(p => {
            let d = '';
            for (let k = 0; k < p.length; k += 2) d += (k ? 'L' : 'M') + f(X(p[k])) + ' ' + f(Y(p[k + 1]));
            return d + 'Z';
        }).join('');
        for (const l of this.layers) {
            if (l.type === 'image') {
                const r = rasters[ri++];
                out.push(`<image x="${lay.L}" y="${lay.T}" width="${lay.W}" height="${lay.H}" preserveAspectRatio="none" xlink:href="data:image/png;base64,${base64(encodePng(r.px, r.w, r.h, 4))}"/>`);
            } else if (l.type === 'poly') {
                out.push(`<path d="${path(l.loops)}" fill-rule="evenodd" ${l.fill ? paint('fill', l.fill) : 'fill="none"'}`
                    + (l.stroke ? ` ${paint('stroke', l.stroke)} stroke-width="${l.width}" stroke-linejoin="round"` : '') + '/>');
            } else if (l.type === 'line') {
                let d = '';
                for (let k = 0; k < l.pts.length; k += 2) d += (k && !(l.segments && k % 4 === 0) ? 'L' : 'M') + f(X(l.pts[k])) + ' ' + f(Y(l.pts[k + 1]));
                out.push(`<path d="${d}" fill="none" ${paint('stroke', l.stroke)} stroke-width="${l.width}" stroke-linecap="round"`
                    + (l.dash ? ` stroke-dasharray="${l.dash}"` : '') + '/>');
            } else if (l.type === 'text') {
                out.push(`<text x="${f(X(l.x) + l.dx)}" y="${f(Y(l.y) + l.dy)}" font-size="${l.size}" text-anchor="${l.anchor}" ${paint('fill', l.fill || th.fg)}>${esc(l.str)}</text>`);
            } else if (l.type === 'mesh') {
                // Each edge once, and only those inside the window.
                const seen = new Set(), v = this.view;
                let d = '';
                this._meshSegments(l, (ax, ay, bx, by) => {
                    if (Math.max(ax, bx) < v.x0 || Math.min(ax, bx) > v.x1 || Math.max(ay, by) < v.y0 || Math.min(ay, by) > v.y1) return;
                    const a = f(X(ax)) + ' ' + f(Y(ay)), b = f(X(bx)) + ' ' + f(Y(by));
                    const key = a < b ? a + '|' + b : b + '|' + a;
                    if (seen.has(key)) return;
                    seen.add(key);
                    d += 'M' + a + 'L' + b;
                });
                out.push(`<path d="${d}" fill="none" ${paint('stroke', l.stroke)} stroke-width="0.5"/>`);
            }
        }
        out.push('</g>');
        const fg = rgbStr(th.fg);
        if (this.axes) {
            out.push(`<rect x="${lay.L}" y="${lay.T}" width="${lay.W}" height="${lay.H}" fill="none" stroke="${fg}" stroke-width="1"/>`);
            for (const t of tx.values) {
                const x = f(X(t / sx));
                out.push(`<line x1="${x}" y1="${lay.T + lay.H}" x2="${x}" y2="${lay.T + lay.H + 5}" stroke="${fg}"/>`);
                out.push(`<text x="${x}" y="${lay.T + lay.H + 19}" text-anchor="middle" fill="${fg}">${tx.label(t)}</text>`);
            }
            for (const t of ty.values) {
                const y = f(Y(t / sy));
                out.push(`<line x1="${lay.L - 5}" y1="${y}" x2="${lay.L}" y2="${y}" stroke="${fg}"/>`);
                out.push(`<text x="${lay.L - 9}" y="${y + 4}" text-anchor="end" fill="${fg}">${ty.label(t)}</text>`);
            }
            out.push(`<text x="${lay.L + lay.W / 2}" y="${lay.T + lay.H + 38}" text-anchor="middle" fill="${fg}">${esc(this.xAxis.label)}</text>`);
            out.push(`<text transform="translate(16 ${lay.T + lay.H / 2}) rotate(-90)" text-anchor="middle" fill="${fg}">${esc(this.yAxis.label)}</text>`);
        }
        if (this.title) out.push(`<text x="${lay.L}" y="23" font-size="14" font-weight="bold" fill="${fg}">${esc(this.title)}</text>`);
        if (this.colorbar) {
            const cb = this.colorbar, x = lay.L + lay.W + 16, n = 64;
            const id = 'cb';
            out.push(`<defs><linearGradient id="${id}" x1="0" y1="1" x2="0" y2="0">`
                + Array.from({ length: n + 1 }, (_, k) => `<stop offset="${f(100 * k / n)}%" stop-color="${rgbStr(colorAt(cb.map, k / n))}"/>`).join('') + '</linearGradient></defs>');
            out.push(`<rect x="${x}" y="${lay.T}" width="14" height="${lay.H}" fill="url(#${id})" stroke="${fg}" stroke-width="0.5"/>`);
            for (const t of cb.ticks) {
                const y = f(lay.T + lay.H * (1 - t.u));
                out.push(`<line x1="${x + 14}" y1="${y}" x2="${x + 18}" y2="${y}" stroke="${fg}"/>`);
                out.push(`<text x="${x + 21}" y="${y + 4}" fill="${fg}">${esc(t.label)}</text>`);
            }
            out.push(`<text transform="translate(${lay.width - 8} ${lay.T + lay.H / 2}) rotate(-90)" text-anchor="middle" fill="${fg}">${esc(cb.title)}</text>`);
        }
        let lx = lay.L;
        for (const e of this.legend) {
            const y = lay.height - 20;
            out.push(`<rect x="${lx}" y="${y}" width="14" height="12" ${paint('fill', e.color)} stroke="${fg}" stroke-width="0.5"/>`);
            out.push(`<text x="${lx + 19}" y="${y + 10}" fill="${fg}">${esc(e.label)}</text>`);
            lx += 19 + 7.2 * String(e.label).length + 18;
        }
        out.push('</svg>');
        return out.join('\n');
    }

    /**
     * The figure as PNG file bytes (Node): the SVG rendered by resvg with the bundled
     * DejaVu Sans, so the text is the same on every machine. scale: pixel scale of the
     * whole figure.
     */
    png({ scale = 1 } = {}) {
        if (!Resvg) throw new Error('png() needs Node and the @resvg/resvg-js package. Use svg() elsewhere.');
        const k = scale > 0 ? scale : 1;
        const r = new Resvg(this.svg({ imageScale: Math.max(2, Math.ceil(k)) }), {
            fitTo: { mode: 'zoom', value: k },
            font: { fontFiles: FONT_FILES, loadSystemFonts: false, defaultFontFamily: 'DejaVu Sans' },
        });
        return new Uint8Array(r.render().asPng());
    }

    /**
     * The figure as a Plotly figure { data, layout, config }, plain JSON, for
     * Plotly.newPlot(div, fig.data, fig.layout, fig.config). Coordinates are in the
     * figure's axis units (um or mm). Field images are embedded at `imageScale` times
     * the plot resolution; shapes stay vectors, so they are sharp at any zoom.
     */
    plotly({ imageScale = 2 } = {}) {
        const lay = this.layout(), th = this.theme, v = this.view;
        const rgba = (c) => `rgba(${c[0]},${c[1]},${c[2]},${c[3] ?? 1})`;
        const nx = (x) => +(x * this.xAxis.scale).toPrecision(9), ny = (y) => +(y * this.yAxis.scale).toPrecision(9);
        const pathOf = (p, close, segments = false) => {
            let d = '';
            for (let k = 0; k < p.length; k += 2) d += (k && !(segments && k % 4 === 0) ? 'L' : 'M') + nx(p[k]) + ',' + ny(p[k + 1]);
            return d + (close ? 'Z' : '');
        };
        const shapes = [], images = [], annotations = [];
        const rasters = this._rasters(lay, imageScale);
        // Plotly draws, bottom to top: images below, shapes below, traces, images above,
        // shapes above. Layers before the first image go below it, the rest above.
        const firstImage = this.layers.findIndex(l => l.type === 'image');
        let ri = 0;
        this.layers.forEach((l, i) => {
            const layer = firstImage > 0 && i < firstImage ? 'below' : 'above';
            if (l.type === 'image') {
                const r = rasters[ri++];
                images.push({ source: 'data:image/png;base64,' + base64(encodePng(r.px, r.w, r.h, 4)), xref: 'x', yref: 'y',
                    x: nx(v.x0), y: ny(v.y1), sizex: nx(v.x1 - v.x0), sizey: ny(v.y1 - v.y0), sizing: 'stretch', xanchor: 'left', yanchor: 'top',
                    layer: firstImage > 0 ? 'above' : 'below' });
            } else if (l.type === 'poly') {
                shapes.push({ type: 'path', path: l.loops.map(p => pathOf(p, true)).join(' '), fillrule: 'evenodd', layer,
                    fillcolor: l.fill ? rgba(l.fill) : 'rgba(0,0,0,0)',
                    line: l.stroke ? { color: rgba(l.stroke), width: l.width } : { width: 0 } });
            } else if (l.type === 'line') {
                shapes.push({ type: 'path', path: pathOf(l.pts, false, l.segments), layer, fillcolor: 'rgba(0,0,0,0)',
                    line: { color: rgba(l.stroke), width: l.width, ...(l.dash ? { dash: 'dot' } : {}) } });
            } else if (l.type === 'text') {
                annotations.push({ x: nx(l.x), y: ny(l.y), text: esc(l.str), showarrow: false, xshift: l.dx, yshift: -l.dy,
                    xanchor: l.anchor === 'start' ? 'left' : l.anchor === 'end' ? 'right' : 'center', yanchor: 'bottom',
                    font: { size: l.size, color: rgba(l.fill || th.fg) } });
            } else if (l.type === 'mesh') {
                // Every edge once, as one open path.
                const seen = new Set();
                let d = '';
                this._meshSegments(l, (ax, ay, bx, by) => {
                    const a = nx(ax) + ',' + ny(ay), b = nx(bx) + ',' + ny(by);
                    const key = a < b ? a + '|' + b : b + '|' + a;
                    if (seen.has(key)) return;
                    seen.add(key);
                    d += 'M' + a + 'L' + b;
                });
                shapes.push({ type: 'path', path: d, layer, fillcolor: 'rgba(0,0,0,0)', line: { color: rgba(l.stroke), width: 0.5 } });
            }
        });
        const fg = rgbStr(th.fg);
        const axis = (title, range, extra) => ({ title: { text: title }, range, showgrid: false, zeroline: false, ticks: 'outside',
            linecolor: fg, tickcolor: fg, mirror: true, showline: this.axes, visible: this.axes, ...extra });
        const data = [];
        if (this.colorbar) {
            const cb = this.colorbar, m = 32;
            // A trace without points that only carries the color bar.
            data.push({ type: 'scatter', mode: 'markers', x: [null], y: [null], hoverinfo: 'skip', showlegend: false,
                marker: { color: [0, 1], cmin: 0, cmax: 1, showscale: true,
                    colorscale: Array.from({ length: m + 1 }, (_, k) => [k / m, rgbStr(colorAt(cb.map, k / m))]),
                    colorbar: { title: { text: cb.title, side: 'right' }, tickmode: 'array', tickvals: cb.ticks.map(t => t.u),
                        ticktext: cb.ticks.map(t => t.label), len: 1, thickness: 14, outlinecolor: fg, tickcolor: fg } } });
        }
        for (const e of this.legend) {
            data.push({ type: 'scatter', mode: 'markers', x: [null], y: [null], name: e.label, hoverinfo: 'skip', showlegend: true,
                marker: { symbol: 'square', size: 12, color: rgba(e.color), line: { color: fg, width: 0.5 } } });
        }
        // The axes need a trace to exist.
        if (!data.length) data.push({ type: 'scatter', mode: 'markers', x: [null], y: [null], hoverinfo: 'skip', showlegend: false });
        const layout = {
            width: lay.width, height: lay.height + (this.legend.length ? 10 : 0),
            margin: { l: lay.L, r: this.colorbar ? 20 : lay.R, t: lay.T + (this.title ? 6 : 0), b: lay.B },
            title: this.title ? { text: esc(this.title), x: 0, xref: 'paper', xanchor: 'left', font: { size: 15 } } : undefined,
            paper_bgcolor: rgbStr(th.bg), plot_bgcolor: rgbStr(th.plot), font: { color: fg },
            xaxis: axis(this.xAxis.label, [nx(v.x0), nx(v.x1)], { constrain: 'domain' }),
            yaxis: axis(this.yAxis.label, [ny(v.y0), ny(v.y1)], this.aspect ? {} : { scaleanchor: 'x', scaleratio: 1, constrain: 'domain' }),
            shapes, images, annotations,
            showlegend: this.legend.length > 0,
            legend: { orientation: 'h', x: 0, y: -0.02, yref: 'container', yanchor: 'bottom' },
        };
        return { data, layout, config: { responsive: false, displaylogo: false } };
    }

    /**
     * A standalone HTML page that shows the figure with Plotly.
     * opts: { plotlySrc (URL of plotly.js, default the Plotly CDN; a relative or file
     *         URL of a local copy works offline), imageScale }.
     */
    html({ plotlySrc = PLOTLY_CDN, imageScale = 2 } = {}) {
        const fig = this.plotly({ imageScale });
        // '<' escaped so no text of the figure can end the script element.
        const json = JSON.stringify(fig).replace(/</g, '\\u003c');
        const title = esc(this.title || 'Plot');
        return `<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>${title}</title>
<script src="${esc(plotlySrc).replace(/"/g, '&quot;')}"></script>
<style>html, body { margin: 0; background: ${rgbStr(this.theme.bg)}; }</style>
</head>
<body>
<div id="plot"></div>
<script>
const fig = ${json};
Plotly.newPlot('plot', fig.data, fig.layout, fig.config);
</script>
</body>
</html>
`;
    }

    /**
     * Write the figure to a file (Node), the format by its extension: .svg, .png, .html
     * (interactive, with Plotly) or .json (the Plotly figure). Missing directories of the
     * path are made.
     */
    save(file, opts = {}) {
        if (!fs) throw new Error('save() needs Node. Use svg(), png(), html() or plotly() and store the result yourself.');
        if (!/\.(svg|png|html?|json)$/i.test(file)) throw new Error(`Unknown figure format of "${file}": use .svg, .png, .html or .json.`);
        const dir = file.replace(/[^/\\]*$/, '');
        if (dir) fs.mkdirSync(dir, { recursive: true });
        if (/\.svg$/i.test(file)) fs.writeFileSync(file, this.svg(opts));
        else if (/\.png$/i.test(file)) fs.writeFileSync(file, this.png(opts));
        else if (/\.html?$/i.test(file)) fs.writeFileSync(file, this.html(opts));
        else fs.writeFileSync(file, JSON.stringify(this.plotly(opts)));
        return file;
    }
}

// ---------------------------------------------------------------- geometry

const rectLoop = (b) => [b.x_min, b.y_min, b.x_max, b.y_min, b.x_max, b.y_max, b.x_min, b.y_max];
// Loops of a body: a rectangle, a polygon, or a ring's outer loop and hole.
const bodyLoops = (b) => !isPolyShape(b.shape) ? [rectLoop(b)]
    : b.shape.type === 'ring' ? [Array.from(b.shape.poly), Array.from(b.shape.hole)] : [Array.from(b.shape.poly)];

function bodyBox(b) {
    if (!isPolyShape(b.shape)) return { x0: b.x_min, x1: b.x_max, y0: b.y_min, y1: b.y_max };
    const p = b.shape.poly;
    const box = { x0: Infinity, x1: -Infinity, y0: Infinity, y1: -Infinity };
    for (let k = 0; k < p.length; k += 2) {
        box.x0 = Math.min(box.x0, p[k]); box.x1 = Math.max(box.x1, p[k]);
        box.y0 = Math.min(box.y0, p[k + 1]); box.y1 = Math.max(box.y1, p[k + 1]);
    }
    return box;
}

const union = (a, b) => ({ x0: Math.min(a.x0, b.x0), x1: Math.max(a.x1, b.x1), y0: Math.min(a.y0, b.y0), y1: Math.max(a.y1, b.y1) });
const EMPTY = { x0: Infinity, x1: -Infinity, y0: Infinity, y1: -Infinity };

/** Bounding box { x0, x1, y0, y1 } of everything in a geometry. */
export function geometryBounds(geometry) {
    let box = EMPTY;
    for (const b of [...(geometry.dielectrics || []), ...(geometry.conductors || [])]) box = union(box, bodyBox(b));
    const w = geometry.walls;
    if (w) box = union(box, { x0: w.x_min - w.thickness, x1: w.x_max + w.thickness, y0: w.y_min - w.thickness, y1: w.y_max + w.thickness });
    return box;
}

/**
 * Window around the signal conductors: their bounding box with `margin` times its
 * larger side added on every side, cut to the geometry. The whole geometry when there
 * are no signal conductors (a waveguide).
 */
export function signalView(geometry, margin = 1.2) {
    const all = geometryBounds(geometry);
    let box = EMPTY;
    for (const c of geometry.conductors || []) if (c.is_signal) box = union(box, bodyBox(c));
    const pad = (b, m) => ({ x0: b.x0 - m, x1: b.x1 + m, y0: b.y0 - m, y1: b.y1 + m });
    if (!(box.x1 > box.x0)) return pad(all, 0.04 * Math.max(all.x1 - all.x0, all.y1 - all.y0));
    const v = pad(box, margin * Math.max(box.x1 - box.x0, box.y1 - box.y0));
    return { x0: Math.max(v.x0, all.x0), x1: Math.min(v.x1, all.x1), y0: Math.max(v.y0, all.y0), y1: Math.min(v.y1, all.y1) };
}

const blendOver = (rgb, a, bg) => rgb.map((c, k) => Math.round(a * c + (1 - a) * bg[k]));
const SIGNAL_N = [37, 99, 235];
const GROUND = [120, 113, 108];
const GOLD = [234, 179, 8];

// Fill color of a conductor. polarity: the app's orange for every conductor, or with
// `byRole` grounds grey and the negative trace of a pair blue.
function conductorColor(c, byRole) {
    const own = hexToRGB(c.color);
    if (own) return own;
    if (!byRole) return hexToRGB(CONDUCTOR_COLOR);
    return !c.is_signal ? GROUND : c.polarity < 0 ? SIGNAL_N : hexToRGB(CONDUCTOR_COLOR);
}

// Dielectric layers of a figure. alpha below 1 lets a field image show through.
function addDielectrics(fig, geometry, { alpha = 1, outline = true } = {}) {
    const diels = geometry.dielectrics || [], th = fig.theme;
    const visible = visibleLoops(diels);
    diels.forEach((d, i) => {
        const air = d.epsilon_r <= 1.01 && !(d.sigma > 0);
        const rgb = hexToRGB(d.color) || (air ? th.air : blendOver(dielectricRGB(d.epsilon_r, d.sigma), 0.8, th.air));
        const loops = visible[i] ? visible[i].map(p => Array.from(p)) : bodyLoops(d);
        if (alpha > 0 && !(air && alpha < 1)) fig.polygon(loops, { fill: [...rgb, alpha] });
        if (outline && !air) fig.polygon(bodyLoops(d), { stroke: [110, 110, 110, 0.6], width: 0.6 });
    });
}

// Conductor layers: fills, outlines and the plated faces. fill false: outlines only.
function addConductors(fig, geometry, { fill = true, byRole = false, alpha = 1 } = {}) {
    const th = fig.theme;
    const w = geometry.walls;
    if (w && !w.inner) {
        const t = w.thickness;
        fig.polygon([rectLoop({ x_min: w.x_min - t, x_max: w.x_max + t, y_min: w.y_min - t, y_max: w.y_max + t }), rectLoop(w)],
            { fill: fill ? [...(byRole ? GROUND : hexToRGB(CONDUCTOR_COLOR)), alpha] : null, stroke: th.edge, width: 1 });
    }
    for (const c of geometry.conductors || []) {
        const loops = bodyLoops(c);
        fig.polygon(loops, { fill: fill ? [...conductorColor(c, byRole), alpha] : null, stroke: th.edge, width: 1 });
        const pl = c.plating;
        if (!pl) continue;
        if (isPolyShape(c.shape)) { fig.polygon(loops, { stroke: GOLD, width: 2 }); continue; }
        const { x_min: x0, x_max: x1, y_min: y0, y_max: y1 } = c;
        if (pl.top) fig.line([x0, y1, x1, y1], { stroke: GOLD, width: 2.5 });
        if (pl.bottom) fig.line([x0, y0, x1, y0], { stroke: GOLD, width: 2.5 });
        if (pl.sides) { fig.line([x0, y0, x0, y1], { stroke: GOLD, width: 2.5 }); fig.line([x1, y0, x1, y1], { stroke: GOLD, width: 2.5 }); }
    }
    if (w && w.inner) fig.polygon([Array.from(w.inner)], { stroke: th.edge, width: 1 });
}

/**
 * Cross-section of a line.
 * geometry: { conductors, dielectrics, walls } (line.geometry(), or fields.geometry).
 * opts: { view ({ x0, x1, y0, y1 } in m, 'signal' (default) or 'all'), width, title,
 *         theme, units, legend (default true), byRole (color grounds and the negative
 *         trace differently, default true) }.
 */
export function plotGeometry(geometry, opts = {}) {
    const view = resolveView(geometry, opts.view);
    const fig = new Figure(view, opts);
    addDielectrics(fig, geometry);
    const byRole = opts.byRole ?? true;
    addConductors(fig, geometry, { byRole });
    if (opts.legend ?? true) {
        const conds = geometry.conductors || [];
        const pair = conds.some(c => c.is_signal && c.polarity < 0);
        if (conds.some(c => c.is_signal && !(c.polarity < 0))) fig.addLegend(hexToRGB(CONDUCTOR_COLOR), pair && byRole ? 'signal +' : 'signal');
        if (byRole && pair) fig.addLegend(SIGNAL_N, 'signal -');
        if (geometry.walls) fig.addLegend(byRole ? GROUND : hexToRGB(CONDUCTOR_COLOR), 'wall');
        else if (byRole && conds.some(c => !c.is_signal)) fig.addLegend(GROUND, 'ground');
        if (conds.some(c => c.plating)) fig.addLegend(GOLD, 'plating');
        const seen = new Set();
        for (const d of geometry.dielectrics || []) {
            if (d.epsilon_r <= 1.01 && !(d.sigma > 0)) continue;
            const key = `${d.epsilon_r}|${d.color || ''}`;
            if (seen.has(key) || seen.size >= 4) continue;
            seen.add(key);
            fig.addLegend(hexToRGB(d.color) || blendOver(dielectricRGB(d.epsilon_r, d.sigma), 0.8, fig.theme.air), `er ${+d.epsilon_r.toPrecision(4)}`);
        }
    }
    return fig;
}

function resolveView(geometry, view) {
    if (view && typeof view === 'object') return view;
    if (view === 'all') {
        const all = geometryBounds(geometry), m = 0.03 * Math.max(all.x1 - all.x0, all.y1 - all.y0);
        return { x0: all.x0 - m, x1: all.x1 + m, y0: all.y0 - m, y1: all.y1 + m };
    }
    return signalView(geometry);
}

/**
 * Mesh over the cross-section: plotMesh(geometry, { nodes, tris }).
 * opts as plotGeometry.
 */
export function plotMesh(geometry, mesh, opts = {}) {
    const fig = plotGeometry(geometry, { legend: false, ...opts });
    fig.mesh(mesh.nodes, mesh.tris, { stroke: opts.meshColor ?? [0, 0, 0, 0.45], mirror: isHalfMesh(geometry, mesh) });
    return fig;
}

// A mesh that covers only x >= 0 of a geometry reaching x < 0: a symmetric half-domain solve.
function isHalfMesh(geometry, mesh) {
    const all = geometryBounds(geometry), tol = 1e-9 * (all.x1 - all.x0);
    if (!(all.x0 < -tol)) return false;
    for (let k = 0; k < mesh.nodes.length; k += 2) if (mesh.nodes[k] < -tol) return false;
    return true;
}

// ---------------------------------------------------------------- field scales

// Area of the part of a triangle's bounding box inside the view, as a weight. Zero outside.
function inView(v, x0, x1, y0, y1) {
    return !(x1 < v.x0 || x0 > v.x1 || y1 < v.y0 || y0 > v.y1);
}

// Value below which the fraction q of the weighted samples lies.
function quantile(samples, q) {
    if (!samples.length) return 0;
    samples.sort((a, b) => a[0] - b[0]);
    let total = 0;
    for (const s of samples) total += s[1];
    let acc = 0;
    for (const s of samples) { acc += s[1]; if (acc >= q * total) return s[0]; }
    return samples[samples.length - 1][0];
}

// Samples [value, area] of vertex-valued triangles inside the view.
function triSamples(tris, vals, view, out = []) {
    for (let t = 0; t < vals.length / 3; t++) {
        const x = [tris[6 * t], tris[6 * t + 2], tris[6 * t + 4]], y = [tris[6 * t + 1], tris[6 * t + 3], tris[6 * t + 5]];
        if (!inView(view, Math.min(...x), Math.max(...x), Math.min(...y), Math.max(...y))) continue;
        const area = 0.5 * Math.abs((x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0]));
        const v = (vals[3 * t] + vals[3 * t + 1] + vals[3 * t + 2]) / 3;
        if (v > 0 && area > 0) out.push([v, area]);
    }
    return out;
}

// Samples [value, area] of grid cells inside the view.
function gridSamples(x, y, z, view, out = []) {
    for (let r = 0; r + 1 < y.length; r++) {
        if (y[r + 1] < view.y0 || y[r] > view.y1) continue;
        for (let k = 0; k + 1 < x.length; k++) {
            if (x[k + 1] < view.x0 || x[k] > view.x1) continue;
            const v = z[r][k];
            if (v !== null && v > 0) out.push([v, (x[k + 1] - x[k]) * (y[r + 1] - y[r])]);
        }
    }
    return out;
}

const SI = [[1e12, 'T'], [1e9, 'G'], [1e6, 'M'], [1e3, 'k'], [1, ''], [1e-3, 'm'], [1e-6, 'u'], [1e-9, 'n']];
function siLabel(v) {
    if (v === 0) return '0';
    const [m, p] = SI.find(([q]) => Math.abs(v) >= q) || SI[SI.length - 1];
    return `${+(v / m).toPrecision(3)}${p}`;
}

/**
 * Color scale of a field plot.
 * opts: { scale: 'db' | 'linear', max (the top of the scale; default the 99.5 % area
 *         quantile of the samples in view, which ignores the singular corners), range
 *         (dB below max, default 40), min (linear) }.
 * Returns { color(v) -> 0..1, ticks, max }.
 */
function fieldScale(samples, { scale = 'db', max = null, range = 40, min = 0 } = {}, quantity, unit) {
    const top = max ?? (quantile(samples, 0.995) || 1);
    if (scale === 'linear') {
        const tk = ticks(min, top, 5);
        return { max: top, u: (v) => (v - min) / (top - min), title: `${quantity} (${unit})`,
            ticks: tk.values.map(v => ({ u: (v - min) / (top - min), label: siLabel(v) })) };
    }
    const step = range > 60 ? 20 : range > 25 ? 10 : 5, tk = [];
    for (let d = 0; d >= -range; d -= step) tk.push({ u: 1 + d / range, label: `${d}` });
    return { max: top, u: (v) => 1 + 20 * Math.log10(Math.max(v, 1e-300) / top) / range, title: `${quantity} (dB)`, ticks: tk };
}

const freqLabel = (f) => f == null ? '' : f >= 1e9 ? `${+(f / 1e9).toPrecision(4)} GHz` : f >= 1e6 ? `${+(f / 1e6).toPrecision(4)} MHz`
    : f >= 1e3 ? `${+(f / 1e3).toPrecision(4)} kHz` : `${+f.toPrecision(4)} Hz`;

// ---------------------------------------------------------------- field plots

/**
 * Electric field magnitude or potential of one mode.
 * fields: the result of line.fields(). opts: { mode (index, default 0), quantity: 'E'
 *   (default) | 'V', scale, max, range, min (see fieldScale), colormap, mesh (true: draw
 *   the triangle edges over the field), view, width, title, theme, units }.
 * A full-wave field is drawn on its triangles, a quasi-static one on its grid.
 */
export function plotField(fields, opts = {}) {
    const geometry = fields.geometry, view = resolveView(geometry, opts.view);
    const m = fields.modes[opts.mode ?? 0];
    const quantity = opts.quantity ?? 'E';
    const fig = new Figure(view, { title: `|E| of the ${m.name ?? ''} mode at ${freqLabel(fields.freq)}`.replace('  ', ' '), ...opts });
    fig.layout();   // settles the view (a tall window is widened) before the scale is sampled
    const v = fig.view;
    const map = opts.colormap ?? (quantity === 'V' ? 'viridis' : 'inferno');
    let sc;
    if (quantity === 'V') {
        const g = m.grid;
        sc = fieldScale([], { scale: 'linear', max: opts.max ?? 1, min: opts.min ?? (fields.modes.length > 1 ? -1 : 0) }, 'V', 'V');
        fig.image(r => r.grid(g.x, g.y, g.V, (val) => colorAt(map, sc.u(val))));
        if (!opts.title) fig.title = `Potential of the ${m.name ?? ''} mode`.replace('  ', ' ');
    } else if (m.E && m.E.tris) {
        sc = fieldScale(triSamples(m.E.tris, m.E.mag, v), opts, '|E|', 'V/m');
        fig.image(r => r.triangles(m.E.tris, m.E.mag, (val) => colorAt(map, sc.u(val))));
    } else {
        const g = m.grid, mag = gridMagnitude(g);
        sc = fieldScale(gridSamples(g.x, g.y, mag, v), opts, '|E|', 'V/m');
        fig.image(r => r.grid(g.x, g.y, mag, (val) => colorAt(map, sc.u(val))));
    }
    if (opts.mesh && fields.mesh) {
        fig.mesh(fields.mesh.nodes, fields.mesh.tris, { stroke: opts.meshColor ?? [255, 255, 255, 0.35], mirror: isHalfMesh(geometry, fields.mesh) });
    }
    addDielectrics(fig, geometry, { alpha: 0 });
    addConductors(fig, geometry, { byRole: false });
    fig.setColorbar(map, sc.ticks, sc.title);
    fig.scaleMax = sc.max;
    return fig;
}

/**
 * |E| of one mode of line.modes(): plotMode(modes, idx), idx as in modes.modes[].idx.
 * The field is drawn on the triangles of the mode solve's mesh. The default view is
 * the solved domain, which an open line shrinks to the field region.
 * opts: { scale, max, range, min, colormap, view, width, title, theme, units }.
 */
export function plotMode(modes, idx, opts = {}) {
    const info = modes.modes.find(m => m.idx === idx);
    if (!info) throw new Error(`No mode with idx ${idx} in this result.`);
    const field = modes.field(idx);
    if (!field || !field.mesh) throw new Error(`Mode ${idx} has no field.`);
    const geometry = modes.geometry, d = modes.domain;
    const view = resolveView(geometry, opts.view ?? (d ? { x0: d.x_min, x1: d.x_max, y0: d.y_min, y1: d.y_max } : 'signal'));
    const eps = isFinite(info.eps_eff) ? `, eps_eff ${info.eps_eff.toFixed(3)}` : '';
    const fig = new Figure(view, { title: `|E| of mode ${idx}${eps} at ${freqLabel(modes.freq)}`, ...opts });
    fig.layout();
    const map = opts.colormap ?? 'inferno';
    const sc = fieldScale(triSamples(field.mesh.tris, field.mesh.E, fig.view), opts, '|E|', 'normalized');
    fig.image(r => r.triangles(field.mesh.tris, field.mesh.E, (val) => colorAt(map, sc.u(val))));
    addDielectrics(fig, geometry, { alpha: 0 });
    addConductors(fig, geometry, { byRole: false });
    fig.setColorbar(map, sc.ticks, sc.title);
    fig.scaleMax = sc.max;
    return fig;
}

// |E| on a grid from its components, the imaginary parts included when present.
function gridMagnitude(g) {
    return g.Ex.map((row, r) => Float64Array.from(row, (ex, k) =>
        Math.hypot(ex, g.Ey[r][k], g.ExIm ? g.ExIm[r][k] : 0, g.EyIm ? g.EyIm[r][k] : 0)));
}

/**
 * Current density |J| inside the conductors of one mode (full-wave solve with
 * currents: true), per 1 A in each trace.
 * A rectangular conductor is a graded grid block { x, y, J }, a shaped one (trapezoid,
 * ring, polygon) its triangles { tris, Jv } with |J| at the vertices; both are drawn.
 * quantity 'K' draws the surface current density |K| along the conductor faces instead
 * (A/m per 1 A, the quasi-static solver's current, or the full-wave one of faces that
 * have no solved interior).
 * opts: { mode, quantity ('J' | 'K'), scale, max, range, min, colormap, mesh (true: the
 *         skin mesh edges), lineWidth (K, px), view, width, title, theme, units }.
 */
export function plotCurrent(fields, opts = {}) {
    const geometry = fields.geometry, view = resolveView(geometry, opts.view);
    const m = fields.modes[opts.mode ?? 0];
    const fig = new Figure(view, { title: `|J| of the ${m.name ?? ''} mode at ${freqLabel(fields.freq)}`.replace('  ', ' '), ...opts });
    fig.layout();
    const v = fig.view, map = opts.colormap ?? 'viridis';
    if (opts.quantity === 'K') {
        // Face segments as parallel arrays { x0, y0, x1, y1, K }.
        const k = m.K, segs = [];
        if (!k || !k.K) throw new Error('These fields have no surface current: call fields(freq, { currents: true }).');
        for (let i = 0; i < k.K.length; i++) if (isFinite(k.K[i])) segs.push({ x0: k.x0[i], y0: k.y0[i], x1: k.x1[i], y1: k.y1[i], K: k.K[i] });
        // Each segment weighs by its length.
        const ks = segs.filter(s => s.K > 0 && inView(v, Math.min(s.x0, s.x1), Math.max(s.x0, s.x1), Math.min(s.y0, s.y1), Math.max(s.y0, s.y1)))
            .map(s => [s.K, Math.hypot(s.x1 - s.x0, s.y1 - s.y0)]);
        const scK = fieldScale(ks, opts, '|K|', 'A/m');
        if (!opts.title) fig.title = `|K| of the ${m.name ?? ''} mode at ${freqLabel(fields.freq)}`.replace('  ', ' ');
        addDielectrics(fig, geometry);
        addConductors(fig, geometry, { byRole: false, alpha: 0.25 });
        for (const s of segs) fig.line([s.x0, s.y0, s.x1, s.y1], { stroke: colorAt(map, scK.u(s.K)), width: opts.lineWidth ?? 3 });
        fig.setColorbar(map, scK.ticks, scK.title);
        fig.scaleMax = scK.max;
        return fig;
    }
    const blocks = (m.J || []).filter(Boolean);
    const samples = [];
    for (const b of blocks) {
        if (b.tris) triSamples(b.tris, b.Jv, v, samples);
        else gridSamples(b.x, b.y, b.J, v, samples);
    }
    const sc = fieldScale(samples, opts, '|J|', 'A/m^2');
    addDielectrics(fig, geometry);
    // Conductors without a solved current (ideal grounds) in a flat color under the blocks.
    addConductors(fig, geometry, { byRole: false, alpha: 0.25 });
    fig.image(r => {
        for (const b of blocks) {
            if (b.tris) r.triangles(b.tris, b.Jv, (val) => colorAt(map, sc.u(val)));
            else r.grid(b.x, b.y, b.J, (val) => colorAt(map, sc.u(val)));
        }
    });
    if (opts.mesh && m.currentMesh) {
        fig.mesh(m.currentMesh.nodes, m.currentMesh.tris, { stroke: opts.meshColor ?? [255, 255, 255, 0.3], mirror: isHalfMesh(geometry, m.currentMesh) });
    }
    addConductors(fig, geometry, { fill: false });
    fig.setColorbar(map, sc.ticks, sc.title);
    fig.scaleMax = sc.max;
    return fig;
}

// ---------------------------------------------------------------- eye diagrams

// Line pieces [x0, y0, x1, y1, ...] where z[row][column] on the grid x, y crosses
// `level`, linear along the cell edges. Cells with a null or NaN corner are skipped.
export function contourSegments(x, y, z, level) {
    const out = [];
    const ok = (v) => v !== null && v === v;
    for (let r = 0; r + 1 < y.length; r++) {
        for (let k = 0; k + 1 < x.length; k++) {
            const a = z[r][k], b = z[r][k + 1], c = z[r + 1][k + 1], d = z[r + 1][k];
            if (!ok(a) || !ok(b) || !ok(c) || !ok(d)) continue;
            // Crossings of the four edges, in order around the cell.
            const pts = [];
            const edge = (va, vb, xa, ya, xb, yb) => {
                if ((va < level) === (vb < level)) return;
                const t = (level - va) / (vb - va);
                pts.push(xa + t * (xb - xa), ya + t * (yb - ya));
            };
            edge(a, b, x[k], y[r], x[k + 1], y[r]);
            edge(b, c, x[k + 1], y[r], x[k + 1], y[r + 1]);
            edge(c, d, x[k + 1], y[r + 1], x[k], y[r + 1]);
            edge(d, a, x[k], y[r + 1], x[k], y[r]);
            if (pts.length === 4) out.push(...pts);
            else if (pts.length === 8) {
                // Saddle: the centre value decides which corners join.
                const lowCentre = (a + b + c + d) / 4 < level;
                if ((a < level) === lowCentre) out.push(pts[0], pts[1], pts[2], pts[3], pts[4], pts[5], pts[6], pts[7]);
                else out.push(pts[6], pts[7], pts[0], pts[1], pts[2], pts[3], pts[4], pts[5]);
            }
        }
    }
    return out;
}

const OPEN = [74, 222, 128], CLOSED = [248, 113, 113];
const uiLabel = (ui) => !(ui > 0) ? 'Time (UI)' : `Time (UI = ${ui >= 1e-9 ? +(ui * 1e9).toPrecision(4) + ' ns' : +(ui * 1e12).toPrecision(4) + ' ps'})`;

// A figure over 2 UI and a voltage range, with the voltage axis in mV below 1 V.
function eyeFigure(y0, y1, ui, opts, title) {
    const mv = Math.max(Math.abs(y0), Math.abs(y1)) < 1;
    return new Figure({ x0: 0, x1: 2, y0, y1 }, {
        theme: 'dark', title, aspect: 0.62,
        xAxis: { label: uiLabel(ui), scale: 1 }, yAxis: { label: mv ? 'Voltage (mV)' : 'Voltage (V)', scale: mv ? 1e3 : 1 },
        ...opts,
    });
}

// Color bar of a log10 quantity from `lo` to 0.
function decadeBar(fig, map, lo, title) {
    const step = -lo > 8 ? 3 : -lo > 4 ? 2 : 1, tk = [];
    for (let e = 0; e >= lo - 1e-9; e -= step) tk.push({ u: 1 - e / lo, label: e === 0 ? '1' : `1e${e}` });
    fig.setColorbar(map, tk, title);
}

/**
 * Statistical eye of a pattern run: plotStatEye(result) or plotStatEye(result.statEye).
 * The probability density over 2 UI and voltage, BER contours every three decades down
 * to the target BER (white), the eye height at the sample point and the eye width at
 * the threshold (green).
 * opts: { decades (of density shown below the target BER, 4), contours (false: none),
 *         colormap, width, title, theme, aspect }.
 */
export function plotStatEye(result, opts = {}) {
    const s = result && result.statEye ? result.statEye : result;
    if (!s || !s.plot) throw new Error('No statistical eye in this result: run pattern() with statEye set.');
    const { x, y, density, logBer } = s.plot;
    const lt = Math.log10(s.ber), map = opts.colormap ?? 'eye';
    let dMin = Infinity;
    for (const row of density) for (const d of row) if (d !== null && d < dMin) dMin = d;
    const lo = Math.floor(Math.max(dMin, lt - (opts.decades ?? 4)));
    const fig = eyeFigure(y[0], y[y.length - 1], s.ui, opts, opts.title ?? `Statistical eye, BER 1e${Math.round(lt)}`);
    fig.image(r => r.grid(x, y, density, (v) => colorAt(map, 1 - v / lo)));
    if (opts.contours !== false) {
        for (let e = -3; e > lt + 1e-9; e -= 3) fig.line(contourSegments(x, y, logBer, e), { stroke: [159, 183, 217], width: 1, segments: true });
        fig.line(contourSegments(x, y, logBer, lt), { stroke: [255, 255, 255], width: 2, segments: true });
    }
    const xs = 1 - s.centre;
    if (s.height > 0) {
        fig.line([xs, s.sampleBottom, xs, s.sampleTop], { stroke: OPEN, width: 2 });
        fig.text(xs, s.sampleTop, 'EH', { fill: OPEN, anchor: 'middle', dy: -4 });
    }
    if (s.width > 0) {
        fig.line([xs + s.widthLeft, s.thr, xs + s.widthRight, s.thr], { stroke: OPEN, width: 2 });
        fig.text(xs + s.widthRight, s.thr, 'EW', { fill: OPEN, dx: 4, dy: 4 });
    } else {
        fig.text(1, s.thr, 'closed', { fill: CLOSED, anchor: 'middle' });
    }
    decadeBar(fig, map, lo, 'Probability density');
    return fig;
}

/**
 * Eye diagram of the simulated bits of a pattern run: plotEye(result). The density of
 * the waveform folded over 2 UI, on a log scale below its peak, with the eye height at
 * the centre and the eye width at the threshold (green, red when closed).
 * opts: { decades (3), colormap, width, title, theme, aspect }.
 */
export function plotEye(result, opts = {}) {
    const h = result && result.eyeHist, inf = (result && result.eyeInfo) || {};
    if (!h) throw new Error('No eye histogram in this result: plotEye takes the result of pattern().');
    const decades = opts.decades ?? 3, map = opts.colormap ?? 'eye';
    let peak = 0;
    for (const v of h.counts) if (v > peak) peak = v;
    const z = Array.from({ length: h.vBins }, (_, j) => Array.from({ length: h.tBins }, (_, i) => {
        const v = h.counts[j * h.tBins + i];
        return v > 0 ? Math.log10(v / peak) : null;
    }));
    // Bin centres, the outer ones moved to the edges so the image fills the window.
    const x = Array.from({ length: h.tBins }, (_, i) => i === 0 ? 0 : i === h.tBins - 1 ? 2 : 2 * (i + 0.5) / h.tBins);
    const y = Array.from({ length: h.vBins }, (_, j) => j === 0 ? h.y0 : j === h.vBins - 1 ? h.y1 : h.y0 + (h.y1 - h.y0) * (j + 0.5) / h.vBins);
    const fig = eyeFigure(h.y0, h.y1, inf.ui, opts, opts.title ?? 'Eye diagram');
    fig.image(r => r.grid(x, y, z, (v) => colorAt(map, 1 + v / decades)));
    if (isFinite(inf.heightTop)) {
        const open = inf.heightTop > inf.heightBottom, c = open ? OPEN : CLOSED;
        fig.line([1, inf.heightBottom, 1, inf.heightTop], { stroke: c, width: 2 });
        fig.text(1, Math.max(inf.heightTop, inf.heightBottom), open ? 'EH' : 'closed', { fill: c, anchor: 'middle', dy: -4 });
        if (inf.widthRight > inf.widthLeft) {
            fig.line([inf.widthLeft, inf.thr, inf.widthRight, inf.thr], { stroke: c, width: 2 });
            fig.text(inf.widthRight, inf.thr, 'EW', { fill: c, dx: 4, dy: 4 });
        }
    }
    decadeBar(fig, map, -decades, 'Density / peak');
    return fig;
}
