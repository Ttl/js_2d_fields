// PNG frames without dependencies: a canvas of RGB pixels over a window of the
// cross-section, rasterizers for the field data the solver returns, and a PNG writer.
//
// The solver returns numbers only. These helpers are enough for the example scripts;
// for publication plots export the data and use a plotting library.

import fs from 'fs';
import zlib from 'zlib';

// ---------------------------------------------------------------- color maps

const ramp = (stops) => (u) => {
    u = Math.min(1, Math.max(0, u));
    const s = u * (stops.length - 1), i = Math.min(stops.length - 2, Math.floor(s)), f = s - i;
    return stops[i].map((c, k) => Math.round(c + (stops[i + 1][k] - c) * f));
};

export const COLORMAPS = {
    inferno: ramp([[0, 0, 4], [40, 11, 84], [101, 21, 110], [159, 42, 99], [212, 72, 66], [245, 125, 21], [250, 193, 39], [252, 255, 164]]),
    viridis: ramp([[68, 1, 84], [71, 44, 122], [59, 81, 139], [44, 113, 142], [33, 144, 141], [39, 173, 129], [92, 200, 99], [170, 220, 50], [253, 231, 37]]),
    eye: ramp([[29, 47, 111], [44, 127, 184], [242, 193, 78], [255, 255, 255]]),
};

// Value to 0..1 on a linear or dB scale. dB: 20 log10(v / max) from -range to 0.
export function scale({ min = 0, max = 1, db = null }) {
    if (db) return (v) => (20 * Math.log10(Math.max(v, 1e-300) / max) + db) / db;
    return (v) => (v - min) / (max - min);
}

// ---------------------------------------------------------------- canvas

// A width x height canvas over the window [x0, x1] x [y0, y1] (y up). The height
// follows the aspect ratio of the window when it is left out.
export function canvas({ x0, x1, y0, y1, width = 960, height = null, background = [16, 16, 24] }) {
    const h = height ?? Math.max(2, 2 * Math.round(width * (y1 - y0) / (x1 - x0) / 2));
    const rgb = new Uint8Array(3 * width * h);
    for (let i = 0; i < width * h; i++) rgb.set(background, 3 * i);
    const c = {
        width, height: h, rgb, x0, x1, y0, y1,
        // Pixel centre to coordinates and back.
        xAt: (i) => x0 + (i + 0.5) / width * (x1 - x0),
        yAt: (j) => y1 - (j + 0.5) / h * (y1 - y0),
        col: (x) => (x - x0) / (x1 - x0) * width - 0.5,
        row: (y) => (y1 - y) / (y1 - y0) * h - 0.5,
        set(i, j, color) { if (i >= 0 && i < width && j >= 0 && j < h) rgb.set(color, 3 * (j * width + i)); },
    };
    return c;
}

// Values at the vertices of triangles, linear inside each: tris [x0, y0, x1, y1, x2, y2, ...],
// vals [v0, v1, v2, ...] (the solver's field mesh blocks).
export function drawTriangles(c, tris, vals, { colormap = COLORMAPS.inferno, norm = scale({}) } = {}) {
    for (let t = 0; t < vals.length / 3; t++) {
        const ax = c.col(tris[6 * t]), ay = c.row(tris[6 * t + 1]);
        const bx = c.col(tris[6 * t + 2]), by = c.row(tris[6 * t + 3]);
        const cx = c.col(tris[6 * t + 4]), cy = c.row(tris[6 * t + 5]);
        const det = (bx - ax) * (cy - ay) - (cx - ax) * (by - ay);
        if (det === 0) continue;
        const i0 = Math.max(0, Math.ceil(Math.min(ax, bx, cx))), i1 = Math.min(c.width - 1, Math.floor(Math.max(ax, bx, cx)));
        const j0 = Math.max(0, Math.ceil(Math.min(ay, by, cy))), j1 = Math.min(c.height - 1, Math.floor(Math.max(ay, by, cy)));
        for (let j = j0; j <= j1; j++) {
            for (let i = i0; i <= i1; i++) {
                const u = ((i - ax) * (cy - ay) - (cx - ax) * (j - ay)) / det;
                const v = ((bx - ax) * (j - ay) - (i - ax) * (by - ay)) / det;
                if (u < -1e-9 || v < -1e-9 || u + v > 1 + 1e-9) continue;
                const val = vals[3 * t] * (1 - u - v) + vals[3 * t + 1] * u + vals[3 * t + 2] * v;
                c.set(i, j, colormap(norm(val)));
            }
        }
    }
}

// Values on a rectilinear grid, z[row][column] at the nodes x[column], y[row] (either
// may be non-uniform), bilinear between the nodes. null and NaN are left unpainted.
export function drawGrid(c, x, y, z, { colormap = COLORMAPS.inferno, norm = scale({}) } = {}) {
    const locate = (a, v) => {
        if (!(v >= a[0] && v <= a[a.length - 1])) return -1;
        let lo = 0, hi = a.length - 1;
        while (hi - lo > 1) { const m = (lo + hi) >> 1; if (a[m] <= v) lo = m; else hi = m; }
        return lo;
    };
    const ok = (v) => v !== null && v === v;
    for (let j = 0; j < c.height; j++) {
        const yy = c.yAt(j), r = locate(y, yy);
        if (r < 0) continue;
        const fy = (yy - y[r]) / (y[r + 1] - y[r]);
        for (let i = 0; i < c.width; i++) {
            const xx = c.xAt(i), k = locate(x, xx);
            if (k < 0) continue;
            const fx = (xx - x[k]) / (x[k + 1] - x[k]);
            const a = z[r][k], b = z[r][k + 1], d = z[r + 1][k], e = z[r + 1][k + 1];
            if (!ok(a) || !ok(b) || !ok(d) || !ok(e)) continue;
            c.set(i, j, colormap(norm((a * (1 - fx) + b * fx) * (1 - fy) + (d * (1 - fx) + e * fx) * fy)));
        }
    }
}

// Contour line of a grid at `level`: the pixels where the bilinear value crosses it.
export function drawContour(c, x, y, z, level, color = [255, 255, 255]) {
    const at = (xx, yy) => {
        const fi = (xx - x[0]) / (x[x.length - 1] - x[0]) * (x.length - 1);
        const fj = (yy - y[0]) / (y[y.length - 1] - y[0]) * (y.length - 1);
        if (!(fi >= 0 && fi <= x.length - 1 && fj >= 0 && fj <= y.length - 1)) return NaN;
        const k = Math.min(x.length - 2, Math.floor(fi)), r = Math.min(y.length - 2, Math.floor(fj)), fx = fi - k, fy = fj - r;
        return (z[r][k] * (1 - fx) + z[r][k + 1] * fx) * (1 - fy) + (z[r + 1][k] * (1 - fx) + z[r + 1][k + 1] * fx) * fy;
    };
    const side = new Int8Array(c.width * c.height);
    for (let j = 0; j < c.height; j++) {
        for (let i = 0; i < c.width; i++) {
            const v = at(c.xAt(i), c.yAt(j));
            side[j * c.width + i] = v !== v ? 0 : v < level ? -1 : 1;
        }
    }
    for (let j = 0; j < c.height - 1; j++) {
        for (let i = 0; i < c.width - 1; i++) {
            const s = side[j * c.width + i];
            if (s && ((side[j * c.width + i + 1] && side[j * c.width + i + 1] !== s)
                || (side[(j + 1) * c.width + i] && side[(j + 1) * c.width + i] !== s))) c.set(i, j, color);
        }
    }
}

// Straight line between two points of the window.
export function drawLine(c, xa, ya, xb, yb, color = [255, 255, 255]) {
    const ia = c.col(xa), ja = c.row(ya), ib = c.col(xb), jb = c.row(yb);
    const n = Math.max(1, Math.ceil(Math.max(Math.abs(ib - ia), Math.abs(jb - ja))));
    for (let k = 0; k <= n; k++) c.set(Math.round(ia + (ib - ia) * k / n), Math.round(ja + (jb - ja) * k / n), color);
}

// Outline of a rectangle { x, y, w, h }.
export function drawRect(c, r, color = [255, 255, 255]) {
    drawLine(c, r.x, r.y, r.x + r.w, r.y, color);
    drawLine(c, r.x + r.w, r.y, r.x + r.w, r.y + r.h, color);
    drawLine(c, r.x + r.w, r.y + r.h, r.x, r.y + r.h, color);
    drawLine(c, r.x, r.y + r.h, r.x, r.y, color);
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

function chunk(type, data) {
    const body = Buffer.concat([Buffer.from(type, 'ascii'), data]);
    let crc = 0xffffffff;
    for (const b of body) crc = CRC[(crc ^ b) & 0xff] ^ (crc >>> 8);
    const out = Buffer.alloc(body.length + 8);
    out.writeUInt32BE(data.length, 0);
    body.copy(out, 4);
    out.writeUInt32BE((crc ^ 0xffffffff) >>> 0, body.length + 4);
    return out;
}

// Write a canvas as an 8-bit RGB PNG.
export function writePng(file, c) {
    const { width, height, rgb } = c;
    const raw = Buffer.alloc((3 * width + 1) * height);
    for (let j = 0; j < height; j++) Buffer.from(rgb.buffer, 3 * width * j, 3 * width).copy(raw, (3 * width + 1) * j + 1);
    const head = Buffer.alloc(13);
    head.writeUInt32BE(width, 0);
    head.writeUInt32BE(height, 4);
    head.set([8, 2, 0, 0, 0], 8);
    fs.writeFileSync(file, Buffer.concat([
        Buffer.from([137, 80, 78, 71, 13, 10, 26, 10]),
        chunk('IHDR', head), chunk('IDAT', zlib.deflateSync(raw)), chunk('IEND', Buffer.alloc(0)),
    ]));
}

// ---------------------------------------------------------------- tables

// Write columns as CSV: { name: array, ... }, all of one length.
export function writeCsv(file, columns) {
    const names = Object.keys(columns), n = columns[names[0]].length;
    const lines = [names.join(',')];
    for (let i = 0; i < n; i++) lines.push(names.map(k => columns[k][i]).join(','));
    fs.writeFileSync(file, lines.join('\n') + '\n');
}
