// Plots: the cross-section of a line, the mesh, the electric field and the current
// density, as SVG, PNG and interactive HTML.
//
// The render module draws a Figure from solver output: shapes and text as vectors in
// the SVG with the field embedded as an image, everything rasterized in the PNG. Fields
// are drawn on the triangles of the mesh, so slanted and curved faces stay sharp.
// The same figure saved as .html is a standalone page that shows it with Plotly (zoom
// and pan in a browser), and as .json the Plotly figure itself.
//
// Run: node examples/09_plots.mjs

import fs from 'fs';
import { createLine } from 'js-2d-fields';
import { plotGeometry, plotMesh, plotField, plotCurrent } from 'js-2d-fields/render';

const out = new URL('./out/plots/', import.meta.url).pathname;
fs.mkdirSync(out, { recursive: true });

// ---------------------------------------------------------------- cross-sections

// No solve is needed to draw a geometry. The default view is around the signal
// conductors, view: 'all' shows the whole solved domain.
const gcpw = createLine({
    type: 'diff_gcpw',
    w: 0.15e-3, trace_spacing: 0.15e-3, gap: 0.2e-3, via_gap: 0.3e-3, h: 0.2e-3, t: 35e-6, er: 3.5, tand: 0.004,
    use_sm: true, sm_t_sub: 20e-6, sm_t_trace: 15e-6, sm_t_side: 15e-6, sm_er: 3.5, sm_tand: 0.02,
    use_plating: true, plating_sigma: 1.45e7, plating_t: 4e-6, plating_rq: 0, plating_top: true, plating_sides: true, plating_bottom: false,
});
plotGeometry(gcpw.geometry(), { title: 'Differential GCPW with solder mask and ENIG plating' }).save(out + 'geometry_gcpw.svg');
plotGeometry(gcpw.geometry(), { title: 'Differential GCPW, whole domain', view: 'all' }).save(out + 'geometry_gcpw_all.png');
// The page loads Plotly from its CDN. plotlySrc points it at a local copy instead.
plotGeometry(gcpw.geometry(), { title: 'Differential GCPW with solder mask and ENIG plating' }).save(out + 'geometry_gcpw.html');

const coax = createLine({ type: 'coax', coax_d: 0.91e-3, coax_D: 2.98e-3, coax_er: 2.1, coax_tand: 0.0004, coax_sigma: 5.8e7 });
plotGeometry(coax.geometry(), { title: 'Coax', width: 600 }).save(out + 'geometry_coax.svg');

const guide = createLine({
    type: 'rect_waveguide', wg_a: 2.54e-3, wg_b: 1.27e-3, wg_sigma: 5.8e7,
    wg_ridge: true, wg_ridge_top: true, wg_ridge_bottom: true, wg_ridge_w: 0.6e-3, wg_ridge_gap: 0.4e-3, wg_ridge_r_tip: 0.05e-3, wg_ridge_r_base: 0.05e-3,
});
plotGeometry(guide.geometry(), { title: 'Double-ridge waveguide', width: 700 }).save(out + 'geometry_ridge.svg');

// ---------------------------------------------------------------- fields of a custom geometry

// A stripline pair with etched (trapezoid) traces, full-wave.
const pair = createLine({
    type: 'custom',
    backend: 'fullwave',
    geometry: `
        units um
        w = 100; s = 113; t = 18; h1 = 90; h2 = 110
        bounds open open gnd gnd
        diel  x=-inf y=0  w=inf h=h1 er=3.6 tand=0.004
        diel  x=-inf y=h1 w=inf h=h2 er=3.2 tand=0.006 color=#9fc5e8
        sig+ trap x=s/2 y=h1 w=w h=t angle=20 mirror=1
    `,
});
const f = 10e9;
await pair.solve(f);
const fields = await pair.fields(f, { currents: true });
const geometry = fields.geometry;
plotGeometry(geometry, { title: 'Stripline pair, 20 degree etch' }).save(out + 'geometry_pair.svg');

// The mesh of the solve over the cross-section.
// A symmetric line is solved on its right half; the plot mirrors the mesh.
plotMesh(geometry, fields.mesh, { title: `Mesh, ${fields.mesh.nTris} triangles` }).save(out + 'mesh_pair.svg');
plotMesh(geometry, fields.mesh, { title: 'Mesh around the right-hand trace', view: { x0: 20e-6, x1: 200e-6, y0: 60e-6, y1: 140e-6 } }).save(out + 'mesh_trace.png');

// |E| of both modes on a dB scale. The top of the scale is the 99.5 % area quantile of
// the field in view, so the singular corners do not set it; max fixes it instead.
for (const [i, mode] of fields.modes.entries()) {
    plotField(fields, { mode: i, range: 40 }).save(`${out}e_${mode.name}.png`);
}
// The same on a linear scale as SVG, with the mesh drawn over the field.
plotField(fields, { mode: 0, scale: 'linear', mesh: true, colormap: 'turbo' }).save(out + 'e_odd_linear_mesh.svg');
// Interactive: the field stays an image, the conductors and the mesh are vectors.
plotField(fields, { mode: 0, range: 40, mesh: true }).save(out + 'e_odd.html');

// |J| inside the traces: a shaped conductor is drawn on the triangles of its skin
// mesh. The view is the right-hand trace.
const trace = geometry.conductors.find(c => c.is_signal && c.x_min > 0);
const zoom = { x0: trace.x_min - 12e-6, x1: trace.x_max + 12e-6, y0: trace.y_min - 8e-6, y1: trace.y_max + 8e-6 };
plotCurrent(fields, { mode: 0, view: zoom, range: 30 }).save(out + 'j_odd_trace.png');
plotCurrent(fields, { mode: 0, view: zoom, range: 30, mesh: true }).save(out + 'j_odd_trace_mesh.svg');
plotCurrent(fields, { mode: 0, view: zoom, range: 30 }).save(out + 'j_odd_trace.html');
// The Plotly figure as data, for Plotly.newPlot() in a page of your own or for Kaleido.
plotCurrent(fields, { mode: 0, view: zoom, range: 30 }).save(out + 'j_odd_trace.json');
// Both traces and the return current in the planes are in the default view when the
// planes are drawn conductors; here they are ideal walls, so only the traces carry |J|.
plotCurrent(fields, { mode: 1, range: 30, title: 'Even mode |J| at 10 GHz' }).save(out + 'j_even.png');

// ---------------------------------------------------------------- quasi-static field

// The quasi-static solver returns fields on its rectilinear grid; the same call plots them.
const ms = createLine({ type: 'microstrip', w: 0.35e-3, h: 0.21e-3, t: 35e-6, er: 4.4, tand: 0.02 });
await ms.solve(10e9);
const qs = await ms.fields(10e9);
plotField(qs, { theme: 'dark' }).save(out + 'e_microstrip_qs.png');
plotField(qs, { quantity: 'V', theme: 'dark' }).save(out + 'v_microstrip_qs.png');

console.log(`Wrote ${fs.readdirSync(out).length} files to ${out}`);
