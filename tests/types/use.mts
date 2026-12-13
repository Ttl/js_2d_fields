// Type check of the package declarations: a script that uses every public call.
// Checked with `npm run test:types`, never run.
import { createLine, sweepParameter, mapParallel, linkPreset, InvalidGeometryError, linspace, LINE_TYPES } from 'js-2d-fields';
import { plotField, plotCurrent, plotMode, plotGeometry, plotMesh, plotEye, plotStatEye, Figure } from 'js-2d-fields/render';

const line = createLine({ type: 'diff_microstrip', w: 0.15e-3, trace_spacing: 0.1e-3, backend: 'fullwave' },
    { tolerance: 0.005, maxNodes: 30000, advanced: { solver: { symmetry: false } }, log: (e) => { if (e.warning) e.warning.reason; } });
const r = await line.solve(5e9);
const z: number = r.modes[0].Z0 + (r.Z_diff ?? 0) + (r.info.certificate?.error ?? 0) + (r.info.mesh.nodes ?? 0) + r.modes[0].Zc.abs();
const stop: string | null = r.info.stop;
const sw = await line.sweep({ fMin: 1e9, fMax: 10e9, points: 11, scale: 'log', dc: true });
await line.sweep({ frequencies: [1e9, 2e9], interpolate: false });
const s21: number = sw.sparameters({ length: 0.1 }).mixed!.SDD21[0].abs() + sw.column('RLGC.R')[0] + sw.at(1e9).modes[0].RLGC.C;
const ts: string = sw.touchstone({ length: 0.1, zRef: 50 });
const f = await line.fields(5e9, { currents: true });
plotField(f, { mode: 0, range: 40, mesh: true, quantity: 'V' }).save('e.png');
plotCurrent(f, { quantity: 'K', lineWidth: 2 }).svg();
if (f.mesh) plotMesh(f.geometry, f.mesh, { theme: 'dark' }).png({ scale: 2 });
const k: number = f.modes[0].K ? f.modes[0].K.K[0] : 0;
const m = await line.modes(40e9, { count: 4 });
const fig: Figure = plotMode(m, m.modes[0].idx, { colormap: 'viridis' });
const page: string = plotGeometry(line.geometry(), { view: 'all' }).html({ plotlySrc: './plotly.js' });
const tracks = (await line.modeSweep([1e9, 2e9])).tracks[0].eps;
const p = linkPreset('pcie5');
const link = line.link({ length: 0.2, ...p.network });
const lr = await link.pattern({ ...p.pattern, bitRate: 16e9 });
await link.pulse({ width: 1e-9, tr: 50e-12 });
await link.clock({ freq: 1e9, duty: 0.5, mode: 'steady' });
const eh = lr.metric('Eye amplitude')?.value;
plotEye(lr, { decades: 4 }).save('eye.png');
plotStatEye(lr, { contours: false, width: 1000 }).svg();
const rows = await sweepParameter({ type: 'microstrip' }, 'w', linspace(1e-4, 5e-4, 5), { freq: 1e9 });
const errs = rows.filter(x => x.error instanceof InvalidGeometryError).length;
const out = await mapParallel<number, { z: number }>([1, 2], new URL('./e.mjs', import.meta.url), { jobs: 2 });
console.log(z, stop, s21, ts, k, fig.title, page, tracks, eh, errs, out[0].value?.z, LINE_TYPES);

// @ts-expect-error unknown setting
createLine({}, { tolerence: 1 });
// @ts-expect-error unknown parameter
createLine({ tan_d: 1 });
// @ts-expect-error unknown line type
createLine({ type: 'microstripe' });
// @ts-expect-error a sweep needs a range or a list
line.sweep({ points: 3 });
// @ts-expect-error unknown quantity
plotCurrent(f, { quantity: 'E' });
