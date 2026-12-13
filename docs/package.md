# Script use: the `js-2d-fields` package

The solver as a library for Node scripts. Define line geometry using custom
geometry or predefined constructors. Line parameters solving, time-domain
simulation, S-parameter export, modes, and everything else the UI can do.
Everything is in SI units (m, Hz, S/m, s, V). The scripts in `examples/`
demonstrate some use cases.

```js
import { createLine } from 'js-2d-fields';

const line = createLine({ type: 'microstrip', w: 0.35e-3, h: 0.21e-3, t: 35e-6, er: 4.4, tand: 0.02 });
const r = await line.solve(1e9);
console.log(r.modes[0].Z0, r.modes[0].eps_eff, r.modes[0].RLGC);
console.log(r.info.passes, r.info.mesh.nodes, r.info.certificate.error);
```

Node 18 or later. The WASM solvers ship prebuilt in the package. A solve blocks
during the WASM calls.

## The calls

| Call | Result |
|---|---|
| `createLine(params, settings)` | A line. Nothing is solved yet. |
| `line.solve(freq)` | `modes[]` (`Z0`, `Zc`, `eps_eff`, `RLGC`, `alpha_c`, `alpha_d` in dB/m), for pairs `Z_diff`, `Z_common`, `RLGC_matrix`; `info`, `warnings`. |
| `line.sweep({ fMin, fMax, points, scale, dc })` | A sweep: `freqs`, `results`, `column('RLGC.R')`, `at(f)`, `sparameters({ length })`, `touchstone({ length })`. Interpolated between exact solves unless `interpolate: false`. |
| `line.fields(freq, { currents })` | Fields per mode: `E` on triangles (full-wave), `grid` (`V`, `Ex`, `Ey`), `J` and `K` (current densities). |
| `line.modes(freq, { count })` | The propagating modes of the cross-section (full-wave), `field(idx)`. |
| `line.modeSweep(freqs, { count })` | Mode tracks over frequency. |
| `line.geometry()` | Conductors and dielectrics, without solving. |
| `line.link({ length, ... })` | A link for time-domain runs: `pulse`, `step`, `clock`, `pattern`. |
| `sweepParameter(params, key, values, { freq })` | One parameter over values; a failed point is a row with `error`. |
| `mapParallel(items, module, { context })` | A function of your module over items on worker threads. |
| `linkPreset(name)` | Interface values: `lvds`, `pcie1` to `pcie5`, `lvpecl`, `lvcmos33`, `lvcmos25`, `lvcmos18`. |

A line keeps its mesh solve. The highest frequency of a call sizes the mesh, so calls
at or below it reuse the solve and a higher one solves again.

## Line parameters

`type` is one of `microstrip`, `diff_microstrip`, `stripline`, `diff_stripline`,
`gcpw`, `diff_gcpw`, `broadside_stripline`, `coax`, `rect_waveguide`, `custom`.
`backend` is `'quasistatic'` (default, fast) or `'fullwave'` (dispersion, accurate
conductor loss; coax and waveguide always use it). An unknown key throws and names the
nearest one. `LINE_DEFAULTS` holds every key with its default.

| Keys | Meaning |
|---|---|
| `w`, `h`, `t` | Trace width, substrate height, trace thickness (negative `t` embeds the trace) |
| `er`, `tand`, `sigma`, `rq` | Substrate permittivity and loss tangent, conductor conductivity, RMS roughness |
| `trace_spacing` | Edge-to-edge spacing of a pair |
| `gap`, `via_gap`, `gnd_width` | GCPW: slot width, via fence distance, coplanar ground width (unset: to the domain edge) |
| `stripline_top_h`, `er_top`, `tand_top` | Stripline: dielectric above the trace |
| `gnd_thickness` | Ground plane thickness (35 um). It matters once the skin depth reaches it and with a ground cutout. |
| `use_sm`, `sm_t_sub`, `sm_t_trace`, `sm_t_side`, `sm_er`, `sm_tand` | Solder mask |
| `use_top_diel`, `top_diel_h`, `top_diel_er`, `top_diel_tand` | Dielectric layer over the substrate |
| `use_gnd_cut`, `gnd_cut_w`, `gnd_cut_h` | Cutout in the ground under the trace |
| `use_enclosure`, `use_side_gnd`, `use_top_gnd`, `enclosure_width`, `enclosure_height` | Metal walls |
| `use_plating`, `plating_sigma`, `plating_t`, `plating_rq`, `plating_rq_iface`, `plating_top`, `plating_sides`, `plating_bottom`, `plating_thick_corners` | Surface plating |
| `bs_*` | Broadside coupled stripline: `bs_w`, `bs_t`, `bs_x_offset`, three layers `bs_h_*`, `bs_er_*`, `bs_tand_*` |
| `coax_d`, `coax_D`, `coax_er`, `coax_tand`, `coax_sigma` | Coaxial line |
| `wg_a`, `wg_b`, `wg_r`, `wg_er`, `wg_tand`, `wg_sigma`, `wg_ridge*` | Rectangular and ridged waveguide |
| `geometry`, `overrides` | Custom line type: the geometry text (format in `docs/custom_geometry_plan.md` and example 02) and values that replace its parameters |

## Solver settings

The second argument of `createLine`.

| Setting | Default | Meaning |
|---|---|---|
| `tolerance` | 0.01 | Energy error at which adaptive refinement stops |
| `maxIterations` | 10 | Most adaptive passes |
| `maxNodes` | 20000 | Mesh budget: grid nodes or triangles |
| `certify` | `true` | Estimate the remaining error |
| `minConvergedPasses` | 2 | Passes in a row that must meet the tolerance |
| `causal` | `true` | Djordjevic-Sarkar dielectric dispersion |
| `z0Definition` | `'pi'` | Full-wave impedance definition: `pi`, `pv`, `static` |
| `log` | `'warnings'` | `'silent'`, `'all'`, or a function called with every entry |
| `onProgress`, `signal` | | Progress per pass and per sweep solve, `AbortSignal` |
| `advanced` | | `{ solver, adaptive, fullwave }`, below |

`advanced` holds three dictionaries that are passed on as they are, under the solver's
own option names. They are not validated and may change between versions.

| Dictionary | Goes to | Useful keys |
|---|---|---|
| `solver` | The solver class constructor | `nx`, `ny` (initial grid), `symmetry: false` (full domain), `boundaries`, `domain_width` |
| `adaptive` | `solve_adaptive` | `param_tol`, `refine_frac`, `certify_max_nodes` |
| `fullwave` | The full-wave backend | `lossMethod`, `dispTol`, `mqsInterpTol`, `mqsMaxTris`, `wavelengthDensity` |

## What a solve reports

```js
r.info = {
    backend: 'quasistatic',
    passes: 9, maxPasses: 10, converged: true, stop: 'converged',
    energyError: 0.0041, paramError: 0.0009,
    mesh: { nodes: 7881, nx: 71, ny: 111 },      // full-wave: { triangles, nodes }
    halfDomain: true,
    certificate: { error: 0.0051, pass: true, tolerance: 0.01 },
    seconds: 0.98,
};
```

- `stop` is `converged`, `iterations` (pass limit) or `budget` (mesh limit).
- `certificate.error` estimates the remaining error of the static solution, which sets
  Z0 and eps_eff. It does not cover R, G or internal inductance.
- `warnings` are objects `{ type, reason, mode, message }`. Each distinct one is also
  printed once on stderr unless `log` is `'silent'` or a function. Common `reason`
  codes: `certificate` (tolerance not verified), `skin-transition`, `narrow-gap`,
  `plating-transition`, `ground-spreading` (quasi-static loss model outside its
  range: use full-wave), `floating-grounds`, `mqs-*` (full-wave loss fallbacks).
- Invalid geometry throws `InvalidGeometryError` with the reasons in `messages`. Other
  failures throw a plain `Error`.

## Sweeps of a parameter, optimization, many solves

```js
const rows = await sweepParameter(pair, 'trace_spacing', linspace(0.08e-3, 0.3e-3, 12), { freq: 5e9 });
```

There is no optimizer in the package: call `solve` from the search you use (example 10
has a Newton iteration on two parameters). Every solve adapts its own mesh, so results
carry mesh noise of the order of 0.01 % in Z0; finite-difference steps of 0.2 % or more
are well above it.

`mapParallel` runs solves on worker threads. The function lives in its own module:

```js
// evaluate.mjs
import { createLine } from 'js-2d-fields';
export default async (w, index, ctx) => (await createLine({ ...ctx.base, w }, { log: 'silent' }).solve(ctx.freq)).modes[0].Z0;

// main script
const out = await mapParallel(widths, new URL('./evaluate.mjs', import.meta.url), { context: { base, freq: 1e9 } });
// out[i] is { value } or { error }
```

## Time domain

```js
const preset = linkPreset('pcie5');
const link = pair.link({ length: 0.25, ...preset.network });
const r = await link.pattern(preset.pattern);
r.metric('Statistical eye height').value;     // V
r.statEye.height, r.statEye.width;            // V, UI
```

A link solves the line from DC to the bandwidth its stimulus needs and keeps that
model. Results hold `t`, `traces`, `metrics` (`{ label, value, unit, text, note }`,
`value` in SI units or an array for a metric of several quantities), and for patterns
`eyeHist` and `statEye`. The presets are the ones of the app's Eye tab.

## Plots

```js
import { plotGeometry, plotMesh, plotField, plotCurrent, plotMode, plotEye, plotStatEye } from 'js-2d-fields/render';

plotGeometry(line.geometry()).save('line.svg');
const fields = await line.fields(10e9, { currents: true });
plotField(fields, { mode: 0, range: 40, mesh: true }).save('e.png');
plotCurrent(fields).save('j.html');           // interactive, with Plotly

const r = await link.pattern(preset.pattern);
plotEye(r).save('eye.png');                   // the simulated bits over 2 UI
plotStatEye(r).save('stat_eye.png');          // density, BER contours, eye height and width
```

`save` writes `.svg`, `.png`, `.html` (a standalone Plotly page) or `.json` (the Plotly
figure). Fields are drawn on the mesh triangles. No browser is needed. PNG output is
the SVG rendered by `@resvg/resvg-js` (the package's one dependency) with a bundled
DejaVu Sans, so it looks the same on every machine. The HTML page loads Plotly from
its CDN unless `plotlySrc` points elsewhere.

## Low level

The solver classes (`MicrostripSolver`, `GroundedCPWSolver2D`, `BroadsideStriplineSolver`,
`CoaxSolver`, `RectWaveguideSolver`, `CustomGeometrySolver`), `buildSolverFromParams`,
`InterpolatingSweep`, the S-parameter and Touchstone functions and `simulateLink` are
exported too (example 11). They are the application's internals and change more
freely than the calls above. `line.solver` is the class instance behind a line.
