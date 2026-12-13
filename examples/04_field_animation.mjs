// Animation of the electric field and the current density over frequency.
//
// A microstrip on 0.254 mm alumina with a drawn ground plane, solved with the full-wave
// solver to 110 GHz. One mesh solve at the top frequency, then the fields at each frame
// frequency on that mesh. The substrate is a quarter of a wavelength thick at the top,
// so the field of the propagating mode visibly leaves the air and gathers in the
// substrate (eps_eff 6.3 at 1 GHz, 8.1 at 110 GHz), and the current density in the
// metal goes from the uniform DC distribution to the skin layer.
//
// Writes PNG frames with the render module. Encode them with ffmpeg, for example:
//   ffmpeg -framerate 24 -i examples/out/fields/e_%04d.png -pix_fmt yuv420p e_field.mp4
//   ffmpeg -framerate 24 -i examples/out/fields/j_%04d.png -pix_fmt yuv420p current.mp4
//
// Run: node examples/04_field_animation.mjs

import fs from 'fs';
import { createLine, logspace } from 'js-2d-fields';
import { plotField, plotCurrent } from 'js-2d-fields/render';

const out = new URL('./out/fields/', import.meta.url).pathname;
fs.mkdirSync(out, { recursive: true });

const w = 240e-6, h = 254e-6, t = 35e-6;
const line = createLine({
    type: 'custom',
    backend: 'fullwave',
    // The ground is a drawn conductor, so its return current is solved and plotted too.
    geometry: `
        units um
        w = ${w * 1e6}; h = ${h * 1e6}; t = ${t * 1e6}; tg = 35; wg = 5000
        bounds open open open open
        diel  x=-wg/2  y=0    w=wg  h=h   er=9.8  tand=0.0002
        gnd   x=-wg/2  y=-tg  w=wg  h=tg
        sig+  x=-w/2   y=h    w=w   h=t
    `,
});

// FRAMES=12 gives a quick preview.
const frames = +(process.env.FRAMES || 120);
const freqs = logspace(1e6, 110e9, frames);

// The mesh solve at the top frequency sizes the mesh for every frame below it.
await line.solve(freqs[frames - 1]);

// Views (m): the field around the trace, and the right half of the trace with the
// ground under it. The skin depth is 0.2 um at 110 GHz, 0.4 um per pixel in this view.
const eView = { x0: -1.24e-3, x1: 1.24e-3, y0: -0.14e-3, y1: 1.1e-3 };
const jView = { x0: 0, x1: 0.28e-3, y0: -0.045e-3, y1: 0.3e-3 };

// Fixed color scales over the whole animation: |E| in dB below the top of the scale of
// the first frame drawn (the highest frequency), |J| against the uniform DC current
// density of the trace (1 A).
const jDc = 1 / (w * t);
let eMax = null;
const fmt = (f) => f >= 1e9 ? `${(f / 1e9).toFixed(2)} GHz` : `${(f / 1e6).toFixed(2)} MHz`;

for (let k = frames - 1; k >= 0; k--) {
    const f = freqs[k];
    // currents: true also solves the current density at f (an eddy-current solve on a
    // mesh refined into the skin layer).
    const fields = await line.fields(f, { currents: true });
    const name = String(k).padStart(4, '0');

    // |E| on the triangles of the field mesh. Without max the scale follows each frame.
    const e = plotField(fields, { view: eView, max: eMax, range: 50, title: `|E| at ${fmt(f)}`, theme: 'dark' });
    eMax ??= e.scaleMax;
    e.save(`${out}e_${name}.png`);

    // |J| in the metal: grid blocks graded into the skin layer.
    plotCurrent(fields, { view: jView, max: 30 * jDc, range: 60, title: `|J| at ${fmt(f)}, 0 dB = 30 x DC density`, theme: 'dark' })
        .save(`${out}j_${name}.png`);

    const m = fields.result.modes[0];
    console.log(`${name}  ${fmt(f).padStart(12)}  ${fields.kind.padEnd(8)} eps_eff ${m.eps_eff.toFixed(3)}  R ${m.RLGC.R.toFixed(2)} ohm/m`);
}
console.log(`Wrote ${2 * frames} frames to ${out}`);
