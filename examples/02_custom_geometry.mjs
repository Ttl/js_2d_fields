// Custom geometry: a cross-section written in the geometry text format.
//
// An edge-coupled stripline pair between a core and a prepreg of different
// permittivity. The script
//   1. finds the trace spacing for 85 ohm differential impedance with the fast
//      quasi-static solver, changing the parameter `s` of the text,
//   2. checks the result with the full-wave solver and trapezoidal (etched) traces,
//      which only the full-wave solver can mesh.
//
// Run: node examples/02_custom_geometry.mjs

import { createLine } from 'js-2d-fields';

// Lengths in the declared units, parameters usable in every expression. `bounds` lists
// the left, right, top and bottom walls. mirror=1 adds the image about x = 0 with the
// opposite polarity, which makes the pair.
const geometry = `
units um
w = 100; s = 120; t = 18; h1 = 90; h2 = 110; etch = 0
bounds open open gnd gnd

diel  x=-inf y=0  w=inf h=h1 er=3.6 tand=0.004    # core
diel  x=-inf y=h1 w=inf h=h2 er=3.2 tand=0.006    # prepreg
sig+ trap x=s/2 y=h1 w=w h=t angle=etch mirror=1
`;

const freq = 10e9;
const target = 85;

// Differential impedance at a spacing. `overrides` replaces parameter values of the
// text without editing it.
async function zdiff(s, extra = {}) {
    const line = createLine({ type: 'custom', geometry, overrides: { s, ...extra.overrides }, backend: extra.backend ?? 'quasistatic' });
    const r = await line.solve(freq);
    return { z: r.Z_diff, result: r, line };
}

// ---------------------------------------------------------------- spacing for the target

// Z_diff rises with the spacing: bisect on it.
let lo = 40, hi = 400;
for (let i = 0; i < 12; i++) {
    const mid = Math.sqrt(lo * hi);
    const { z } = await zdiff(mid);
    console.log(`  s = ${mid.toFixed(1).padStart(6)} um   Z_diff = ${z.toFixed(2)} ohm`);
    if (z < target) lo = mid; else hi = mid;
    if (Math.abs(z - target) < 0.05) break;
}
const s = Math.round(Math.sqrt(lo * hi));
console.log(`Spacing for ${target} ohm (rectangular traces, quasi-static): ${s} um\n`);

// ---------------------------------------------------------------- full-wave check, etched traces

for (const etch of [0, 15]) {
    const { result, line } = await zdiff(s, { backend: 'fullwave', overrides: { etch } });
    console.log(`Full-wave, etch angle ${etch} deg: Z_diff ${result.Z_diff.toFixed(2)} ohm, Z_common ${result.Z_common.toFixed(2)} ohm`);
    for (const m of result.modes) {
        console.log(`  ${m.mode.padEnd(4)} Z0 ${m.Z0.toFixed(2)} ohm, eps_eff ${m.eps_eff.toFixed(3)}, ` +
            `${m.alpha_c.toFixed(2)} + ${m.alpha_d.toFixed(2)} dB/m (conductor + dielectric)`);
    }
    for (const w of line.warnings) console.log(`  warning: ${w.message}`);
}
