// Basic use: define a line with createLine and read its parameters.
//
// createLine takes the line type, its geometry and materials in SI units, and returns
// a line. Nothing is solved until a call asks for a result:
//   line.solve(f)    line parameters at one frequency
//   line.sweep(...)  line parameters over a frequency range, and S-parameters from them
// A line keeps its mesh solve, so further calls at or below the highest frequency
// solved so far are fast.
//
// Run: node examples/01_basic_lines.mjs

import { createLine } from 'js-2d-fields';

// ---------------------------------------------------------------- microstrip

const msParams = {
    type: 'microstrip',
    w: 0.35e-3,         // trace width
    h: 0.21e-3,         // substrate height
    t: 35e-6,           // trace thickness
    er: 4.4,
    tand: 0.02,
    sigma: 5.8e7,       // conductor conductivity
    rq: 0.5e-6,         // surface roughness, rms
};
const ms = createLine(msParams);

// The first solve refines the mesh. `info` describes it.
const top = await ms.solve(20e9);
const mesh = top.info.mesh, cert = top.info.certificate;
console.log(`Microstrip mesh: ${mesh.nx} x ${mesh.ny} nodes, ` +
    `estimated error ${(100 * cert.error).toFixed(2)} % (${cert.pass ? 'within' : 'above'} tolerance)`);

console.log('  f (GHz)    Z0 (ohm)   eps_eff   loss (dB/m)   R (ohm/m)   L (nH/m)   G (mS/m)   C (pF/m)');
for (const f of [0.1e9, 1e9, 5e9, 10e9, 20e9]) {
    const m = (await ms.solve(f)).modes[0], { R, L, G, C } = m.RLGC;
    console.log(`  ${(f / 1e9).toFixed(1).padStart(7)}   ${m.Z0.toFixed(2).padStart(9)}   ${m.eps_eff.toFixed(3).padStart(7)}   ` +
        `${(m.alpha_c + m.alpha_d).toFixed(2).padStart(11)}   ${R.toFixed(2).padStart(9)}   ${(L * 1e9).toFixed(1).padStart(8)}   ` +
        `${(G * 1e3).toFixed(2).padStart(8)}   ${(C * 1e12).toFixed(2).padStart(8)}`);
}

// S-parameters of a 50 mm line, referenced to 50 ohm, from a sweep.
const sweep = await ms.sweep({ fMin: 1e9, fMax: 20e9, points: 20 });
const S = sweep.sparameters({ length: 0.05, zRef: 50 });
const dB = (z) => 20 * Math.log10(Math.hypot(z.re, z.im));
const i10 = S.freqs.findIndex(f => f >= 10e9);
console.log(`50 mm at ${S.freqs[i10] / 1e9} GHz: S11 ${dB(S.S11[i10]).toFixed(1)} dB, S21 ${dB(S.S21[i10]).toFixed(2)} dB\n`);

// ---------------------------------------------------------------- differential GCPW

// A differential line has two modes. The result adds the differential and common-mode
// impedances and the 2x2 per-unit-length matrices of the two traces.
const cpw = createLine({
    type: 'diff_gcpw',
    w: 0.15e-3,
    trace_spacing: 0.15e-3,   // edge to edge
    gap: 0.2e-3,              // trace to coplanar ground
    via_gap: 0.3e-3,          // coplanar ground edge to the via fence
    h: 0.2e-3,
    t: 35e-6,
    er: 3.5,
    tand: 0.004,
});
const r = await cpw.solve(20e9);
console.log(`Differential GCPW at 20 GHz: Z_diff ${r.Z_diff.toFixed(2)} ohm, Z_common ${r.Z_common.toFixed(2)} ohm`);
for (const m of r.modes) {
    console.log(`  ${m.mode.padEnd(4)} mode: Z0 ${m.Z0.toFixed(2)} ohm, eps_eff ${m.eps_eff.toFixed(3)}, ${(m.alpha_c + m.alpha_d).toFixed(2)} dB/m`);
}
console.log();

// ---------------------------------------------------------------- full-wave

// backend: 'fullwave' solves the same line with the triangular full-wave solver, which
// adds dispersion and a more accurate conductor loss. Its meshing and eigensolver WASM
// modules load on first use.
const fw = await createLine({ ...msParams, backend: 'fullwave' }).solve(20e9);
console.log(`Microstrip at 20 GHz: quasi-static Z0 ${top.modes[0].Z0.toFixed(2)} ohm, eps_eff ${top.modes[0].eps_eff.toFixed(3)}; ` +
    `full-wave Z0 ${fw.modes[0].Z0.toFixed(2)} ohm, eps_eff ${fw.modes[0].eps_eff.toFixed(3)}`);

// Round conductors always use the full-wave solver.
const coax = createLine({ type: 'coax', coax_d: 0.91e-3, coax_D: 2.98e-3, coax_er: 2.1, coax_tand: 0.0004, coax_sigma: 5.8e7 });
const cm = (await coax.solve(20e9)).modes[0];
const analytic = 59.96 / Math.sqrt(2.1) * Math.log(2.98 / 0.91);
console.log(`Coax at 20 GHz: Z0 ${cm.Z0.toFixed(2)} ohm (ideal ${analytic.toFixed(2)} ohm), ${(cm.alpha_c + cm.alpha_d).toFixed(2)} dB/m`);
