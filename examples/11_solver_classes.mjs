// Solver classes, used directly.
//
// createLine (example 01) is the normal way to define a line. The classes under it are
// the low-level interface, for scripts that need control over each step: one class per
// line family, constructed from SI geometry and materials. A solve is two steps:
//   solve_adaptive()         refines the mesh at the solver's frequency (set it to the
//                            highest frequency of interest) and returns that solve
//   computeAtFrequency(f, r) line parameters at another frequency on the same mesh
//
// Run: node examples/11_solver_classes.mjs

import { MicrostripSolver, GroundedCPWSolver2D, CoaxSolver, computeSParamsSingleEnded } from 'js-2d-fields';

const fMax = 20e9;

// ---------------------------------------------------------------- microstrip

const ms = new MicrostripSolver({
    trace_width: 0.35e-3,
    substrate_height: 0.21e-3,
    trace_thickness: 35e-6,
    epsilon_r: 4.4,
    tan_delta: 0.02,
    sigma_cond: 5.8e7,
    rq: 0.5e-6,              // surface roughness, rms
    freq: fMax,
});
// Frequency-dependent permittivity (Djordjevic-Sarkar), referenced to 1 GHz.
ms.use_causal_materials = true;

const mesh = await ms.solve_adaptive({ energy_tol: 0.01, certify: true });
const cert = ms.certification;
console.log(`Microstrip mesh: ${ms.x.length} x ${ms.y.length} nodes, ` +
    `estimated error ${(100 * cert.err).toFixed(2)} % (${cert.pass ? 'within' : 'above'} tolerance)`);

console.log('  f (GHz)    Z0 (ohm)   eps_eff   loss (dB/m)   R (ohm/m)   L (nH/m)   G (mS/m)   C (pF/m)');
for (const f of [0.1e9, 1e9, 5e9, 10e9, 20e9]) {
    const r = await ms.computeAtFrequency(f, mesh);
    const m = r.modes[0], { R, L, G, C } = m.RLGC;
    console.log(`  ${(f / 1e9).toFixed(1).padStart(7)}   ${m.Z0.toFixed(2).padStart(9)}   ${m.eps_eff.toFixed(3).padStart(7)}   ` +
        `${m.alpha_total.toFixed(2).padStart(11)}   ${R.toFixed(2).padStart(9)}   ${(L * 1e9).toFixed(1).padStart(8)}   ` +
        `${(G * 1e3).toFixed(2).padStart(8)}   ${(C * 1e12).toFixed(2).padStart(8)}`);
}

// S-parameters of a 50 mm line at 10 GHz from the RLGC values.
const at10 = await ms.computeAtFrequency(10e9, mesh);
const S = computeSParamsSingleEnded(10e9, at10.modes[0].RLGC, 0.05, 50);
const dB = (z) => 20 * Math.log10(Math.hypot(z.re, z.im));
console.log(`50 mm at 10 GHz: S11 ${dB(S.S11).toFixed(1)} dB, S21 ${dB(S.S21).toFixed(2)} dB\n`);

// ---------------------------------------------------------------- differential GCPW

// A differential line has two modes. The result adds the differential and common-mode
// impedances and the 2x2 per-unit-length matrices of the two traces.
const cpw = new GroundedCPWSolver2D({
    trace_width: 0.15e-3,
    trace_spacing: 0.15e-3,   // makes the line differential
    gap: 0.2e-3,              // trace to coplanar ground
    via_gap: 0.3e-3,          // coplanar ground edge to the via fence
    substrate_height: 0.2e-3,
    trace_thickness: 35e-6,
    epsilon_r: 3.5,
    tan_delta: 0.004,
    sigma_cond: 5.8e7,
    freq: fMax,
});
const cpwResult = await cpw.solve_adaptive({ energy_tol: 0.01 });
console.log(`Differential GCPW at ${fMax / 1e9} GHz: Z_diff ${cpwResult.Z_diff.toFixed(2)} ohm, ` +
    `Z_common ${cpwResult.Z_common.toFixed(2)} ohm`);
for (const m of cpwResult.modes) {
    console.log(`  ${m.mode.padEnd(4)} mode: Z0 ${m.Z0.toFixed(2)} ohm, eps_eff ${m.eps_eff.toFixed(3)}, ${m.alpha_total.toFixed(2)} dB/m`);
}
console.log();

// ---------------------------------------------------------------- coax (full-wave only)

// Round conductors need the triangular full-wave backend. Its meshing and eigensolver
// WASM modules load on first use.
const coax = new CoaxSolver({
    inner_diameter: 0.91e-3,
    dielectric_diameter: 2.98e-3,
    epsilon_r: 2.1,
    tan_delta: 0.0004,
    sigma_cond: 5.8e7,
    freq: fMax,
});
const coaxResult = await coax.solve_adaptive({ energy_tol: 0.01 });
const cm = coaxResult.modes[0];
const analytic = 59.96 / Math.sqrt(2.1) * Math.log(2.98 / 0.91);
console.log(`Coax at ${fMax / 1e9} GHz: Z0 ${cm.Z0.toFixed(2)} ohm (ideal ${analytic.toFixed(2)} ohm), ${cm.alpha_total.toFixed(2)} dB/m`);
