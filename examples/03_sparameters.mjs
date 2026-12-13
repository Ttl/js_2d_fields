// Frequency sweep and S-parameters.
//
// A single-ended microstrip and a differential pair, swept from DC to 40 GHz with the
// interpolating sweep (exact solves only where the line parameters need them), written
// as Touchstone files and as a CSV of the line parameters.
//
// Run: node examples/03_sparameters.mjs

import fs from 'fs';
import { createLine } from 'js-2d-fields';

// Columns { name: array, ... } of one length as a CSV file.
function writeCsv(file, columns) {
    const names = Object.keys(columns);
    const rows = Array.from(columns[names[0]], (_, i) => names.map(k => columns[k][i]).join(','));
    fs.writeFileSync(file, [names.join(','), ...rows].join('\n') + '\n');
}

const out = new URL('./out/', import.meta.url).pathname;
fs.mkdirSync(out, { recursive: true });

// ---------------------------------------------------------------- single-ended

const ms = createLine({
    type: 'microstrip',
    w: 0.35e-3, h: 0.21e-3, t: 35e-6,
    er: 4.4, tand: 0.02, sigma: 5.8e7, rq: 0.5e-6,
});

// 401 output points from 100 MHz to 40 GHz and a DC point. `tolerance` is the
// interpolation error the sweep accepts between its exact solves.
const sweep = await ms.sweep({ fMin: 0.1e9, fMax: 40e9, points: 401, scale: 'log', dc: true, tolerance: 0.005 });
console.log(`Microstrip: ${sweep.solves} exact solves for ${sweep.freqs.length} points, ` +
    `mesh error estimate ${(100 * sweep.info.certificate.error).toFixed(2)} %`);
for (const w of sweep.warnings) console.log(`  warning: ${w.message}`);

// Columns of the sweep: a quantity of mode 0, one value per frequency.
writeCsv(out + 'microstrip_line.csv', {
    freq_hz: sweep.freqs,
    z0_ohm: sweep.column('Z0'),
    eps_eff: sweep.column('eps_eff'),
    alpha_c_db_m: sweep.column('alpha_c'),
    alpha_d_db_m: sweep.column('alpha_d'),
    r_ohm_m: sweep.column('RLGC.R'),
    l_h_m: sweep.column('RLGC.L'),
    g_s_m: sweep.column('RLGC.G'),
    c_f_m: sweep.column('RLGC.C'),
});

// S-parameters of a 50 mm line referenced to 50 ohm: complex numbers per frequency.
const length = 0.05;
const S = sweep.sparameters({ length, zRef: 50 });
const dB = (z) => 20 * Math.log10(Math.hypot(z.re, z.im));
const i10 = S.freqs.findIndex(f => f >= 10e9);
console.log(`  50 mm at ${(S.freqs[i10] / 1e9).toFixed(2)} GHz: S11 ${dB(S.S11[i10]).toFixed(1)} dB, S21 ${dB(S.S21[i10]).toFixed(2)} dB`);

// The same as a Touchstone file. The DC row is kept: time-domain tools need it.
fs.writeFileSync(out + 'microstrip_50mm.s2p', sweep.touchstone({ length, zRef: 50 }));

// ---------------------------------------------------------------- differential pair

const pair = createLine({
    type: 'diff_microstrip',
    w: 0.12e-3, trace_spacing: 0.15e-3, h: 0.1e-3, t: 18e-6,
    er: 3.4, tand: 0.003, sigma: 5.8e7, rq: 0.3e-6,
    use_sm: true, sm_t_sub: 20e-6, sm_t_trace: 15e-6, sm_t_side: 15e-6, sm_er: 3.5, sm_tand: 0.02,
});
const pairSweep = await pair.sweep({ fMin: 10e6, fMax: 40e9, points: 401, scale: 'log', dc: true });
const at = pairSweep.at(1e9);
console.log(`Pair at 1 GHz: Z_diff ${at.Z_diff.toFixed(2)} ohm, Z_common ${at.Z_common.toFixed(2)} ohm`);

// Four single-ended ports (1, 2 near ends, 3, 4 far ends) and the mixed-mode view.
const S4 = pairSweep.sparameters({ length: 0.1, zRef: 50 });
const nyq = S4.freqs.findIndex(f => f >= 16e9);
console.log(`  100 mm at ${(S4.freqs[nyq] / 1e9).toFixed(1)} GHz: SDD21 ${dB(S4.mixed.SDD21[nyq]).toFixed(2)} dB, ` +
    `SCC21 ${dB(S4.mixed.SCC21[nyq]).toFixed(2)} dB, SDD11 ${dB(S4.mixed.SDD11[nyq]).toFixed(1)} dB`);
fs.writeFileSync(out + 'pair_100mm.s4p', pairSweep.touchstone({ length: 0.1, zRef: 50 }));

writeCsv(out + 'pair_sdd.csv', {
    freq_hz: S4.freqs,
    sdd21_db: S4.mixed.SDD21.map(dB),
    sdd11_db: S4.mixed.SDD11.map(dB),
    scc21_db: S4.mixed.SCC21.map(dB),
});
console.log(`Wrote ${out}`);
