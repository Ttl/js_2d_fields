// Propagating modes: the modes of a cross-section at one frequency, their fields, and
// the dispersion of each mode over a frequency range.
//
// Run: node examples/05_modes.mjs

import fs from 'fs';
import { createLine, linspace } from 'js-2d-fields';
import { plotMode } from 'js-2d-fields/render';

// Columns { name: array, ... } of one length as a CSV file.
function writeCsv(file, columns) {
    const names = Object.keys(columns);
    const rows = Array.from(columns[names[0]], (_, i) => names.map(k => columns[k][i]).join(','));
    fs.writeFileSync(file, [names.join(','), ...rows].join('\n') + '\n');
}

const out = new URL('./out/modes/', import.meta.url).pathname;
fs.mkdirSync(out, { recursive: true });

// ---------------------------------------------------------------- microstrip at 60 GHz

// A wide microstrip on a thick substrate carries a higher-order mode next to the
// quasi-TEM one at millimetre waves.
const ms = createLine({ type: 'microstrip', backend: 'fullwave', w: 1.2e-3, h: 0.5e-3, t: 35e-6, er: 9.8, tand: 0.001 });

const at60 = await ms.modes(60e9, { count: 6 });
console.log(`Microstrip at 60 GHz: ${at60.modes.length} propagating modes on ${at60.nTris} triangles`);
for (const m of at60.modes) {
    console.log(`  #${m.idx}  eps_eff ${m.eps_eff.toFixed(4)}  ${m.parity ?? ''}  ` +
        `loss ${m.alpha_c.toFixed(1)} + ${m.alpha_d.toFixed(1)} dB/m  ${m.status === 'continuum' ? '(substrate continuum)' : ''}`);
}

// Field of each mode, |E| on the triangles of the mesh over the solved domain.
// at60.field(idx) holds the numbers: { mesh: { tris, E } }.
for (const m of at60.modes) plotMode(at60, m.idx, { range: 40 }).save(`${out}microstrip_mode${m.idx}.png`);

// Dispersion: the modes tracked over frequency. A track is one mode, with null where it
// does not propagate. Status 'continuum' marks substrate modes of the open domain,
// which are not guided by the trace.
// The sweep is the slow part of this script (about 40 s): every mode asked for is tracked
// through the substrate continuum of the open domain. count: 2 follows the two guided modes.
const freqs = linspace(5e9, 50e9, 91);
const disp = await ms.modeSweep(freqs, { count: 2 });
console.log(`Mode sweep: ${disp.tracks.length} modes, ${disp.anchors.length} full solves for ${freqs.length} points`);
const columns = { freq_hz: freqs };
disp.tracks.forEach((tr, i) => {
    const first = tr.eps.findIndex(e => e !== null);
    console.log(`  track ${i} (${tr.parity ?? 'no symmetry'}, ${tr.status}): propagates from ${(freqs[first] / 1e9).toFixed(1)} GHz`);
    columns[`eps_eff_${i}`] = tr.eps.map(e => e ?? '');
    columns[`alpha_db_m_${i}`] = tr.eps.map((e, k) => e === null ? '' : tr.alpha_c[k] + tr.alpha_d[k]);
});
writeCsv(out + 'microstrip_dispersion.csv', columns);

// ---------------------------------------------------------------- rectangular waveguide

// WR-10. Modes below cutoff are not listed, so the count grows with frequency.
const wg = createLine({ type: 'rect_waveguide', wg_a: 2.54e-3, wg_b: 1.27e-3, wg_sigma: 5.8e7 });
for (const f of [75e9, 110e9, 140e9]) {
    const r = await wg.modes(f, { count: 6 });
    const c0 = 299792458;
    console.log(`WR-10 at ${f / 1e9} GHz: ` + r.modes.map(m =>
        `eps_eff ${m.eps_eff.toFixed(3)} (cutoff ${(f * Math.sqrt(1 - m.eps_eff) / 1e9).toFixed(1)} GHz)`).join(', ')
        + `, TE10 guide wavelength ${(c0 / f / Math.sqrt(r.modes[0].eps_eff) * 1e3).toFixed(2)} mm`);
}
console.log(`Wrote ${out}`);
