// PCI Express 32 GT/s (Gen5) channel: statistical eye and bit error ratio.
//
// A differential pair between the behavioral transmitter and receiver of the base
// specification: die pad capacitances and package models at both ends, 220 nF AC
// coupling, transmitter jitter, the transmitter preset and the receiver CTLE gain
// chosen for the best eye, and a 3-tap DFE. The statistical eye gives the eye opening
// at a bit error ratio of 1e-12, which no simulated bit sequence can reach.
//
// Writes the statistical eye as a PNG with its BER contours, the bathtub curves as
// CSV, and the eye of the simulated PRBS15 waveform as a second PNG.
//
// Run: node examples/08_pcie_stat_eye.mjs

import fs from 'fs';
import { createLine, linkPreset } from 'js-2d-fields';
import { canvas, drawGrid, drawContour, drawLine, writePng, writeCsv, scale, COLORMAPS } from './lib/png.mjs';

const out = new URL('./out/pcie/', import.meta.url).pathname;
fs.mkdirSync(out, { recursive: true });

// ---------------------------------------------------------------- the line

// 85 ohm stripline pair in a low-loss laminate with smooth copper.
const pair = createLine({
    type: 'diff_stripline',
    w: 0.11e-3, trace_spacing: 0.14e-3, t: 18e-6,
    h: 0.11e-3, er: 3.3, tand: 0.002,
    stripline_top_h: 0.13e-3, er_top: 3.3, tand_top: 0.002,
    sigma: 5.8e7, rq: 0.2e-6,
});

// ---------------------------------------------------------------- the link

// The preset holds the link in SI units: preset.network (driver, pads, packages, AC
// coupling, termination) and preset.pattern (bit rate, edges, jitter, equalization,
// statistical eye settings and the eye mask). Every value can be replaced.
const preset = linkPreset('pcie5');
const link = pair.link({ length: 0.25, ...preset.network });

const r = await link.pattern({
    ...preset.pattern,
    // 32 Gb/s, PRBS15, Gaussian edges of 10.94 ps, and the jitter of the specification:
    //   jitter: { rj: 0.276e-12, djdd: 1.875e-12, pwRj: 0.27e-12, pwDj: 2.5e-12 }
    // Transmitter: the best of the presets P0..P10. A fixed one: txEq: { preset: 'P7' }.
    txEq: { auto: true },
    // Receiver: 2nd-order CTLE with the DC gain chosen from -15 to -5 dB, and a 3-tap
    // DFE whose first tap is limited to 0.8 of the cursor and the others to 20 mV.
    rxEq: {
        ctle: { auto: true, adcMin: -15, adcMax: -5, order: 2, fz1: 450e6, fp2: 9.5e9, fp3: 28e9 },
        dfeTaps: 3,
        dfeLimits: [{ rel: 0.8 }, 20e-3, 20e-3],
    },
    statEye: {
        ber: 1e-12,
        // Sample points tried, in UI from the mean UI centre.
        offsets: [-0.3, -0.25, -0.2, -0.15, -0.1, -0.05, 0],
        // Minimum eye height (V) and width (UI) at the target BER.
        mask: { eh: 15e-3, ew: 0.3 },
    },
});

console.log(`PCIe 32 GT/s over ${link.length * 1e3} mm, line model to ${(r.fTop / 1e9).toFixed(0)} GHz:`);
for (const m of r.metrics) console.log(`  ${m.label}: ${m.value}`);
for (const w of r.warnings) console.log(`  warning: ${w}`);

// ---------------------------------------------------------------- numbers

const se = r.statEye;
const eq = r.eqChoice;
console.log(`\nEqualization: TX ${eq.firName} (taps ${eq.fir.map(c => c.toFixed(3)).join(' / ')}), CTLE ${eq.adc} dB, ` +
    `DFE ${eq.dfe.map(v => (v * 1e3).toFixed(1) + ' mV').join(', ')}`);
console.log(`Eye at BER ${se.ber}: height ${(se.height * 1e3).toFixed(1)} mV, width ${se.width.toFixed(3)} UI ` +
    `(${(se.width * se.ui * 1e12).toFixed(2)} ps)`);
console.log(`BER at the sample point: ${se.berSample < 1e-30 ? '< 1e-30' : se.berSample.toExponential(1)}`);
if (se.mask) {
    console.log(`Mask ${se.mask.pass ? 'pass' : 'fail'}: height margin ${(se.mask.ehMargin * 1e3).toFixed(1)} mV, ` +
        `width margin ${se.mask.ewMargin.toFixed(3)} UI`);
}

// ---------------------------------------------------------------- statistical eye plot

// se.plot: probability density and BER on a grid over 2 UI (x, the eye centre at 1 UI)
// and voltage (y). density[row][column] is log10 of the probability, null where it is
// zero; logBer[row][column] is log10 of the BER of a decision at that time and level.
const { x, y, density, logBer } = se.plot;
const lt = Math.log10(se.ber);
const c = canvas({ x0: 0, x1: 2, y0: y[0], y1: y[y.length - 1], width: 1000, height: 640, background: [10, 14, 32] });
drawGrid(c, x, y, density, { colormap: COLORMAPS.eye, norm: scale({ min: lt - 4, max: 0 }) });
// BER contours every three decades, the target BER in white.
for (let e = -3; e > lt + 1e-9; e -= 3) drawContour(c, x, y, logBer, e, [159, 183, 217]);
drawContour(c, x, y, logBer, lt, [255, 255, 255]);
// Eye height at the sample point and eye width at the threshold.
const xs = 1 - se.centre;
if (se.height > 0) drawLine(c, xs, se.sampleBottom, xs, se.sampleTop, [74, 222, 128]);
if (se.width > 0) drawLine(c, xs + se.widthLeft, se.thr, xs + se.widthRight, se.thr, [74, 222, 128]);
writePng(out + 'stat_eye.png', c);

// ---------------------------------------------------------------- bathtub curves

// Timing bathtub: BER against the sampling time at the decision threshold. Voltage
// bathtub: BER against the decision level at the sample point.
const nearest = (a, v) => a.reduce((best, q, i) => Math.abs(q - v) < Math.abs(a[best] - v) ? i : best, 0);
const rowThr = nearest(y, se.thr), colSample = nearest(x, xs);
writeCsv(out + 'bathtub_time.csv', {
    time_ui: x.map(v => v - xs),
    log10_ber: logBer[rowThr],
});
writeCsv(out + 'bathtub_voltage.csv', {
    level_v: y,
    log10_ber: logBer.map(row => row[colSample]),
});

// Eye opening at other BER targets, from the timing bathtub.
const tub = logBer[rowThr];
for (const e of [-6, -9, -12, -15]) {
    let l = colSample, rgt = colSample;
    while (l > 0 && tub[l - 1] < e) l--;
    while (rgt < x.length - 1 && tub[rgt + 1] < e) rgt++;
    const open = tub[colSample] < e ? x[rgt] - x[l] : 0;
    console.log(`  eye width at BER 1e${e}: ${open.toFixed(3)} UI (to the plot resolution of ${(x[1] - x[0]).toFixed(4)} UI)`);
}

// ---------------------------------------------------------------- simulated eye

// The eye of the simulated bits after the receiver equalizer: a histogram of the
// PRBS15 waveform folded over 2 UI. It shows the 32767 simulated bits with one draw of
// the jitter, the statistical eye the tails beyond them.
const hist = r.eyeHist;
const img = canvas({ x0: 0, x1: hist.tBins, y0: 0, y1: hist.vBins, width: 1000, height: 640, background: [10, 14, 32] });
let peak = 0;
for (const v of hist.counts) peak = Math.max(peak, v);
const rows = Array.from({ length: hist.vBins }, (_, j) =>
    Array.from({ length: hist.tBins }, (_, i) => { const v = hist.counts[j * hist.tBins + i]; return v > 0 ? Math.log10(v / peak) : null; }));
drawGrid(img, Array.from({ length: hist.tBins }, (_, i) => i + 0.5), Array.from({ length: hist.vBins }, (_, j) => j + 0.5), rows,
    { colormap: COLORMAPS.eye, norm: scale({ min: -3, max: 0 }) });
writePng(out + 'eye.png', img);

// The first bits of the waveform at the receiver.
writeCsv(out + 'waveform.csv', { time_s: r.t, rx_diff: r.traces.rxDiff, tx_diff: r.traces.txDiff });
console.log(`Wrote ${out}`);
