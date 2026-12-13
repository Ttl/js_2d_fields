// Time domain: a clock on a differential pair.
//
// A 156.25 MHz LVPECL-style clock into a 200 mm pair with 50 ohm to V_TT at the
// receiver, in the periodic steady state, and the start-up of a 2 GHz clock as a burst
// of cycles from rest.
//
// Run: node examples/07_time_domain_clock.mjs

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

const pair = createLine({
    type: 'diff_stripline',
    w: 0.1e-3, trace_spacing: 0.15e-3, t: 18e-6,
    h: 0.12e-3, er: 3.6, tand: 0.004,                    // below the traces
    stripline_top_h: 0.15e-3, er_top: 3.4, tand_top: 0.005, // above them
    sigma: 5.8e7, rq: 0.3e-6,
});

const link = pair.link({
    length: 0.2,
    driver: { type: 'voltage', rs: 7 },
    termination: { type: 'vtt', rt: 50, vtt: 1.3 },
});

// ---------------------------------------------------------------- steady state

// One period of the periodic response: no start-up transient, AC coupling and slow
// settling already at their final state.
const steady = await link.clock({
    freq: 156.25e6, duty: 0.5,
    vLow: 1.6, vHigh: 2.4,
    tr: 200e-12, tf: 200e-12,
    mode: 'steady',
    // Transmitter jitter (s): random rms and dual-Dirac peak to peak.
    jitter: { rj: 1e-12, djdd: 5e-12 },
});
console.log(`Steady-state clock, period ${(steady.period * 1e9).toFixed(3)} ns:`);
for (const m of steady.metrics) console.log(`  ${m.label}: ${m.text}`);
for (const w of steady.warnings) console.log(`  warning: ${w}`);

// A pair has both legs and the derived differential and common-mode traces.
writeCsv(out + 'clock_steady.csv', {
    time_s: steady.t,
    rx_p: steady.traces.rxP,
    rx_n: steady.traces.rxN,
    rx_diff: steady.traces.rxDiff,
    rx_cm: steady.traces.rxCM,
    tx_diff: steady.traces.txDiff,
});

// ---------------------------------------------------------------- burst from rest

const burst = await link.clock({
    freq: 2e9, duty: 0.5,
    vLow: 1.6, vHigh: 2.4,
    tr: 60e-12, tf: 60e-12,
    mode: 'burst', cycles: 12,
});
console.log(`Burst of 12 cycles at 2 GHz (${burst.t.length} samples):`);
for (const m of burst.metrics) console.log(`  ${m.label}: ${m.text}`);
writeCsv(out + 'clock_burst.csv', { time_s: burst.t, rx_diff: burst.traces.rxDiff, tx_diff: burst.traces.txDiff });

// The link keeps its line model between runs and solves the line again only when a
// stimulus needs more bandwidth than the model has (the top frequency sizes the mesh).
// Passing fMax to pair.link() solves it once for every run.
console.log(`Line model to ${(link.channel.fMax / 1e9).toFixed(1)} GHz from ${link.channel.solves} exact solves. Wrote ${out}`);
