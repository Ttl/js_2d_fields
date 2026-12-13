// Time domain: a single pulse through a lossy line.
//
// A 200 ps pulse from a 50 ohm driver into a 150 mm microstrip, once into a matched
// termination and once into an open end. The line model is solved from DC up to the
// bandwidth the edges need, which the link works out from the stimulus.
//
// Run: node examples/06_time_domain_pulse.mjs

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

const line = createLine({
    type: 'microstrip',
    w: 0.35e-3, h: 0.21e-3, t: 35e-6,
    er: 4.4, tand: 0.02, sigma: 5.8e7, rq: 0.5e-6,
});

const pulse = {
    width: 200e-12,          // between the 50 % points
    vLow: 0, vHigh: 1,       // open-circuit levels of the driver
    tr: 35e-12, tf: 35e-12,  // 10-90 %
    shape: 'rcos',           // edge shape: 'ramp', 'rcos' or 'gauss'
};

for (const [name, termination] of [['matched', { type: 'r', rt: 50 }], ['open', { type: 'open' }]]) {
    // The link: the line of a given length between a driver and a receiver.
    const link = line.link({ length: 0.15, driver: { type: 'voltage', rs: 50 }, termination });
    const r = await link.pulse(pulse);

    console.log(`${name} end (${r.t.length} samples, line model to ${(r.fTop / 1e9).toFixed(1)} GHz):`);
    for (const m of r.metrics) console.log(`  ${m.label}: ${m.text}`);
    for (const w of r.warnings) console.log(`  warning: ${w}`);

    // Traces: 'rx' at the receiver, 'tx' at the driver pin, 'src' the driver EMF. The
    // time window follows the reflections, so each run has its own time axis.
    writeCsv(`${out}pulse_${name}.csv`, { time_s: r.t, src: r.traces.src, tx: r.traces.tx, rx: r.traces.rx });
}
console.log(`Wrote ${out}pulse_matched.csv and ${out}pulse_open.csv`);
