// A link: a length of a line between a driver and a termination, run in the time
// domain. The line model (line parameters from DC to the bandwidth a stimulus needs) is
// solved on first use and kept; a stimulus that needs more bandwidth solves it again,
// since the top frequency sizes the mesh.
import { channelTableFromRows } from '../eye/channel_grid.js';
import { runChannelSweep } from './run_sweep.js';
import { loadFFT } from '../eye/fft.js';
import { simulateLink } from '../eye/transient.js';
import { requiredBandwidth } from '../eye/stimulus.js';
import { patternBits, PRBS_TRUNCATED } from '../eye/pattern.js';
import { PCIE_PRESETS, REDUCED_SWING_PRESETS, firFromPresetDb } from '../eye/eq.js';
import { PRESETS, presetConfig } from '../eye/config.js';

let fftPromise = null;

export function makeLink({ make, adaptive, shouldStop, report, causal }, cfg) {
    const { length, driver = {}, termination = { type: 'r', rt: 50 }, padTx = 0, padRx = 0, pkgTx = null, pkgRx = null,
        tx = { ac: false }, rx = { ac: false }, fMax = null, tolerance = 0.005 } = cfg;
    if (!(length > 0)) throw new TypeError('A link needs a length in metres: { length }.');
    const network = { driver: driver.type ?? 'voltage', rs: driver.rs ?? 50, rout: driver.rout ?? 0, vcm: driver.vcm ?? 0,
        padTx, padRx, pkgTx, pkgRx, tx, rx, term: { loc: 'die', ...termination } };
    let ch = null;   // { table, fMax, solves, warnings }
    const channel = async (fNeed) => {
        if (ch && ch.fMax >= fNeed) return ch;
        const solver = make(fNeed);
        if (solver.allow_dc === false) throw new Error(solver.dc_block_reason || 'This line type does not propagate at DC.');
        solver.plot_freq_target = fNeed;
        solver.ensure_mesh();
        const cached = await solver.solve_adaptive({ ...adaptive, certify: false, shouldStop });
        const sw = await runChannelSweep(solver, cached, { fNeed, length, tolerance, shouldStop });
        if (sw.stopped) throw new DOMException('The solve was aborted.', 'AbortError');
        const warnings = report([...(cached.warnings || []), ...sw.warnings]);
        ch = { table: channelTableFromRows(sw.rows), fMax: fNeed, solves: sw.solves, warnings };
        return ch;
    };
    const run = async (stimulus, extra = {}) => {
        const fNeed = Math.max(requiredBandwidth(stimulus), fMax || 0);
        const { table } = await channel(fNeed);
        fftPromise ??= loadFFT();
        const r = simulateLink(table, { length, network, stimulus, samplesPerEdge: extra.samplesPerEdge ?? 16, span: extra.span ?? 0,
            causal, txEq: extra.txEq ?? null, rxEq: extra.rxEq ?? null, statEye: extra.statEye ?? null }, await fftPromise);
        // value: the number in SI units (an array for a metric of several quantities),
        // null for a metric that is only text. text: as the app shows it.
        r.metrics = (r.metrics.list ?? r.metrics).map(m => ({ label: m.label, value: m.num ?? null, unit: m.unit ?? null, text: m.value, note: m.note ?? null }));
        r.metric = (label) => r.metrics.find(m => m.label === label || m.label.startsWith(label)) || null;
        return r;
    };
    const edges = (o) => ({ vLow: o.vLow ?? 0, vHigh: o.vHigh ?? 1, tr: o.tr ?? 35e-12, tf: o.tf ?? o.tr ?? 35e-12,
        edgeDef: o.edgeDef ?? '10-90', shape: o.shape ?? 'rcos', delay: o.delay ?? 0, skew: o.skew ?? 0 });
    const jitter = (j = {}) => ({ rj: j.rj ?? 0, djdd: j.djdd ?? 0, pwRj: j.pwRj ?? 0, pwDj: j.pwDj ?? 0 });
    return {
        length,
        /** The line model of the last run: { table, fMax, solves, warnings }, or null. */
        get channel() { return ch; },
        /** A single pulse of `width`. */
        pulse: (o) => run({ ...edges(o), type: 'pulse', width: o.width }, o),
        /** A single edge. */
        step: (o) => run({ ...edges(o), type: 'step' }, o),
        /** A clock: mode 'steady' (periodic steady state, with jitter) or 'burst' (cycles from rest). */
        clock: (o) => run({ ...edges(o), type: 'clock', clockFreq: o.freq, duty: o.duty ?? 0.5, steady: (o.mode ?? 'steady') === 'steady',
            cycles: o.cycles ?? 8, ...((o.mode ?? 'steady') === 'steady' ? { jitter: jitter(o.jitter) } : {}) }, o),
        /** A bit pattern at bitRate, with TX and RX equalization and the statistical eye. */
        pattern: (o) => {
            const stimulus = { ...edges(o), type: 'pattern', bitRate: o.bitRate, bits: patternBits({ pattern: o.pattern ?? 'prbs7', bits: o.bits, nbits: o.nbits }),
                jitter: jitter(o.jitter) };
            let txEq = null;
            if (o.txEq?.auto) txEq = o.txEq.reducedSwing ? { auto: true, presets: REDUCED_SWING_PRESETS } : { auto: true };
            else if (o.txEq?.preset) {
                if (!PCIE_PRESETS[o.txEq.preset]) throw new TypeError(`Unknown TX preset "${o.txEq.preset}".`);
                stimulus.fir = firFromPresetDb(...PCIE_PRESETS[o.txEq.preset]); txEq = { name: o.txEq.preset };
            } else if (o.txEq) { stimulus.fir = firFromPresetDb(o.txEq.preshoot ?? 0, o.txEq.deemphasis ?? 0); txEq = { name: null }; }
            return run(stimulus, { ...o, txEq, rxEq: o.rxEq ?? { dfeTaps: 0 } });
        },
    };
}

// Interface presets, from the tables the Eye tab of the app fills its inputs from.
export const LINK_PRESETS = Object.keys(PRESETS);

/**
 * Typical values of an interface: { name, differential, network, stimulus, pulse |
 * step | clock | pattern }. Spread `network` into line.link() and pass the stimulus
 * options to the link method named by `stimulus`.
 */
export function linkPreset(name) {
    const p = presetConfig(name);
    if (!p) throw new TypeError(`Unknown link preset "${name}". Available: ${LINK_PRESETS.join(', ')}.`);
    const { network: n, stimulus: s, txEq, rxEq, statEye, samplesPerEdge } = p.config;
    const { term, driver, rs, rout, vcm, ...rest } = n;
    const network = { driver: { type: driver, rs, rout, vcm }, termination: term, ...rest };
    const o = { vLow: s.vLow, vHigh: s.vHigh, tr: s.tr, tf: s.tf, edgeDef: s.edgeDef, shape: s.shape, skew: s.skew, samplesPerEdge };
    if (s.jitter) o.jitter = s.jitter;
    if (s.type === 'pulse') o.width = s.width;
    if (s.type === 'clock') Object.assign(o, { freq: s.clockFreq, duty: s.duty, mode: s.steady ? 'steady' : 'burst', cycles: s.cycles });
    if (s.type === 'pattern') {
        const v = p.values;
        Object.assign(o, { bitRate: s.bitRate, pattern: v['eye-pattern'], rxEq, statEye });
        if (v['eye-pattern'] === 'custom') o.bits = v['eye-bits'];
        if (PRBS_TRUNCATED.has(v['eye-pattern'])) o.nbits = Math.round(parseFloat(v['eye-nbits']));
        const tx = v['eye-txeq'];
        if (tx === 'auto') o.txEq = { auto: true };
        else if (tx === 'auto-rs') o.txEq = { auto: true, reducedSwing: true };
        else if (tx === 'db') o.txEq = { preshoot: parseFloat(v['eye-preshoot']), deemphasis: parseFloat(v['eye-deemph']) };
        else if (PCIE_PRESETS[tx]) o.txEq = { preset: tx };
    }
    return { name, differential: p.differential, network, stimulus: s.type, [s.type]: o };
}
