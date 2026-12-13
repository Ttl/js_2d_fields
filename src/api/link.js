// A link: a length of a line between a driver and a termination, run in the time
// domain. The line model (line parameters from DC to the bandwidth a stimulus needs) is
// solved on first use and kept; a stimulus that needs more bandwidth solves it again,
// since the top frequency sizes the mesh.
import { InterpolatingSweep } from '../interpolating_sweep.js';
import { channelTableFromRows, channelLowFreq, logGrid } from '../eye/channel_grid.js';
import { loadFFT } from '../eye/fft.js';
import { simulateLink } from '../eye/transient.js';
import { requiredBandwidth } from '../eye/stimulus.js';
import { patternBits } from '../eye/pattern.js';
import { PACKAGES } from '../eye/network.js';
import { PCIE_PRESETS, firFromPresetDb } from '../eye/eq.js';

const TABLE_PER_DECADE = 40;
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
        const dc = await solver.computeAtFrequency(0, cached);
        const fLow = channelLowFreq(fNeed, length);
        const sw = new InterpolatingSweep(solver, cached, { tolerance });
        const n = await sw.run(fLow, fNeed, { shouldStop });
        if (shouldStop && shouldStop()) throw new DOMException('The solve was aborted.', 'AbortError');
        const warnings = report([...(cached.warnings || []), ...(dc.warnings || []), ...(sw.warnings || [])]);
        ch = { table: channelTableFromRows([{ freq: 0, result: dc }, ...sw.buildResults(logGrid(fLow, fNeed, TABLE_PER_DECADE))]),
            fMax: fNeed, solves: n + 1, warnings };
        return ch;
    };
    const run = async (stimulus, extra = {}) => {
        const fNeed = Math.max(requiredBandwidth(stimulus), fMax || 0);
        const { table } = await channel(fNeed);
        fftPromise ??= loadFFT();
        const r = simulateLink(table, { length, network, stimulus, samplesPerEdge: extra.samplesPerEdge ?? 16, span: extra.span ?? 0,
            causal, txEq: extra.txEq ?? null, rxEq: extra.rxEq ?? null, statEye: extra.statEye ?? null }, await fftPromise);
        r.metrics = r.metrics.list ?? r.metrics;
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
            if (o.txEq?.auto) txEq = { auto: true };
            else if (o.txEq?.preset) {
                if (!PCIE_PRESETS[o.txEq.preset]) throw new TypeError(`Unknown TX preset "${o.txEq.preset}".`);
                stimulus.fir = firFromPresetDb(...PCIE_PRESETS[o.txEq.preset]); txEq = { name: o.txEq.preset };
            } else if (o.txEq) { stimulus.fir = firFromPresetDb(o.txEq.preshoot ?? 0, o.txEq.deemphasis ?? 0); txEq = { name: null }; }
            return run(stimulus, { ...o, txEq, rxEq: o.rxEq ?? { dfeTaps: 0 } });
        },
    };
}

// Interface presets: { network, pattern } to spread into line.link() and link.pattern().
const pcie = (bitRate, tr, [rj, djdd, pwRj, pwDj], [eh, ew], tx, rxPkg, extra) => ({
    network: { driver: { type: 'voltage', rs: 50 }, termination: { type: 'r', rt: 50 }, tx: { ac: true, c: 220e-9 },
        padTx: PACKAGES[tx].pad, padRx: PACKAGES[rxPkg].pad, pkgTx: { ...PACKAGES[tx].model }, pkgRx: { ...PACKAGES[rxPkg].model } },
    pattern: { bitRate, pattern: 'prbs15', vLow: 0, vHigh: 0.804, tr, tf: tr, edgeDef: '10-90', shape: 'gauss',
        jitter: { rj, djdd, pwRj, pwDj }, txEq: { auto: true }, statEye: { ber: 1e-12, offsets: [-0.1, -0.05, 0, 0.05, 0.1], mask: { eh, ew } }, ...extra },
});
const PRESETS = {
    pcie5: () => pcie(32e9, 10.94e-12, [0.276e-12, 1.875e-12, 0.27e-12, 2.5e-12], [15e-3, 0.3], 'pcie32Root', 'pcie32NonRoot', {
        rxEq: { ctle: { auto: true, adcMin: -15, adcMax: -5, order: 2, fz1: 450e6, fp2: 9.5e9, fp3: 28e9 }, dfeTaps: 3, dfeLimits: [{ rel: 0.8 }, 20e-3, 20e-3] } }),
};

export function linkPreset(name) {
    if (!PRESETS[name]) throw new TypeError(`Unknown link preset "${name}". Available: ${Object.keys(PRESETS).join(', ')}.`);
    return PRESETS[name]();
}
