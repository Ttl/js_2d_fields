// Link configuration of the time-domain simulation, without the page: the units of its
// inputs, the configuration read from input values (the Eye tab passes its form, a
// script a plain object), and the interface presets as input values.
import { patternBits, PRBS_TRUNCATED } from './pattern.js';
import { PCIE_PRESETS, REDUCED_SWING_PRESETS, firFromPresetDb } from './eq.js';
import { PACKAGES } from './network.js';

export const UNIT = {
    time: { s: 1, ms: 1e-3, us: 1e-6, 'μs': 1e-6, ns: 1e-9, ps: 1e-12, fs: 1e-15 },
    freq: { hz: 1, khz: 1e3, mhz: 1e6, ghz: 1e9, thz: 1e12 },
    cap: { f: 1, mf: 1e-3, uf: 1e-6, 'μf': 1e-6, nf: 1e-9, pf: 1e-12, ff: 1e-15 },
    ind: { h: 1, mh: 1e-3, uh: 1e-6, 'μh': 1e-6, nh: 1e-9, ph: 1e-12 },
    res: { '': 1, ohm: 1, ohms: 1, 'ω': 1, k: 1e3, kohm: 1e3, 'kω': 1e3 },
    volt: { v: 1, mv: 1e-3 },
    mvolt: { v: 1, mv: 1e-3 },
    cur: { a: 1, ma: 1e-3, ua: 1e-6, 'μa': 1e-6 },
    rate: { 'b/s': 1, bps: 1, 'kb/s': 1e3, kbps: 1e3, 'mb/s': 1e6, mbps: 1e6, 'gb/s': 1e9, gbps: 1e9, 'tb/s': 1e12, tbps: 1e12 },
    pct: { '%': 1 },
    num: {},
};
export const DEFAULT_UNIT = { time: 'ps', freq: 'ghz', cap: 'nf', ind: 'nh', res: 'ohm', volt: 'v', mvolt: 'mv', pct: '%', num: '', rate: 'gb/s', cur: 'ma' };

const LENGTH = { m: 1, mm: 1e-3, um: 1e-6, 'μm': 1e-6, mil: 25.4e-6, in: 25.4e-3 };
function lengthFromText(raw) {
    const m = raw.match(/^([+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)\s*([a-zμ]*)$/i);
    if (!m || !((m[2] || 'mm').toLowerCase() in LENGTH)) return NaN;
    return parseFloat(m[1]) * LENGTH[(m[2] || 'mm').toLowerCase()];
}

// Value of an input text in SI units. Throws with the field label on a bad value.
// A length goes through parseLength (the app's unit parser) when given, else mm.
export function parseQuantityText(text, kind, label, { optional = false, parseLength = null } = {}) {
    const raw = String(text ?? '').trim().replace(/µ/g, 'μ');
    if (!raw) {
        if (optional) return null;
        throw new Error(`${label}: enter a value.`);
    }
    if (kind === 'len') {
        const v = parseLength ? parseLength(raw) : lengthFromText(raw);
        if (!isFinite(v)) throw new Error(`${label}: "${raw}" is not a length.`);
        return v;
    }
    const m = raw.match(/^([+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)\s*([a-zμω%/]*)$/i);
    if (!m) throw new Error(`${label}: "${raw}" is not a number.`);
    const unit = (m[2] || DEFAULT_UNIT[kind]).toLowerCase();
    const table = UNIT[kind];
    if (kind === 'num') {
        if (m[2] && m[2].toLowerCase() !== 'db') throw new Error(`${label}: no unit expected.`);
        return parseFloat(m[1]);
    }
    if (!(unit in table)) throw new Error(`${label}: unknown unit "${m[2]}".`);
    return parseFloat(m[1]) * table[unit];
}

// Package of one side ('tx' or 'rx') from its inputs, null without one.
export function packageFromInputs(parse, inp, x, side) {
    const form = inp.value(`eye-pkg${x}`);
    if (form === 'none') return null;
    const q = (k, kind, label) => parse(`eye-pkg${x}-${k}`, kind, `${side} package ${label}`);
    const p = { form, cpin: q('cpin', 'cap', 'pin capacitance'), r: q('r', 'res', 'DC resistance') };
    if (form === 'rl') return { ...p, l: q('l', 'ind', 'inductance') };
    return { ...p, z0: q('z0', 'res', 'impedance'), delay: q('delay', 'time', 'delay'),
        lossC: q('lossc', 'num', 'conductor loss'), lossD: q('lossd', 'num', 'dielectric loss') };
}

// Input values of a package template (PACKAGES key) on one side, its pad capacitance too.
export function packageInputs(x, name) {
    const { pad, model: m } = PACKAGES[name];
    const num = (v, scale = 1) => `${parseFloat((v * scale).toPrecision(6))}`;
    const out = {
        [`eye-pkg${x}`]: m.form, [`eye-pkg${x}-cpin`]: `${num(m.cpin, 1e12)} pF`, [`eye-pkg${x}-r`]: num(m.r),
        [x === 'tx' ? 'eye-padtx' : 'eye-padrx']: `${num(pad, 1e12)} pF`,
    };
    if (m.form === 'rl') return { ...out, [`eye-pkg${x}-l`]: `${num(m.l, 1e9)} nH` };
    return { ...out, [`eye-pkg${x}-z0`]: num(m.z0), [`eye-pkg${x}-delay`]: `${num(m.delay, 1e12)} ps`,
        [`eye-pkg${x}-lossc`]: num(m.lossC), [`eye-pkg${x}-lossd`]: num(m.lossD) };
}

// The simulation configuration from input values. `inp.value(id)` is the text or select
// value of an input and `inp.checked(id)` the state of a checkbox, by the input ids of
// the Eye tab. diff: the line is a pair. causal: causal dielectric model of the line.
export function configFromInputs(inp, { diff, causal, parseLength = null }) {
    const q = (id, kind, label, opts) => parseQuantityText(inp.value(id), kind, label, { ...opts, parseLength });
    const readPackage = (x, side) => packageFromInputs(q, inp, x, side);
    const type = inp.value('eye-stim');
    const current = inp.value('eye-driver') === 'current';
    // A current-mode leg switches between -I and +I (A instead of V).
    const iout = current ? q('eye-iout', 'cur', 'Output current') : 0;
    if (current && !(iout > 0)) throw new Error('Output current must be positive.');
    const stimulus = {
        type,
        vLow: current ? -iout : q('eye-vlow', 'volt', 'Low level'),
        vHigh: current ? iout : q('eye-vhigh', 'volt', 'High level'),
        tr: q('eye-tr', 'time', 'Rise time'),
        tf: q('eye-tf', 'time', 'Fall time'),
        edgeDef: inp.value('eye-edge-def'),
        shape: inp.value('eye-edge-shape'),
        delay: q('eye-delay', 'time', 'Start delay'),
        skew: diff ? q('eye-skew', 'time', 'P/N skew') : 0,
    };
    if (type === 'pulse') stimulus.width = q('eye-width', 'time', 'Pulse width');
    if (type === 'pattern') {
        stimulus.bitRate = q('eye-bitrate', 'rate', 'Bit rate');
        const pattern = inp.value('eye-pattern');
        let nbits;
        if (PRBS_TRUNCATED.has(pattern)) {
            nbits = Math.round(q('eye-nbits', 'num', 'Bits simulated'));
            if (!(nbits >= 2)) throw new Error('Bits simulated: at least 2.');
        }
        stimulus.bits = patternBits({ pattern, bits: inp.value('eye-bits'), nbits });
    }
    if (type === 'clock') {
        stimulus.clockFreq = q('eye-clock-freq', 'freq', 'Clock frequency');
        stimulus.duty = q('eye-duty', 'num', 'Duty cycle') / 100;
        stimulus.steady = inp.value('eye-clock-mode') === 'steady';
        stimulus.cycles = Math.round(q('eye-cycles', 'num', 'Cycles'));
        if (!stimulus.steady && !(stimulus.cycles >= 1 && stimulus.cycles <= 2000)) {
            throw new Error('Cycles: between 1 and 2000.');
        }
    }
    if (type === 'pattern' || (type === 'clock' && stimulus.steady)) {
        const jitter = { rj: q('eye-rj', 'time', 'Rj'), djdd: q('eye-djdd', 'time', 'DjDD'),
            pwRj: q('eye-pwrj', 'time', 'Pulse-width Rj'), pwDj: q('eye-pwdj', 'time', 'Pulse-width DDj') };
        if (Object.values(jitter).some(x => !(x >= 0))) throw new Error('TX jitter: the values must be zero or positive.');
        stimulus.jitter = jitter;
    }
    const term = { type: inp.value('eye-term'), loc: inp.value('eye-termloc') };
    if (['vtt', 'r', 'rc'].includes(term.type)) term.rt = q('eye-rt', 'res', 'Termination resistance');
    if (term.type === 'vtt') term.vtt = q('eye-vtt', 'volt', 'V_TT');
    if (term.type === 'rc') term.ct = q('eye-ct', 'cap', 'Termination capacitance');
    if (term.type === 'diff') {
        if (!diff) throw new Error('A differential termination needs a differential line.');
        term.rdiff = q('eye-rdiff', 'res', 'Differential termination');
    }
    if (term.type === 'thev') {
        term.rup = q('eye-rup', 'res', 'Pull-up resistance');
        term.rdn = q('eye-rdn', 'res', 'Pull-down resistance');
        term.vsup = q('eye-vsup', 'volt', 'Supply');
    }
    const network = {
        driver: current ? 'current' : 'voltage',
        rs: current ? 0 : q('eye-rs', 'res', 'Driver resistance'),
        rout: current ? q('eye-rout', 'res', 'Output resistance') : 0,
        vcm: current ? q('eye-vcm', 'volt', 'Common-mode voltage') : 0,
        padTx: q('eye-padtx', 'cap', 'TX pad capacitance'),
        padRx: q('eye-padrx', 'cap', 'RX pad capacitance'),
        pkgTx: readPackage('tx', 'TX'),
        pkgRx: readPackage('rx', 'RX'),
        tx: { ac: inp.checked('eye-tx-ac') },
        rx: { ac: inp.checked('eye-rx-ac') },
        term,
    };
    // Equalization (bit patterns).
    let txEq = null, rxEq = null;
    if (type === 'pattern') {
        const tx = inp.value('eye-txeq');
        if (tx === 'auto') txEq = { auto: true };
        else if (tx === 'auto-rs') txEq = { auto: true, presets: REDUCED_SWING_PRESETS };
        else if (tx === 'db') {
            stimulus.fir = firFromPresetDb(q('eye-preshoot', 'num', 'Pre-shoot'), q('eye-deemph', 'num', 'De-emphasis'));
            txEq = { name: null };
        } else if (PCIE_PRESETS[tx]) {
            stimulus.fir = firFromPresetDb(...PCIE_PRESETS[tx]);
            txEq = { name: tx };
        }
        const ctle = inp.value('eye-ctle');
        rxEq = { dfeTaps: Math.round(q('eye-dfe', 'num', 'DFE taps')) };
        if (!(rxEq.dfeTaps >= 0 && rxEq.dfeTaps <= 16)) throw new Error('DFE taps: 0 to 16.');
        // Tap limits in tap order, voltages or ratios to the cursor h0, e.g. "0.8 h0, 20 mV";
        // empty: unlimited.
        const lim = inp.value('eye-dfelim').trim();
        if (rxEq.dfeTaps > 0 && lim) {
            rxEq.dfeLimits = lim.split(/[,;]/).map(s => s.trim()).filter(Boolean).map((s, i) => {
                const rel = s.replace(/^[±+]/, '').match(/^(\d+\.?\d*|\.\d+)\s*\*?\s*h0$/i);
                if (rel) {
                    if (!(parseFloat(rel[1]) > 0)) throw new Error(`DFE tap limit ${i + 1} must be positive.`);
                    return { rel: parseFloat(rel[1]) };
                }
                const m = s.replace(/^[±+]/, '').match(/^(\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?\s*(mv|v)?$/i);
                if (!m) throw new Error(`DFE tap limit ${i + 1}: "${s}" is neither a voltage nor a ratio like 0.8 h0.`);
                const v = parseFloat(s.replace(/^[±+]/, '')) * ((m[2] || 'mv').toLowerCase() === 'v' ? 1 : 1e-3);
                if (!(v > 0)) throw new Error(`DFE tap limit ${i + 1} must be positive.`);
                return v;
            });
        }
        if (ctle !== 'off') {
            let shape;
            if (inp.value('eye-ctleorder') === '2') {
                const fz1 = q('eye-fz1', 'freq', 'CTLE zero 1'), fp2 = q('eye-fp2', 'freq', 'CTLE pole 2');
                const fp3 = q('eye-fp3', 'freq', 'CTLE poles 3 and 4');
                if (!(fz1 > 0 && fp2 > 1.65 * fz1 && fp3 >= fp2)) throw new Error('CTLE: 1.65 x zero 1 (pole 1) < pole 2 <= poles 3 and 4.');
                shape = { order: 2, fz1, fp2, fp3 };
            } else {
                const fp1 = q('eye-fp1', 'freq', 'CTLE pole 1'), fp2 = q('eye-fp2', 'freq', 'CTLE pole 2');
                if (!(fp1 > 0 && fp2 > fp1)) throw new Error('CTLE: the poles must be positive, pole 2 above pole 1.');
                shape = { order: 1, fp1, fp2 };
            }
            rxEq.ctle = ctle === 'auto'
                ? { auto: true, adcMin: q('eye-adcmin', 'num', 'DC gain from'), adcMax: q('eye-adcmax', 'num', 'DC gain to'), ...shape }
                : { adcDb: q('eye-adc', 'num', 'CTLE DC gain'), ...shape };
            if (rxEq.ctle.auto && !(rxEq.ctle.adcMax >= rxEq.ctle.adcMin && rxEq.ctle.adcMax - rxEq.ctle.adcMin <= 40)) {
                throw new Error('CTLE: the DC gain range must run upwards, at most 40 dB.');
            }
            if ((rxEq.ctle.adcDb ?? rxEq.ctle.adcMax) > 0) throw new Error('CTLE: the DC gain is at most 0 dB (the high-frequency gain is 0 dB).');
        }
    }
    let statEye = null;
    if (type === 'pattern' && inp.checked('eye-stat')) {
        const ber = q('eye-ber', 'num', 'Target BER');
        if (!(ber >= 1e-30 && ber <= 1e-2)) throw new Error('Target BER: between 1e-30 and 1e-2.');
        const from = q('eye-soff-from', 'num', 'Sample offsets from'), to = q('eye-soff-to', 'num', 'Sample offsets to');
        const step = q('eye-soff-step', 'num', 'Sample offset step');
        if (!(Math.abs(from) <= 0.5 && Math.abs(to) <= 0.5 && to >= from)) throw new Error('Sample offsets: from <= to, both within +-0.5 UI.');
        const n = to > from ? Math.round((to - from) / step) + 1 : 1;
        if (to > from && !(step > 0 && n <= 41)) throw new Error('Sample offset step: positive, at most 41 offsets.');
        const offsets = Array.from({ length: n }, (_, i) => +Math.min(to, from + i * step).toFixed(9));
        statEye = { ber, offsets };
        // Pass / fail limits (PCIe Table 8-15), either may be empty.
        const eh = q('eye-mask-eh', 'mvolt', 'Mask eye height', { optional: true });
        const ew = q('eye-mask-ew', 'num', 'Mask eye width', { optional: true });
        if (eh !== null && !(eh > 0)) throw new Error('Mask eye height: positive, or empty for no limit.');
        if (ew !== null && !(ew > 0 && ew < 1)) throw new Error('Mask eye width: between 0 and 1 UI, or empty for no limit.');
        if (eh !== null || ew !== null) statEye.mask = { eh, ew };
    }
    if (network.tx.ac) network.tx.c = q('eye-ctx', 'cap', 'TX coupling capacitor');
    if (network.rx.ac) network.rx.c = q('eye-crx', 'cap', 'RX coupling capacitor');
    const spe = q('eye-spe', 'num', 'Samples per edge');
    if (!(spe >= 4 && spe <= 256)) throw new Error('Samples per edge: between 4 and 256.');
    const span = q('eye-span', 'time', 'Time span', { optional: true });
    const length = q('eye-length', 'len', 'Line length');
    if (!(length > 0)) throw new Error('Line length must be positive.');
    return {
        length, network, stimulus, samplesPerEdge: spe, span: span || 0, txEq, rxEq, statEye,
        causal: !!causal,
    };
}

// Interface presets

// Typical starting values per interface (input id -> value; true/false for checkboxes).
export const PRESET_BASE = {
    'eye-driver': 'voltage', 'eye-padtx': '0 pF', 'eye-padrx': '0 pF', 'eye-pkgtx': 'none', 'eye-pkgrx': 'none', 'eye-termloc': 'die', 'eye-tx-ac': false, 'eye-rx-ac': false,
    'eye-txeq': 'none', 'eye-ctle': 'off', 'eye-ctleorder': '1', 'eye-dfe': '0', 'eye-dfelim': '', 'eye-skew': '0 ps', 'eye-edge-def': '20-80', 'eye-edge-shape': 'rcos',
    'eye-rj': '0 ps', 'eye-djdd': '0 ps', 'eye-pwrj': '0 ps', 'eye-pwdj': '0 ps', 'eye-mask-eh': '', 'eye-mask-ew': '',
};
// The behavioral transmitter of channel tolerancing at the die pad (Table 8-14): 804 mVpp
// full swing into a matched load (0.804 V EMF steps per pad behind 50 ohm), Gaussian edges
// of the table's 10-90 % time, and its jitter [Rj, DjDD, PW Rj, PW DDj] in ps.
// Packages default to the 8 GT/s ones (Gen1-3); extra may replace them.
// Mask: the Table 8-15 eye height (mV) and width (UI) at BER 1e-12.
const pcie = (rate, tr, [rj, djdd, pwrj, pwdj], [eh, ew], extra) => ({
    'eye-vlow': '0 V', 'eye-vhigh': '0.804 V', 'eye-rs': '50', 'eye-stim': 'pattern', 'eye-bitrate': rate, 'eye-tr': tr, 'eye-tf': tr,
    'eye-edge-def': '10-90', 'eye-edge-shape': 'gauss',
    'eye-rj': `${rj} ps`, 'eye-djdd': `${djdd} ps`, 'eye-pwrj': `${pwrj} ps`, 'eye-pwdj': `${pwdj} ps`,
    'eye-tx-ac': true, 'eye-ctx': '100 nF', 'eye-term': 'r', 'eye-rt': '50', 'eye-stat': true, 'eye-ber': '1e-12', 'eye-soff-from': '-0.1', 'eye-soff-to': '0.1', 'eye-soff-step': '0.05',
    'eye-mask-eh': `${eh} mV`, 'eye-mask-ew': `${ew}`,
    ...packageInputs('tx', 'pcie8Tx'), ...packageInputs('rx', 'pcie8Rx'), ...extra,
});
const pcieEq = (adcMin, adcMax, fp1, fp2, dfe, dfelim) => ({ 'eye-pattern': 'prbs15', 'eye-ctx': '220 nF', 'eye-txeq': 'auto', 'eye-ctle': 'auto',
    'eye-adcmin': adcMin, 'eye-adcmax': adcMax, 'eye-fp1': fp1, 'eye-fp2': fp2, 'eye-dfe': dfe, 'eye-dfelim': dfelim });
// The generic FPGA I/O package at both ends.
const fpgaPins = { ...packageInputs('tx', 'fpga18'), ...packageInputs('rx', 'fpga18') };
const peclPins = { ...packageInputs('tx', 'qfnPecl'), ...packageInputs('rx', 'qfnPecl') };
const lvcmos = (v, rs, tr) => ({ 'eye-vlow': '0 V', 'eye-vhigh': v, 'eye-rs': rs, 'eye-stim': 'clock', 'eye-clock-freq': '100 MHz',
    'eye-duty': '50', 'eye-clock-mode': 'steady', 'eye-tr': tr, 'eye-tf': tr, 'eye-term': 'open', ...fpgaPins });
export const PRESETS = {
    lvds: { differential: true, 'eye-driver': 'current', 'eye-iout': '3.5 mA', 'eye-rout': '10k', 'eye-vcm': '1.2 V',
        'eye-stim': 'pattern', 'eye-bitrate': '1 Gb/s', 'eye-pattern': 'prbs7', 'eye-tr': '300 ps', 'eye-tf': '300 ps',
        'eye-term': 'diff', 'eye-rdiff': '100', ...fpgaPins },
    pcie1: { differential: true, ...pcie('2.5 Gb/s', '140 ps', [3.45, 20, 1.42, 80], [130, 0.35], { 'eye-pattern': 'prbs7', 'eye-txeq': 'db', 'eye-deemph': '-3.5', 'eye-preshoot': '0' }) },
    pcie2: { differential: true, ...pcie('5 Gb/s', '70 ps', [3.45, 20, 1.42, 40], [85, 0.30], { 'eye-pattern': 'prbs7', 'eye-txeq': 'db', 'eye-deemph': '-6', 'eye-preshoot': '0' }) },
    pcie3: { differential: true, ...pcie('8 Gb/s', '43.75 ps', [1.31, 7, 1, 10], [25, 0.3], pcieEq('-12', '-6', '2 GHz', '8 GHz', '1', '30 mV')) },
    // Behavioral receiver equalization of the base spec. Gen3 and Gen4: 1st-order CTLE (poles
    // 2 / 8 GHz and 2 / 16 GHz, DC gain -6 to -12 dB) and 1- / 2-tap DFE. Gen5: 2nd-order CTLE
    // (zero 450 MHz, poles 1.65 x 450 MHz, 9.5 GHz, 28 GHz twice, DC gain -5 to -15 dB) and
    // 3-tap DFE with |d1| <= 0.8 h0.
    // Gen4: the behavioral packages of the spec, root port transmitting.
    pcie4: { differential: true, ...pcie('16 Gb/s', '21.875 ps', [0.71, 3.75, 0.54, 5], [15, 0.3], pcieEq('-12', '-6', '2 GHz', '16 GHz', '2', '30 mV, 20 mV')),
        ...packageInputs('tx', 'pcie16Root'), ...packageInputs('rx', 'pcie16NonRoot') },
    pcie5: { differential: true, ...pcie('32 Gb/s', '10.94 ps', [0.276, 1.875, 0.27, 2.5], [15, 0.3], { ...pcieEq('-15', '-5', '2 GHz', '9.5 GHz', '3', '0.8 h0, 20 mV, 20 mV'),
        'eye-ctleorder': '2', 'eye-fz1': '450 MHz', 'eye-fp3': '28 GHz',
        // 32 GT/s: the sample point up to 0.30 UI left of the mean UI centre in 0.05 UI steps.
        'eye-soff-from': '-0.3', 'eye-soff-to': '0', 'eye-soff-step': '0.05',
        ...packageInputs('tx', 'pcie32Root'), ...packageInputs('rx', 'pcie32NonRoot') }) },
    lvpecl: { differential: true, 'eye-vlow': '1.6 V', 'eye-vhigh': '2.4 V', 'eye-rs': '7', 'eye-stim': 'clock', 'eye-clock-freq': '156.25 MHz',
        'eye-duty': '50', 'eye-clock-mode': 'steady', 'eye-tr': '200 ps', 'eye-tf': '200 ps', 'eye-term': 'vtt', 'eye-rt': '50', 'eye-vtt': '1.3 V', ...peclPins,
        'eye-termloc': 'board' },
    lvcmos33: lvcmos('3.3 V', '25', '1 ns'),
    lvcmos25: lvcmos('2.5 V', '30', '800 ps'),
    lvcmos18: lvcmos('1.8 V', '35', '700 ps'),
};

// The values the inputs of the Eye tab start with (field_solver.html), for reading a
// preset without the page. tests/test_api.mjs compares them with the page.
export const INPUT_DEFAULTS = {
    'eye-adc': '-6', 'eye-adcmax': '-6', 'eye-adcmin': '-12', 'eye-ber': '1e-12', 'eye-bitrate': '10 Gb/s', 'eye-bits': '0011010111',
    'eye-clock-freq': '1 GHz', 'eye-clock-mode': 'steady', 'eye-crx': '100 nF', 'eye-ct': '100 nF', 'eye-ctle': 'off', 'eye-ctleorder': '1',
    'eye-ctx': '100 nF', 'eye-cycles': '8', 'eye-deemph': '-3.5', 'eye-delay': '0 ps', 'eye-dfe': '0', 'eye-dfelim': '', 'eye-djdd': '0 ps',
    'eye-driver': 'voltage', 'eye-duty': '50', 'eye-edge-def': '10-90', 'eye-edge-shape': 'rcos', 'eye-fp1': '2 GHz', 'eye-fp2': '8 GHz',
    'eye-fp3': '28 GHz', 'eye-fz1': '450 MHz', 'eye-iout': '3.5 mA', 'eye-length': '100 mm', 'eye-mask-eh': '', 'eye-mask-ew': '',
    'eye-nbits': '32767', 'eye-padrx': '0 pF', 'eye-padtx': '0 pF', 'eye-pattern': 'prbs7', 'eye-pkgrx': 'none', 'eye-pkgtx': 'none',
    'eye-preshoot': '0', 'eye-pwdj': '0 ps', 'eye-pwrj': '0 ps', 'eye-rdiff': '100', 'eye-rdn': '82', 'eye-rj': '0 ps', 'eye-rout': '10k',
    'eye-rs': '50', 'eye-rt': '50', 'eye-rup': '130', 'eye-rx-ac': false, 'eye-skew': '0 ps', 'eye-soff-from': '-0.1', 'eye-soff-step': '0.05',
    'eye-soff-to': '0.1', 'eye-span': '', 'eye-spe': '16', 'eye-stat': true, 'eye-stim': 'pulse', 'eye-term': 'r', 'eye-termloc': 'die',
    'eye-tf': '35 ps', 'eye-tr': '35 ps', 'eye-tx-ac': false, 'eye-txeq': 'none', 'eye-vcm': '1.2 V', 'eye-vhigh': '1 V', 'eye-vlow': '0 V',
    'eye-vsup': '3.3 V', 'eye-vtt': '1.2 V', 'eye-width': '1 ns',
};

// The simulation configuration of a preset, as configFromInputs returns it, and whether
// the interface is differential.
export function presetConfig(name) {
    const preset = PRESETS[name];
    if (!preset) return null;
    const values = { ...INPUT_DEFAULTS, ...PRESET_BASE, ...preset };
    const inp = { value: (id) => values[id] ?? '', checked: (id) => !!values[id] };
    return { config: configFromInputs(inp, { diff: !!preset.differential, causal: true }), values, differential: !!preset.differential };
}
