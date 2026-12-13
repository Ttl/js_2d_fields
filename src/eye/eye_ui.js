// Time domain tab: stimulus, coupling and termination settings, the channel sweep request and
// the plots of the time-domain link simulation (eye_worker.js).
import { darkAxis, darkBackground } from '../plot.js';
import { channelTableFromRows, checkCoverage, channelLowFreq, fmtHz } from './channel_grid.js';
import { requiredBandwidth } from './stimulus.js';
import { PRBS_TRUNCATED } from './pattern.js';
import { lowFrequencyNotes, BOARD_WIDTH, GAP_ERR_MAX, SKIN_ERR } from './sensitivity.js';
import { PACKAGES, packageModel, packageSParams } from './network.js';
import { parseQuantityText, packageFromInputs, packageInputs, configFromInputs, PRESET_BASE, PRESETS } from './config.js';

// Accuracy notes the tab quantifies on the waveform instead of logging them.
const QUANTIFIED = new Set(['narrow-gap', 'skin-transition', 'ground-spreading']);
// Waveform change (fraction of the swing) above which such a note is a warning.
const LOW_FREQ_WARN = 0.01;
// Accuracy notes of sweep rows (discrete sweeps carry them per row).
const rowWarnings = (rows) => rows.flatMap(r => (r.result && r.result.warnings) || []);

const getPlotly = () => window.Plotly;
const $ = (id) => document.getElementById(id);

const COLORS = ['#1f77b4', '#ff7f0e', '#2ca02c', '#d62728', '#9467bd', '#8c564b', '#e377c2', '#17becf'];

// Settings of the tab: key, input id, kind. 'eye' inputs are stored in the settings and
// links as SI numbers (qty says how to read and show them), 'text' keeps a select value.
const EYE_FIELDS = [
    ['eye_length', 'eye-length', 'eye', 'len'],
    ['eye_stim', 'eye-stim', 'text'],
    ['eye_delay', 'eye-delay', 'eye', 'time'],
    ['eye_width', 'eye-width', 'eye', 'time'],
    ['eye_clock_freq', 'eye-clock-freq', 'eye', 'freq'],
    ['eye_duty', 'eye-duty', 'eye', 'num'],
    ['eye_clock_mode', 'eye-clock-mode', 'text'],
    ['eye_cycles', 'eye-cycles', 'eye', 'num'],
    ['eye_vlow', 'eye-vlow', 'eye', 'volt'],
    ['eye_vhigh', 'eye-vhigh', 'eye', 'volt'],
    ['eye_tr', 'eye-tr', 'eye', 'time'],
    ['eye_tf', 'eye-tf', 'eye', 'time'],
    ['eye_edge_def', 'eye-edge-def', 'text'],
    ['eye_edge_shape', 'eye-edge-shape', 'text'],
    ['eye_rs', 'eye-rs', 'eye', 'res'],
    ['eye_skew', 'eye-skew', 'eye', 'time'],
    ['eye_rj', 'eye-rj', 'eye', 'time'],
    ['eye_djdd', 'eye-djdd', 'eye', 'time'],
    ['eye_pwrj', 'eye-pwrj', 'eye', 'time'],
    ['eye_pwdj', 'eye-pwdj', 'eye', 'time'],
    ['eye_tx_ac', 'eye-tx-ac', 'chk'],
    ['eye_ctx', 'eye-ctx', 'eye', 'cap'],
    ['eye_rx_ac', 'eye-rx-ac', 'chk'],
    ['eye_crx', 'eye-crx', 'eye', 'cap'],
    ['eye_term', 'eye-term', 'text'],
    ['eye_termloc', 'eye-termloc', 'text'],
    ['eye_rt', 'eye-rt', 'eye', 'res'],
    ['eye_vtt', 'eye-vtt', 'eye', 'volt'],
    ['eye_ct', 'eye-ct', 'eye', 'cap'],
    ['eye_rdiff', 'eye-rdiff', 'eye', 'res'],
    ['eye_bitrate', 'eye-bitrate', 'eye', 'rate'],
    ['eye_pattern', 'eye-pattern', 'text'],
    ['eye_bits', 'eye-bits', 'text'],
    ['eye_nbits', 'eye-nbits', 'eye', 'num'],
    ['eye_driver', 'eye-driver', 'text'],
    ['eye_iout', 'eye-iout', 'eye', 'cur'],
    ['eye_rout', 'eye-rout', 'eye', 'res'],
    ['eye_vcm', 'eye-vcm', 'eye', 'volt'],
    ['eye_padtx', 'eye-padtx', 'eye', 'cap'],
    ['eye_padrx', 'eye-padrx', 'eye', 'cap'],
    ...['tx', 'rx'].flatMap(x => [
        [`eye_pkg${x}`, `eye-pkg${x}`, 'text'],
        [`eye_pkg${x}_cpin`, `eye-pkg${x}-cpin`, 'eye', 'cap'],
        [`eye_pkg${x}_z0`, `eye-pkg${x}-z0`, 'eye', 'res'],
        [`eye_pkg${x}_delay`, `eye-pkg${x}-delay`, 'eye', 'time'],
        [`eye_pkg${x}_lossc`, `eye-pkg${x}-lossc`, 'eye', 'num'],
        [`eye_pkg${x}_lossd`, `eye-pkg${x}-lossd`, 'eye', 'num'],
        [`eye_pkg${x}_r`, `eye-pkg${x}-r`, 'eye', 'res'],
        [`eye_pkg${x}_l`, `eye-pkg${x}-l`, 'eye', 'ind'],
    ]),
    ['eye_rup', 'eye-rup', 'eye', 'res'],
    ['eye_rdn', 'eye-rdn', 'eye', 'res'],
    ['eye_vsup', 'eye-vsup', 'eye', 'volt'],
    ['eye_txeq', 'eye-txeq', 'text'],
    ['eye_deemph', 'eye-deemph', 'eye', 'num'],
    ['eye_preshoot', 'eye-preshoot', 'eye', 'num'],
    ['eye_ctle', 'eye-ctle', 'text'],
    ['eye_adc', 'eye-adc', 'eye', 'num'],
    ['eye_adcmin', 'eye-adcmin', 'eye', 'num'],
    ['eye_adcmax', 'eye-adcmax', 'eye', 'num'],
    ['eye_fp1', 'eye-fp1', 'eye', 'freq'],
    ['eye_fp2', 'eye-fp2', 'eye', 'freq'],
    ['eye_ctleorder', 'eye-ctleorder', 'text'],
    ['eye_fz1', 'eye-fz1', 'eye', 'freq'],
    ['eye_fp3', 'eye-fp3', 'eye', 'freq'],
    ['eye_dfe', 'eye-dfe', 'eye', 'num'],
    ['eye_dfelim', 'eye-dfelim', 'text'],
    ['eye_stat', 'eye-stat', 'chk'],
    ['eye_ber', 'eye-ber', 'eye', 'num'],
    ['eye_soff_from', 'eye-soff-from', 'eye', 'num'],
    ['eye_soff_to', 'eye-soff-to', 'eye', 'num'],
    ['eye_soff_step', 'eye-soff-step', 'eye', 'num'],
    ['eye_mask_eh', 'eye-mask-eh', 'eye', 'mvolt'],
    ['eye_mask_ew', 'eye-mask-ew', 'eye', 'num'],
    ['eye_spe', 'eye-spe', 'eye', 'num'],
    ['eye_span', 'eye-span', 'eye', 'time'],
];
const QTY = Object.fromEntries(EYE_FIELDS.filter(f => f[2] === 'eye').map(f => [f[1], f[3]]));

// Defaults, the same as the HTML values (links only carry what differs). NaN: empty
// (automatic span).
const EYE_DEFAULTS = {
    eye_length: 0.1, eye_stim: 'pulse', eye_delay: 0, eye_width: 1e-9,
    eye_clock_freq: 1e9, eye_duty: 50, eye_clock_mode: 'steady', eye_cycles: 8,
    eye_vlow: 0, eye_vhigh: 1, eye_tr: 35e-12, eye_tf: 35e-12, eye_edge_def: '10-90',
    eye_edge_shape: 'rcos', eye_rs: 50, eye_skew: 0, eye_rj: 0, eye_djdd: 0, eye_pwrj: 0, eye_pwdj: 0, eye_tx_ac: 0, eye_ctx: 1e-7,
    eye_rx_ac: 0, eye_crx: 1e-7, eye_term: 'r', eye_termloc: 'die', eye_rt: 50, eye_vtt: 1.2, eye_ct: 1e-7,
    eye_rdiff: 100, eye_spe: 16, eye_span: NaN,
    eye_bitrate: 10e9, eye_pattern: 'prbs7', eye_bits: '0011010111', eye_nbits: 32767,
    eye_driver: 'voltage', eye_iout: 3.5e-3, eye_rout: 1e4, eye_vcm: 1.2, eye_padtx: 0, eye_padrx: 0,
    eye_rup: 130, eye_rdn: 82, eye_vsup: 3.3, eye_txeq: 'none', eye_deemph: -3.5, eye_preshoot: 0,
    ...Object.fromEntries(['tx', 'rx'].flatMap(x => [[`eye_pkg${x}`, 'none'], [`eye_pkg${x}_cpin`, 0.25e-12], [`eye_pkg${x}_z0`, 40],
        [`eye_pkg${x}_delay`, 150e-12], [`eye_pkg${x}_lossc`, 0.5], [`eye_pkg${x}_lossd`, 0], [`eye_pkg${x}_r`, 1], [`eye_pkg${x}_l`, 1e-9]])),
    eye_ctle: 'off', eye_adc: -6, eye_adcmin: -12, eye_adcmax: -6, eye_fp1: 2e9, eye_fp2: 8e9, eye_ctleorder: '1', eye_fz1: 4.5e8, eye_fp3: 28e9, eye_dfe: 0, eye_dfelim: '',
    eye_stat: 1, eye_ber: 1e-12, eye_soff_from: -0.1, eye_soff_to: 0.1, eye_soff_step: 0.05,
    eye_mask_eh: NaN, eye_mask_ew: NaN,
};

// Whether a setting applies to the selected options; links leave out the others.
function eyeKeyActive(settings, key) {
    const v = (k) => settings[k] ?? EYE_DEFAULTS[k];
    switch (key) {
        case 'eye_width': return v('eye_stim') === 'pulse';
        case 'eye_clock_freq': case 'eye_duty': case 'eye_clock_mode': return v('eye_stim') === 'clock';
        case 'eye_cycles': return v('eye_stim') === 'clock' && v('eye_clock_mode') === 'burst';
        case 'eye_bitrate': case 'eye_pattern': return v('eye_stim') === 'pattern';
        case 'eye_bits': return v('eye_stim') === 'pattern' && v('eye_pattern') === 'custom';
        case 'eye_nbits': return v('eye_stim') === 'pattern' && PRBS_TRUNCATED.has(v('eye_pattern'));
        case 'eye_delay': case 'eye_span': return v('eye_stim') !== 'pattern';
        case 'eye_vlow': case 'eye_vhigh': case 'eye_rs': return v('eye_driver') !== 'current';
        case 'eye_iout': case 'eye_rout': case 'eye_vcm': return v('eye_driver') === 'current';
        case 'eye_rup': case 'eye_rdn': case 'eye_vsup': return v('eye_term') === 'thev';
        case 'eye_txeq': case 'eye_ctle': case 'eye_dfe': return v('eye_stim') === 'pattern';
        case 'eye_rj': case 'eye_djdd': case 'eye_pwrj': case 'eye_pwdj':
            return v('eye_stim') === 'pattern' || (v('eye_stim') === 'clock' && v('eye_clock_mode') === 'steady');
        case 'eye_deemph': case 'eye_preshoot': return v('eye_stim') === 'pattern' && v('eye_txeq') === 'db';
        case 'eye_adc': return v('eye_stim') === 'pattern' && v('eye_ctle') === 'fixed';
        case 'eye_adcmin': case 'eye_adcmax': return v('eye_stim') === 'pattern' && v('eye_ctle') === 'auto';
        case 'eye_fp2': case 'eye_ctleorder': return v('eye_stim') === 'pattern' && v('eye_ctle') !== 'off';
        case 'eye_fp1': return v('eye_stim') === 'pattern' && v('eye_ctle') !== 'off' && v('eye_ctleorder') !== '2';
        case 'eye_fz1': case 'eye_fp3': return v('eye_stim') === 'pattern' && v('eye_ctle') !== 'off' && v('eye_ctleorder') === '2';
        case 'eye_dfelim': return v('eye_stim') === 'pattern' && v('eye_dfe') > 0;
        case 'eye_stat': return v('eye_stim') === 'pattern';
        case 'eye_ber': case 'eye_soff_from': case 'eye_soff_to': case 'eye_soff_step': case 'eye_mask_eh': case 'eye_mask_ew':
            return v('eye_stim') === 'pattern' && !!v('eye_stat');
        case 'eye_ctx': return !!v('eye_tx_ac');
        case 'eye_crx': return !!v('eye_rx_ac');
        case 'eye_rt': return ['vtt', 'r', 'rc'].includes(v('eye_term'));
        case 'eye_vtt': return v('eye_term') === 'vtt';
        case 'eye_ct': return v('eye_term') === 'rc';
        case 'eye_rdiff': return v('eye_term') === 'diff';
        case 'eye_termloc': return v('eye_term') !== 'open' && v('eye_pkgrx') !== 'none';
        default: {
            const m = key.match(/^eye_pkg(tx|rx)_(\w+)$/);
            if (!m) return true;
            const form = v(`eye_pkg${m[1]}`);
            if (form === 'none') return false;
            return PKG_ROWS[form].includes(m[2]);
        }
    }
}

// Package inputs of each form.
const PKG_ROWS = { line: ['cpin', 'z0', 'delay', 'lossc', 'lossd', 'r'], rl: ['cpin', 'r', 'l'] };

// Settings value of an 'eye' input: SI number to 12 significant digits (so a typed
// "35 ps" equals the default 35e-12), NaN when empty or invalid.
function readEyeSetting(id) {
    try {
        const v = parseQuantity(id, QTY[id], id, { optional: true });
        return v === null ? NaN : parseFloat(v.toPrecision(12));
    } catch {
        return NaN;
    }
}

// Display units of each quantity: [threshold, scale, unit], the first whose threshold
// the magnitude reaches.
const SHOW = {
    len: [[0, 1e-3, 'mm']],
    time: [[1e-3, 1e-3, 'ms'], [1e-6, 1e-6, 'µs'], [1e-9, 1e-9, 'ns'], [0, 1e-12, 'ps']],
    freq: [[1e9, 1e9, 'GHz'], [1e6, 1e6, 'MHz'], [1e3, 1e3, 'kHz'], [0, 1, 'Hz']],
    cap: [[1e-6, 1e-6, 'µF'], [1e-9, 1e-9, 'nF'], [0, 1e-12, 'pF']],
    ind: [[1e-6, 1e-6, 'µH'], [0, 1e-9, 'nH']],
    volt: [[0, 1, 'V']],
    mvolt: [[1, 1, 'V'], [0, 1e-3, 'mV']],
    cur: [[1, 1, 'A'], [1e-3, 1e-3, 'mA'], [0, 1e-6, 'µA']],
    rate: [[1e9, 1e9, 'Gb/s'], [1e6, 1e6, 'Mb/s'], [1e3, 1e3, 'kb/s'], [0, 1, 'b/s']],
    res: [[0, 1, '']],
    num: [[0, 1, '']],
};

// Put a settings value into an 'eye' input: a number with a fitting unit, or a string
// as it is (settings saved before the numeric form).
function writeEyeSetting(id, value) {
    const el = $(id);
    if (!el) return;
    if (typeof value === 'string') { el.value = value; return; }
    if (value === null || value === undefined || !isFinite(value)) { el.value = ''; return; }
    const a = Math.abs(value);
    const [, scale, unit] = SHOW[QTY[id]].find(([th]) => a >= th) || SHOW[QTY[id]].at(-1);
    const shown = parseFloat((value / scale).toPrecision(12));
    el.value = unit ? `${shown} ${unit}` : `${shown}`;
}

// ---------------------------------------------------------------- input parsing

// Value of a text input in SI units. Throws with the field label on a bad value.
function parseQuantity(id, kind, label, opts = {}) {
    const el = $(id);
    return parseQuantityText(el ? el.value : '', kind, label, { ...opts, parseLength });
}
const parseLength = (raw) => window.parseValueWithUnit ? window.parseValueWithUnit(raw, 'mm') : parseFloat(raw) * 1e-3;
const FORM = { value: (id) => { const el = $(id); return el ? el.value : ''; }, checked: (id) => { const el = $(id); return !!(el && el.checked); } };

// The package model of one side from its inputs, null for none.
const readPackage = (x, side) => packageFromInputs((id, kind, label) => parseQuantity(id, kind, label), FORM, x, side);

function fillPackage(x) {
    const sel = $(`eye-pkg${x}-fill`), name = sel.value;
    sel.value = '';
    if (!PACKAGES[name]) return;
    for (const [id, v] of Object.entries(packageInputs(x, name))) $(id).value = v;
    updateVisibility();
}

// ---------------------------------------------------------------- state

let app = null;
let eyeWorker = null, eyeJobId = 0;
const eyeJobs = new Map();
let busy = false, stopRequested = false;
let lastResult = null, frozen = null;
let channelCache = null;   // { key, fMax, fLow, rows, source }

function isBusy() { return busy; }

function getEyeWorker() {
    if (eyeWorker) return eyeWorker;
    // The literal "eye_worker.js" is rewritten by build.sh to add a content hash.
    const w = new Worker(new URL("eye_worker.js", import.meta.url), { type: 'module' });
    w.onmessage = (e) => {
        const m = e.data, job = eyeJobs.get(m.id);
        if (!job) return;
        eyeJobs.delete(m.id);
        if (m.type === 'done') job.resolve(m.result); else job.reject(new Error(m.message));
    };
    w.onerror = (e) => {
        for (const [id, job] of eyeJobs) { eyeJobs.delete(id); job.reject(new Error(e.message || 'Eye worker failed')); }
        w.terminate();
        if (eyeWorker === w) eyeWorker = null;
    };
    eyeWorker = w;
    return w;
}

function runEyeJob(table, cfg) {
    const w = getEyeWorker(), id = ++eyeJobId;
    return new Promise((resolve, reject) => {
        eyeJobs.set(id, { resolve, reject });
        w.postMessage({ id, type: 'run', table, cfg });
    });
}

// ---------------------------------------------------------------- settings

function readConfig() {
    return configFromInputs(FORM, { diff: app.isDifferential(), parseLength,
        causal: !!($('chk_causal_materials') && $('chk_causal_materials').checked) });
}

// Show the inputs that apply to the selected options.
function updateVisibility() {
    const diff = app.isDifferential();
    const type = $('eye-stim').value, term = $('eye-term').value;
    const show = (id, on) => { const el = $(id); if (el) el.style.display = on ? '' : 'none'; };
    show('eye-row-width', type === 'pulse');
    for (const id of ['eye-row-clock-freq', 'eye-row-duty', 'eye-row-clock-mode']) show(id, type === 'clock');
    show('eye-row-cycles', type === 'clock' && $('eye-clock-mode').value === 'burst');
    const pat = $('eye-pattern').value;
    for (const id of ['eye-row-bitrate', 'eye-row-pattern']) show(id, type === 'pattern');
    show('eye-row-bits', type === 'pattern' && pat === 'custom');
    show('eye-row-nbits', type === 'pattern' && PRBS_TRUNCATED.has(pat));
    // A pattern simulates one period of its steady state: no start delay, no span.
    for (const id of ['eye-delay', 'eye-span']) {
        $(id).disabled = type === 'pattern';
        $(id).title = type === 'pattern' ? 'Not used for bit patterns' : '';
    }
    show('eye-row-skew', diff);
    const current = $('eye-driver').value === 'current';
    for (const id of ['eye-row-vlow', 'eye-row-vhigh', 'eye-row-rs']) show(id, !current);
    for (const id of ['eye-row-iout', 'eye-row-rout', 'eye-row-vcm']) show(id, current);
    for (const id of ['eye-row-rup', 'eye-row-rdn', 'eye-row-vsup']) show(id, term === 'thev');
    show('eye-txeq-set', type === 'pattern');
    show('eye-jitter-set', type === 'pattern' || (type === 'clock' && $('eye-clock-mode').value === 'steady'));
    show('eye-rxeq-set', type === 'pattern');
    show('eye-stat-set', type === 'pattern');
    for (const id of ['eye-row-ber', 'eye-row-soff-from', 'eye-row-soff-to', 'eye-row-soff-step', 'eye-row-mask-eh', 'eye-row-mask-ew']) show(id, $('eye-stat').checked);
    const txeq = $('eye-txeq').value, ctle = $('eye-ctle').value;
    for (const id of ['eye-row-deemph', 'eye-row-preshoot']) show(id, txeq === 'db');
    show('eye-row-adc', ctle === 'fixed');
    show('eye-row-dfelim', ($('eye-dfe').value.trim() || '0') !== '0');
    for (const id of ['eye-row-adcmin', 'eye-row-adcmax']) show(id, ctle === 'auto');
    const order2 = $('eye-ctleorder').value === '2';
    for (const id of ['eye-row-ctleorder', 'eye-row-fp2']) show(id, ctle !== 'off');
    show('eye-row-fp1', ctle !== 'off' && !order2);
    for (const id of ['eye-row-fz1', 'eye-row-fp3']) show(id, ctle !== 'off' && order2);
    // A current-mode source is a current: not on the voltage plot.
    $('eye-show-src').disabled = current;
    show('eye-row-rt', ['vtt', 'r', 'rc'].includes(term));
    show('eye-row-vtt', term === 'vtt');
    show('eye-row-ct', term === 'rc');
    show('eye-row-rdiff', term === 'diff');
    // Without an RX package the pin and the die are one node.
    show('eye-row-termloc', term !== 'open' && $('eye-pkgrx').value !== 'none');
    for (const x of ['tx', 'rx']) {
        const form = $(`eye-pkg${x}`).value;
        for (const k of ['fill', 'cpin', 'z0', 'delay', 'lossc', 'lossd', 'r', 'l']) {
            show(`eye-row-pkg${x}-${k}`, k === 'fill' || (form !== 'none' && PKG_ROWS[form].includes(k)));
        }
    }
    $('eye-ctx').disabled = !$('eye-tx-ac').checked;
    $('eye-crx').disabled = !$('eye-rx-ac').checked;
    const diffOpt = $('eye-term').querySelector('option[value="diff"]');
    if (diffOpt) diffOpt.disabled = !diff;
    // The trace toggles do not apply to the package plot.
    const pkgView = $('eye-view').value === 'package';
    for (const id of ['eye-show-rx', 'eye-show-tx', 'eye-show-src']) $(id).parentElement.style.display = pkgView ? 'none' : '';
    show('eye-show-legs-label', diff && !pkgView);
    show('eye-show-cm-label', diff && !pkgView);
    $('eye-term-label').textContent = diff ? 'per pad' : '';
    // Level readout and clock data rate.
    let note = '';
    try {
        if ($('eye-driver').value === 'current') {
            const i = parseQuantity('eye-iout', 'cur', 'I');
            note = diff ? `${fmtVolt(100 * i)} differential into 100 Ω` : `±${+(i * 1e3).toPrecision(3)} mA`;
        } else {
            const lo = parseQuantity('eye-vlow', 'volt', 'Low level'), hi = parseQuantity('eye-vhigh', 'volt', 'High level');
            note = diff ? `${fmtVolt(2 * Math.abs(hi - lo))} pp differential, ${fmtVolt((hi + lo) / 2)} common mode` : '';
        }
    } catch { note = ''; }
    $('eye-level-note').textContent = note;
    let rate = '';
    try { if (type === 'clock') rate = `= ${+(2 * parseQuantity('eye-clock-freq', 'freq', 'f') / 1e9).toPrecision(4)} Gb/s data rate`; } catch { rate = ''; }
    $('eye-rate-note').textContent = rate;
    const hasEye = type === 'clock' || type === 'pattern';
    $('eye-view').querySelector('option[value="eye"]').disabled = !hasEye;
    if (!hasEye && $('eye-view').value === 'eye') $('eye-view').value = 'wave';
    for (const v of ['pulse', 'stat']) {
        $('eye-view').querySelector(`option[value="${v}"]`).disabled = type !== 'pattern';
        if (type !== 'pattern' && $('eye-view').value === v) $('eye-view').value = 'wave';
    }
    const wg = app.isSelfReferenced();
    $('btn-eye-run').disabled = wg || busy;
    setNotice(wg ? ['Time-domain simulation needs a TEM or quasi-TEM line: not available for a waveguide.'] : null, 'eye-notice');
    schedulePackagePlot();
}

function fmtVolt(v) { return Math.abs(v) >= 1 ? `${+v.toPrecision(4)} V` : `${+(v * 1e3).toPrecision(4)} mV`; }

function setNotice(list, id = 'eye-warnings') {
    const el = $(id);
    if (!el) return;
    if (!list || !list.length) { el.style.display = 'none'; return; }
    el.innerHTML = list.map(w => `<div><strong>⚠</strong> ${escapeHtml(w)}</div>`).join('');
    el.style.display = 'block';
}
const escapeHtml = (s) => String(s).replace(/[&<>"]/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;' }[c]));

function setStatus(text) { $('eye-status').textContent = text || ''; }

// ---------------------------------------------------------------- channel

// Channel key: every solver parameter except the plot/solve frequency.
function channelKey(params) {
    const { freq, ...rest } = params;
    void freq;
    return JSON.stringify(rest);
}

// Sweep rows from DC to at least fNeed for a line of length len: the cache, the last
// solve, or a channel sweep.
async function getChannel(fNeed, len) {
    const fLow = channelLowFreq(fNeed, len);
    const params = app.getParams();
    const key = channelKey(params);
    // The cache also depends on the interpolation tolerance of the sweeps it ran.
    const cacheKey = JSON.stringify([key, app.interpTolerance()]);
    if (channelCache && channelCache.key === cacheKey && channelCache.fMax >= fNeed && channelCache.fLow <= fLow) {
        return { rows: channelCache.rows, source: channelCache.source, warnings: channelCache.warnings };
    }
    const sw = app.getSweepState();
    let reason = 'there is no solve of the current geometry';
    // The geometry hash leaves out the backend and mesh settings, the solved parameters do not.
    if (sw.rows && sw.current && sw.params && channelKey(sw.params) !== key) {
        reason = 'the solver settings changed since the last solve';
    } else if (sw.rows && sw.current) {
        const kept = sw.keptJob != null;
        const cov = checkCoverage(sw.rows, fNeed, sw.interp, kept, len);
        if (cov.ok && (sw.interp || cov.fill) && !kept) {
            reason = 'the last solve is no longer kept';
        } else if (cov.ok && (sw.interp || cov.fill)) {
            // The kept solve, extended below its first point (DC included) on its mesh.
            const nz = sw.rows.map(r => r.freq).filter(f => f > 0);
            const discreteLow = sw.interp ? undefined : Math.min(...nz);
            try {
                const out = await app.solveJob('eyeChannel', {
                    mode: 'reuse', job: sw.keptJob, fNeed, length: len, interpTolerance: app.interpTolerance(), discreteLow,
                }, {
                    progress: (m) => setStatus(m.text || 'Channel sweep...'),
                });
                if (out.stopped) return null;
                const added = [out.dcSolved ? 'DC' : '', out.lowFill ? `${fmtHz(out.lowFill[0])} to ${fmtHz(out.lowFill[1])}` : '']
                    .filter(Boolean).join(' and ');
                const fMax = sw.interp ? out.fMax : Math.max(...nz);
                const source = `Last solve, ${sw.interp ? 'interpolating sweep, ' : ''}DC to ${fmtHz(fMax)}`
                    + (added ? ` + new points ${added}` : '');
                let rows = out.rows, warnings = out.warnings || [];
                if (!sw.interp) {
                    if (cov.warning) app.log(`⚠ Time domain: ${cov.warning}.`);
                    rows = [...out.rows, ...sw.rows.filter(r => r.freq > 0)];
                    warnings = [...warnings, ...rowWarnings(sw.rows.filter(r => r.freq > 0))];
                }
                channelCache = { key: cacheKey, fMax, fLow, rows, source, warnings };
                return channelCache;
            } catch (e) {
                reason = e.message;
            }
        } else if (cov.ok) {
            const fMax = Math.max(...sw.rows.map(r => r.freq));
            const source = `Last solve, DC to ${fmtHz(fMax)}`;
            if (cov.warning) app.log(`⚠ Time domain: ${cov.warning}.`);
            channelCache = { key: cacheKey, fMax, fLow, rows: sw.rows, source, warnings: rowWarnings(sw.rows) };
            return channelCache;
        } else {
            reason = cov.reason;
        }
    } else if (sw.rows) {
        reason = 'the geometry or frequencies changed since the last solve';
    }
    app.log(`Time domain: running a channel sweep from DC to ${fmtHz(fNeed)}: ${reason}.`);
    setStatus(`Channel sweep to ${fmtHz(fNeed)}...`);
    const out = await app.solveJob('eyeChannel', {
        mode: 'solve', params, fNeed, length: len, interpTolerance: app.interpTolerance(),
    }, {
        progress: (m) => setStatus(m.text || 'Channel sweep...'),
    });
    if (out.stopped) return null;
    const logged = (out.warnings || []).filter(w => !QUANTIFIED.has(w && w.reason));
    for (const w of new Set(logged.map(w => w.message || String(w)))) app.log(`⚠ Time domain channel: ${w}`);
    const source = `New sweep, DC to ${fmtHz(out.fMax)}`;
    channelCache = { key: cacheKey, fMax: out.fMax, fLow, rows: out.rows, source, warnings: out.warnings || [] };
    return channelCache;
}

// ---------------------------------------------------------------- low-frequency notes

const NOTE_NAME = { 'narrow-gap': 'Narrow-gap loss error', 'skin-transition': 'Skin-effect transition error', 'ground-spreading': 'Ground return spreading error' };

// Receiver change of a low-frequency note, in % of the swing.
function lowFreqPct(lf) {
    return `${lf.impact < 1e-5 ? '< 0.001' : +(100 * lf.impact).toPrecision(2)} %`;
}

// Warning text of a low-frequency note, also the tooltip of its details row.
function lowFreqText(lf) {
    const pct = lowFreqPct(lf);
    if (lf.reason === 'narrow-gap') {
        return `Below ${fmtHz(lf.band)} the quasi-static model overstates the skin-effect loss of closely facing conductors ` +
            `(up to ${100 * GAP_ERR_MAX} %): its estimated error changes this receiver waveform by ${pct} of the swing. ` +
            `The full-wave solver models the current in the gap.`;
    }
    if (lf.reason === 'skin-transition') {
        return `Below ${fmtHz(lf.band)} the quasi-static conductor loss and internal inductance are approximate (DC-skin ` +
            `transition): a ${100 * SKIN_ERR} % error there changes this receiver waveform by ${pct} of the swing. ` +
            `The full-wave solver resolves the transition-region current.`;
    }
    return `Below ${fmtHz(lf.band)} the ground return spreads sideways, modelled as an ideal return: the resulting ` +
        `inductance increase (up to a ${BOARD_WIDTH * 1e3} mm wide board) changes this receiver waveform by ${pct} of the swing. ` +
        `Use custom geometry with finite grounds when this matters.`;
}

// ---------------------------------------------------------------- run

async function runEye() {
    if (busy) return;
    if (app.isBusy()) { setStatus('Wait for the running solve to finish.'); return; }
    let cfg, fNeed;
    try {
        cfg = readConfig();
        fNeed = requiredBandwidth(cfg.stimulus);
    } catch (e) {
        setStatus('');
        setNotice([e.message]);
        return;
    }
    busy = true; stopRequested = false;
    $('btn-eye-run').style.display = 'none';
    $('btn-eye-stop').style.display = '';
    setNotice(null);
    setStatus('Preparing...');
    const t0 = Date.now();
    try {
        const ch = await getChannel(fNeed, cfg.length);
        if (!ch || stopRequested) { setStatus('Stopped.'); return; }
        const table = channelTableFromRows(ch.rows);
        if (table.differential !== app.isDifferential()) throw new Error('The channel does not match the line type, solve again.');
        setStatus('Simulating...');
        const res = await runEyeJob(table, { ...cfg, notes: lowFrequencyNotes(ch.warnings) });
        if (stopRequested) { setStatus('Stopped.'); return; }
        res.source = ch.source;
        res.cfg = cfg;
        for (const lf of res.lowFreq || []) if (lf.impact > LOW_FREQ_WARN) res.warnings.push(lowFreqText(lf));
        lastResult = res;
        $('eye-export-btn').disabled = false;
        setNotice(res.warnings);
        for (const w of res.warnings) app.log(`⚠ Time domain: ${w}`);
        draw();
        setStatus(`Done in ${((Date.now() - t0) / 1000).toFixed(1)} s`);
    } catch (e) {
        setStatus('');
        setNotice([e.message]);
        app.log('Eye simulation failed: ' + e.message);
    } finally {
        busy = false;
        $('btn-eye-run').style.display = '';
        $('btn-eye-stop').style.display = 'none';
        updateVisibility();
    }
}

function stopEye() {
    if (!busy) return;
    stopRequested = true;
    app.stopSolveJob();
    // The simulation itself is short. A long one is cut by replacing the worker.
    if (eyeWorker && eyeJobs.size) {
        eyeWorker.terminate(); eyeWorker = null;
        for (const [id, job] of eyeJobs) { eyeJobs.delete(id); job.reject(new Error('Stopped.')); }
    }
}

// ---------------------------------------------------------------- plots

function timeUnit(tMax) {
    if (tMax < 2e-9) return { s: 1e12, name: 'ps' };
    if (tMax < 2e-6) return { s: 1e9, name: 'ns' };
    if (tMax < 2e-3) return { s: 1e6, name: 'μs' };
    return { s: 1e3, name: 'ms' };
}

// Traces to draw, [key, label] by the toggles.
function selectedTraces(res) {
    const on = (id) => $(id) && $(id).checked;
    const out = [];
    const eq = res.plot && res.plot.traces.rxEq ? [['rxEq', 'RX after equalization']] : [];
    if (!res.differential) {
        if (on('eye-show-rx')) out.push(['rx', 'RX'], ...eq);
        if (on('eye-show-tx')) out.push(['tx', 'TX pad']);
        if (on('eye-show-src')) out.push(['src', 'Source EMF']);
        return out;
    }
    if (on('eye-show-rx')) out.push(['rxDiff', 'RX diff'], ...eq);
    if (on('eye-show-tx')) out.push(['txDiff', 'TX pad diff']);
    if (on('eye-show-src')) out.push(['srcDiff', 'Source EMF diff']);
    if (on('eye-show-legs')) {
        if (on('eye-show-rx') || !on('eye-show-tx')) out.push(['rxP', 'RX P'], ['rxN', 'RX N']);
        if (on('eye-show-tx')) out.push(['txP', 'TX pad P'], ['txN', 'TX pad N']);
    }
    if (on('eye-show-cm')) out.push(['rxCM', 'RX common mode']);
    return out;
}

// One colour per trace; the single-ended and differential versions of a trace never
// share a plot, so they share a colour.
const TRACE_COLORS = {
    rx: COLORS[0], rxDiff: COLORS[0], tx: COLORS[1], txDiff: COLORS[1], src: COLORS[2], srcDiff: COLORS[2],
    rxP: COLORS[3], rxN: COLORS[4], txP: COLORS[5], txN: COLORS[6], rxCM: COLORS[7], rxEq: '#facc15',
};
const colorOf = (key) => TRACE_COLORS[key] || COLORS[0];

function layoutBase(xTitle, yTitle) {
    return {
        xaxis: darkAxis(xTitle), yaxis: darkAxis(yTitle),
        margin: { l: 70, r: 30, t: 30, b: 55 },
        showlegend: true, legend: { x: 1, xanchor: 'right', y: 1, font: { color: '#fff' }, bgcolor: 'rgba(0,0,0,0.3)' },
        ...darkBackground(),
    };
}

function drawWave(res) {
    const Plotly = getPlotly();
    const sel = selectedTraces(res);
    const tMax = Math.max(Math.abs(res.plot.t[0]), Math.abs(res.plot.t[res.plot.t.length - 1]));
    const u = timeUnit(tMax);
    const traces = [];
    const add = (r, faint) => {
        const x = Array.from(r.plot.t, v => v * u.s);
        for (const [key, label] of sel) {
            const y = r.plot.traces[key];
            if (!y) continue;
            traces.push({
                x, y: Array.from(y), name: faint ? `${label} (frozen)` : label, type: 'scatter', mode: 'lines',
                line: { color: colorOf(key), width: faint ? 1.5 : 2, dash: faint ? 'dot' : 'solid' },
                opacity: faint ? 0.5 : 1, legendgroup: key + (faint ? 'f' : ''),
            });
        }
    };
    if (frozen && frozen.kind === res.kind) add(frozen, true);
    add(res, false);
    const layout = layoutBase(`Time (${u.name})`, 'Voltage (V)');
    layout.shapes = (res.markers || []).map(m => ({
        type: 'line', x0: m.t * u.s, x1: m.t * u.s, yref: 'paper', y0: 0, y1: 1,
        line: { color: '#777', width: 1, dash: 'dot' },
    }));
    layout.annotations = (res.markers || []).map((m, i) => ({
        x: m.t * u.s, y: 1 - 0.05 * i, yref: 'paper', text: m.label, showarrow: false, xanchor: 'left', yanchor: 'top',
        font: { color: '#999', size: 10 },
    }));
    Plotly.newPlot('eye-plot', traces, layout, { responsive: true, modeBarButtonsToRemove: ['select2d', 'lasso2d'] });
}

// Density eye of a pattern: log counts over 2 UI, the eye height and width marked.
function drawEyeHeatmap(res) {
    const Plotly = getPlotly();
    const h = res.eyeHist, inf = res.eyeInfo;
    const z = [];
    for (let iy = 0; iy < h.vBins; iy++) {
        const row = new Array(h.tBins);
        for (let ix = 0; ix < h.tBins; ix++) {
            const c = h.counts[iy * h.tBins + ix];
            row[ix] = c > 0 ? Math.log10(1 + c) : null;
        }
        z.push(row);
    }
    const x = Array.from({ length: h.tBins }, (_, i) => 2 * (i + 0.5) / h.tBins);
    const y = Array.from({ length: h.vBins }, (_, i) => h.y0 + (h.y1 - h.y0) * (i + 0.5) / h.vBins);
    const traces = [{
        type: 'heatmap', x, y, z, showscale: false, hoverongaps: false, zsmooth: false,
        colorscale: [[0, '#1d2f6f'], [0.35, '#2c7fb8'], [0.7, '#f2c14e'], [1, '#ffffff']],
        hovertemplate: '%{x:.3f} UI<br>%{y:.4g} V<extra></extra>', name: 'RX',
    }];
    if (frozen && frozen.eyeHist && frozen.eyeHist.tBins === h.tBins) {
        const f = frozen.eyeHist, fz = [];
        for (let iy = 0; iy < f.vBins; iy++) {
            const row = new Array(f.tBins);
            for (let ix = 0; ix < f.tBins; ix++) row[ix] = f.counts[iy * f.tBins + ix] > 0 ? 1 : 0;
            fz.push(row);
        }
        traces.push({ type: 'contour', x, y: Array.from({ length: f.vBins }, (_, i) => f.y0 + (f.y1 - f.y0) * (i + 0.5) / f.vBins),
            z: fz, showscale: false, contours: { coloring: 'lines', start: 0.5, end: 0.5, size: 1 },
            line: { color: '#ddd', width: 1, dash: 'dot' }, name: 'Frozen', hoverinfo: 'skip' });
    }
    const layout = layoutBase(`Time (UI = ${fmtT(inf.ui)})`, 'Voltage (V)');
    layout.xaxis.range = [0, 2];
    layout.showlegend = false;
    layout.shapes = [];
    layout.annotations = [];
    if (isFinite(inf.heightTop)) {
        const open = inf.heightTop > inf.heightBottom;
        const mark = { color: open ? '#4ade80' : '#f87171', width: 2 };
        layout.shapes.push({ type: 'line', x0: 1, x1: 1, y0: inf.heightBottom, y1: inf.heightTop, line: mark });
        if (inf.widthRight > inf.widthLeft) {
            layout.shapes.push({ type: 'line', x0: inf.widthLeft, x1: inf.widthRight, y0: inf.thr, y1: inf.thr, line: mark });
        }
        const off = res.eqChoice ? offsetLabel(res.eqChoice.sampleOffset) : '';
        layout.annotations.push({ x: 1, y: inf.heightTop, text: open ? `EH${off}` : 'closed', showarrow: false,
            yanchor: 'bottom', font: { color: mark.color, size: 10 } });
        if (inf.widthRight > inf.widthLeft) {
            layout.annotations.push({ x: inf.widthRight, y: inf.thr, text: 'EW', showarrow: false, xanchor: 'left', font: { color: mark.color, size: 10 } });
        }
        // The statistical eye's mask for scale; the pass / fail is at the target BER, not of this run.
        const mask = res.statEye && res.statEye.mask;
        if (mask) layout.shapes.push(maskShape(mask, {
            x: 1, vMid: open ? (inf.heightTop + inf.heightBottom) / 2 : inf.thr,
            wMid: inf.widthRight > inf.widthLeft ? (inf.widthLeft + inf.widthRight) / 2 : 1, thr: inf.thr,
        }, { color: '#e5e7eb', width: 1.5, dash: 'dash' }, 'rgba(229,231,235,0.12)'));
    }
    Plotly.newPlot('eye-plot', traces, layout, { responsive: true, modeBarButtonsToRemove: ['select2d', 'lasso2d'] });
}

function drawEyeDiagram(res) {
    if (res.eyeHist) { drawEyeHeatmap(res); return; }
    const Plotly = getPlotly();
    const traces = [];
    const add = (r, faint) => {
        if (!r.eye) return;
        traces.push({
            x: Array.from(r.eye.x), y: Array.from(r.eye.y), type: 'scatter', mode: 'lines',
            name: faint ? 'Frozen' : (r.differential ? 'RX diff' : 'RX'),
            line: { color: faint ? '#aaa' : COLORS[0], width: 1.5, dash: faint ? 'dot' : 'solid' },
            opacity: faint ? 0.5 : 0.85, connectgaps: false,
        });
    };
    if (frozen) add(frozen, true);
    add(res, false);
    const ui = res.eye ? res.eye.ui : NaN;
    const layout = layoutBase(`Time (UI = ${isFinite(ui) ? fmtT(ui) : '-'})`, 'Voltage (V)');
    layout.xaxis.range = [0, 2];
    Plotly.newPlot('eye-plot', traces, layout, { responsive: true, modeBarButtonsToRemove: ['select2d', 'lasso2d'] });
}

function drawSpectrum(res) {
    const Plotly = getPlotly();
    const traces = [];
    const db = (a) => Array.from(a, v => 20 * Math.log10(Math.max(v, 1e-15)));
    const add = (r, faint) => {
        const x = Array.from(r.hplot.f, v => v / 1e9);
        // Current drive: the transimpedance relative to its low-frequency level, the largest
        // value below 100 MHz (above the corner of any coupling capacitor).
        let ref = 1;
        if (r.currentDrive && r.hplot.mag.length) {
            ref = r.hplot.mag[0];
            for (let i = 1; i < r.hplot.f.length && r.hplot.f[i] <= 1e8; i++) ref = Math.max(ref, r.hplot.mag[i]);
        }
        const what = r.currentDrive ? (r.differential ? 'diff RX / diff current, relative to low frequency' : 'RX / current, relative to low frequency')
            : (r.differential ? 'diff RX / diff EMF' : 'RX / EMF');
        traces.push({ x, y: db(Array.from(r.hplot.mag, v => v / ref)), name: faint ? 'Transfer (frozen)' : `Transfer, ${what}`,
            type: 'scatter', mode: 'lines', line: { color: COLORS[0], width: faint ? 1.5 : 2, dash: faint ? 'dot' : 'solid' }, opacity: faint ? 0.5 : 1 });
        if (!faint) traces.push({ x, y: db(r.hplot.stim), name: 'Rising edge spectrum', type: 'scatter', mode: 'lines',
            line: { color: COLORS[1], width: 1.5 } });
    };
    if (frozen) add(frozen, true);
    add(res, false);
    const layout = layoutBase('Frequency (GHz)', 'Magnitude (dB)');
    const vline = (f, label, color) => ({ f: f / 1e9, label, color });
    const lines = [vline(res.fNeed, 'needed bandwidth', '#888'), vline(res.fTop, 'sweep stop (extrapolated above)', '#d97706')];
    layout.shapes = lines.map(l => ({ type: 'line', x0: l.f, x1: l.f, yref: 'paper', y0: 0, y1: 1, line: { color: l.color, width: 1, dash: 'dash' } }));
    layout.annotations = lines.map((l, i) => ({ x: l.f, y: 1 - 0.06 * i, yref: 'paper', text: l.label, showarrow: false, xanchor: 'left', yanchor: 'top', font: { color: l.color, size: 10 } }));
    layout.yaxis.range = [-80, 10];
    // Up to a few times the needed bandwidth, beyond it the edge carries little.
    const fEnd = res.hplot.f.length ? res.hplot.f[res.hplot.f.length - 1] : 0;
    layout.xaxis.range = [0, Math.min(fEnd, 4 * Math.max(res.fNeed, res.fTop)) / 1e9];
    Plotly.newPlot('eye-plot', traces, layout, { responsive: true, modeBarButtonsToRemove: ['select2d', 'lasso2d'] });
}

// Frequency span of the package plot: the bit rate of a pattern (twice its Nyquist
// frequency), else 1 / t_r; 1 to 200 GHz.
function packagePlotSpan() {
    let f = 20e9, nyq = null;
    try {
        if ($('eye-stim').value === 'pattern') {
            const rate = parseQuantity('eye-bitrate', 'rate', 'Bit rate');
            if (rate > 0) { f = rate; nyq = rate / 2; }
        } else {
            const tr = parseQuantity('eye-tr', 'time', 'Rise time');
            if (tr > 0) f = 1 / tr;
        }
    } catch { /* keep the default span */ }
    return { fMax: Math.min(200e9, Math.max(1e9, f)), nyq };
}

// S-parameters of the TX and RX packages from the current inputs, port 1 at the pin and
// port 2 at the die pad, 50 ohm per leg (SDD at 100 ohm for a pair, the legs uncoupled).
// Drawn without a simulation and redrawn as the inputs change.
function drawPackage() {
    const Plotly = getPlotly();
    if (!Plotly) return;
    const diff = app.isDifferential();
    const { fMax, nyq } = packagePlotSpan();
    const n = 400, f = Array.from({ length: n }, (_, i) => fMax * (i + 1) / n);
    const x = f.map(v => v / 1e9);
    const db = (z) => 20 * Math.log10(Math.max(Math.hypot(z[0], z[1]), 1e-15));
    const traces = [], problems = [];
    const sides = [['tx', 'TX', 'eye-padtx', COLORS[0]], ['rx', 'RX', 'eye-padrx', COLORS[1]]];
    for (const [k, side, padId, color] of sides) {
        let m, pad;
        try {
            const p = readPackage(k, side);
            if (!p) continue;
            m = packageModel(p, side);
            pad = parseQuantity(padId, 'cap', `${side} pad capacitance`);
            if (!(pad >= 0)) throw new Error(`${side} pad capacitance must be zero or positive.`);
        } catch (e) {
            problems.push(e.message);
            continue;
        }
        const S = f.map(fi => packageSParams(m, pad, fi));
        const nm = (ij) => `${side} ${diff ? 'SDD' : 'S'}${ij}`;
        traces.push({ x, y: S.map(s => db(s.s21)), name: nm('21'), type: 'scatter', mode: 'lines', line: { color, width: 2 } });
        traces.push({ x, y: S.map(s => db(s.s11)), name: nm('11') + ' (pin)', type: 'scatter', mode: 'lines', line: { color, width: 1.5, dash: 'dash' } });
        traces.push({ x, y: S.map(s => db(s.s22)), name: nm('22') + ' (die)', type: 'scatter', mode: 'lines', line: { color, width: 1.5, dash: 'dot' }, visible: 'legendonly' });
    }
    const layout = layoutBase('Frequency (GHz)', 'Magnitude (dB)');
    layout.xaxis.range = [0, fMax / 1e9];
    layout.shapes = [];
    layout.annotations = [];
    if (nyq) {
        layout.shapes.push({ type: 'line', x0: nyq / 1e9, x1: nyq / 1e9, yref: 'paper', y0: 0, y1: 1, line: { color: '#888', width: 1, dash: 'dash' } });
        layout.annotations.push({ x: nyq / 1e9, y: 1, yref: 'paper', text: 'Nyquist', showarrow: false, xanchor: 'left', yanchor: 'top', font: { color: '#888', size: 10 } });
    }
    const msg = problems.length ? problems.join('<br>') : !traces.length ? 'No package selected (Packages: TX or RX).' : '';
    if (msg) layout.annotations.push({ text: msg, showarrow: false, xref: 'paper', yref: 'paper', x: 0.5, y: 0.5, font: { color: problems.length ? '#f87171' : '#888' } });
    // react: in-place update while typing.
    Plotly.react('eye-plot', traces, layout, { responsive: true, modeBarButtonsToRemove: ['select2d', 'lasso2d'] });
}

// Redraw the package plot at most once per frame while its inputs are edited.
let packageFrame = 0;
function schedulePackagePlot() {
    if ($('eye-view').value !== 'package' || packageFrame) return;
    packageFrame = requestAnimationFrame(() => { packageFrame = 0; drawPackage(); });
}

function fmtT(s) {
    const a = Math.abs(s);
    if (a >= 1e-6) return `${+(s * 1e6).toPrecision(4)} μs`;
    if (a >= 1e-9) return `${+(s * 1e9).toPrecision(4)} ns`;
    return `${+(s * 1e12).toPrecision(4)} ps`;
}

let detailsOpen = false;   // the Simulation details list stays as the user left it

function drawMetrics(res) {
    const el = $('eye-metrics');
    if (!res) { el.innerHTML = ''; return; }
    const rows = res.metrics.list.map(m =>
        `<div${m.note ? ` title="${escapeHtml(m.note)}"` : ''}><span>${escapeHtml(m.label)}</span><span>${escapeHtml(m.value)}</span></div>`).join('');
    const i = res.info;
    const row = (label, value, note) => `<div${note ? ` title="${escapeHtml(note)}"` : ''}><span>${label}</span><span>${escapeHtml(value)}</span></div>`;
    const delay = row(res.differential ? 'Line delay (odd / even)' : 'Line delay', res.tau.map(fmtT).join(' / '));
    const sim = res.kind === 'steady' ? (i.jitterCycles ? `Clock steady state, jitter over ${i.jitterCycles} cycles` : 'Clock steady state')
        : res.kind === 'pattern' ? `Pattern steady state, step responses over ${fmtT(i.window)}`
        : `Transient over ${fmtT(i.window)}`;
    const per = res.kind === 'steady' ? 'half period' : 'bit';
    const details = [
        row('Simulation', sim),
        row('Time step', `${fmtT(i.dt)}${i.samplesPerBit ? ` (${i.samplesPerBit} per ${per})` : ''}, ${i.N} samples`),
        row('Line parameters', res.source),
        ...(res.lowFreq || []).map(lf => row(`${NOTE_NAME[lf.reason]} below ${fmtHz(lf.band)}`, lowFreqPct(lf), lowFreqText(lf))),
    ].join('');
    el.innerHTML = `<div class="eye-metric-grid">${rows}${delay}</div>` +
        `<details class="eye-info"${detailsOpen ? ' open' : ''}><summary>Simulation details</summary><div class="eye-metric-grid">${details}</div></details>`;
    el.querySelector('details').addEventListener('toggle', e => { detailsOpen = e.target.open; });
}

// Mask shape (Fig 8-79 limits) as a Plotly path: top and bottom at the sample point x,
// eh apart around the opening's middle vMid; left and right on the zero-crossing line thr,
// ew apart around the width's middle wMid. A missing limit leaves a single bar.
function maskShape(mask, { x, vMid, wMid, thr }, line, fill) {
    const top = vMid + (mask.eh ?? 0) / 2, bot = vMid - (mask.eh ?? 0) / 2;
    const l = wMid - (mask.ew ?? 0) / 2, r = wMid + (mask.ew ?? 0) / 2;
    const path = mask.eh !== null && mask.ew !== null ? `M ${l},${thr} L ${x},${top} L ${r},${thr} L ${x},${bot} Z`
        : mask.eh !== null ? `M ${x},${bot} L ${x},${top}` : `M ${l},${thr} L ${r},${thr}`;
    return { type: 'path', path, line, fillcolor: fill, layer: 'above' };
}

// Sample point offset from the mean UI centre for a label, '' without one.
function offsetLabel(o) {
    return o ? ` (${o > 0 ? '+' : ''}${+o.toFixed(3)} UI)` : '';
}

// Statistical eye: log10 probability density over 2 UI (the eye centre at 1 UI), BER
// contours by decade down to the target, the eye height and width at the target marked.
function drawStatEye(res) {
    const Plotly = getPlotly();
    const s = res.statEye;
    if (!s) {
        Plotly.newPlot('eye-plot', [], { ...layoutBase('UI', 'Voltage (V)'), annotations: [{ text: 'The statistical eye is computed for bit patterns with "Statistical eye: Compute" on.',
            showarrow: false, xref: 'paper', yref: 'paper', x: 0.5, y: 0.5, font: { color: '#888' } }] }, { responsive: true });
        return;
    }
    const { x, y, density, logBer } = s.plot;
    const lt = Math.log10(s.ber), levels = [];
    for (let e = -3; e > lt + 1e-9; e -= 3) levels.push(e);
    levels.push(lt);
    let dMin = Infinity;
    for (const row of density) for (const d of row) if (d !== null) dMin = Math.min(dMin, d);
    const traces = [{
        type: 'heatmap', x, y, z: density, showscale: false, hoverongaps: false, zsmooth: false, zmin: Math.max(dMin, lt - 4), zmax: 0,
        colorscale: [[0, '#1d2f6f'], [0.35, '#2c7fb8'], [0.7, '#f2c14e'], [1, '#ffffff']],
        hovertemplate: '%{x:.3f} UI<br>%{y:.4g} V<br>log10 p %{z:.1f}<extra></extra>', name: 'Density',
    }];
    // One contour trace per level: Plotly spaces contour levels evenly.
    const contour = (r, e, color, width, dash, name) => ({
        type: 'contour', x: r.plot.x, y: r.plot.y, z: r.plot.logBer, showscale: false, hoverinfo: 'skip', name,
        contours: { coloring: 'none', start: e, end: e, size: 1, showlabels: !dash, labelfont: { color, size: 9 } },
        line: { color, width, dash: dash ? 'dot' : 'solid', smoothing: 0.6 },
    });
    for (const e of levels) traces.push(contour(s, e, e === lt ? '#ffffff' : '#9fb7d9', e === lt ? 2 : 1, false, `BER 1e${Math.round(e)}`));
    if (frozen && frozen.statEye) traces.push(contour(frozen, Math.log10(frozen.statEye.ber), '#ddd', 1.5, true, 'Frozen'));
    const layout = layoutBase(`Time (UI = ${fmtT(s.ui)})`, 'Voltage (V)');
    layout.xaxis.range = [0, 2];
    layout.yaxis.range = [y[0], y[y.length - 1]];
    layout.showlegend = false;
    layout.shapes = [];
    layout.annotations = [];
    const mark = (open) => ({ color: open ? '#4ade80' : '#f87171', width: 2 });
    // EH at the sample point, labelled with its offset from the mean UI centre.
    const cAt = 1 - s.centre;
    if (s.height > 0) {
        layout.shapes.push({ type: 'line', x0: cAt, x1: cAt, y0: s.sampleBottom, y1: s.sampleTop, line: mark(true) });
        layout.annotations.push({ x: cAt, y: s.sampleTop, text: `EH${offsetLabel(s.offset)}`, showarrow: false, yanchor: 'bottom', font: { color: '#4ade80', size: 10 } });
    }
    if (s.width > 0) {
        layout.shapes.push({ type: 'line', x0: cAt + s.widthLeft, x1: cAt + s.widthRight, y0: s.thr, y1: s.thr, line: mark(true) });
        layout.annotations.push({ x: cAt + s.widthRight, y: s.thr, text: 'EW', showarrow: false, xanchor: 'left', font: { color: '#4ade80', size: 10 } });
    } else {
        layout.annotations.push({ x: 1, y: s.thr, text: 'closed', showarrow: false, font: { color: '#f87171', size: 11 } });
    }
    if (s.mask) {
        const color = s.mask.pass ? '#4ade80' : '#f87171';
        layout.shapes.push(maskShape(s.mask, {
            x: cAt, vMid: s.height > 0 ? (s.sampleTop + s.sampleBottom) / 2 : s.thr,
            wMid: s.width > 0 ? cAt + (s.widthLeft + s.widthRight) / 2 : cAt, thr: s.thr,
        }, { color, width: 1.5, dash: 'dash' }, s.mask.pass ? 'rgba(74,222,128,0.15)' : 'rgba(248,113,113,0.25)'));
        layout.annotations.push({ x: 0.02, y: 0.98, xref: 'paper', yref: 'paper', xanchor: 'left', yanchor: 'top', showarrow: false,
            text: s.mask.pass ? 'Mask: pass' : 'Mask: fail', font: { color, size: 12 } });
    }
    Plotly.newPlot('eye-plot', traces, layout, { responsive: true, modeBarButtonsToRemove: ['select2d', 'lasso2d'] });
}

// Pulse response at the slicer: the equalized response to one bit, in UI from its main
// cursor, the cursors marked (DFE taps filled).
function drawPulse(res) {
    const Plotly = getPlotly();
    const traces = [];
    const add = (r, faint) => {
        if (!r.pulse) return;
        traces.push({ x: Array.from(r.pulse.x), y: Array.from(r.pulse.y), type: 'scatter', mode: 'lines',
            name: faint ? 'Frozen' : 'Pulse response', line: { color: faint ? '#aaa' : COLORS[0], width: faint ? 1.5 : 2, dash: faint ? 'dot' : 'solid' } });
        if (faint) return;
        const c = r.pulse.cursors;
        const dfe = c.filter(x => x.k >= 1 && x.k <= r.pulse.dfeTaps), other = c.filter(x => !(x.k >= 1 && x.k <= r.pulse.dfeTaps));
        traces.push({ x: other.map(x => x.k), y: other.map(x => x.value), type: 'scatter', mode: 'markers', name: 'Cursors',
            marker: { color: COLORS[1], size: 7 }, hovertemplate: 'cursor %{x}: %{y:.4g} V<extra></extra>' });
        // The taps themselves (equal to the cursors unless at their limits).
        if (dfe.length) traces.push({ x: dfe.map(x => x.k), y: dfe.map(x => r.pulse.dfe && r.pulse.dfe[x.k - 1] !== undefined ? r.pulse.dfe[x.k - 1] : x.value), type: 'scatter', mode: 'markers', name: 'DFE taps',
            marker: { color: COLORS[2], size: 9, symbol: 'diamond' }, hovertemplate: 'DFE tap %{x}: %{y:.4g} V<extra></extra>' });
    };
    if (frozen && frozen.pulse) add(frozen, true);
    add(res, false);
    if (!res.pulse) {
        Plotly.newPlot('eye-plot', [], { ...layoutBase('UI', 'Voltage (V)'), annotations: [{ text: 'The pulse response is computed with TX or RX equalization.', showarrow: false, xref: 'paper', yref: 'paper', x: 0.5, y: 0.5, font: { color: '#888' } }] }, { responsive: true });
        return;
    }
    const layout = layoutBase('Time from the main cursor (UI)', 'Voltage (V)');
    layout.xaxis.dtick = 1;
    layout.xaxis.range = [-4, Math.max(16, res.pulse.dfeTaps + 4)];
    Plotly.newPlot('eye-plot', traces, layout, { responsive: true, modeBarButtonsToRemove: ['select2d', 'lasso2d'] });
}

function draw() {
    const Plotly = getPlotly();
    if (!Plotly) return;
    const view = $('eye-view').value;
    if (view === 'package') { drawPackage(); drawMetrics(lastResult); return; }
    if (!lastResult) return;
    if (view === 'eye' && (lastResult.eye || lastResult.eyeHist)) drawEyeDiagram(lastResult);
    else if (view === 'pulse') drawPulse(lastResult);
    else if (view === 'stat') drawStatEye(lastResult);
    else if (view === 'spectrum') drawSpectrum(lastResult);
    else drawWave(lastResult);
    drawMetrics(lastResult);
}

function exportCsv() {
    if (!lastResult) return;
    const { csv, differential } = lastResult;
    const keys = Object.keys(csv.traces);
    const lines = [`# Eye tab transient, ${differential ? 'differential' : 'single-ended'}, voltages in V`,
        ['time_s', ...keys].join(',')];
    for (let i = 0; i < csv.t.length; i++) {
        lines.push([csv.t[i].toExponential(9), ...keys.map(k => csv.traces[k][i].toPrecision(9))].join(','));
    }
    const blob = new Blob([lines.join('\n') + '\n'], { type: 'text/csv' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = 'transient.csv';
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
}

function toggleFreeze() {
    const btn = $('eye-freeze-btn');
    if (frozen) { frozen = null; btn.textContent = 'Freeze'; btn.classList.remove('freeze-active'); }
    else if (lastResult) { frozen = lastResult; btn.textContent = 'Unfreeze'; btn.classList.add('freeze-active'); }
    draw();
}

// ---------------------------------------------------------------- interface presets

function applyPreset(name) {
    const p = PRESETS[name];
    if (!p) return;
    for (const [id, v] of Object.entries({ ...PRESET_BASE, ...p })) {
        const el = $(id);
        if (!el) continue;
        if (el.type === 'checkbox') el.checked = !!v; else el.value = v;
    }
    updateVisibility();
    const label = $('eye-preset').selectedOptions[0].textContent;
    if (p.differential && !app.isDifferential()) {
        setNotice([`${label} is a differential interface: choose a differential line type for it.`]);
    } else {
        setNotice(null);
        setStatus(`${label}: typical values filled in. Simulate to run.`);
    }
}

// ---------------------------------------------------------------- setup

const SETTINGS_HIDDEN_KEY = 'eye_settings_hidden';

// Hides the settings panel so the plot gets the whole tab; the choice persists.
function setSettingsHidden(hidden) {
    $('eye-settings').classList.toggle('collapsed', hidden);
    const btn = $('eye-settings-btn');
    btn.textContent = hidden ? 'Show settings' : 'Hide settings';
    btn.setAttribute('aria-expanded', String(!hidden));
    try { localStorage.setItem(SETTINGS_HIDDEN_KEY, hidden ? '1' : '0'); } catch { /* unavailable */ }
    window.dispatchEvent(new Event('resize'));
}

/**
 * ctx: { getParams, getSweepState, solveJob(type, payload, handlers), stopSolveJob,
 *        log, isBusy, isDifferential, isSelfReferenced, interpTolerance }
 */
function initEyeTab(ctx) {
    app = ctx;
    $('btn-eye-run').addEventListener('click', runEye);
    $('btn-eye-stop').addEventListener('click', stopEye);
    $('eye-export-btn').addEventListener('click', exportCsv);
    $('eye-freeze-btn').addEventListener('click', toggleFreeze);
    $('eye-settings-btn').addEventListener('click', () => setSettingsHidden(!$('eye-settings').classList.contains('collapsed')));
    let hidden = false;
    try { hidden = localStorage.getItem(SETTINGS_HIDDEN_KEY) === '1'; } catch { /* unavailable */ }
    setSettingsHidden(hidden);
    $('eye-view').addEventListener('change', () => { updateVisibility(); draw(); });
    for (const id of ['eye-show-rx', 'eye-show-tx', 'eye-show-src', 'eye-show-legs', 'eye-show-cm']) {
        $(id).addEventListener('change', draw);
    }
    $('eye-preset').addEventListener('change', (e) => applyPreset(e.target.value));
    for (const x of ['tx', 'rx']) $(`eye-pkg${x}-fill`).addEventListener('change', () => fillPackage(x));
    const panel = $('eye-settings');
    panel.addEventListener('change', updateVisibility);
    panel.addEventListener('input', updateVisibility);
    panel.addEventListener('keydown', (e) => { if (e.key === 'Enter' && e.target.tagName === 'INPUT') runEye(); });
}

function onEyeTabShown() {
    updateVisibility();
    const Plotly = getPlotly(), c = $('eye-plot');
    if (lastResult || $('eye-view').value === 'package') draw();
    else if (Plotly && c && !c.data) {
        Plotly.newPlot('eye-plot', [], { ...layoutBase('Time', 'Voltage (V)'),
            annotations: [{ text: 'No results. Click Simulate.', showarrow: false, xref: 'paper', yref: 'paper', x: 0.5, y: 0.5, font: { color: '#888' } }] },
            { responsive: true });
    }
}

export { initEyeTab, onEyeTabShown, isBusy as eyeBusy, updateVisibility as updateEyeVisibility, EYE_FIELDS, EYE_DEFAULTS,
    eyeKeyActive, readEyeSetting, writeEyeSetting, parseQuantity };
