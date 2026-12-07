// Fuzzer: the Modes tab frequency sweep (TriBackend.sweepModes) on random geometries of
// every line type. The sweep has three parts that can fail on their own: the reduced
// basis (a mode missing or invented between the anchor solves), the tracking (a curve
// that changes mode, breaks or has a hole) and the mode solver itself.
//
// Case kinds:
//   native    - the QS vs full-wave generator's native line types, as drawn
//   boxed     - the same inside a closed metal box (side walls and lid)
//   homog     - a boxed stripline with one dielectric
//   custom    - the generator's custom geometries
//   waveguide - rectangular waveguide, random aspect, fill and corner radius
//   coax      - coaxial line, random ratio and fill
//
// Checks:
//   FULL   the sweep against the full mode search at three of its frequencies on the
//          same mesh: same modes, same eps_eff. The listed modes of a point belong to
//          the curves.
//   TRACK  no curve has a hole, starts away from its cutoff or ends below the top of
//          the sweep with room under the mode cap, or jumps (one step far larger than
//          the steps beside it). Bounds for where a curve can start come from
//          d(beta^2)/d(k^2) <= max eps_r.
//          On a closed homogeneous cross-section (homog, waveguide) the fields do not
//          change with frequency, eps_eff = eps_r - (kc/k)^2 with kc fixed: kc along
//          every curve must stay put. A curve that changes mode does not.
//   SHAPE  eps_eff <= max eps_r, and on nominal (non-causal) materials no curve falls
//          with frequency.
//   TEM    the quasi-TEM modes of the sweep against eps_eff_mode of the default
//          full-wave solve (its own mesh and mode pick) at three frequencies, and
//          their curves span the sweep. Not held when the default solve warns about
//          its mode pick.
//   EXACT  closed forms: waveguide eps_eff = eps_r - (fc/f)^2 for every TE/TM mode,
//          coax TEM eps_eff = eps_r and the TE11 cutoff, homog TEM eps_eff = eps_r.
//   LOSS   attenuations finite and not negative, on closed homogeneous cross-sections
//          alpha_d = k0^2 eps_r tand / (2 beta).
//
// Usage:    node tests/fuzz_modes_sweep.js [N] [seed]
// Parallel: node tests/fuzz_parallel.mjs --fuzzer modes [-j jobs] [N] [seed]
// ONLY=4,11 solves just those case indices, KIND=coax,homog just those kinds (the
// others are drawn and skipped). VERBOSE=1 prints the curves of a failing case.

import { createRng, randomSpec, randomCustomSpec, buildSolver } from './fuzz_qs_vs_fullwave.js';
import { sweepTop, maxEr } from './fuzz_fullwave_self.js';
import { RectWaveguideSolver } from '../src/rect_waveguide.js';
import { CoaxSolver } from '../src/coax.js';

const C0 = 299792458;
const F_CAP = 200e9;
const ADAPTIVE = { max_iters: 10, energy_tol: 0.01, param_tol: 0.05, max_nodes: 20000, min_converged_passes: 2 };
// The Modes tab's refinement settings (app_solver.runModesSolve).
const MODES_OPTS = { maxRefineIters: 10, refineTol: 0.01, maxNodes: 20000, minConvergedPasses: 2, certify: false, wavelengthDensity: 8 };

const FULL_MATCH = 1e-3;     // a sweep mode and a full-search mode are the same within this (relative to max(1, eps))
const FULL_TOL = 1e-4;       // and must then agree within this
const DAMPED = 0.5;          // |Im gamma^2| / |Re gamma^2| above which a mode is not compared
const EDGE = 3e-3;           // modes this close to the window's lower end may be on either side of it
const START_MARGIN = 0.02;   // of max eps_r: a curve may start or end this far inside the window
const JUMP = 3, JUMP_TOL = 0.004;
const MONO_TOL = 0.002;
const BOUND_TOL = 0.01;       // numerical dispersion of the mesh at the top of the sweep
const KC_TOL = 0.02;         // spread of (kc/k_top)^2 along a curve, relative to eps_r
const TEM_GATE = 0.015;      // quasi-TEM eps_eff, sweep vs default solve
const EXACT_TOL = 0.01;      // closed forms, absolute in eps_eff / eps_r
const LOSS_TOL = 0.03;

const PICK_WARNINGS = new Set(['floating-grounds', 'wall-tied-grounds', 'eigen-ambiguous', 'eigensolve',
    'eigen-anchor', 'no-quasi-tem', 'near-surface-wave-limit', 'weakly-bound', 'open-boundary']);

export function parseArgs(args) {
    return {
        N: parseInt(args[0]) || 12,
        seed: args[1] !== undefined ? parseInt(args[1]) : 1,
        only: process.env.ONLY ? new Set(process.env.ONLY.split(',').map(Number)) : null,
        kinds: process.env.KIND ? new Set(process.env.KIND.split(',')) : null,
        verbose: !!process.env.VERBOSE,
    };
}

export function printHeader(cfg) {
    console.log(`\n### Fuzz Modes sweep (tracking, full search, default solve, closed forms) — N=${cfg.N} seed=${cfg.seed} ###\n`);
}

const KINDS = [['native', 0.35], ['boxed', 0.2], ['homog', 0.1], ['custom', 0.15], ['waveguide', 0.1], ['coax', 0.1]];

// Every case is drawn so the stream does not depend on ONLY or KIND.
export function drawCases(cfg) {
    const nat = createRng(cfg.seed), cus = createRng((cfg.seed ^ 0x51ed270b) >>> 0);
    const x = createRng((cfg.seed ^ 0x2f6b1c35) >>> 0);
    const cases = [];
    for (let i = 0; i < cfg.N; i++) {
        let u = x.f(0, 1), kind = KINDS[KINDS.length - 1][0];
        for (const [k, p] of KINDS) { if (u < p) { kind = k; break; } u -= p; }
        let spec;
        if (kind === 'waveguide') {
            const a = x.logf(1e-3, 60e-3), b = a * x.f(0.25, 1);
            spec = { tl: 'waveguide', a, b, er: x.bool(0.5) ? 1 : x.f(1.5, 10), tand: x.bool(0.5) ? x.f(0.001, 0.02) : 0,
                r: x.bool(0.25) ? x.f(0.05, 0.45) * b : 0, use_causal: x.bool(0.25) };
        } else if (kind === 'coax') {
            const D = x.logf(0.5e-3, 10e-3);
            spec = { tl: 'coax', D, d: D / x.f(1.5, 6), er: x.bool(0.2) ? 1 : x.f(1.4, 6), tand: x.f(0, 0.02), use_causal: x.bool(0.25) };
        } else if (kind === 'custom') {
            spec = randomCustomSpec(cus);
        } else {
            do { spec = randomSpec(nat); } while (kind === 'homog' && !(spec.tl === 'stripline' || spec.tl === 'diff_stripline'));
            if (kind === 'boxed' || kind === 'homog') box(spec, x);
            if (kind === 'homog') {
                spec.er_top = spec.er; spec.tand_top = spec.tand;
                spec.use_top_diel = false; spec.use_causal = false;
            }
        }
        // Sweep: top at xTop times the first transverse resonance, a span of 3..40 below it.
        spec.ms = { kind, xTop: x.logf(0.3, 4), span: x.logf(3, 40), nPts: Math.round(x.f(12, 40)), nev: Math.round(x.f(4, 8)),
            shrink: x.bool(0.5), pick: [x.f(0, 1), x.f(0, 1)] };
        if (cfg.only && !cfg.only.has(i)) continue;
        if (cfg.kinds && !cfg.kinds.has(kind)) continue;
        cases.push({ i, spec });
    }
    return cases;
}

// Close a native spec in a metal box.
function box(spec, x) {
    spec.use_enclosure = true; spec.use_side_gnd = true; spec.use_top_gnd = true;
    spec.enclosure_style = 'box';
    if (spec.tl === 'broadside_stripline') {
        if (typeof spec.enclosure_width !== 'number') spec.enclosure_width = (spec.bs_w + 2 * Math.abs(spec.bs_x_offset)) * x.f(3, 8);
        return;
    }
    const isDiff = spec.tl.includes('diff');
    let span = isDiff ? 2 * spec.w + spec.trace_spacing : spec.w;
    if (spec.tl.includes('gcpw')) span += (isDiff ? 0 : spec.w) + 2 * (spec.gap + (spec.gnd_width ?? spec.via_gap));
    if (typeof spec.enclosure_width !== 'number') spec.enclosure_width = span * x.f(2.5, 6) + 2 * spec.gnd_thickness;
    if (!spec.tl.includes('stripline') && typeof spec.enclosure_height !== 'number')
        spec.enclosure_height = (spec.h + Math.abs(spec.t)) * x.f(1.5, 4);
}

function makeSolver(spec, freq) {
    let s;
    if (spec.tl === 'waveguide') s = new RectWaveguideSolver({ width: spec.a, height: spec.b, epsilon_r: spec.er, tan_delta: spec.tand, corner_radius: spec.r, freq });
    else if (spec.tl === 'coax') s = new CoaxSolver({ inner_diameter: spec.d, dielectric_diameter: spec.D, epsilon_r: spec.er, tan_delta: spec.tand, freq });
    else { s = buildSolver({ ...spec, freq }, 'triangular'); }
    if (spec.tl === 'waveguide' || spec.tl === 'coax') s.use_causal_materials = !!spec.use_causal;
    s.mesh_backend = 'triangular';
    s.freq = freq;
    return s;
}

// Top of the sweep before xTop: the first transverse resonance of the cross-section.
function firstResonance(spec, s) {
    if (spec.tl === 'waveguide') return C0 / (2 * Math.max(spec.a, spec.b) * Math.sqrt(spec.er));
    if (spec.tl === 'coax') return C0 / (Math.PI * (spec.d + spec.D) / 2 * Math.sqrt(spec.er));
    if (spec.tl === 'custom') {
        // Dielectric stack height and half the signal span, at the largest eps_r.
        const ds = s.dielectrics.filter(d => d.epsilon_r > 1.0001), sig = s.conductors.filter(c => c.is_signal);
        const er = Math.max(1, ...ds.map(d => d.epsilon_r));
        const H = ds.length ? Math.max(...ds.map(d => d.y_max)) - Math.min(...ds.map(d => d.y_min)) : 0;
        const span = sig.length ? Math.max(...sig.map(c => c.x_max)) - Math.min(...sig.map(c => c.x_min)) : 0;
        const D = Math.max(H, span / 2) || 1e-3;
        return C0 / (4 * D * Math.sqrt(er));
    }
    let f = sweepTopRaw(spec);
    if (spec.use_side_gnd && typeof spec.enclosure_width === 'number')
        f = Math.min(f, C0 / (2 * spec.enclosure_width * Math.sqrt(maxEr(spec))));
    return f;
}
// sweepTop without its cap: the cap is applied after xTop here.
function sweepTopRaw(spec) {
    let lo = 0, x = 1;
    // sweepTop is min(F_CAP, x * f1): a small x keeps it below the cap.
    for (let k = 0; k < 60; k++) { lo = sweepTop(spec, x); if (lo < 199e9) break; x /= 4; }
    return lo / x;
}

// The frequency list of a case, and its sweep: { s, r, tSweep }.
export function caseFreqs(spec) {
    const m = spec.ms;
    // A waveguide sweep reaches above the first cutoff.
    const fTop = Math.min(F_CAP, (spec.tl === 'waveguide' ? Math.max(1.3, m.xTop) : m.xTop) * firstResonance(spec, makeSolver(spec, 1e9)));
    return lin(fTop / m.span, fTop, m.nPts);
}
export async function runSweep(spec, freqs) {
    const m = spec.ms, s = makeSolver(spec, freqs[freqs.length - 1]);
    const open = (s.boundaries || []).some(b => b === 'open');
    const t0 = performance.now();
    const r = await quiet(() => s.sweepModes(freqs, m.nev, null, { ...MODES_OPTS, shrinkDomain: m.shrink && open && spec.tl !== 'coax' }));
    return { s, r, tSweep: (performance.now() - t0) / 1e3 };
}

const lin = (a, b, n) => Array.from({ length: n }, (_, i) => a + (b - a) * i / (n - 1));
const fmtF = f => f >= 1e9 ? `${(f / 1e9).toFixed(2)}G` : `${(f / 1e6).toFixed(1)}M`;
const quiet = async fn => {
    const log = console.log, warn = console.warn;
    console.log = () => {}; console.warn = () => {};
    try { return await fn(); } finally { console.log = log; console.warn = warn; }
};

// ---- Bessel functions for the coax TE11 cutoff (integral forms, x > 0.05) ----
function simpson(fn, a, b, n) {
    const h = (b - a) / n;
    let s = fn(a) + fn(b);
    for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * fn(a + i * h);
    return s * h / 3;
}
const besselJ = (n, x) => simpson(t => Math.cos(n * t - x * Math.sin(t)), 0, Math.PI, 400) / Math.PI;
function besselY(n, x) {
    const T = Math.asinh(60 / x) + 1;
    const a = simpson(t => Math.sin(x * Math.sin(t) - n * t), 0, Math.PI, 400);
    const b = simpson(t => (Math.exp(n * t) + (n % 2 ? -1 : 1) * Math.exp(-n * t)) * Math.exp(-x * Math.sinh(t)), 0, T, 4000);
    return (a - b) / Math.PI;
}
// kc of the coax TE11 mode: J1'(kc a) Y1'(kc b) = J1'(kc b) Y1'(kc a), first root.
export function coaxTE11(a, b) {
    const dJ = x => besselJ(0, x) - besselJ(1, x) / x, dY = x => besselY(0, x) - besselY(1, x) / x;
    const F = kc => dJ(kc * a) * dY(kc * b) - dJ(kc * b) * dY(kc * a);
    const k0 = 2 / (a + b);
    let lo = 0.5 * k0, hi = 0.5 * k0, flo = F(lo);
    for (let k = 0; k < 40; k++) {
        hi *= 1.05;
        if (F(hi) * flo < 0) break;
        lo = hi; flo = F(lo);
    }
    for (let k = 0; k < 50; k++) {
        const mid = 0.5 * (lo + hi), fm = F(mid);
        if (fm * flo <= 0) hi = mid; else { lo = mid; flo = fm; }
    }
    return 0.5 * (lo + hi);
}

// ---- Curve checks ----
// tracks: [{ parity, status, eps }], ctx: { freqs, eLo, erMax, cap, causal }.
// Returns { track: [...], shape: [...] } messages, worst per kind.
export function curveIssues(tracks, ctx) {
    const { freqs, eLo, erMax, cap, causal } = ctx;
    const nf = freqs.length;
    const worst = { track: {}, shape: {} };
    const note = (cat, kind, size, text) => { if (!worst[cat][kind] || size > worst[cat][kind].size) worst[cat][kind] = { size, text }; };
    // Modes of a pencil (parity) at a point: the cap applies per pencil.
    const count = (parity, i) => tracks.reduce((n, t) => n + (t.parity === parity && t.eps[i] != null ? 1 : 0), 0);
    const margin = START_MARGIN * erMax;
    tracks.forEach((t, ti) => {
        const e = t.eps, have = e.map(v => v != null), a = have.indexOf(true), b = have.lastIndexOf(true);
        if (a < 0) { note('track', 'empty', 1, `curve ${ti} has no point`); return; }
        const id = `curve ${ti}${t.parity ? ' ' + t.parity : ''} (${t.status})`;
        for (let i = a; i <= b; i++) if (!have[i]) note('track', 'hole', 1, `${id} has a hole at ${fmtF(freqs[i])}`);
        // The slowest a mode can fall towards lower frequency keeps it in the window at
        // the point before its first: it was missed there.
        if (a > 0 && count(t.parity, a - 1) < cap) {
            const lb = erMax - (erMax - e[a]) * (freqs[a] / freqs[a - 1]) ** 2;
            if (lb > eLo + margin) note('track', 'start', lb - eLo,
                `${id} starts at ${fmtF(freqs[a])} with eps ${e[a].toFixed(3)}: at ${fmtF(freqs[a - 1])} it is above ${lb.toFixed(3)}, inside the window`);
        }
        if (b < nf - 1 && !causal && count(t.parity, b + 1) < cap && e[b] > eLo + margin)
            note('track', 'end', e[b] - eLo, `${id} ends at ${fmtF(freqs[b])} with eps ${e[b].toFixed(3)}, inside the window`);
        for (let k = a; k <= b; k++) {
            if (!have[k]) continue;
            if (e[k] > erMax * (1 + BOUND_TOL)) note('shape', 'above', e[k] / erMax, `${id} eps ${e[k].toFixed(4)} above max eps_r ${erMax.toFixed(3)} at ${fmtF(freqs[k])}`);
            if (k > a && have[k - 1] && !causal && !ctx.leaky && t.status === 'propagating' && e[k] < e[k - 1] - MONO_TOL * Math.max(1, e[k]))
                note('shape', 'mono', e[k - 1] - e[k], `${id} eps falls ${e[k - 1].toFixed(4)} -> ${e[k].toFixed(4)} at ${fmtF(freqs[k])}`);
            // A step far larger than the steps on both sides of it.
            if (k >= a + 2 && k <= b - 1 && have[k - 1] && have[k - 2] && have[k + 1]) {
                const s = Math.abs(e[k] - e[k - 1]), s0 = Math.abs(e[k - 1] - e[k - 2]), s1 = Math.abs(e[k + 1] - e[k]);
                const allow = JUMP * Math.max(s0, s1) + JUMP_TOL * Math.max(1, e[k]);
                if (s > allow) note('track', 'jump', s / allow, `${id} jumps ${e[k - 1].toFixed(4)} -> ${e[k].toFixed(4)} at ${fmtF(freqs[k])} (steps beside it ${s0.toExponential(1)}, ${s1.toExponential(1)})`);
            }
        }
    });
    return { track: Object.values(worst.track).map(w => w.text), shape: Object.values(worst.shape).map(w => w.text) };
}

// (kc / k_top)^2 = (eps_r - eps_eff) (f / f_top)^2 along each curve of a homogeneous
// closed cross-section: fixed for a mode.
function kcIssues(tracks, freqs, er) {
    const out = [], fT = freqs[freqs.length - 1];
    let worst = 0;
    tracks.forEach((t, ti) => {
        const q = t.eps.map((e, i) => e == null ? null : (er - e) * (freqs[i] / fT) ** 2).filter(v => v != null);
        if (q.length < 2) return;
        const spread = (Math.max(...q) - Math.min(...q)) / er;
        worst = Math.max(worst, spread);
        if (spread > KC_TOL) out.push(`curve ${ti}${t.parity ? ' ' + t.parity : ''}: (kc/k_top)^2 runs ${Math.min(...q).toFixed(4)} .. ${Math.max(...q).toFixed(4)} along it (a mode has one cutoff)`);
    });
    return { issues: out, worst };
}

function fmtSpec(spec, freqs) {
    const u = (x, sc = 1e3, d = 3) => (x * sc).toFixed(d);
    const m = spec.ms;
    let s = `${m.kind}/${spec.tl}`;
    if (spec.tl === 'waveguide') s += ` a=${u(spec.a)}mm b=${u(spec.b)}mm er=${spec.er.toFixed(2)} r=${u(spec.r)}mm`;
    else if (spec.tl === 'coax') s += ` d=${u(spec.d)}mm D=${u(spec.D)}mm er=${spec.er.toFixed(2)}`;
    else if (spec.tl === 'custom') s += ` [${(spec.tags || []).join(',')}]`;
    else if (spec.tl === 'broadside_stripline') s += ` w=${u(spec.bs_w)}mm off=${u(spec.bs_x_offset)}mm hM=${u(spec.bs_h_middle)}mm`;
    else {
        s += ` w=${u(spec.w)}mm h=${u(spec.h)}mm t=${u(spec.t, 1e6, 1)}um er=${spec.er.toFixed(2)}`;
        if (spec.trace_spacing) s += ` gap=${u(spec.trace_spacing)}mm`;
        if (spec.tl.includes('stripline') && spec.er_top !== spec.er) s += ` er_top=${spec.er_top.toFixed(2)}`;
        const feats = ['use_sm', 'use_top_diel', 'use_gnd_cut', 'use_enclosure'].filter(k => spec[k])
            .map(k => k === 'use_enclosure' && spec.enclosure_style ? `enclosure:${spec.enclosure_style}` : k.replace('use_', ''));
        if (feats.length) s += ` [${feats.join(',')}]`;
    }
    if (freqs) s += ` ${fmtF(freqs[0])}..${fmtF(freqs[freqs.length - 1])} x${freqs.length} nev=${m.nev}`;
    if (spec.use_causal) s += ' causal';
    return s;
}

// Sweep one case and check it. Returns a plain (cloneable) record.
export async function evaluateCase(i, spec, cfg) {
    const m = spec.ms;
    const res = { i, kind: m.kind, tl: spec.tl, desc: fmtSpec(spec), lines: [], status: 'checked', ok: false,
        cats: {}, notes: [], stats: {} };
    const fail = (cat, text) => { (res.cats[cat] ||= []).push(text); };
    let s, freqs, r, tSweep;
    try {
        freqs = caseFreqs(spec);
        res.desc = fmtSpec(spec, freqs);
        ({ s, r, tSweep } = await runSweep(spec, freqs));
        if (r.error) throw new Error(r.error);
    } catch (e) {
        const msg = String(e && e.message || e);
        if (/cannot be meshed|too large|Reduce Max Nodes|wavelength/i.test(msg)) { res.status = 'rejected'; res.lines.push(`[${i}] ○ not meshable: ${msg.slice(0, 110)}\n      ${res.desc}`); }
        else if (/must be|invalid|exceeds|overlap|outside|too close|at least|greater than|less than/i.test(msg)) { res.status = 'skipped'; }
        else { res.status = 'crash'; res.lines.push(`[${i}] ✗ CRASH ${msg.slice(0, 300)}\n      ${res.desc}`); }
        return res;
    }
    const tri = s._modesBackend, nf = freqs.length, fT = freqs[nf - 1];
    const abc = tri._sweep.abc, isOpen = !!(abc.left || abc.right || abc.top || abc.bottom);
    const eLo = isOpen ? 1 : 1e-4;
    const causal = !!s.use_causal_materials;
    const warn = new Set((r.warnings || []).map(w => w.type));
    const closedHomog = !isOpen && (m.kind === 'homog' || m.kind === 'waveguide');
    const er = spec.er;

    // Largest eps_r at both ends of the sweep (the causal model raises it towards low f).
    let erMax = 1;
    const erAt = () => { let v = 1; for (const e of tri.mesh.epsMap) if (e.re > v) v = e.re; return v; };

    // ---- FULL: against the full search on the same mesh, and the listed modes ----
    const at = [...new Set([0, Math.round(m.pick[0] * (nf - 1)), Math.round(m.pick[1] * (nf - 1)), nf - 1])].sort((a, b) => a - b);
    let fullDiff = 0, nRef = 0, nDamped = 0, miss = [], extra = [];
    const tem = new Map();   // point -> quasi-TEM modes of the sweep
    for (const k of at) {
        const ins = tri.inspectSweep(k);
        erMax = Math.max(erMax, erAt());
        const listed = ins.modes || [];
        for (const md of listed) {
            const te = r.tracks[md.track] && r.tracks[md.track].eps[k];
            if (te == null || Math.abs(te - md.eps_eff) > 1e-9) fail('full', `listed mode eps ${md.eps_eff.toFixed(5)} at ${fmtF(freqs[k])} is not on its curve ${md.track} (${te})`);
            for (const q of ['alpha_c', 'alpha_d']) {
                if (md.status === 'spurious' || md[q] == null) continue;
                if (!Number.isFinite(md[q]) || md[q] < -1e-6 * Math.max(1, Math.abs(md.alpha_total || 0)))
                    fail('loss', `${q} = ${md[q]} at ${fmtF(freqs[k])}, eps ${md.eps_eff.toFixed(4)}`);
            }
        }
        tem.set(k, listed.filter(md => md.status !== 'spurious' && md.overlap >= 0.5));
        // A mode that radiates strongly into an open wall (|Im gamma^2| a large part of
        // |Re gamma^2|) is outside what the slicing of the full search settles, and is
        // compared in neither list.
        const damped = md => Math.abs(md.g2Im) > DAMPED * Math.abs(md.g2Re);
        nDamped += listed.filter(damped).length;
        const mine = listed.filter(md => !damped(md)).map(md => md.eps_eff);
        tri._modesCache = null;
        const ref = await quiet(() => tri.solveModes(freqs[k], m.nev));
        if (ref.error) { res.notes.push(`full search failed at ${fmtF(freqs[k])}: ${ref.error.slice(0, 60)}`); continue; }
        const hunted = (ref.modes || []).filter(md => md.hunted);
        const rf = (ref.modes || []).filter(md => !md.hunted && md.status !== 'spurious' && md.eps_eff >= eLo && !damped(md)).map(md => md.eps_eff);
        if (hunted.length && !tem.get(k).length) res.notes.push(`quasi-TEM at ${fmtF(freqs[k])} (eps ${hunted[0].eps_eff.toFixed(3)}) is beyond the listed modes of the sweep`);
        nRef += rf.length;
        // One to one, nearest first.
        const used = new Set();
        const tol = e => FULL_MATCH * Math.max(1, e);
        // Both lists are capped at nev: their last entries may differ at the cap.
        const capped = rf.length >= m.nev || mine.length >= m.nev;
        const floor = capped ? Math.max(Math.min(...rf), Math.min(...mine)) : -Infinity;
        for (const e of rf) {
            let best = -1, bd = Infinity;
            mine.forEach((x, j) => { const d = Math.abs(x - e); if (!used.has(j) && d < bd) { bd = d; best = j; } });
            if (best >= 0 && bd <= tol(e)) { used.add(best); fullDiff = Math.max(fullDiff, bd); }
            else if (e > eLo + EDGE && e > floor + tol(e)) miss.push(`${e.toFixed(4)}@${fmtF(freqs[k])}`);
        }
        mine.forEach((e, j) => { if (!used.has(j) && e > eLo + EDGE && e > floor + tol(e)) extra.push(`${e.toFixed(4)}@${fmtF(freqs[k])}`); });
        if ((ref.warnings || []).some(w => w.type === 'modes-incomplete')) res.notes.push(`full search incomplete at ${fmtF(freqs[k])}`);
    }
    if (miss.length) fail('full', `sweep lacks modes of the full search: ${miss.slice(0, 6).join(', ')}`);
    if (extra.length) fail('full', `sweep has modes the full search lacks: ${extra.slice(0, 6).join(', ')}`);
    if (fullDiff > FULL_TOL) fail('full', `eps_eff differs from the full search by ${fullDiff.toExponential(1)}`);
    if (nDamped) res.notes.push(`${nDamped} heavily damped modes not compared`);
    for (const w of ['sweep-unresolved', 'sweep-curve-start']) if (warn.has(w)) res.notes.push(w);

    // ---- TRACK and SHAPE ----
    // With floating grounds the line modes couple to the parallel-plate wave between
    // them and may fall with frequency.
    const ci = curveIssues(r.tracks, { freqs, eLo, erMax, cap: m.nev, causal, leaky: warn.has('floating-grounds') });
    ci.track.forEach(t => fail('track', t));
    ci.shape.forEach(t => fail('shape', t));
    let kcWorst = null;
    if (closedHomog && !causal) {
        const kc = kcIssues(r.tracks, freqs, er);
        kc.issues.forEach(t => fail('track', t));
        kcWorst = kc.worst;
    }
    // ---- EXACT ----
    if (spec.tl === 'waveguide' && !spec.r) {
        const cut = [];
        for (let p = 0; p <= 12; p++) for (let q = 0; q <= 12; q++) {
            if (!p && !q) continue;
            const fc = C0 / (2 * Math.sqrt(er)) * Math.hypot(p / spec.a, q / spec.b);
            cut.push(fc); if (p && q) cut.push(fc);
        }
        let err = 0, nMiss = 0, nExtra = 0;
        freqs.forEach((f, k) => {
            const exact = cut.filter(c => c < f).map(c => er * (1 - (c / f) ** 2)).sort((x, y) => y - x);
            const got = r.tracks.map(t => t.eps[k]).filter(e => e != null).sort((x, y) => y - x);
            // The cap is per symmetry-plane parity: only the uncapped points are counted.
            const need = exact.filter(e => e > EDGE * er);
            if (need.length <= m.nev) {
                if (got.length < need.length) nMiss += need.length - got.length;
                if (got.filter(e => e > EDGE * er).length > exact.length) nExtra += got.length - exact.length;
            }
            const n = Math.min(got.length, need.length, m.nev);
            for (let j = 0; j < n; j++) err = Math.max(err, Math.abs(got[j] - exact[j]) / er);
        });
        if (nMiss || nExtra) fail('exact', `waveguide modes: ${nMiss} missing, ${nExtra} extra against the closed form`);
        if (err > EXACT_TOL) fail('exact', `waveguide eps_eff off the closed form by ${err.toExponential(1)} of eps_r`);
        res.stats.exact = err;
    }
    if (spec.tl === 'coax' || m.kind === 'homog') {
        // TEM: eps_eff = eps_r at every point (the causal model moves eps_r itself).
        const top = tem.get(nf - 1) || [];
        if (!top.length) fail('exact', 'no quasi-TEM mode listed at the top of the sweep');
        if (!causal) for (const md of top) {
            const d = Math.max(...r.tracks[md.track].eps.filter(e => e != null).map(e => Math.abs(e - er) / er));
            res.stats.exact = Math.max(res.stats.exact || 0, d);
            if (d > EXACT_TOL) fail('exact', `TEM eps_eff off eps_r ${er.toFixed(3)} by ${(d * 100).toFixed(2)}%`);
        }
    }
    if (spec.tl === 'coax' && !causal) {
        const kc = coaxTE11(spec.d / 2, spec.D / 2), kT = 2 * Math.PI * fT / C0;
        const eTE = er - (kc / kT) ** 2;
        res.stats.te11 = eTE;
        if (eTE > 1 + 0.03 * er) {
            const temTracks = new Set((tem.get(nf - 1) || []).map(md => md.track));
            const others = r.tracks.map((t, j) => temTracks.has(j) ? null : t.eps[nf - 1]).filter(e => e != null && e < er * (1 - 1e-3));
            const d = Math.min(Infinity, ...others.map(e => Math.abs(e - eTE))) / er;
            // The pair of TE11 polarizations: one per symmetry-plane parity.
            const n = others.filter(e => Math.abs(e - eTE) / er < 5e-3).length;
            if (!(d < 5e-3)) fail('exact', `coax TE11 expected at eps ${eTE.toFixed(4)} at the top, nearest curve ${(d * er).toFixed(4)} away`);
            else if (n !== 2 && m.nev >= 3) fail('exact', `coax TE11 at eps ${eTE.toFixed(4)}: ${n} curves, expected its two polarizations`);
        }
    }

    // ---- LOSS: dielectric attenuation of a closed homogeneous cross-section ----
    if (closedHomog && !causal && spec.tand > 0) {
        let worst = 0;
        r.tracks.forEach(t => t.eps.forEach((e, k) => {
            if (e == null || t.alpha_d[k] == null || e < 0.05 * er) return;
            const k0 = 2 * Math.PI * freqs[k] / C0;
            const exact = 8.685889638 * k0 * k0 * er * spec.tand / (2 * k0 * Math.sqrt(e));
            worst = Math.max(worst, Math.abs(t.alpha_d[k] - exact) / exact);
        }));
        res.stats.alphaD = worst;
        if (worst > LOSS_TOL) fail('loss', `alpha_d off k0^2 eps_r tand / (2 beta) by ${(worst * 100).toFixed(1)}%`);
    }
    for (const t of r.tracks) for (const q of ['alpha_c', 'alpha_d']) {
        const bad = t[q].findIndex((v, k) => v != null && t.status !== 'spurious' && (!Number.isFinite(v) || v < -1e-3 * (Math.abs(t.alpha_c[k] || 0) + Math.abs(t.alpha_d[k] || 0) + 1e-9)));
        if (bad >= 0) { fail('loss', `${q} = ${t[q][bad]} dB/m at ${fmtF(freqs[bad])} on a ${t.status} curve, eps ${t.eps[bad]?.toFixed(4)}`); break; }
    }

    // ---- TEM: against the default full-wave solve ----
    let temErr = null, pick = [];
    if (spec.tl !== 'waveguide') {
        try {
            const d = makeSolver(spec, fT);
            d._sweepFmax = fT;
            const r0 = await quiet(() => d.solve_adaptive({ ...ADAPTIVE }));
            const w = new Set((r0.warnings || []).map(x => x.type));
            for (const k of at) {
                const rk = await quiet(() => d.computeAtFrequency(freqs[k], null));
                for (const x of rk.warnings || []) w.add(x.type);
                const cand = tem.get(k) || [];
                for (const md of rk.modes) {
                    const e = md.eps_eff_mode ?? md.eps_eff;
                    if (!cand.length) { if (!isOpen || e > 1 + EDGE) (res.cats.temMissing ||= []).push(`${md.mode}@${fmtF(freqs[k])} eps ${e.toFixed(3)}`); continue; }
                    const dd = Math.min(...cand.map(c => Math.abs(c.eps_eff - e) / e));
                    if (temErr == null || dd > temErr.d) temErr = { d: dd, f: freqs[k], mode: md.mode, def: e, sw: cand.map(c => c.eps_eff.toFixed(4)).join('/') };
                }
            }
            const tw = d._triBackend;
            for (const st of Object.values((tw && tw._static) || {}))
                if (st && st.abc && tw._eigenRadiates && tw._eigenRadiates(st.abc, tw.mesh.epsMap)) w.add('floating-grounds');
            pick = [...w].filter(x => PICK_WARNINGS.has(x)).sort();
        } catch (e) { res.notes.push(`default solve failed: ${String(e && e.message || e).slice(0, 80)}`); }
        const mm = res.cats.temMissing; delete res.cats.temMissing;
        const excused = pick.length > 0 || warn.has('floating-grounds');
        if (mm && !excused) fail('tem', `no quasi-TEM mode listed in the sweep for: ${mm.slice(0, 4).join(', ')}`);
        else if (mm) res.notes.push(`no quasi-TEM listed (${mm.length} mode-points), default solve warns ${pick.join(',') || [...warn].join(',')}`);
        if (temErr && temErr.d > TEM_GATE) {
            const text = `quasi-TEM eps ${(temErr.d * 100).toFixed(2)}% off the default solve at ${fmtF(temErr.f)} [${temErr.mode}]: default ${temErr.def.toFixed(4)}, sweep ${temErr.sw}`;
            if (excused) res.notes.push(text + ` (default warns ${pick.join(',') || [...warn].join(',')})`); else fail('tem', text);
        }
    }

    res.stats = { ...res.stats, tem: temErr ? temErr.d : null, full: fullDiff, nRef, tracks: r.tracks.length, anchors: r.anchors.length,
        basis: r.basis, nTris: r.nTris, t: tSweep, kc: kcWorst };
    const st = r.tracks.reduce((o, t) => { o[t.status[0]] = (o[t.status[0]] || 0) + 1; return o; }, {});
    const tail = `${r.tracks.length} curves (${Object.entries(st).map(([k, v]) => k + v).join(' ')}), ${r.anchors.length} anchors, ${r.nTris} tris${r.symmetry ? ' half' : ''}, ${tSweep.toFixed(0)}s`
        + ` | full ${nRef} modes ${fullDiff.toExponential(0)}`
        + (temErr ? ` | TEM ${(temErr.d * 100).toFixed(2)}%` : '') + (kcWorst != null ? ` | kc ${kcWorst.toExponential(0)}` : '')
        + (res.stats.exact != null ? ` | exact ${res.stats.exact.toExponential(0)}` : '') + (res.stats.alphaD != null ? ` | alpha_d ${(res.stats.alphaD * 100).toFixed(1)}%` : '')
        + (warn.size ? ` | warns ${[...warn].join(',')}` : '') + (pick.length ? ` | default warns ${pick.join(',')}` : '');
    const bad = Object.entries(res.cats).flatMap(([cat, list]) => list.slice(0, 4).map(t => `${cat.toUpperCase()} ${t}`));
    const notes = res.notes.length ? `\n      note: ${res.notes.slice(0, 4).join('; ')}` : '';
    if (bad.length) {
        res.lines.push(`[${i}] ✗ ${bad.join('\n      ')}\n      ${res.desc}  (${tail})${notes}`);
        if (cfg.verbose) for (const [j, t] of r.tracks.entries())
            res.lines.push(`      curve ${j} ${t.parity || ''} ${t.status}: ${t.eps.map(e => e == null ? '-' : e.toFixed(3)).join(' ')}`);
    } else { res.ok = true; res.lines.push(`[${i}] ✓ ${res.desc}  (${tail})${notes}`); }
    return res;
}

export function printSummary(results, cfg) {
    const sorted = [...results].sort((x, y) => x.i - y.i);
    const byKind = {};
    for (const r of sorted) byKind[r.kind] = (byKind[r.kind] || 0) + 1;
    const count = f => sorted.filter(f).length;
    const checked = sorted.filter(r => r.status === 'checked');
    const mx = k => Math.max(0, ...checked.map(r => r.stats[k] || 0));
    const tems = checked.map(r => r.stats.tem).filter(v => v != null).sort((a, b) => a - b);
    console.log(`\n${'='.repeat(72)}`);
    console.log(`coverage: ${Object.entries(byKind).map(([k, v]) => `${k}:${v}`).join('  ')}`);
    console.log(`SUMMARY: ${count(r => r.ok)}/${sorted.length} clean | ` +
        ['full', 'track', 'shape', 'tem', 'exact', 'loss'].map(c => `${count(r => r.cats && r.cats[c])} ${c}`).join(' | ') +
        ` | ${count(r => r.status === 'crash')} crash | ${count(r => r.status === 'rejected')} not meshable | ${count(r => r.status === 'skipped')} skipped(invalid)`);
    console.log(`worst: full search ${mx('full').toExponential(1)}, kc spread ${mx('kc').toExponential(1)}, closed form ${mx('exact').toExponential(1)}, alpha_d ${(mx('alphaD') * 100).toFixed(1)}%` +
        (tems.length ? ` | TEM vs default: median ${(tems[tems.length >> 1] * 100).toFixed(2)}%, max ${(tems[tems.length - 1] * 100).toFixed(2)}% over ${tems.length}` : ''));
    console.log(`${'='.repeat(72)}`);
    if (sorted.some(r => r.status === 'crash' || Object.keys(r.cats || {}).length)) process.exitCode = 1;
}

async function main() {
    const cfg = parseArgs(process.argv.slice(2));
    printHeader(cfg);
    const results = [];
    for (const { i, spec } of drawCases(cfg)) {
        const r = await evaluateCase(i, spec, cfg);
        for (const line of r.lines) console.log(line);
        results.push(r);
    }
    printSummary(results, cfg);
}

import { pathToFileURL } from 'url';
if (process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href) main();
