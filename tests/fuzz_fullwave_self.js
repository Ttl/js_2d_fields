// Fuzzer: the full-wave (triangular FEM) backend against itself, at frequencies where
// the line disperses. The QS vs full-wave fuzzer stops at 6 GHz because the two models
// part ways above it, so nothing there checks the eigensolve's own contribution. This
// one needs no second solver:
//
//   1. Scale invariance. Maxwell's equations keep their solutions when every length is
//      multiplied by s, the frequency divided by s and every conductivity divided by s
//      (the skin depth scales with the geometry). The scaled line then has the same
//      eps_eff, Z0, L and C at the scaled frequency, and R and G smaller by s. The
//      same spec is solved twice, at scale 1 and at a random scale of 2..10 either
//      way, and compared at every sweep point. Anything in the solver keyed to an
//      absolute length or frequency shows up here (model units, snap tolerances,
//      wavelength caps, the static anchor frequency).
//
//   2. Shape of the dispersion curve. The eigenmode eps_eff of a lossless quasi-TEM
//      mode on nominal (non-causal) materials rises with frequency from the static
//      value towards the largest eps_r of the cross-section. Per mode, over the
//      ascending sweep:
//        - bounds:   eps_static <= eps_eff(f) <= max eps_r
//        - monotone: no point below the one before it
//        - smooth:   no interior point far off the chord of its neighbours, the
//                    signature of a sweep point that picked another mode
//      Checked on eps_eff_mode, the eigensolve's eps: the reported phase eps_eff
//      also carries the internal inductance, which falls with frequency.
//
// The sweep tops out at a random multiple (0.15..1.5) of the first transverse resonance of the
// cross-section, f = c / (4 D sqrt(max eps_r)) with D the larger of the dielectric
// stack height and half the conductor span, capped at F_CAP. Causal materials are off
// (their eps_r(f) is tied to absolute frequency and falls with it). Geometries come
// from the QS vs full-wave generator, native line types only.
//
// A solve that carries a warning about the mode pick itself (ambiguous or failed
// eigensolve, no static anchor), or whose grounds float against each other on an
// inhomogeneous fill (the mode then couples to the parallel-plate wave between them
// and eps_eff may fall), is not held to the shape checks and is counted separately.
// Its scale comparison covers R and G only: the pick is a near tie there and can fall
// either way at the two scales. Such a warning at one scale only is flagged.
//
// Usage:    node tests/fuzz_fullwave_self.js [N] [seed]
// Parallel: node tests/fuzz_parallel.mjs --fuzzer self [-j jobs] [N] [seed]
// Reproduce a flagged case: rerun with the same N and seed; ONLY=4,11 solves just
// those case indices (the others are drawn and skipped).

import { createRng, randomSpec, buildSolver } from './fuzz_qs_vs_fullwave.js';

const C0 = 299792458;
const F_CAP = 200e9;
const N_F = 8;            // sweep points, log-spaced over F_SPAN up to f_max
const F_SPAN = 20;
const ADAPTIVE = { max_iters: 10, energy_tol: 0.01, param_tol: 0.05, max_nodes: 20000, min_converged_passes: 2 };

// Scale-invariance gates, relative. The mesher is scale-covariant, so the two solves
// run on similar meshes and agree to ~0.01% when nothing is keyed to an absolute size.
const SCALE_GATES = { eps: 0.003, Z0: 0.003, L: 0.005, C: 0.005, R: 0.02, G: 0.01 };
// Shape tolerances, relative to eps_eff.
const BOUND_TOL = 0.005;
const MONO_TOL = 0.002;
// An interior point may sit off the chord of its neighbours by KINK_SPAN of their
// difference (a smooth curve sampled this densely stays well inside) plus KINK_TOL.
const KINK_SPAN = 0.6, KINK_TOL = 0.004;

// Warnings that say the reported eps_eff is not the plain quasi-TEM mode.
const PICK_WARNINGS = new Set(['floating-grounds', 'wall-tied-grounds', 'eigen-ambiguous', 'eigensolve',
    'eigen-anchor', 'no-quasi-tem', 'near-surface-wave-limit', 'weakly-bound']);

const LENGTH_KEYS = ['w', 'h', 't', 'gnd_thickness', 'trace_spacing', 'stripline_top_h', 'gap', 'via_gap',
    'gnd_width', 'sm_t_sub', 'sm_t_trace', 'sm_t_side', 'top_diel_h', 'gnd_cut_w', 'gnd_cut_h',
    'enclosure_width', 'enclosure_height', 'plating_t', 'plating_rq', 'rq',
    'bs_w', 'bs_t', 'bs_x_offset', 'bs_gnd_thickness', 'bs_h_bottom', 'bs_h_middle', 'bs_h_top'];
const SIGMA_KEYS = ['sigma', 'bs_sigma', 'plating_sigma'];

// The same line with every length times s: conductivities and frequency go down by s.
export function scaleSpec(spec, s) {
    const out = { ...spec };
    for (const k of LENGTH_KEYS) if (typeof out[k] === 'number') out[k] *= s;
    for (const k of SIGMA_KEYS) if (typeof out[k] === 'number') out[k] /= s;
    out.freq /= s;
    return out;
}

export function maxEr(spec) {
    return Math.max(1, ...['er', 'er_top', 'bs_er_bottom', 'bs_er_middle', 'bs_er_top']
        .map(k => spec[k]).filter(v => typeof v === 'number'),
        spec.use_sm ? spec.sm_er : 1, spec.use_top_diel ? spec.top_diel_er : 1);
}

// Top of the sweep: x times the first transverse resonance of the cross-section.
export function sweepTop(spec, x) {
    let H, span;
    if (spec.tl === 'broadside_stripline') {
        H = spec.bs_h_bottom + spec.bs_h_middle + spec.bs_h_top;
        span = spec.bs_w + 2 * Math.abs(spec.bs_x_offset);
    } else {
        H = spec.h + (spec.tl.includes('stripline') ? spec.stripline_top_h : 0)
            + (spec.use_top_diel && !spec.tl.includes('stripline') ? spec.top_diel_h : 0);
        span = spec.trace_spacing ? 2 * spec.w + spec.trace_spacing : spec.w;
        if (spec.tl.includes('gcpw')) span += 2 * spec.gap;
    }
    const D = Math.max(H, span / 2);
    return Math.min(F_CAP, x * C0 / (4 * D * Math.sqrt(maxEr(spec))));
}

export function parseArgs(args) {
    return {
        N: parseInt(args[0]) || 12,
        seed: args[1] !== undefined ? parseInt(args[1]) : 1,
        only: process.env.ONLY ? new Set(process.env.ONLY.split(',').map(Number)) : null,
    };
}

export function printHeader(cfg) {
    console.log(`\n### Fuzz full-wave self-consistency (scale invariance + dispersion shape) — N=${cfg.N} seed=${cfg.seed} ###`);
    console.log(`scale gates: ${Object.entries(SCALE_GATES).map(([q, g]) => `${q} ${(g * 100).toFixed(1)}%`).join('  ')}` +
        ` | shape: bounds ${(BOUND_TOL * 100).toFixed(1)}%  monotone ${(MONO_TOL * 100).toFixed(1)}%  kink ${KINK_SPAN} span + ${(KINK_TOL * 100).toFixed(1)}%\n`);
}

// Every case is drawn so the stream does not depend on ONLY. The geometry stream is the
// QS vs full-wave fuzzer's (same seed, same native geometries), the sweep and scale
// draws come from a second one.
export function drawCases(cfg) {
    const rng = createRng(cfg.seed);
    const xrng = createRng((cfg.seed ^ 0x2545f491) >>> 0);
    const cases = [];
    for (let i = 0; i < cfg.N; i++) {
        const spec = randomSpec(rng);
        spec.use_causal = false;
        // The broadside generator leaves the ground thickness to the solver default,
        // which would not scale with the rest.
        if (spec.tl === 'broadside_stripline') spec.bs_gnd_thickness = 35e-6;
        spec.freq = sweepTop(spec, xrng.logf(0.15, 1.5));
        const k = xrng.logf(2, 10);
        spec.scale = xrng.bool(0.5) ? k : 1 / k;
        if (!cfg.only || cfg.only.has(i)) cases.push({ i, spec });
    }
    return cases;
}

const sweepFreqs = fTop => Array.from({ length: N_F }, (_, k) => fTop * Math.pow(F_SPAN, (k - (N_F - 1)) / (N_F - 1)));

// Adaptive solve at the top of the sweep, then every point exactly on that mesh.
async function solveSweep(spec) {
    const log = console.log;
    console.log = () => {};
    try {
        const s = buildSolver(spec, 'triangular');
        const freqs = sweepFreqs(spec.freq);
        s.freq = spec.freq;
        s._sweepFmax = spec.freq;
        // The static anchor of the eigensolve is set up (and warned about) here, once per mesh.
        const r0 = await s.solve_adaptive({ ...ADAPTIVE });
        const points = [], warns = new Map();
        for (const w of r0.warnings || []) warns.set(w.type, w);
        for (const f of freqs) {
            const r = await s.computeAtFrequency(f, null);
            for (const w of r.warnings || []) if (!warns.has(w.type)) warns.set(w.type, w);
            points.push(r.modes.map(m => ({ mode: m.mode, eps: m.eps_eff_mode, Z0: m.Z0,
                R: m.RLGC.R, L: m.RLGC.L, G: m.RLGC.G, C: m.RLGC.C })));
        }
        // Grounds that float against each other on an inhomogeneous fill: the backend
        // warns once eps_eff has left the static value by 2%, the drift below that is
        // the same parallel-plate coupling. (Grounds tied through enclosure side walls
        // keep the shape checks until the backend warns.)
        const tri = s._triBackend;
        for (const st of Object.values((tri && tri._static) || {}))
            if (st && st.abc && tri._eigenRadiates(st.abc, tri.mesh.epsMap)) warns.set('floating-grounds', null);
        return { freqs, points, warns: [...warns.keys()].sort() };
    } catch (e) {
        return { error: e.message || String(e) };
    } finally {
        console.log = log;
    }
}

const relDiff = (a, b) => Math.abs(a - b) / Math.max(Math.abs(a), Math.abs(b), 1e-30);
const fmtF = f => f >= 1e9 ? `${(f / 1e9).toFixed(2)} GHz` : `${(f / 1e6).toFixed(1)} MHz`;

// Worst scale-gate ratio over points, modes and the quantities of gates. b is the solve
// at scale s.
function compareScaled(a, b, s, gates) {
    let worst = null;
    for (let fi = 0; fi < a.points.length; fi++) {
        const n = Math.min(a.points[fi].length, b.points[fi].length);
        for (let mi = 0; mi < n; mi++) {
            const pa = a.points[fi][mi], pb = b.points[fi][mi];
            for (const q of Object.keys(gates)) {
                const va = pa[q], vb = pb[q] * (q === 'R' || q === 'G' ? s : 1);
                if (!isFinite(va) || !isFinite(vb)) continue;
                const d = relDiff(va, vb), over = d / gates[q];
                if (!worst || over > worst.over) worst = { over, q, d, f: a.freqs[fi], mode: pa.mode, va, vb };
            }
        }
    }
    return worst;
}

// Shape violations of one sweep, worst per kind.
export function shapeIssues(sw, erMax) {
    const issues = [];
    const nModes = sw.points[0].length;
    for (let mi = 0; mi < nModes; mi++) {
        const e = sw.points.map(p => p[mi].eps), mode = sw.points[0][mi].mode;
        if (e.some(v => !isFinite(v))) { issues.push(`[${mode}] eps_eff not finite`); continue; }
        const worst = {};
        const note = (kind, size, text) => { if (!worst[kind] || size > worst[kind].size) worst[kind] = { size, text }; };
        for (let k = 0; k < e.length; k++) {
            const at = `@ ${fmtF(sw.freqs[k])}`;
            if (e[k] < e[0] * (1 - BOUND_TOL)) note('below', e[0] / e[k], `eps ${e[k].toFixed(4)} below the low-frequency ${e[0].toFixed(4)} ${at}`);
            if (e[k] > erMax * (1 + BOUND_TOL)) note('above', e[k] / erMax, `eps ${e[k].toFixed(4)} above max eps_r ${erMax.toFixed(3)} ${at}`);
            if (k > 0 && e[k] < e[k - 1] * (1 - MONO_TOL))
                note('mono', e[k - 1] / e[k], `eps falls ${e[k - 1].toFixed(4)} -> ${e[k].toFixed(4)} ${at}`);
            if (k > 0 && k < e.length - 1) {
                // Points are evenly spaced in log f: the chord value is the neighbours' mean.
                const dev = Math.abs(e[k] - 0.5 * (e[k - 1] + e[k + 1]));
                const allow = KINK_SPAN * Math.abs(e[k + 1] - e[k - 1]) + KINK_TOL * e[k];
                if (dev > allow) note('kink', dev / allow, `eps kinks ${e[k - 1].toFixed(4)}, ${e[k].toFixed(4)}, ${e[k + 1].toFixed(4)} ${at}`);
            }
        }
        for (const w of Object.values(worst)) issues.push(`[${mode}] ${w.text}`);
    }
    return issues;
}

function fmtSpec(spec) {
    const u = (x, sc = 1e3, d = 3) => (x * sc).toFixed(d);
    let s = spec.tl;
    if (spec.tl === 'broadside_stripline') s += ` w=${u(spec.bs_w)}mm t=${u(spec.bs_t, 1e6, 1)}µm off=${u(spec.bs_x_offset)}mm hM=${u(spec.bs_h_middle)}mm`;
    else s += ` w=${u(spec.w)}mm h=${u(spec.h)}mm t=${u(spec.t, 1e6, 1)}µm er=${spec.er.toFixed(2)}`;
    if (spec.trace_spacing) s += ` gap=${u(spec.trace_spacing)}mm`;
    if (spec.tl.includes('stripline') && spec.tl !== 'broadside_stripline' && spec.er_top !== spec.er) s += ` er_top=${spec.er_top.toFixed(2)}`;
    s += ` fmax=${fmtF(spec.freq)} scale=${spec.scale.toPrecision(3)}`;
    const feats = ['use_sm', 'use_top_diel', 'use_gnd_cut', 'use_enclosure', 'use_plating']
        .filter(k => spec[k]).map(k => k === 'use_enclosure' && spec.enclosure_style ? `enclosure:${spec.enclosure_style}` : k.replace('use_', ''));
    if (spec.rq) feats.push('rq');
    if (feats.length) s += ` [${feats.join(',')}]`;
    return s;
}

// Solve one case at both scales and check it. Returns a plain (cloneable) record.
export async function evaluateCase(i, spec, cfg) {
    const res = { i, tl: spec.tl, desc: fmtSpec(spec), lines: [], status: 'compared', ok: false,
        scale: null, shape: null, pick: null, crash: null };
    const a = await solveSweep(spec);
    const b = await solveSweep(scaleSpec(spec, spec.scale));
    if (a.error && b.error) { res.status = 'skipped'; return res; }
    if (a.error || b.error) {
        const err = a.error || b.error;
        const who = a.error ? `scale 1 threw (scaled OK): ${err}` : `scaled threw (scale 1 OK): ${err}`;
        if (/cannot be meshed/i.test(err)) {
            res.status = 'rejected';
            res.lines.push(`[${i}] ○ MESHABILITY REJECTED at one scale only (${a.error ? 'scale 1' : 'scaled'})\n      ${res.desc}`);
        } else {
            res.status = 'crash'; res.crash = who;
            res.lines.push(`[${i}] ✗ ONE-SIDED FAILURE — ${who}\n      ${res.desc}`);
        }
        return res;
    }
    const pickA = a.warns.filter(w => PICK_WARNINGS.has(w)), pickB = b.warns.filter(w => PICK_WARNINGS.has(w));
    const warned = pickA.length > 0 && pickB.length > 0;
    const bad = [];
    // With a mode-pick warning at both scales the pick itself is a near tie that can
    // fall either way, so only the loss terms are held to the gates.
    const gates = warned ? { R: SCALE_GATES.R, G: SCALE_GATES.G } : SCALE_GATES;
    const worst = compareScaled(a, b, spec.scale, gates);
    if (worst && worst.over > 1) {
        res.scale = { q: worst.q, d: worst.d };
        bad.push(`SCALE ${worst.q} ${(worst.d * 100).toFixed(2)}% (gate ${(SCALE_GATES[worst.q] * 100).toFixed(1)}%) @ ${fmtF(worst.f)} ` +
            `[${worst.mode}] scale 1 = ${worst.va.toPrecision(5)}, scaled = ${worst.vb.toPrecision(5)}`);
    }
    // A mode-pick warning at one scale only is a mismatch. Both warned with different
    // sets is a note: the ambiguity flag depends on which neighbours the Arnoldi returns.
    let note = '';
    if (!pickA.length !== !pickB.length) {
        res.scale = res.scale || { q: 'warnings', d: 0 };
        bad.push(`SCALE warnings differ: scale 1 [${pickA.join(',') || 'none'}], scaled [${pickB.join(',') || 'none'}]`);
    } else if (pickA.join() !== pickB.join()) note = `, scaled warns ${pickB.join(',')}`;
    if (pickA.length || pickB.length) res.pick = [...new Set([...pickA, ...pickB])];
    else {
        const erMax = maxEr(spec);
        const issues = [...shapeIssues(a, erMax).map(t => `SHAPE ${t}`), ...shapeIssues(b, erMax).map(t => `SHAPE (scaled) ${t}`)];
        if (issues.length) { res.shape = issues; bad.push(...issues); }
    }
    const e0 = a.points[0][0].eps, e1 = a.points[N_F - 1][0].eps;
    const wEps = warned ? compareScaled(a, b, spec.scale, { eps: SCALE_GATES.eps }) : null;
    const tail = `eps ${e0.toFixed(3)} -> ${e1.toFixed(3)}, scale worst ${worst ? `${worst.q} ${(worst.d * 100).toFixed(2)}%` : 'n/a'}` +
        (wEps ? ` (eps ${(wEps.d * 100).toFixed(2)}%, not gated)` : '') +
        (res.pick ? `, shape not checked: ${pickA.join(',') || 'none'}${note}` : '');
    if (bad.length) res.lines.push(`[${i}] ✗ ${bad.join('\n      ')}\n      ${res.desc}  (${tail})`);
    else { res.ok = true; res.lines.push(`[${i}] ✓ ${res.desc}  (${tail})`); }
    return res;
}

export function printSummary(results, cfg) {
    const sorted = [...results].sort((x, y) => x.i - y.i);
    const byType = {};
    for (const r of sorted) byType[r.tl] = (byType[r.tl] || 0) + 1;
    const count = f => sorted.filter(f).length;
    console.log(`\n${'='.repeat(72)}`);
    console.log(`coverage: ${Object.entries(byType).map(([k, v]) => `${k}:${v}`).join('  ')}`);
    console.log(`SUMMARY: ${count(r => r.ok)}/${cfg.N} clean | ${count(r => r.scale)} scale-mismatch | ${count(r => r.shape)} shape | ` +
        `${count(r => r.status === 'crash')} one-sided-fail | ${count(r => r.status === 'rejected')} meshability-rejected | ` +
        `${count(r => r.status === 'skipped')} skipped(invalid) | ${count(r => r.pick)} mode-pick warned (shape not checked)`);
    console.log(`${'='.repeat(72)}`);
    if (sorted.some(r => r.scale || r.shape || r.crash)) process.exitCode = 1;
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
