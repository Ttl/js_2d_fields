// Attenuation of the modes of the Modes tab: conductor (surface impedance on the walls
// and conductor faces) and dielectric, per mode.
//
// The rectangular waveguide has both in closed form for every mode. TE_mn and TM_mn
// with m, n > 0 are degenerate and the wall loss couples them, so the eigensolver's
// pair is some mix of the two: only the sum of their conductor attenuation is checked.
// On a microstrip the quasi-TEM mode is compared with the RLGC solve of the line.
import { RectWaveguideSolver } from '../src/rect_waveguide.js';
import { MicrostripSolver } from '../src/microstrip.js';
import { check, quiet, relErr, APP, done } from './helpers.js';
import { buildSolver } from './fuzz_qs_vs_fullwave.js';

const c0 = 299792458, MU0 = 4e-7 * Math.PI, eta0 = 376.730313668, DB = 8.685889638;
const a = 22.86e-3, b = 10.16e-3, sigma = 5.8e7;

// Modes of the filled guide propagating at f: { name, eps, ac, ad } (dB/m).
function exact(f, er, tand) {
    const Rs = Math.sqrt(Math.PI * f * MU0 / sigma), eta = eta0 / Math.sqrt(er), k0 = 2 * Math.PI * f / c0, ba = b / a;
    const out = [];
    for (let m = 0; m <= 5; m++) for (let n = 0; n <= 4; n++) {
        if (!m && !n) continue;
        const k = (c0 / (2 * Math.sqrt(er)) * Math.hypot(m / a, n / b) / f) ** 2;
        if (k >= 1) continue;
        const q = Math.sqrt(1 - k), eps = er * (1 - k), ad = DB * k0 * er * tand / (2 * Math.sqrt(eps));
        const push = (name, ac) => out.push({ name, m, n, eps, ac: DB * ac, ad });
        if (!n) push(`TE${m}0`, Rs / (b * eta * q) * (1 + 2 * ba * k));
        else if (!m) push(`TE0${n}`, Rs / (a * eta * q) * (1 + 2 / ba * k));
        else {
            push(`TE${m}${n}`, 2 * Rs / (b * eta * q) * ((1 + ba) * k + (1 - k) * ba * (ba * m * m + n * n) / (ba * ba * m * m + n * n)));
            push(`TM${m}${n}`, 2 * Rs / (b * eta * q) * (m * m * ba ** 3 + n * n) / (m * m * ba * ba + n * n));
        }
    }
    return out;
}
const guide = (f, er, tand) => {
    const s = new RectWaveguideSolver({ width: a, height: b, freq: f, epsilon_r: er, tan_delta: tand, sigma_cond: sigma });
    s.use_causal_materials = false;
    return s;
};

console.log('-- filled waveguide at 15.5 GHz against the closed forms');
{
    const f = 15.5e9, er = 2.2, tand = 0.01;
    const r = await quiet(() => guide(f, er, tand).solveModes(f, 8));
    const ref = exact(f, er, tand);
    let ec = 0, ed = 0, n = 0;
    for (const x of ref.filter(x => !x.m || !x.n)) {
        const m = r.modes.find(m => Math.abs(m.eps_eff - x.eps) < 2e-3);
        if (!m) { check(`${x.name} listed`, false); continue; }
        n++; ec = Math.max(ec, relErr(m.alpha_c, x.ac)); ed = Math.max(ed, relErr(m.alpha_d, x.ad));
    }
    check('TE_m0 and TE_0n conductor attenuation within 1 %', n >= 4 && ec < 0.01, `${n} modes, max error ${(ec * 100).toFixed(2)} %`);
    check('TE_m0 and TE_0n dielectric attenuation within 0.2 %', n >= 4 && ed < 2e-3, `max error ${(ed * 100).toFixed(3)} %`);
    for (const [mm, nn] of [[1, 1], [2, 1]]) {
        const pair = ref.filter(x => x.m === mm && x.n === nn);
        const got = r.modes.filter(m => Math.abs(m.eps_eff - pair[0].eps) < 2e-3);
        const sum = got.reduce((t, m) => t + m.alpha_c, 0), want = pair[0].ac + pair[1].ac;
        check(`TE${mm}${nn} + TM${mm}${nn} conductor attenuation within 2 %`, got.length === 2 && relErr(sum, want) < 0.02,
            `${sum.toFixed(4)} vs ${want.toFixed(4)} dB/m`);
        check(`TE${mm}${nn} / TM${mm}${nn} dielectric attenuation within 0.2 %`, got.length === 2 && got.every(m => relErr(m.alpha_d, pair[0].ad) < 2e-3));
    }
    check('degenerate pairs are flagged', r.warnings.some(w => w.type === 'modes-loss-degenerate'));
    check('total is the sum of the parts', r.modes.every(m => Math.abs(m.alpha_total - m.alpha_c - m.alpha_d) < 1e-12));
}

console.log('-- loss tangent below the damping floor of the eigensolve');
{
    const f = 9e9, er = 2.2, tand = 2e-4;
    const r = await quiet(() => guide(f, er, tand).solveModes(f, 4));
    const x = exact(f, er, tand).find(x => x.name === 'TE10');
    const m = r.modes.find(m => Math.abs(m.eps_eff - x.eps) < 2e-3);
    check('TE10 dielectric attenuation within 0.2 %', !!m && relErr(m.alpha_d, x.ad) < 2e-3, m ? `${m.alpha_d.toFixed(5)} vs ${x.ad.toFixed(5)} dB/m` : 'not listed');
    const r0 = await quiet(() => guide(f, 1, 0).solveModes(f, 4));
    check('no dielectric attenuation in an air guide', r0.modes.length > 0 && r0.modes.every(m => Math.abs(m.alpha_d) < 1e-9));
}

console.log('-- attenuation along a sweep');
{
    const er = 2.2, tand = 0.005;
    const freqs = Array.from({ length: 31 }, (_, i) => 5e9 + i * 0.25e9);
    const s = guide(freqs[freqs.length - 1], er, tand);
    const r = await quiet(() => s.sweepModes(freqs, 6));
    // TE10 is alone in the band: cutoff 4.42 GHz, TE20 at 8.84 GHz.
    let ec = 0, ed = 0, n = 0;
    freqs.forEach((f, i) => {
        if (f > 8.5e9) return;
        const x = exact(f, er, tand)[0];
        const t = r.tracks.find(t => t.eps[i] != null && Math.abs(t.eps[i] - x.eps) < 2e-3);
        if (!t) return;
        n++; ec = Math.max(ec, relErr(t.alpha_c[i], x.ac)); ed = Math.max(ed, relErr(t.alpha_d[i], x.ad));
    });
    check('TE10 conductor attenuation within 1 % over the band', n >= 14 && ec < 0.01, `${n} points, max error ${(ec * 100).toFixed(2)} %`);
    check('TE10 dielectric attenuation within 0.2 % over the band', n >= 14 && ed < 2e-3, `max error ${(ed * 100).toFixed(3)} %`);
    const i = 20, ins = s.inspectModeSweep(i);
    check('the listed modes of a sweep point carry the attenuation of their curves', ins.modes.length > 0 && ins.modes.every(m =>
        Math.abs(m.alpha_c - r.tracks[m.track].alpha_c[i]) < 1e-9 && Math.abs(m.alpha_d - r.tracks[m.track].alpha_d[i]) < 1e-9));
}

console.log('-- microstrip quasi-TEM mode against the RLGC solve');
{
    const p = { trace_width: 0.3e-3, substrate_height: 0.254e-3, trace_thickness: 35e-6, gnd_thickness: 35e-6,
        epsilon_r: 4, tan_delta: 0.01, sigma_cond: 5.8e7, freq: 20e9, rq: 0, boundaries: ['open', 'open', 'open', 'gnd'] };
    const mk = () => { const s = new MicrostripSolver({ ...p, mesh_backend: 'triangular' }); s.use_causal_materials = false; return s; };
    const f = 5e9;
    const s = mk();
    const res = await quiet(() => s.solve_adaptive({ ...APP }));
    const line = (await quiet(() => s.computeAtFrequency(f, res))).modes[0];
    const r = await quiet(() => mk().solveModes(f, 4));
    const m = r.modes.find(m => m.overlap > 0.5);
    check('quasi-TEM mode listed', !!m);
    if (m) {
        check('dielectric attenuation within 1.5 % of the line', relErr(m.alpha_d, line.alpha_d) < 0.015, `${m.alpha_d.toFixed(3)} vs ${line.alpha_d.toFixed(3)} dB/m`);
        check('conductor attenuation within 10 % of the line', relErr(m.alpha_c, line.alpha_c) < 0.1, `${m.alpha_c.toFixed(3)} vs ${line.alpha_c.toFixed(3)} dB/m`);
        check('thick conductors are not flagged', !r.warnings.some(w => w.type === 'modes-loss-thin'));
    }
    // The dielectric loss of the RLGC solve follows the dispersion of the mode: the
    // static G is 4 % low at 20 GHz and 16 % low at 60 GHz on this line.
    for (const fh of [20e9, 60e9]) {
        const lh = (await quiet(() => s.computeAtFrequency(fh, res))).modes[0];
        const mh = (await quiet(() => mk().solveModes(fh, 4))).modes.find(m => m.overlap > 0.5);
        check(`dielectric attenuation of the line within 1 % of the mode at ${fh / 1e9} GHz`, !!mh && relErr(lh.alpha_d, mh.alpha_d) < 0.01,
            mh ? `${lh.alpha_d.toFixed(3)} vs ${mh.alpha_d.toFixed(3)} dB/m` : 'mode not listed');
    }
    const thin = new MicrostripSolver({ ...p, trace_thickness: 1e-6, mesh_backend: 'triangular' });
    const rt = await quiet(() => thin.solveModes(1e9, 2));
    check('a film thinner than the skin depth is flagged', rt.warnings.some(w => w.type === 'modes-loss-thin'));
}

console.log('-- stripline under air on a very lossy substrate at 48 GHz');
{
    // tan_delta 0.17 at 1 GHz, 0.29 here with causal materials. The radiating box modes
    // keep a dielectric attenuation between zero and their whole attenuation.
    const lossy = buildSolver({ tl: 'stripline', freq: 48.19e9, rq: 0, use_causal: true, w: 0.155e-3, h: 0.342e-3, t: 0.78e-6,
        er: 5, tand: 0.172, sigma: 6.2e5, gnd_thickness: 11e-6, er_top: 1, tand_top: 0, stripline_top_h: 79e-6,
        use_plating: false }, 'triangular');
    const rl = await quiet(() => lossy.solveModes(48.19e9, 7, null, { shrinkDomain: true }));
    // Whole attenuation of a mode from its eigenvalue, dB/m.
    const total = m => DB * Math.sqrt((Math.hypot(m.g2Re, m.g2Im) + m.g2Re) / 2);
    const bad = rl.modes.filter(m => m.alpha_d != null && !(m.alpha_d >= 0 && m.alpha_d <= 1.02 * total(m)));
    check('dielectric attenuation of every mode is within 0..total', rl.modes.length > 2 && !bad.length,
        `${rl.modes.length} modes` + bad.map(m => `, eps ${m.eps_eff.toFixed(3)}: ${m.alpha_d.toFixed(1)} dB/m`).join(''));
}

done();
