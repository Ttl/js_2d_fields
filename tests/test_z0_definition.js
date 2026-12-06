// Full-wave Z0 definition (solver.z0_definition): 'static' keeps the vacuum inductance,
// 'pi', 'pv' and 'vi' take the power-current, power-voltage and voltage-current
// impedance of the eigenmode.
// The definition renormalizes the line: the propagation constant, eps_eff and the
// attenuation must not move, the definitions must meet at low frequency, and the
// microstrip impedance must rise with frequency for 'pi' and more for 'pv'.
import { MicrostripSolver } from '../src/microstrip.js';
import { check, quiet, rel, APP, done } from './helpers.js';

const MS = { trace_width: 0.3e-3, substrate_height: 0.254e-3, trace_thickness: 35e-6, gnd_thickness: 35e-6,
    epsilon_r: 4, tan_delta: 0.01, sigma_cond: 5.8e7, freq: 60e9, rq: 0, boundaries: ['open', 'open', 'open', 'gnd'] };
const FREQS = [0.1e9, 1e9, 10e9, 30e9, 60e9];
async function run(opts, def, freqs = FREQS, adapt = {}) {
    const s = new MicrostripSolver({ ...MS, ...opts, mesh_backend: 'triangular' });
    s.use_causal_materials = false; s.z0_definition = def;
    const r = await quiet(() => s.solve_adaptive({ ...APP, ...adapt }));
    const out = [];
    for (const f of freqs) out.push((await quiet(() => s.computeAtFrequency(f, r))).modes);
    return { out, s };
}
const gammaOf = (m, f) => { const w = 2 * Math.PI * f, { R, L, G, C } = m.RLGC; return [R * G - w * w * L * C, w * (R * C + L * G)]; };

console.log('-- microstrip');
{
    const st = await run({}, 'static'), pi = await run({}, 'pi'), pv = await run({}, 'pv');
    let dg = 0, da = 0;
    FREQS.forEach((f, i) => for2(st.out[i][0], [pi.out[i][0], pv.out[i][0]], f));
    function for2(a, list, f) {
        for (const b of list) {
            const ga = gammaOf(a, f), gb = gammaOf(b, f);
            dg = Math.max(dg, Math.hypot(ga[0] - gb[0], ga[1] - gb[1]) / Math.hypot(ga[0], ga[1]));
            da = Math.max(da, rel(a.alpha_total, b.alpha_total), rel(a.eps_eff, b.eps_eff));
        }
    }
    check('gamma^2 = ZY is the same for every definition', dg < 1e-9, `max difference ${dg.toExponential(1)}`);
    check('attenuation and eps_eff are the same for every definition', da < 1e-9, `max difference ${da.toExponential(1)}`);
    const z = (r, i) => r.out[i][0].Z0;
    check('the definitions meet at 100 MHz and 1 GHz (0.1 %)', [0, 1].every(i => rel(z(pi, i), z(st, i)) < 1e-3 && rel(z(pv, i), z(st, i)) < 1e-3),
        `1 GHz: ${z(st, 1).toFixed(3)} / ${z(pi, 1).toFixed(3)} / ${z(pv, 1).toFixed(3)} ohm`);
    check('static inductance: Z0 falls as 1/sqrt(eps_eff)', rel(z(st, 4) / z(st, 0), Math.sqrt(st.out[0][0].eps_eff_mode / st.out[4][0].eps_eff_mode)) < 1e-6);
    const up = (r) => z(r, 4) / z(r, 0) - 1;
    check('power-current Z0 rises 3 to 9 % by 60 GHz', up(pi) > 0.03 && up(pi) < 0.09, `${(up(pi) * 100).toFixed(2)} %`);
    check('power-voltage Z0 rises more, 12 to 25 %', up(pv) > 0.12 && up(pv) < 0.25, `${(up(pv) * 100).toFixed(2)} %`);
    const vi = await run({}, 'vi');
    check('voltage-current Z0 is the geometric mean of the two (0.01 %)', FREQS.every((f, i) => rel(z(vi, i), Math.sqrt(z(pi, i) * z(pv, i))) < 1e-4),
        `60 GHz: ${z(vi, 4).toFixed(3)} ohm`);
    check('Zc follows Z0', rel(pi.out[4][0].Zc.re / st.out[4][0].Zc.re, z(pi, 4) / z(st, 4)) < 1e-9);
    // A finer mesh gives the same impedance.
    const tight = { energy_tol: 0.001, max_nodes: 60000 };
    const fine = await run({}, 'pi', [60e9], tight), fineV = await run({}, 'pv', [60e9], tight);
    check('power-current Z0 at 60 GHz is mesh independent (0.5 %)', rel(fine.out[0][0].Z0, z(pi, 4)) < 5e-3, `${fine.out[0][0].Z0.toFixed(3)} vs ${z(pi, 4).toFixed(3)} ohm`);
    check('power-voltage Z0 at 60 GHz is mesh independent (0.5 %)', rel(fineV.out[0][0].Z0, z(pv, 4)) < 5e-3, `${fineV.out[0][0].Z0.toFixed(3)} vs ${z(pv, 4).toFixed(3)} ohm`);
    check('no warning', ![pi, pv].some(r => (r.s.modeWarnings || []).some(w => w.type === 'z0-definition')));
}

console.log('-- sweep: interpolated anchors against exact points');
{
    // Anchors spread over the band first, so the points between them interpolate.
    const anchors = [1, 60, 30, 15, 45, 8, 22, 38, 52, 4, 11, 19, 26, 34, 42, 49, 56].map(g => g * 1e9), at = [13e9, 28e9, 47e9];
    const sw = await run({}, 'pi', [...anchors, ...at]);
    let d = 0;
    for (let i = 0; i < at.length; i++) {
        const ex = await run({}, 'pi', [at[i]]);
        d = Math.max(d, rel(sw.out[anchors.length + i][0].Z0, ex.out[0][0].Z0));
    }
    check('swept Z0 within 0.3 % of the point solves', d < 3e-3, `max difference ${(d * 100).toFixed(3)} %`);
}

console.log('-- differential pair');
{
    const st = await run({ trace_spacing: 0.2e-3 }, 'static', [1e9, 40e9]), pi = await run({ trace_spacing: 0.2e-3 }, 'pi', [1e9, 40e9]);
    check('both modes meet the static Z0 at 1 GHz (0.1 %)', pi.out[0].every((m, k) => rel(m.Z0, st.out[0][k].Z0) < 1e-3),
        pi.out[0].map(m => m.Z0.toFixed(2)).join(' / '));
    check('both modes rise above the static-inductance Z0 at 40 GHz', pi.out[1].every((m, k) => m.Z0 > st.out[1][k].Z0 * 1.005),
        pi.out[1].map((m, k) => `${m.Z0.toFixed(2)} vs ${st.out[1][k].Z0.toFixed(2)}`).join(' / '));
    check('eps_eff unchanged', pi.out[1].every((m, k) => rel(m.eps_eff, st.out[1][k].eps_eff) < 1e-9));
}

done();
