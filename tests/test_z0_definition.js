// Full-wave Z0 definition (solver.z0_definition): 'pi' (the default), 'pv' and 'vi' take
// the power-current, power-voltage and voltage-current impedance of the eigenmode.
// 'static' keeps the vacuum inductance: what a mode without those impedances falls back
// to, not offered in the app.
// External references: a TEM line, where every definition is the static impedance, and
// the two-layer parallel-plate line, whose fundamental mode has a closed form.
// The definition renormalizes the line: the propagation constant, eps_eff and the
// attenuation must not move, the definitions must meet at low frequency, and the
// microstrip impedance must rise with frequency for 'pi' and more for 'pv'.
import { MicrostripSolver } from '../src/microstrip.js';
import { CoaxSolver } from '../src/coax.js';
import { CustomGeometrySolver } from '../src/custom_geometry.js';
import { buildSolverFromParams } from '../src/solver_factory.js';
import { InterpolatingSweep } from '../src/interpolating_sweep.js';
import { applyZ0Definition } from '../src/line_params.js';
import { check, quiet, rel, APP, done } from './helpers.js';

const MS = { trace_width: 0.3e-3, substrate_height: 0.254e-3, trace_thickness: 35e-6, gnd_thickness: 35e-6,
    epsilon_r: 4, tan_delta: 0.01, sigma_cond: 5.8e7, freq: 60e9, rq: 0, boundaries: ['open', 'open', 'open', 'gnd'] };
const FREQS = [0.1e9, 1e9, 10e9, 30e9, 60e9];
async function run(opts, def, freqs = FREQS, adapt = {}) {
    const s = new MicrostripSolver({ ...MS, ...opts, mesh_backend: 'triangular' });
    s.use_causal_materials = false; if (def) s.z0_definition = def;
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
    const dflt = await run({}, undefined, [60e9]);
    check('power-current is the default', dflt.out[0][0].z0_definition === 'pi' && rel(dflt.out[0][0].Z0, z(pi, 4)) < 1e-12);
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

console.log('-- changing the definition of a solved result');
{
    // A result solved in one definition and converted must equal the solve in the other.
    const keys = (m) => [m.Z0, m.C, m.L_internal, m.L_external, m.RLGC.R, m.RLGC.L, m.RLGC.G, m.RLGC.C, m.Zc.re, m.Zc.im, m.eps_eff, m.alpha_total];
    const diff = (a, b) => Math.max(...keys(a).map((v, i) => rel(v, keys(b)[i])));
    const fs = [0.05e9, 1e9, 30e9, 60e9];
    const st = await run({}, 'static', fs);
    let d = 0, okAll = true;
    for (const def of ['pi', 'pv', 'vi']) {
        const ref = await run({}, def, fs);
        st.out.forEach((modes, i) => {
            const r = { modes };
            okAll = applyZ0Definition(r, def) && okAll;
            d = Math.max(d, diff(modes[0], ref.out[i][0]));
        });
    }
    check('static result converted to pi, pv, vi equals those solves', d < 1e-12 && okAll, `max difference ${d.toExponential(1)}`);
    const back = await run({}, 'static', fs);
    st.out.forEach(modes => applyZ0Definition({ modes }, 'static'));
    d = Math.max(...st.out.map((modes, i) => diff(modes[0], back.out[i][0])));
    check('and back to static', d < 1e-12, `max difference ${d.toExponential(1)}`);

    // Pair: the matrix and the mixed-mode impedances follow.
    const pair = async (def) => {
        const s = new MicrostripSolver({ ...MS, trace_spacing: 0.2e-3, mesh_backend: 'triangular' });
        s.use_causal_materials = false; s.z0_definition = def;
        const r = await quiet(() => s.solve_adaptive({ ...APP }));
        return quiet(() => s.computeAtFrequency(40e9, r));
    };
    const a = await pair('static'), b = await pair('pi');
    applyZ0Definition(a, 'pi');
    const flat = (r) => [r.Z_diff, r.Z_common, ...['R', 'L', 'G', 'C'].flatMap(k => r.RLGC_matrix[k].flat())];
    d = Math.max(...flat(a).map((v, i) => rel(v, flat(b)[i])));
    check('pair: Z_diff, Z_common and the RLGC matrix follow', d < 1e-12 && rel(b.Z_diff, 2 * b.modes.find(m => m.mode === 'odd').Z0) < 1e-12, `max difference ${d.toExponential(1)}`);

    // Interpolating sweep: one set of samples serves every definition.
    const s = new MicrostripSolver({ ...MS, mesh_backend: 'triangular' });
    s.use_causal_materials = false; s.z0_definition = 'pi';
    const r = await quiet(() => s.solve_adaptive({ ...APP }));
    const sweep = new InterpolatingSweep(s, r, { tolerance: 1e-3 });
    await quiet(() => sweep.run(1e9, 60e9));
    const at = [7e9, 33e9, 55e9];
    const rowsPi = sweep.buildResults(at);
    s.z0_definition = 'static';
    const rowsSt = sweep.buildResults(at);
    d = 0;
    for (let i = 0; i < at.length; i++) {
        s.z0_definition = 'pi';
        const ex = await quiet(() => s.computeAtFrequency(at[i], r));
        d = Math.max(d, rel(rowsPi[i].result.modes[0].Z0, ex.modes[0].Z0), rel(rowsPi[i].result.modes[0].Zc.re, ex.modes[0].Zc.re));
        s.z0_definition = 'static';
        const exS = await quiet(() => s.computeAtFrequency(at[i], r));
        d = Math.max(d, rel(rowsSt[i].result.modes[0].Z0, exS.modes[0].Z0));
    }
    check('interpolating sweep rows in pi and static within 0.3 % of point solves', d < 3e-3, `max difference ${(d * 100).toFixed(3)} %`);
    check('interpolated rows carry the factors', rowsSt.every(x => x.result.modes[0].z0_factors.pv > 0 && x.result.modes[0].z0_definition === 'static'));
}

console.log('-- homogeneous lines: the mode is TEM, every definition is the static Z0');
{
    const fs = [1e9, 20e9, 60e9];
    const spread = async (s) => {
        s.use_causal_materials = false;
        const r = await quiet(() => s.solve_adaptive({ ...APP }));
        let d = 0, n = 0, z = 0;
        for (const f of fs) {
            const m = (await quiet(() => s.computeAtFrequency(f, r))).modes[0];
            z = m.Z0;
            for (const k of ['pi', 'pv', 'vi']) { if (m.z0_factors[k] > 0) n++; d = Math.max(d, Math.abs(m.z0_factors[k] - 1)); }
        }
        return { d, n, z };
    };
    const sl = await spread(buildSolverFromParams({ tl_type: 'stripline', mesh_backend: 'fullwave_mqs', w: 0.2e-3, h: 0.2e-3, t: 35e-6,
        er: 3.6, tand: 0, er_top: 3.6, tand_top: 0, stripline_top_h: 0.3e-3, sigma: 5.8e7, freq: 60e9, nx: 30, ny: 30, rq: 0,
        use_top_diel: 0, use_sm: 0, use_gnd_cut: 0, use_enclosure: 0, use_plating: 0 }, () => {}));
    check('stripline: pi, pv, vi within 0.1 % of static up to 60 GHz', sl.n === 9 && sl.d < 1e-3, `Z0 ${sl.z.toFixed(2)} ohm, max deviation ${(sl.d * 100).toFixed(4)} %`);
    const cx = await spread(new CoaxSolver({ inner_diameter: 0.5e-3, dielectric_diameter: 1.7e-3, epsilon_r: 2.1, tan_delta: 0, sigma_cond: 5.8e7,
        freq: 60e9, mesh_backend: 'triangular' }));
    check('coax: pi, pv, vi within 0.1 % of static up to 60 GHz', cx.n === 9 && cx.d < 1e-3, `Z0 ${cx.z.toFixed(2)} ohm, max deviation ${(cx.d * 100).toFixed(4)} %`);
}

console.log('-- two-layer parallel-plate line, magnetic side walls: closed form');
{
    // Plates W wide and H apart, permittivity e1 from the ground up to h1 and e2 above,
    // signal plate on top. The fundamental mode does not vary across the width:
    // Ez = sin(k1 y) / k1 below the interface and B sin(k2 (H - y)) / k2 above,
    // k^2 = (eps - eps_eff) k0^2 of either sign, with (k1 / e1) tan(k1 h1) + (k2 / e2) tan(k2 h2) = 0.
    // Hx = g(y) = (eps / k^2) dEz/dy, Ey = -beta g / (omega eps0 eps). With V the integral of Ey,
    // I = W g(H) on the signal plate and P = W / 2 int Ey Hx:
    //   Zpi = eta0 sqrt(eps_eff) int g^2 / eps / (W g(H)^2)
    //   Zpv = eta0 sqrt(eps_eff) (int g / eps)^2 / (W int g^2 / eps)
    const W = 1e-3, h1 = 0.3e-3, h2 = 0.2e-3, e1 = 9.8, e2 = 1, H = h1 + h2, ETA0 = 376.730313668, c0 = 299792458;
    const analytic = (f) => {
        const k0 = 2 * Math.PI * f / c0;
        const kt = (q, h) => q >= 0 ? Math.sqrt(q) * Math.tan(Math.sqrt(q) * h) : -Math.sqrt(-q) * Math.tanh(Math.sqrt(-q) * h);
        const F = (ee) => kt((e1 - ee) * k0 * k0, h1) / e1 + kt((e2 - ee) * k0 * k0, h2) / e2;
        // The root between the static value and the larger permittivity.
        let lo = H / (h1 / e1 + h2 / e2) * (1 - 1e-9), hi = Math.max(e1, e2) * (1 - 1e-12);
        const sLo = Math.sign(F(lo));
        for (let i = 0; i < 200; i++) { const m = (lo + hi) / 2; if (Math.sign(F(m)) === sLo) lo = m; else hi = m; }
        const ee = (lo + hi) / 2, q1 = (e1 - ee) * k0 * k0, q2 = (e2 - ee) * k0 * k0;
        const cs = (q, u) => q >= 0 ? Math.cos(Math.sqrt(q) * u) : Math.cosh(Math.sqrt(-q) * u);
        const sk = (q, u) => q >= 0 ? Math.sin(Math.sqrt(q) * u) / Math.sqrt(q) : Math.sinh(Math.sqrt(-q) * u) / Math.sqrt(-q);
        const B = sk(q1, h1) / sk(q2, h2);
        const g = (y) => y <= h1 ? e1 / q1 * cs(q1, y) : -e2 / q2 * B * cs(q2, H - y);
        const simpson = (fn, a, b, n = 2000) => { let t = fn(a) + fn(b); for (let i = 1; i < n; i++) t += fn(a + (b - a) * i / n) * (i % 2 ? 4 : 2); return t * (b - a) / (3 * n); };
        const int = (fn) => simpson(y => fn(y) / e1, 0, h1) + simpson(y => fn(y) / e2, h1, H);
        const gg = int(y => g(y) ** 2), gv = int(g), k = ETA0 * Math.sqrt(ee) / W;
        return { ee, pi: k * gg / g(H) ** 2, pv: k * gv * gv / gg, piReturn: k * gg / g(0) ** 2 };
    };
    const mm = (v) => v * 1e3;
    const text = `units mm
bounds open open open gnd
domain ${mm(-W / 2)} ${mm(W / 2)} 0 ${mm(H) + 0.02}
diel x=-inf y=0 w=inf h=${mm(h1)} er=${e1} tand=0
diel x=-inf y=${mm(h1)} w=inf h=${mm(h2)} er=${e2} tand=0
sig+ x=${mm(-W / 2)} y=${mm(H)} w=${mm(W)} h=0.02`;
    const s = new CustomGeometrySolver({ text, freq: 60e9, mesh_backend: 'triangular', sigma_cond: 5.8e7 });
    s.use_causal_materials = false;
    const r = await quiet(() => s.solve_adaptive({ ...APP }));
    const fs = [0.2e9, 10e9, 30e9, 60e9];
    let de = 0, dpi = 0, dpv = 0, last = null, lastA = null;
    for (const f of fs) {
        const m = (await quiet(() => s.computeAtFrequency(f, r))).modes[0], a = analytic(f);
        applyZ0Definition({ modes: [m] }, 'static');
        de = Math.max(de, rel(m.eps_eff_mode, a.ee));
        dpi = Math.max(dpi, rel(m.Z0 * m.z0_factors.pi, a.pi)); dpv = Math.max(dpv, rel(m.Z0 * m.z0_factors.pv, a.pv));
        last = m; lastA = a;
    }
    check('eps_eff within 0.05 % of the closed form up to 60 GHz', de < 5e-4, `max ${(de * 100).toFixed(4)} %, 60 GHz ${last.eps_eff_mode.toFixed(4)}`);
    check('power-current Z0 within 0.1 %', dpi < 1e-3, `max ${(dpi * 100).toFixed(4)} %, 60 GHz ${(last.Z0 * last.z0_factors.pi).toFixed(2)} vs ${lastA.pi.toFixed(2)} ohm`);
    check('power-voltage Z0 within 0.1 %', dpv < 1e-3, `max ${(dpv * 100).toFixed(4)} %, 60 GHz ${(last.Z0 * last.z0_factors.pv).toFixed(2)} vs ${lastA.pv.toFixed(2)} ohm`);
    // The current is that of the signal plate: with the return current of the ground
    // plate the impedance at 60 GHz would be several times lower.
    check('the current is the signal plate current, not the return', lastA.piReturn < 0.5 * lastA.pi, `return-current Zpi ${lastA.piReturn.toFixed(2)} ohm`);
    check('no warning', !(s.modeWarnings || []).some(w => ['z0-definition', 'eigensolve', 'eigen-ambiguous'].includes(w.type)));
}

done();
