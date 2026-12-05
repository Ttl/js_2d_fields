// Modes solve: every propagating mode is listed down to cutoff, and the mesh is refined
// until all of them have settled.
//
// The rectangular waveguide has its modes in closed form, eps_eff = 1 - (fc/f)^2, so the
// list is checked against them a fraction of a percent above a cutoff, where the new
// mode sits at eps_eff of a few 1e-3 next to the pencil's null space, and at a double
// cutoff (TE11 and TM11). A boxed microstrip checks the same on an inhomogeneous lossy
// cross-section, half domain against full.
import { RectWaveguideSolver } from '../src/rect_waveguide.js';
import { MicrostripSolver } from '../src/microstrip.js';
import { check, quiet, done } from './helpers.js';

const c0 = 299792458, a = 22.86e-3, b = 10.16e-3;
const cut = [];
for (let m = 0; m <= 6; m++) for (let n = 0; n <= 4; n++) {
    if (!m && !n) continue;
    const fc = c0 / 2 * Math.hypot(m / a, n / b);
    cut.push(fc);
    if (m && n) cut.push(fc);   // TE and TM
}
cut.sort((x, y) => x - y);
const propagating = r => r.modes.filter(m => m.status === 'propagating').map(m => m.eps_eff).sort((x, y) => y - x);

async function waveguide(f, opts = {}) {
    const s = new RectWaveguideSolver({ width: a, height: b, freq: f });
    const r = await quiet(() => s.solveModes(f, 12, null, opts));
    const exact = cut.filter(c => c < f).map(c => 1 - (c / f) ** 2);
    const p = propagating(r);
    const err = p.length === exact.length ? Math.max(...p.map((e, i) => Math.abs(e - exact[i]))) : Infinity;
    return { s, r, p, exact, err };
}

console.log('-- waveguide modes just above a cutoff');
// cut[1] TE20, cut[3] TE11/TM11 (double), cut[5] TE30.
for (const [i, d, name] of [[0, 1e-3, 'TE10'], [1, 1e-3, 'TE20'], [1, 1e-2, 'TE20'], [3, 1e-3, 'TE11/TM11'], [5, 1e-2, 'TE30']]) {
    const w = await waveguide(cut[i] * (1 + d));
    check(`${name} cutoff + ${(100 * d).toFixed(1)} %: every analytic mode listed`,
        w.p.length === w.exact.length && w.err < 1e-3 && !w.r.error,
        `${w.p.length} of ${w.exact.length}, lowest ${w.p[w.p.length - 1]?.toFixed(5)} vs ${w.exact[w.exact.length - 1].toFixed(5)}, max error ${w.err.toExponential(1)}`);
    check(`${name} cutoff + ${(100 * d).toFixed(1)} %: search settled the whole range`,
        !(w.r.warnings || []).some(x => x.type === 'modes-incomplete'));
}

console.log('-- refinement follows every mode');
{
    const f = cut[5] * 1.03;   // 8 propagating modes
    const loose = await waveguide(f, { refineTol: 3e-3 });
    const tight = await waveguide(f, { refineTol: 3e-5, maxRefineIters: 30, maxNodes: 20000 });
    check('a tighter tolerance refines further', tight.r.nTris > 2 * loose.r.nTris, `${loose.r.nTris} -> ${tight.r.nTris} triangles`);
    check('and lowers the error of the worst mode', tight.err < 0.5 * loose.err,
        `${loose.err.toExponential(1)} -> ${tight.err.toExponential(1)}`);
    check('the last-pass change is reported per mode', tight.r.modes.every(m => m.eps_change != null && m.eps_change >= 0),
        tight.r.modes.map(m => m.eps_change?.toExponential(0)).join(' '));
}

console.log('-- boxed microstrip near a higher-order cutoff');
{
    const ms = { trace_width: 0.35e-3, substrate_height: 0.21e-3, trace_thickness: 35e-6, epsilon_r: 4.4, tan_delta: 0.02,
        enclosure_width: 3e-3, enclosure_height: 1.5e-3, boundaries: ['gnd', 'gnd', 'gnd', 'gnd'] };
    const f = 91.3e9;   // the fourth mode has just cut on
    const run = async symmetry => {
        const s = new MicrostripSolver({ ...ms, freq: f }); s.mesh_backend = 'triangular';
        return quiet(() => s.solveModes(f, 8, null, { symmetry }));
    };
    const H = await run(true), F = await run(false);
    const pH = propagating(H), pF = propagating(F);
    const fmt = p => p.map(e => e.toFixed(4)).join(' ');
    check('four propagating modes, the last one near cutoff', pF.length === 4 && pF[3] < 0.02, fmt(pF));
    // The near-cutoff mode moves with the mesh as (fc/f)^2 does: an absolute bound.
    check('half domain lists the same modes', pH.length === pF.length && pH.every((e, i) => Math.abs(e - pF[i]) < 5e-3 * Math.max(1, e)),
        `${fmt(pH)} vs ${fmt(pF)}`);
    check('both searches settled', ![H, F].some(r => (r.warnings || []).some(x => x.type === 'modes-incomplete')));
}

done();
