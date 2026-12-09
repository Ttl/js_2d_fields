// Mode sweep: the propagating modes over a frequency list, from full eigensolves at a
// few anchor frequencies and a reduced basis in between.
//
// The rectangular waveguide has its dispersion in closed form, eps_eff = 1 - (fc/f)^2:
// every curve must start at its cutoff, with a sweep point a fraction of a percent
// above one. On a boxed and an open microstrip, with and without the causal material
// model, the sweep is compared with the full mode search at single frequencies on the
// same mesh, which it must reproduce.
import { RectWaveguideSolver } from '../src/rect_waveguide.js';
import { MicrostripSolver } from '../src/microstrip.js';
import { check, quiet, done } from './helpers.js';

const c0 = 299792458, a = 22.86e-3, b = 10.16e-3;
const lin = (f0, f1, n) => Array.from({ length: n }, (_, i) => f0 + (f1 - f0) * i / (n - 1));
const cut = [];
for (let m = 0; m <= 6; m++) for (let n = 0; n <= 4; n++) {
    if (!m && !n) continue;
    const fc = c0 / 2 * Math.hypot(m / a, n / b);
    cut.push(fc);
    if (m && n) cut.push(fc);
}
cut.sort((x, y) => x - y);

console.log('-- waveguide dispersion against the closed form');
{
    // Points 0.2 % above the TE20 and the TE11/TM11 cutoffs join the uniform list.
    const freqs = [...lin(5e9, 30e9, 51), cut[1] * 1.002, cut[3] * 1.002].sort((x, y) => x - y);
    const s = new RectWaveguideSolver({ width: a, height: b, freq: 30e9 });
    const steps = [];
    const r = await quiet(() => s.sweepModes(freqs, 12, null, { onSweepStep: st => steps.push(st) }));
    check('progress reports the sweep and the attenuation phase',
        steps.some(st => st.loss == null && st.points === freqs.length && st.settled >= 0 && st.anchors >= 1)
        && steps.some(st => st.loss === freqs.length), `${steps.length} steps`);
    let err = 0, miss = 0, extra = 0;
    freqs.forEach((f, i) => {
        const exact = cut.filter(c => c < f).map(c => 1 - (c / f) ** 2);
        const got = r.tracks.map(t => t.eps[i]).filter(e => e != null).sort((x, y) => y - x);
        if (got.length < exact.length) miss += exact.length - got.length;
        else if (got.length > exact.length) extra += got.length - exact.length;
        else got.forEach((e, k) => { err = Math.max(err, Math.abs(e - exact[k])); });
    });
    check('every analytic mode at every frequency, none besides', !r.error && miss === 0 && extra === 0,
        r.error || `${miss} missing, ${extra} extra over ${freqs.length} points`);
    check('eps_eff within 1e-3 of the closed form', err < 1e-3, `max error ${err.toExponential(1)}`);
    check('one curve per mode', r.tracks.length === cut.filter(c => c < 30e9).length,
        `${r.tracks.length} curves, ${cut.filter(c => c < 30e9).length} modes below 30 GHz`);
    // Curves are numbered as their modes appear along the sweep, highest eps_eff first.
    const start = r.tracks.map(t => t.eps.findIndex(e => e != null));
    check('curves in the order their modes appear', start.every((a, k) => k === 0 || a > start[k - 1]
        || (a === start[k - 1] && r.tracks[k].eps[a] <= r.tracks[k - 1].eps[a])), start.join(' '));
    check('a fraction of the points solved in full', r.anchors.length <= 12 && r.warnings.every(w => w.type !== 'sweep-unresolved'),
        `${r.anchors.length} full solves for ${freqs.length} points`);
    // The listed modes of a frequency belong to the curves and have fields.
    const i = freqs.length - 1;
    const ins = s.inspectModeSweep(i);
    const g = s.getModeField(0);
    check('modes of a sweep point are listed with their curves and fields',
        ins.modes.length === r.tracks.filter(t => t.eps[i] != null).length
        && ins.modes.every(m => Math.abs(r.tracks[m.track].eps[i] - m.eps_eff) < 1e-12) && !!(g && g.mesh),
        `${ins.modes.length} modes`);
}

// A stop request ends the sweep between its solves, and during the mesh refinement
// before it: no curves, nothing held to inspect.
console.log('-- stopping a sweep');
{
    const freqs = lin(5e9, 30e9, 51);
    const mkWg = () => new RectWaveguideSolver({ width: a, height: b, freq: 30e9 });
    // Stop once the sweep itself is under way: the refinement polls first.
    let s = mkWg(), polls = 0, sweeping = false;
    let r = await quiet(() => s.sweepModes(freqs, 12, null, { onSweepStep: () => { sweeping = true; }, shouldStop: () => { polls++; return sweeping; } }));
    check('a sweep stopped between its solves returns no curves', r.stopped === true && r.tracks.length === 0 && polls > 0, `${polls} polls`);
    check('a stopped sweep holds nothing to inspect', !!s.inspectModeSweep(0).error);
    s = mkWg();
    r = await quiet(() => s.sweepModes(freqs, 12, null, { shouldStop: () => true }));
    check('a sweep stopped during the refinement returns no curves', r.stopped === true && r.tracks.length === 0);
    r = await quiet(() => s.solveModes(20e9, 6, null, { shouldStop: () => true }));
    check('a stopped single-frequency solve returns no modes', r.stopped === true && r.modes.length === 0);
}

// Sweep against the full search at single frequencies on the mesh of the sweep.
async function against(name, s, freqs, opts, at) {
    const r = await quiet(() => s.sweepModes(freqs, 8, null, opts));
    if (r.error) { check(`${name}: sweep ran`, false, r.error); return; }
    const tri = s._modesBackend;
    let diff = 0, miss = 0, extra = 0, n = 0;
    for (const i of at) {
        const mine = tri.inspectSweep(i).modes.map(m => m.eps_eff);
        tri._modesCache = null;
        const ref = (await quiet(() => tri.solveModes(freqs[i], 8))).modes
            .filter(m => !m.hunted && m.status !== 'spurious').map(m => m.eps_eff);
        n += ref.length;
        for (const e of ref) {
            const d = Math.min(Infinity, ...mine.map(x => Math.abs(x - e)));
            if (d > 1e-4) miss++; else diff = Math.max(diff, d);
        }
        for (const e of mine) if (!ref.some(x => Math.abs(x - e) < 1e-4)) extra++;
    }
    check(`${name}: same modes as the full search`, miss === 0 && extra === 0 && n > 0, `${n} modes at ${at.length} frequencies, ${miss} missing, ${extra} extra`);
    check(`${name}: eps_eff within 1e-6 of the full search`, diff < 1e-6, `max difference ${diff.toExponential(1)}`);
    check(`${name}: a fraction of the points solved in full`, r.anchors.length < freqs.length / 2
        && r.warnings.every(w => w.type !== 'sweep-unresolved'), `${r.anchors.length} full solves for ${freqs.length} points`);
    return r;
}

const ms = { trace_width: 0.35e-3, substrate_height: 0.21e-3, trace_thickness: 35e-6, epsilon_r: 4.4, tan_delta: 0.02 };
const box = { enclosure_width: 3e-3, enclosure_height: 1.5e-3, boundaries: ['gnd', 'gnd', 'gnd', 'gnd'] };
const mk = (p, causal) => { const s = new MicrostripSolver({ ...p, freq: 100e9 }); s.mesh_backend = 'triangular'; s.use_causal_materials = causal; return s; };

console.log('-- boxed microstrip, half domain, causal materials');
{
    const freqs = lin(5e9, 100e9, 39);
    const r = await against('boxed', mk({ ...ms, ...box }, true), freqs, {}, [0, 9, 19, 30, 38]);
    // The quasi-TEM curve spans the sweep and the box modes cut in above it.
    if (r) check('boxed: the quasi-TEM curve spans the sweep, higher modes cut in', r.tracks.some(t => t.eps.every(e => e != null))
        && r.tracks.some(t => t.eps[0] == null && t.eps[freqs.length - 1] != null), `${r.tracks.length} curves`);
}

console.log('-- open microstrip, shrunken domain');
await against('open', mk(ms, false), lin(2e9, 100e9, 26), { shrinkDomain: true }, [0, 8, 17, 25]);

// A mode the first small basis barely holds is far off there and a mode once the basis
// has grown: a point evaluated early must not keep a hole in the curve.
console.log('-- boxed microstrip to 150 GHz: curves without holes');
{
    const s = mk({ ...ms, epsilon_r: 4.7, tan_delta: 0.015, enclosure_width: 2e-3, enclosure_height: 1e-3, boundaries: ['gnd', 'gnd', 'gnd', 'gnd'], freq: 150e9 }, false);
    const freqs = lin(1e9, 150e9, 76);
    const r = await quiet(() => s.sweepModes(freqs, 6, null, {}));
    const holes = [];
    for (const t of r.tracks || []) {
        const have = t.eps.map(e => e != null), a = have.indexOf(true), b = have.lastIndexOf(true);
        for (let i = a; i <= b; i++) if (!have[i]) holes.push((freqs[i] / 1e9).toFixed(1));
    }
    check('no curve has a hole', !r.error && r.tracks.length >= 4 && holes.length === 0,
        r.error || `${r.tracks.length} curves, holes at ${holes.join(', ') || 'none'} GHz`);
    check('the quasi-TEM curve has every point', !r.error && r.tracks.some(t => t.eps.every(e => e != null)));
    // The change over the last refinement pass (at the top frequency) is listed with
    // each curve at every frequency.
    const top = s.inspectModeSweep(freqs.length - 1).modes, low = s.inspectModeSweep(5).modes;
    const chg = new Map(top.map(m => [m.track, m.eps_change]));
    check('modes of a sweep point carry the refinement change of their curve',
        top.length >= 4 && top.every(m => m.eps_change > 0 && m.eps_change < 0.1) && low.length >= 1 && low.every(m => m.eps_change === chg.get(m.track)),
        top.map(m => m.eps_change == null ? '-' : m.eps_change.toExponential(0)).join(' '));
}

// Towards low frequency the pencil is ill-conditioned (k^2 against the curl-curl terms)
// and the vector of an eigensolve carries rounding error above the sweep's residual
// tolerance: a point solved in full must still list its modes, and a curve the basis
// holds too little of to ask for an anchor must be followed down from the top.
console.log('-- sweeps from low frequency: the TEM curve is complete');
{
    const logf = (f0, f1, n) => Array.from({ length: n }, (_, i) => f0 * (f1 / f0) ** (i / (n - 1)));
    const { CoaxSolver } = await import('../src/coax.js');
    const cx = new CoaxSolver({ inner_diameter: 1.612e-3, dielectric_diameter: 6.85e-3, epsilon_r: 2.8, tan_delta: 0.015, freq: 9.1e9 });
    cx.use_causal_materials = false;
    let freqs = logf(10e6, 9.1e9, 12);
    let r = await quiet(() => cx.sweepModes(freqs, 6, null, {}));
    let tem = (r.tracks || []).find(t => t.eps[freqs.length - 1] > 2.7);
    check('coax 10 MHz - 9 GHz: the TEM curve has every point, eps_eff = eps_r', !r.error && !!tem
        && tem.eps.every(e => e != null && Math.abs(e - 2.8) < 0.01), r.error || (tem ? tem.eps.map(e => e == null ? '-' : e.toFixed(3)).join(' ') : 'no curve'));
    const s = mk(ms, false);
    s.freq = 20e9;
    freqs = logf(1e6, 20e9, 16);
    r = await quiet(() => s.sweepModes(freqs, 6, null, {}));
    tem = (r.tracks || []).find(t => t.eps[freqs.length - 1] != null);
    const first = tem ? tem.eps.findIndex(e => e != null) : -1;
    check('microstrip 1 MHz - 20 GHz: the quasi-TEM curve reaches below 10 MHz without a hole', !r.error && first >= 0 && freqs[first] < 10e6
        && tem.eps.slice(first).every(e => e != null), r.error || (tem ? tem.eps.map(e => e == null ? '-' : e.toFixed(3)).join(' ') : 'no curve'));
    check('a curve that does not reach the lowest frequency is warned about',
        first === 0 || (r.warnings || []).some(w => w.type === 'sweep-curve-start'), (r.warnings || []).map(w => w.type).join(',') || 'no warning');
}

done();
