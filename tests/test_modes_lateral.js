// Modes tab on open side walls: bound modes against the continuum of the layer stack.
//
// Above the cutoff-free TM0 surface wave of the substrate, an open microstrip has a
// continuum of modes, that wave travelling at an angle, which the domain width cuts into
// discrete modes. solveModes tells them from the modes bound to the line by the field
// in front of the side wall (decaying or oscillating), and widens a shrunken domain
// that is too narrow for a weakly bound mode. Default microstrip at 300 GHz: the
// quasi-TEM mode and one odd higher-order mode just above the surface wave are bound.
import { MicrostripSolver } from '../src/microstrip.js';
import { djordjevic_sarkar } from '../src/djordjevic_sarkar.js';
import { check, quiet, rel, done } from './helpers.js';

const base = { trace_width: 0.35e-3, substrate_height: 0.21e-3, trace_thickness: 35e-6, epsilon_r: 4.4, tan_delta: 0.02 };
const F = 300e9;
const fmt = r => r.modes.map(m => `${m.status.slice(0, 4)} ${(m.eps_eff ?? NaN).toFixed(3)}${m.parity ? m.parity[0] : ''} ${m.lateral || '-'}`).join(' | ');
const warnTypes = r => (r.warnings || []).map(w => w.type);

async function solve(opts, f, modesOpts = {}, nev = 6) {
    const s = new MicrostripSolver({ ...opts, freq: f });
    s.mesh_backend = 'triangular';
    const r = await quiet(() => s.solveModes(f, nev, null, modesOpts));
    const d = s._modesBackend.domain;
    return { r, width: d.x_max - d.x_min };
}

// TM0 surface wave of a grounded slab: kd tan(kd h) = er alpha.
function slabTM0(er, h, f) {
    const k0 = 2 * Math.PI * f / 299792458;
    const g = e => { const kd = k0 * Math.sqrt(er - e); return kd * Math.tan(kd * h) - er * k0 * Math.sqrt(e - 1); };
    // Below the first pole of the tangent g rises from negative to +inf with falling eps.
    let lo = Math.max(1, er - (Math.PI / 2 / (k0 * h)) ** 2) + 1e-9, hi = er - 1e-9;
    for (let i = 0; i < 100; i++) { const m = (lo + hi) / 2; if (g(m) > 0) lo = m; else hi = m; }
    return (lo + hi) / 2;
}

const bound = r => r.modes.filter(m => m.status === 'propagating');
const continuum = r => r.modes.filter(m => m.status === 'continuum');

console.log('-- shrunken domain, 300 GHz');
const S = await solve(base, F, { shrinkDomain: true });
console.log('  ' + fmt(S.r));
const sB = bound(S.r).sort((a, b) => b.eps_eff - a.eps_eff);
check('two bound modes: even quasi-TEM and an odd higher-order mode',
    sB.length === 2 && sB[0].parity === 'even' && sB[0].overlap > 0.5 && sB[1].parity === 'odd' && sB[1].overlap < 0.5
    && sB.every(m => m.lateral === 'bound'), fmt(S.r));
check('the other modes are continuum', continuum(S.r).length === S.r.modes.length - 2 && continuum(S.r).length >= 3, fmt(S.r));
check('no warning left after widening', warnTypes(S.r).length === 0 && S.r.lateral_unsettled === false, warnTypes(S.r).join());
const eTM0 = slabTM0(djordjevic_sarkar(F, base.epsilon_r, base.tan_delta).eps_real, base.substrate_height, F);
check('stack wave matches the analytic TM0 surface wave', rel(S.r.surface_wave_eps, eTM0) < 0.006,
    `${S.r.surface_wave_eps?.toFixed(4)} vs ${eTM0.toFixed(4)}`);
if (sB.length === 2) {
    check('bound modes lie above the stack wave, continuum below',
        sB.every(m => m.eps_eff > S.r.surface_wave_eps) && continuum(S.r).every(m => m.eps_eff < S.r.surface_wave_eps));
    check('quasi-TEM decays within the shrunken box, the odd mode needs millimetres',
        sB[0].decay_length < 0.3e-3 && sB[1].decay_length > 1e-3,
        `${(sB[0].decay_length * 1e3).toFixed(2)} mm, ${(sB[1].decay_length * 1e3).toFixed(2)} mm`);
}

console.log('-- narrow fixed domain');
const N = await solve({ ...base, enclosure_width: 2.3e-3, enclosure_height: 1.2e-3 }, F);
console.log('  ' + fmt(N.r));
check('shrunken domain was widened', S.width > 2 * N.width, `${(S.width * 1e3).toFixed(2)} vs ${(N.width * 1e3).toFixed(2)} mm`);
const nB = bound(N.r);
check('narrow domain: only the quasi-TEM mode is bound', nB.length === 1 && nB[0].overlap > 0.5 && nB[0].lateral === 'bound', fmt(N.r));
check('narrow domain: the squeezed odd mode is flagged', warnTypes(N.r).includes('near-surface-wave-limit') && N.r.lateral_unsettled === true,
    warnTypes(N.r).join());
if (sB.length === 2 && nB.length === 1)
    check('quasi-TEM eps_eff does not depend on the width', rel(nB[0].eps_eff, sB[0].eps_eff) < 0.002,
        `${nB[0].eps_eff.toFixed(4)} vs ${sB[0].eps_eff.toFixed(4)}`);
// Both side walls of a full domain give the same classification as the half domain.
const NF = await solve({ ...base, enclosure_width: 2.3e-3, enclosure_height: 1.2e-3 }, F, { symmetry: false });
check('full domain classifies like the half domain',
    NF.r.symmetry === false && bound(NF.r).length === 1 && continuum(NF.r).length === continuum(N.r).length, fmt(NF.r));

console.log('-- wide fixed domain');
const Wd = await solve({ ...base, enclosure_width: 10e-3, enclosure_height: 0.8e-3 }, F);
console.log('  ' + fmt(Wd.r));
const wB = bound(Wd.r).sort((a, b) => b.eps_eff - a.eps_eff);
check('wide domain: the same two bound modes', wB.length === 2 && warnTypes(Wd.r).length === 0, fmt(Wd.r));
if (sB.length === 2 && wB.length === 2) {
    check('bound eps_eff settled on the widened domain', rel(sB[0].eps_eff, wB[0].eps_eff) < 0.001 && rel(sB[1].eps_eff, wB[1].eps_eff) < 0.001,
        `${sB.map(m => m.eps_eff.toFixed(4)).join(' ')} vs ${wB.map(m => m.eps_eff.toFixed(4)).join(' ')}`);
    const top = r => Math.max(...continuum(r).map(m => m.eps_eff));
    check('continuum eps_eff moves with the width', top(Wd.r) - top(S.r) > 0.01, `${top(S.r).toFixed(4)} vs ${top(Wd.r).toFixed(4)}`);
}

console.log('-- no continuum to find');
{
    const L = await solve(base, 20e9, { shrinkDomain: true });
    check('20 GHz: quasi-TEM bound, nothing flagged', bound(L.r).length === 1 && bound(L.r)[0].lateral === 'bound'
        && continuum(L.r).length === 0 && warnTypes(L.r).length === 0 && L.r.lateral_unsettled === false, fmt(L.r));
    // Unconnected grounds: the parallel-plate wave between them has its own warning.
    const G = await solve({ ...base, use_coplanar_gnd: true, gap: 0.2e-3 }, 100e9, { shrinkDomain: true });
    check('GCPW without vias: only the floating-grounds warning', warnTypes(G.r).join() === 'floating-grounds' && G.r.lateral_unsettled === false,
        warnTypes(G.r).join());
    // PEC side walls: box modes are modes of the structure.
    const B = await solve({ ...base, enclosure_width: 3e-3, enclosure_height: 1.5e-3, boundaries: ['gnd', 'gnd', 'gnd', 'gnd'] }, 60e9, {}, 12);
    check('closed box: no lateral classification', B.r.modes.every(m => !m.lateral) && continuum(B.r).length === 0 && B.r.surface_wave_eps === null);
}

done();
