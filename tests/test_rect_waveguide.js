// Rectangular waveguide against CLOSED FORMS — the analytic-truth anchor for the
// SOURCE-FREE (non-TEM) solve path, in the same spirit as tests/test_coax.js.
//
// A waveguide is the sharpest validation target in the suite after coax, and it exercises
// a path nothing else does: there is no driven conductor, so no static solve, no quasi-TEM
// overlap pick and no capacitance-derived RLGC. Everything is anchored on the eigensolve's
// own cutoff wavenumber, and every reported quantity has an exact closed form:
//
//   kc      = pi/max(a,b)                                   (geometric — no er)
//   fc      = c0*kc/(2*pi*sqrt(er))
//   beta    = sqrt(k0^2*er - kc^2)
//   eps_eff = er - (kc/k0)^2
//   Z_TE    = omega*mu0/beta = k0*eta0/beta                 (independent of er)
//   Zpv     = 2*min(a,b)/max(a,b) * Z_TE                    (power-voltage definition)
//   a_d     = k0^2*er*tand/(2*beta)
//   a_c     = Rs*(1 + 2*(b/a)*(fc/f)^2) / (b*eta*sqrt(1-(fc/f)^2)),  eta = eta0/sqrt(er)
//   a_ev    = sqrt(kc^2 - k0^2*er)                          (below cutoff)
//
// (a_c is algebraically identical to Pozar 3.96, Rs(2*b*pi^2 + a^3*k^2)/(a^3*b*beta*k*eta).)
//
// Unlike every other medium here, alpha_c is NOT the slow-converging quantity: the walls
// are straight and the mode is a smooth sinusoid, so there is no corner singularity and no
// polygonized curve. Measured, alpha_c is converged to five figures on the coarsest usable
// mesh while kc is still moving — see the table in RectWaveguideSolver's constructor. The
// tolerances below are set with margin over the measured errors (all under 0.05%), so a
// failure means a real regression, not mesh noise.
//
// Geometry construction and parameter validation live in tests/test_geometry.js (pure JS,
// milliseconds); this file owns the physics.
//
// Run: node tests/test_rect_waveguide.js
import { RectWaveguideSolver } from '../src/rect_waveguide.js';
import { calculate_Zrough, calculate_Zrough_layered } from '../src/surface_roughness.js';
import { computeSParamsSingleEnded, sParamTodB } from '../src/sparameters.js';
import { createInterpolatingSweep, ModelSweep } from '../src/interpolating_sweep.js';
import { check, quiet, done } from './helpers.js';

const EPS0 = 8.854187817e-12, MU0 = 4e-7 * Math.PI;
const C0 = 1 / Math.sqrt(EPS0 * MU0), ETA0 = Math.sqrt(MU0 / EPS0);
const NP_TO_DB = 8.685889638;

// WR-90 (X band): fc = 6.557 GHz, second cutoff 13.114 GHz, published band 8.2-12.4 GHz.
const A = 22.86e-3, B = 10.16e-3, SIG = 5.8e7;
const KAPPA = 2 * B / A;                     // Zpv / Z_TE

const pct = (a_, b_) => ((a_ - b_) / b_ * 100).toFixed(4) + '%';
function near(name, got, want, tolPct) {
    check(name, Math.abs(got / want - 1) * 100 <= tolPct,
        `${got.toExponential(5)} vs ${want.toExponential(5)}, ${pct(got, want)}, tol ${tolPct}%`);
}

// --- closed forms, parameterised by fill ---
const kc = Math.PI / A;
const forms = (er, tand) => {
    const fc = C0 * kc / (2 * Math.PI * Math.sqrt(er));
    const eta = ETA0 / Math.sqrt(er);
    return {
        fc, kc,
        beta: (f) => Math.sqrt((2 * Math.PI * f / C0) ** 2 * er - kc * kc),
        epsEff: (f) => er - (kc / (2 * Math.PI * f / C0)) ** 2,
        ZTE: (f) => 2 * Math.PI * f * MU0 / Math.sqrt((2 * Math.PI * f / C0) ** 2 * er - kc * kc),
        alphaD: (f) => (2 * Math.PI * f / C0) ** 2 * er * tand
            / (2 * Math.sqrt((2 * Math.PI * f / C0) ** 2 * er - kc * kc)),
        alphaC: (f) => {
            const Rs = 1 / (SIG * Math.sqrt(2 / (2 * Math.PI * f * MU0 * SIG)));
            const r = (fc / f) ** 2;
            return Rs * (1 + 2 * (B / A) * r) / (B * eta * Math.sqrt(1 - r));
        },
        alphaEv: (f) => Math.sqrt(kc * kc - (2 * Math.PI * f / C0) ** 2 * er),
    };
};


async function build(opts = {}, hScale = 1) {
    const s = new RectWaveguideSolver({ width: A, height: B, sigma_cond: SIG, freq: 10e9, ...opts });
    // Djordjevic-Sarkar would shift er away from the nominal value and invalidate every
    // closed form above.
    s.use_causal_materials = false;
    if (hScale !== 1) {
        s.tri_mesh_hints = { hFine: s.tri_mesh_hints.hFine * hScale,
                             hCoarse: s.tri_mesh_hints.hCoarse * hScale };
    }
    await quiet(() => s.solve_adaptive({ max_nodes: 20000 }));
    return s;
}
const at = async (s, f) => (await quiet(() => s.computeAtFrequency(f))).modes[0];
const warnsOf = async (s, f) => (await quiet(() => s.computeAtFrequency(f))).warnings || [];

// ---------------------------------------------------------------- air fill, in band
console.log('\n=== WR-90, air fill ===');
const air = forms(1.0, 0);
const s = await build();
console.log(`  mesh: ${s.triMesh.nTris} triangles, half-domain=${s._triBackend.symmetry}`);

// The eigensolve's own cutoff must agree with pi/a, or the analytic fallback would have
// engaged and every number below would be analytic-vs-analytic rather than a real check.
{
    const raw = s._triBackend._wg.kcRaw;
    check('kc from the field solve is not gated', s._triBackend._wg.gated === false);
    near('kc (field solve vs pi/a)', raw, kc, 0.05);
}

for (const f of [8.2e9, 10e9, 12.4e9]) {
    const m = await at(s, f);
    console.log(`\n-- ${(f / 1e9).toFixed(2)} GHz --`);
    check(`${f / 1e9} GHz: propagating`, m.belowCutoff === false);
    near('fc', m.fc, air.fc, 0.05);
    near('beta', m.beta, air.beta(f), 0.2);
    near('eps_eff', m.eps_eff, air.epsEff(f), 0.3);
    near('Z_TE', m.Z_TE, air.ZTE(f), 0.5);
    near('Zc.re (= Zpv)', m.Zc.re, KAPPA * air.ZTE(f), 0.5);
    near('alpha_c', m.alpha_c, air.alphaC(f) * NP_TO_DB, 1.0);
    // Equivalent-circuit elements, normalized to Zpv. L carries the wall surface reactance
    // on top of kappa*mu0, which is a ~3e-4 relative increment for copper.
    check('L_external is exactly kappa*mu0',
        Math.abs(m.L_external / (KAPPA * MU0) - 1) < 1e-12, m.L_external.toExponential(6));
    near('RLGC.L', m.RLGC.L, KAPPA * MU0, 0.5);
    near('RLGC.C', m.RLGC.C, (EPS0 - kc * kc / ((2 * Math.PI * f) ** 2 * MU0)) / KAPPA, 0.5);
    check('RLGC.G is zero for a lossless fill', m.RLGC.G === 0);
    near('RLGC.R = 2*alpha_c*Zpv', m.RLGC.R,
        2 * (m.alpha_c / NP_TO_DB) * m.Zc.re, 0.5);

    // THE S-parameter contract: computeSParamsSingleEnded rebuilds gamma and Zc from RLGC
    // alone, so if this identity fails the exported Touchstone silently disagrees with the
    // Results tab. Checked here rather than assumed.
    const { R, L, G, C } = m.RLGC, w = 2 * Math.PI * f;
    const zr = R, zi = w * L, yr = G, yi = w * C;
    const gr = zr * yr - zi * yi, gi = zr * yi + zi * yr;
    const mag = Math.hypot(gr, gi);
    const gRe = Math.sqrt((mag + gr) / 2), gIm = Math.sqrt((mag - gr) / 2);
    near('gamma from RLGC: alpha', gRe, (m.alpha_c + m.alpha_d) / NP_TO_DB, 1.0);
    near('gamma from RLGC: beta', gIm, m.beta, 0.2);
    const zcMag = Math.hypot(zr, zi) / Math.hypot(yr, yi);
    near('Zc from RLGC', Math.sqrt(zcMag), m.Zc.abs(), 1e-6);
}

// ---------------------------------------------------------------- dielectric fill
// Exercises alpha_d and the 1/sqrt(er) scaling of the cutoff. kc itself must NOT move —
// that invariant is what lets the backend solve the eigenproblem once and propagate
// beta(f) analytically even under causal materials.
console.log('\n=== WR-90, PTFE fill (er=2.1, tand=2e-4) ===');
{
    const ER = 2.1, TAND = 2e-4, f = 10e9;
    const ptfe = forms(ER, TAND);
    const sd = await build({ epsilon_r: ER, tan_delta: TAND });
    const m = await at(sd, f);
    near('kc is unchanged by the fill', m.kc, kc, 0.05);
    near('fc scales as 1/sqrt(er)', m.fc, ptfe.fc, 0.05);
    near('beta', m.beta, ptfe.beta(f), 0.2);
    near('eps_eff', m.eps_eff, ptfe.epsEff(f), 0.3);
    near('alpha_d', m.alpha_d, ptfe.alphaD(f) * NP_TO_DB, 0.5);
    near('alpha_c', m.alpha_c, ptfe.alphaC(f) * NP_TO_DB, 1.0);
    near('RLGC.G = omega*eps0*er*tand/kappa', m.RLGC.G,
        2 * Math.PI * f * EPS0 * ER * TAND / KAPPA, 0.5);
    near('alpha_total', m.alpha_total, (ptfe.alphaC(f) + ptfe.alphaD(f)) * NP_TO_DB, 1.0);
}

// ---------------------------------------------------------------- below cutoff
// The reported quantities are NaN by design (it keeps the Results plots' autoscale clean
// and breaks the trace at cutoff); only the attenuation is meaningful. The S-parameter
// paths key on belowCutoff to drop these points entirely.
console.log('\n=== below cutoff ===');
{
    const f = 5e9;
    const m = await at(s, f);
    check('belowCutoff flag set', m.belowCutoff === true);
    near('alpha_total = 8.686*sqrt(kc^2-k0^2)', m.alpha_total, air.alphaEv(f) * NP_TO_DB, 0.5);
    check('eps_eff / Zc / RLGC are NaN below cutoff',
        Number.isNaN(m.eps_eff) && Number.isNaN(m.Zc.re) && Number.isNaN(m.Z0) &&
        Number.isNaN(m.RLGC.R) && Number.isNaN(m.RLGC.L) &&
        Number.isNaN(m.RLGC.G) && Number.isNaN(m.RLGC.C));
    check('below-cutoff warning raised',
        (await warnsOf(s, f)).some(w => w.type === 'wg-cutoff'));
}

// ---------------------------------------------------------------- warnings
console.log('\n=== single-mode band ===');
{
    check('no warnings in band', (await warnsOf(s, 10e9)).length === 0,
        JSON.stringify((await warnsOf(s, 10e9)).map(w => w.type)));
    // Above the TE20/TE01 cutoff the guide is over-moded and this solver still reports only
    // the fundamental — the limitation the help text states, asserted here.
    check('over-moded warning above the second cutoff',
        (await warnsOf(s, 15e9)).some(w => w.type === 'wg-overmoded'));
}

// ---------------------------------------------------------------- S-parameters
// Referenced to its own characteristic impedance a uniform line is matched BY DEFINITION,
// so S11 must vanish. That only comes out of the ABCD->S conversion when the reference is
// the true COMPLEX Zc: Zc of any lossy line has a small imaginary part, and referencing to
// Re(Zc) alone leaves |S11| ~ |Im(Zc)|/(2*Re(Zc)) — around -80 dB here, which reads as a
// physical reflection when there is none. This pins the general behaviour (complex Zr),
// not a waveguide special case.
console.log('\n=== self-referenced S-parameters ===');
{
    const LEN = 0.01;   // 10 mm
    for (const f of [8.2e9, 10e9, 12.4e9]) {
        const g = (f / 1e9).toFixed(1) + ' GHz';
        const m = await at(s, f);
        const sp = computeSParamsSingleEnded(f, m.RLGC, LEN, m.Zc);
        check(`${g}: S11 vanishes to the -300 dB floor when referenced to the complex Zc`,
            sParamTodB(sp.S11) === -300, `${sParamTodB(sp.S11).toFixed(1)} dB, |S11|=${sp.S11.abs().toExponential(2)}`);
        check(`${g}: S22 likewise`, sParamTodB(sp.S22) === -300,
            sParamTodB(sp.S22).toFixed(1) + ' dB');
        // Referencing to Re(Zc) instead must be visibly WORSE — this is the regression the
        // fix addresses, so assert the difference rather than only the fixed value.
        const real = computeSParamsSingleEnded(f, m.RLGC, LEN, m.Zc.re);
        check(`${g}: a real-only reference would leave a spurious S11`,
            sParamTodB(real.S11) > -120, sParamTodB(real.S11).toFixed(1) + ' dB');
        // The matched-section response: attenuation and phase over the length, nothing else.
        near(`${g}: |S21| = exp(-alpha*L)`, sp.S21.abs(),
            Math.exp(-(m.alpha_total / NP_TO_DB) * LEN), 0.001);
        // beta*L < pi at these frequencies and this length, so no phase wrap to undo.
        near(`${g}: arg(S21) = -beta*L`, sp.S21.arg(), -m.beta * LEN, 0.1);
        check(`${g}: reciprocal (S12 === S21)`, sp.S12 === sp.S21);
    }
}

// ---------------------------------------------------------------- roughness and plating
// The wall is ONE continuous surface, so both enter as a single scalar Zs.re/Rs scaling of
// alpha_c. This is the assertion that catches a silent fall-through to bare metal: the
// per-(rect, face) surface-group machinery finds no rects here, so the waveguide path must
// apply the surface impedance itself.
console.log('\n=== surface finish ===');
{
    const f = 10e9, RQ = 1e-6;
    const Rs = 1 / (SIG * Math.sqrt(2 / (2 * Math.PI * f * MU0 * SIG)));
    const base = await at(s, f);

    const rough = await at(await build({ rq: RQ }), f);
    near('roughness scales alpha_c by Zs.re/Rs', rough.alpha_c / base.alpha_c,
        calculate_Zrough(f, SIG, RQ).re / Rs, 0.5);
    check('roughness raises the internal inductance (slows the mode)',
        rough.L_internal > base.L_internal && rough.eps_eff > base.eps_eff,
        `L_int ${base.L_internal.toExponential(3)} -> ${rough.L_internal.toExponential(3)}`);

    const PL = { sigma: 4.5e7, thickness: 2e-6, rq: 0.5e-6, top: true, sides: true, bottom: true };
    const plated = await at(await build({ rq: RQ, plating: PL }), f);
    near('plating scales alpha_c by the layered Zs.re/Rs', plated.alpha_c / base.alpha_c,
        calculate_Zrough_layered(f, SIG, PL.rq, PL.sigma, PL.thickness).re / Rs, 0.5);
}

// ---------------------------------------------------------------- wall current |K|
// TE10 per 1 W: on the side walls only Hz, |K| = E0*kc/(omega*mu0), at the broad-wall
// centre only Hx, |K| = E0*beta/(omega*mu0), with P = E0^2*a*b/(4*Z_TE). The loss
// integral of |K|^2 is alpha_c: Rs * int |K|^2 dl / 4 at 1 W.
console.log('\n=== wall current |K| ===');
for (const f of [7e9, 10e9]) {
    await quiet(() => s.plotFieldsAt(f));
    const K = s.getPlotFields().surfaceK[0];
    const w = 2 * Math.PI * f, beta = air.beta(f);
    const E0 = Math.sqrt(4 * air.ZTE(f) / (A * B));
    let side = NaN, centre = NaN, h2 = 0;
    for (let i = 0; i < K.K.length; i++) {
        const mx = (K.x0[i] + K.x1[i]) / 2, my = (K.y0[i] + K.y1[i]) / 2;
        h2 += K.K[i] ** 2 * Math.hypot(K.x1[i] - K.x0[i], K.y1[i] - K.y0[i]);
        if (Math.abs(Math.abs(mx) - A / 2) < 1e-9 && Math.abs(my - B / 2) < B / 50) side = K.K[i];
        if (Math.abs(my - B) < 1e-9 && Math.abs(mx) < A / 500) centre = K.K[i];
    }
    const Rs = 1 / (SIG * Math.sqrt(2 / (w * MU0 * SIG)));
    near(`${f / 1e9} GHz: |K| side wall`, side, E0 * kc / (w * MU0), 0.5);
    near(`${f / 1e9} GHz: |K| broad-wall centre`, centre, E0 * beta / (w * MU0), 0.5);
    near(`${f / 1e9} GHz: Rs * int |K|^2 / 4 = alpha_c`, Rs * h2 / 4, air.alphaC(f), 0.5);
}
await quiet(() => s.plotFieldsAt(5e9));
check('no |K| below cutoff', s.getPlotFields().surfaceK[0] === null);

// ---------------------------------------------------------------- mesh independence
// A different mesh either way, so agreement between them is a mesh-independent statement.
console.log('\n=== mesh independence ===');
{
    const f = 10e9;
    const coarse = await build({}, 2);
    const mf = await at(s, f), mc = await at(coarse, f);
    console.log(`  ${s.triMesh.nTris} vs ${coarse.triMesh.nTris} triangles`);
    check('the coarse mesh really is coarser', coarse.triMesh.nTris < s.triMesh.nTris / 2);
    near('fine vs coarse: eps_eff', mc.eps_eff, mf.eps_eff, 0.1);
    near('fine vs coarse: alpha_c', mc.alpha_c, mf.alpha_c, 2.0);
    near('fine vs coarse: Zc', mc.Zc.re, mf.Zc.re, 0.5);
}

// ---------------------------------------------------------------- b > a  (TE01)
// max(a, b) has to pick the HEIGHT here, in both the analytic cutoff and the seed field.
// Rotating the guide 90 degrees must reproduce the same physics exactly.
console.log('\n=== b > a (fundamental is TE01) ===');
{
    const f = 10e9;
    const tall = await build({ width: B, height: A });
    const m = await at(tall, f);
    near('kc = pi/b', m.kc, kc, 0.05);
    near('fc matches the a > b guide', m.fc, air.fc, 0.05);
    near('eps_eff matches the a > b guide', m.eps_eff, air.epsEff(f), 0.3);
    near('Zpv matches (kappa = 2*min/max either way)', m.Zc.re, KAPPA * air.ZTE(f), 0.5);
}

// ---------------------------------------------------------------- rounded corners
// A corner radius turns the wall into a meshed ground ring and takes kc and Zpv/Z_TE
// from the field, so the anchors are the two limits with a closed form: r -> 0 (the
// rectangle above) and a square guide at full radius, which is a circular guide of
// radius R whose fundamental is TE11:
//   kc  = p11'/R,  p11' = 1.841184
//   a_c = Rs/(R*eta*sqrt(1-(fc/f)^2)) * ((fc/f)^2 + 1/(p11'^2 - 1))
console.log('\n=== rounded corners ===');
{
    const f = 10e9;
    const tiny = await build({ corner_radius: 10e-6 });
    const m = await at(tiny, f);
    check('one ground ring is the wall', tiny.conductors.length === 1 && !tiny.conductors[0].is_signal);
    near('r -> 0: fc', m.fc, air.fc, 0.05);
    near('r -> 0: Zpv from the field', m.Zc.re, KAPPA * air.ZTE(f), 0.1);
    near('r -> 0: alpha_c', m.alpha_c, NP_TO_DB * air.alphaC(f), 0.3);

    // Small radius: the cutoff rises by the perturbation estimate the solver carries.
    const r2 = await build({ corner_radius: 2e-3 });
    const raw = r2._triBackend._wg.kcRaw;
    check('rounded: kc is the solved one', r2._triBackend._wg.gated === false && raw > kc * 1.01);
    near('rounded: kc against the perturbation estimate', raw, r2.kc_analytic, 0.1);
    const m2 = await at(r2, f);
    near('rounded: eps_eff = 1 - (kc/k0)^2', m2.eps_eff, 1 - (raw / (2 * Math.PI * f / C0)) ** 2, 0.1);
    // Rotating the rounded guide changes nothing.
    const mt = await at(await build({ width: B, height: A, corner_radius: 2e-3 }), f);
    near('rounded: fc of the rotated guide', mt.fc, m2.fc, 0.02);
    near('rounded: Zpv of the rotated guide', mt.Zc.re, m2.Zc.re, 0.05);
    near('rounded: alpha_c of the rotated guide', mt.alpha_c, m2.alpha_c, 0.1);
}

// ---------------------------------------------------------------- circular limit
// A square guide with the corner radius at half its side IS a circular guide of radius R,
// and its fundamental is TE11 (a degenerate pair), with p = p11' = 1.841184:
//   kc      = p/R
//   beta, eps_eff, Z_TE, a_d   as for the rectangle, with this kc
//   a_c     = Rs/(R*eta*sqrt(1-(fc/f)^2)) * ((fc/f)^2 + 1/(p^2 - 1))        (Pozar 3.133)
//   Zpv/Z_TE = |V|^2 / integral(|E_t|^2 dA),  V across the diameter along E
//            = 8*I^2 / (pi*(p^2 - 1)*J1(p)^2),  I = integral_0^p J1(x)/x dx   (= 2.0190)
// from E_t = z x grad(J1(kc*rho)*cos(phi)): on the diameter phi = pi/2 the field is radial,
// J1(kc*rho)/rho, and integral(|E_t|^2) = kc^2 * integral(psi^2) with J1'(p) = 0.
console.log('\n=== square guide at full corner radius = circular guide (TE11) ===');
{
    const R = 5e-3, P = 1.841184;
    // J1(x)/x by its power series (x <= 2, converged to 1e-16 in 12 terms).
    const j1x = (x) => { let t = 0.5, sum = 0.5; for (let k = 1; k < 12; k++) { t *= -x * x / (4 * k * (k + 1)); sum += t; } return sum; };
    let I = 0;
    const NI = 2000;
    for (let i = 0; i < NI; i++) I += j1x((i + 0.5) / NI * P) * P / NI;
    const J1p = P * j1x(P);
    const kappaC = 8 * I * I / (Math.PI * (P * P - 1) * J1p * J1p);
    const kcC = P / R;

    for (const [er, tand] of [[1, 0], [2.1, 4e-4]]) {
        console.log(`\n-- er = ${er}, tand = ${tand} --`);
        const c = await build({ width: 2 * R, height: 2 * R, corner_radius: R, epsilon_r: er, tan_delta: tand });
        const fcC = C0 * kcC / (2 * Math.PI * Math.sqrt(er)), eta = ETA0 / Math.sqrt(er);
        near('kc from the field solve = p11\'/R', c._triBackend._wg.kcRaw, kcC, 0.05);
        near('Zpv/Z_TE from the field', c._triBackend._wg.kappa, kappaC, 0.1);
        for (const x of [1.15, 1.3]) {
            const f = x * fcC, k0 = 2 * Math.PI * f / C0;
            const beta = Math.sqrt(k0 * k0 * er - kcC * kcC), q = (fcC / f) ** 2;
            const Rs = 1 / (SIG * Math.sqrt(2 / (2 * Math.PI * f * MU0 * SIG)));
            const m = await at(c, f);
            const tag = `${x} fc`;
            near(`${tag}: fc`, m.fc, fcC, 0.05);
            near(`${tag}: beta`, m.beta, beta, 0.2);
            near(`${tag}: eps_eff`, m.eps_eff, er - (kcC / k0) ** 2, 0.3);
            near(`${tag}: Z_TE`, m.Z_TE, 2 * Math.PI * f * MU0 / beta, 0.2);
            near(`${tag}: Zc.re (= Zpv)`, m.Zc.re, kappaC * 2 * Math.PI * f * MU0 / beta, 0.3);
            near(`${tag}: alpha_c`, m.alpha_c,
                NP_TO_DB * Rs / (R * eta * Math.sqrt(1 - q)) * (q + 1 / (P * P - 1)), 0.5);
            if (tand > 0) near(`${tag}: alpha_d`, m.alpha_d, NP_TO_DB * k0 * k0 * er * tand / (2 * beta), 0.3);
        }
        // TE11 comes as two polarizations with the same cutoff, like TE10/TE01 of the
        // sharp-cornered square guide, so the guide counts as over-moded at any frequency.
        check('the degenerate TE11 pair is flagged as over-moded',
            (await warnsOf(c, 1.15 * fcC)).some(w => w.type === 'wg-overmoded'));
    }
}

// ---------------------------------------------------------------- ridged waveguide
// Ridges have no closed form, so the anchors are identities and limits:
//   - the fundamental has E normal to the horizontal mid-plane of a double-ridged guide,
//     which is therefore an electric wall: a single ridge with gap d in height b has the
//     kc of a double ridge with gap 2d in height 2b, and half its Zpv;
//   - a top ridge and a bottom ridge are mirror images;
//   - a small tip radius tends to the sharp ridge, whose wall loss comes from the corner
//     model;
//   - the transverse-resonance estimate is within a few percent of the solve;
//   - the second cutoff agrees with the Modes solve.
console.log('\n=== ridged waveguide ===');
{
    const S = 5e-3, D = 3e-3;
    const ridge = (o) => build({ ridge_width: S, ridge_gap: D, ...o });
    const kcOf = (g) => g._triBackend._wg.kcRaw;

    const dbl = await ridge({ ridge_top: true, ridge_bottom: true });
    const wg = dbl._triBackend._wg;
    check('ridged: kc is the solved one', wg.gated === false);
    check('ridged: the ridges lower the cutoff', kcOf(dbl) < 0.7 * kc, pct(kcOf(dbl), kc));
    near('ridged: kc against the transverse-resonance estimate', kcOf(dbl), dbl.kc_analytic, 3);
    const fcD = C0 * kcOf(dbl) / (2 * Math.PI), f = 1.5 * fcD;
    const m = await at(dbl, f);
    near('ridged: eps_eff = 1 - (kc/k0)^2', m.eps_eff, 1 - (kcOf(dbl) / (2 * Math.PI * f / C0)) ** 2, 0.1);
    near('ridged: Zc.re = kappa * Z_TE', m.Zc.re, wg.kappa * m.Z_TE, 0.1);
    check('ridged: Zpv is below the plain guide (voltage across the gap)', wg.kappa < 0.7 * KAPPA, String(wg.kappa));
    check('ridged: wall loss is above the plain guide at the same f/fc',
        m.alpha_c > NP_TO_DB * forms(1.0, 0).alphaC(1.5 * forms(1.0, 0).fc), String(m.alpha_c));

    // Second cutoff: solved, and the one the Modes solve lists.
    const fTop = 1.3 * m.fc2;
    const modes = await quiet(() => new RectWaveguideSolver({ width: A, height: B, ridge_top: true, ridge_bottom: true,
        ridge_width: S, ridge_gap: D, freq: fTop }).solveModes(fTop, 6));
    const cut = modes.modes.filter(x => x.status === 'propagating')
        .map(x => fTop * Math.sqrt(1 - x.eps_eff)).sort((p, q) => p - q);
    near('ridged: second cutoff against the Modes solve', m.fc2, cut[1], 0.5);
    near('ridged: second cutoff against its estimate', m.fc2, dbl.fc2, 3);
    check('ridged: single-mode band is wider than the plain guide (2:1)', m.fc2 / m.fc > 3, (m.fc2 / m.fc).toFixed(2));
    check('ridged: over-moded warning follows the solved second cutoff',
        !(await warnsOf(dbl, 0.97 * m.fc2)).some(w => w.type === 'wg-overmoded') &&
        (await warnsOf(dbl, 1.03 * m.fc2)).some(w => w.type === 'wg-overmoded'));

    // Image identity.
    const half = await ridge({ ridge_bottom: true, height: B / 2, ridge_gap: D / 2 });
    near('ridged: single ridge on the image plane has the same kc', kcOf(half), kcOf(dbl), 0.2);
    near('ridged: and half the Zpv', half._triBackend._wg.kappa, wg.kappa / 2, 1);

    // Mirror image.
    const bot = await ridge({ ridge_bottom: true }), top = await ridge({ ridge_top: true });
    near('ridged: top and bottom single ridge, kc', kcOf(top), kcOf(bot), 0.1);
    const fb = 1.5 * C0 * kcOf(bot) / (2 * Math.PI);
    const mb = await at(bot, fb), mt = await at(top, fb);
    near('ridged: top and bottom single ridge, Zpv', mt.Zc.re, mb.Zc.re, 0.2);
    near('ridged: top and bottom single ridge, alpha_c', mt.alpha_c, mb.alpha_c, 2);

    // Sharp tips against a small radius (20 um on a 5 mm ridge).
    const tiny = await ridge({ ridge_top: true, ridge_bottom: true, ridge_tip_radius: 20e-6 });
    near('ridged: tip radius -> 0, kc', kcOf(tiny), kcOf(dbl), 0.2);
    near('ridged: tip radius -> 0, Zpv', tiny._triBackend._wg.kappa, wg.kappa, 0.3);
    near('ridged: tip radius -> 0, alpha_c (corner model)', (await at(tiny, f)).alpha_c, m.alpha_c, 5);

    // Rounded ridge with a lossy fill: alpha_d keeps its closed form in the solved kc.
    const er = 2.1, tand = 1e-3;
    const fill = await ridge({ ridge_top: true, ridge_bottom: true, ridge_tip_radius: 0.5e-3, ridge_base_radius: 1e-3,
        corner_radius: 1e-3, epsilon_r: er, tan_delta: tand });
    const kf = kcOf(fill), ff = 1.5 * C0 * kf / (2 * Math.PI * Math.sqrt(er)), k0 = 2 * Math.PI * ff / C0;
    const mf = await at(fill, ff);
    near('ridged, filled: fc scales with 1/sqrt(er)', mf.fc, C0 * kf / (2 * Math.PI * Math.sqrt(er)), 0.01);
    near('ridged, filled: alpha_d', mf.alpha_d, NP_TO_DB * k0 * k0 * er * tand / (2 * Math.sqrt(k0 * k0 * er - kf * kf)), 0.3);
    check('ridged, filled: rounding the ridge raises kc', kf > kcOf(dbl), pct(kf, kcOf(dbl)));
}

// ---------------------------------------------------------------- interpolating sweep
// The sweep splines the wall-loss factor alone and evaluates everything else in closed
// form, so it must reproduce the per-point solve across cutoff, with far fewer wall
// integrals than output points.
console.log('\n=== interpolating sweep ===');
{
    const sweepOf = async (s, f0, f1, n = 60) => {
        const fs = Array.from({ length: n }, (_, i) => f0 + (f1 - f0) * i / (n - 1));
        const sweep = createInterpolatingSweep(s, null, { tolerance: 0.005 });
        const solves = await quiet(() => sweep.run(f0, f1));
        const rows = await quiet(() => sweep.buildResults(fs));
        const exact = [];
        for (const f of fs) exact.push(await quiet(() => s.computeAtFrequency(f)));
        let worst = 0, shape = true, warn = true;
        rows.forEach((row, i) => {
            const a = row.result.modes[0], b = exact[i].modes[0];
            const pairs = [[a.Z0, b.Z0], [a.eps_eff, b.eps_eff], [a.alpha_c, b.alpha_c], [a.alpha_d, b.alpha_d],
                [a.alpha_total, b.alpha_total], [a.L_internal, b.L_internal], [a.Zc.re, b.Zc.re], [a.Zc.im, b.Zc.im],
                ...['R', 'L', 'G', 'C'].map(k => [a.RLGC[k], b.RLGC[k]])];
            for (const [x, y] of pairs) {
                if (Number.isNaN(y)) { if (!Number.isNaN(x)) shape = false; continue; }
                worst = Math.max(worst, Math.abs(x - y) / Math.max(Math.abs(y), 1e-300));
            }
            if (a.belowCutoff !== b.belowCutoff || a.self_referenced !== true || a.fc !== b.fc) shape = false;
            const types = (r) => (r.warnings || []).map(w => w.type).sort().join();
            if (types(row.result) !== types(exact[i])) warn = false;
        });
        return { sweep, solves, worst, shape, warn, n };
    };

    // Across cutoff and into the over-moded range, rough plated wall.
    const s = await build({ rq: 0.5e-6, plating: { sigma: 4.1e7, thickness: 2e-6, all: true } });
    check('waveguide sweeps with its own model', s.allow_interp_sweep !== false
        && createInterpolatingSweep(s, null) instanceof ModelSweep);
    const r = await sweepOf(s, 4e9, 20e9);
    check('interpolated sweep matches the per-point solve', r.worst < 1e-6, `worst ${r.worst.toExponential(2)}`);
    check('interpolated sweep keeps the cutoff break and the result fields', r.shape);
    check('interpolated sweep carries the per-point warnings', r.warn
        && r.sweep.warnings.some(w => w.type === 'wg-cutoff') && r.sweep.warnings.some(w => w.type === 'wg-overmoded'));
    check('interpolated sweep needs few wall integrals', r.solves > 0 && r.solves <= 15, `${r.solves} for ${r.n} points`);

    // Entirely below cutoff: nothing to sample, every point still evaluated.
    const below = await sweepOf(s, 2e9, 6e9, 9);
    check('sweep below cutoff takes no sample', below.solves === 0 && below.shape && below.worst === 0,
        `${below.solves} solves`);

    // A sweep that ends a hair above cutoff.
    const fc = (await at(s, 10e9)).fc;
    const edge = await sweepOf(s, 0.9 * fc, fc * (1 + 5e-5), 9);
    check('sweep ending just above cutoff', edge.solves === 1 && edge.shape && edge.worst < 1e-3,
        `${edge.solves} solves, worst ${edge.worst.toExponential(2)}`);

    // Causal fill: the permittivity, and with it the cutoff, moves along the sweep.
    const cs = new RectWaveguideSolver({ width: A, height: B, sigma_cond: SIG, freq: 10e9, epsilon_r: 3.5, tan_delta: 0.01 });
    cs.use_causal_materials = true;
    await quiet(() => cs.solve_adaptive({ max_nodes: 20000 }));
    const c = await sweepOf(cs, 2e9, 12e9);
    check('causal fill: interpolated sweep matches the per-point solve', c.worst < 1e-3 && c.shape && c.warn,
        `worst ${c.worst.toExponential(2)}, ${c.solves} solves`);

    // Sharp ridge tips: the corner model depends on the skin depth, so the factor is
    // no longer a straight line and the tolerance is what holds.
    const rg = await quiet(async () => {
        const g = new RectWaveguideSolver({ width: A, height: B, sigma_cond: SIG, freq: 10e9,
            ridge_top: true, ridge_bottom: true, ridge_width: 5e-3, ridge_gap: 2e-3 });
        g.use_causal_materials = false;
        await g.solve_adaptive({ max_nodes: 20000 });
        return g;
    });
    const g = await sweepOf(rg, 2e9, 20e9, 40);
    check('ridged: interpolated sweep within tolerance', g.worst < 0.005 && g.shape,
        `worst ${g.worst.toExponential(2)}, ${g.solves} solves`);
}

done();
