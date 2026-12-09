import { FieldSolver2D, CONSTANTS, paramChecks, throwIfErrors } from './field_solver.js';
import { Dielectric, Conductor } from './mesher.js';

const C0 = CONSTANTS.C;

/**
 * Hollow rectangular waveguide.
 *
 * A rectangular metal pipe of inner dimensions a (broad wall) x b (narrow wall), filled
 * with a homogeneous dielectric. Single-ended, and the FIRST medium in this solver that
 * is not TEM or quasi-TEM.
 *
 * FULL-WAVE BACKEND ONLY, and for a different reason than coax. Coax cannot use the
 * rectilinear backend because a tensor-product grid staircases a circle; a waveguide
 * meshes fine on any grid, but the quasi-static backend solves Laplace for a TEM mode
 * and a hollow guide HAS no TEM mode — there is no second conductor, so no potential
 * difference and no static drive. The constructor throws rather than returning zeros.
 *
 * Geometry model — the meshed domain IS the guide interior:
 *
 *   • the domain is the rectangle x in [-a/2, a/2], y in [0, b];
 *   • it is filled by one homogeneous dielectric;
 *   • there are NO conductors. The walls live entirely in `boundaries` (all 'gnd'),
 *     which _clipDomain turns into wallPEC on all four sides, isEdgePEC turns into
 *     Dirichlet edges, and buildLossEdges turns into conductor-loss surfaces.
 *
 * That last point is what makes this medium source-free, and it is why the backend needs
 * a waveguide path at all: everything downstream of _prepareStatic assumes a driven
 * conductor. See TriBackend._prepareWaveguide / waveguideEigen.
 *
 * ONLY THE FUNDAMENTAL MODE IS SOLVED — TE10 when a >= b, TE01 otherwise. Above the
 * second cutoff the guide is over-moded and the higher modes are simply not in the
 * reported results (the Modes tab can show them). A warning is raised there.
 *
 * Exact closed forms this geometry must reproduce (used by tests/test_rect_waveguide.js),
 * with L = max(a, b), kc = pi/L, k0 = 2*pi*f/c0, eta = eta0/sqrt(er):
 *   fc      = c0*kc/(2*pi*sqrt(er))
 *   beta    = sqrt(k0^2*er - kc^2)
 *   eps_eff = er - (kc/k0)^2
 *   Z_TE    = k0*eta0/beta
 *   Zpv     = 2*(b/a)*Z_TE
 *   a_d     = k0^2*er*tand/(2*beta)
 *   a_c     = Rs*(1 + 2*(b/a)*(fc/f)^2) / (b*eta*sqrt(1 - (fc/f)^2))     [TE10]
 *
 * Corner radius r > 0 rounds the four inner corners. The wall is then a ground ring
 * (rectangular outline, rounded-rectangle hole, see roundedRectPoly) in a domain one
 * wall thickness larger on every side, and none of the forms above is exact: the cutoff
 * and Zpv/Z_TE come from the field solve (TriBackend._prepareWaveguide), while
 * kc_analytic, fc and fc2 hold perturbation estimates.
 *
 * Ridges (ridge_top, ridge_bottom) are metal bars of width ridge_width centred on the
 * top and bottom walls that leave ridge_gap between them, or between the one ridge and
 * the opposite wall. ridge_tip_radius rounds the two corners at the free end of a ridge,
 * ridge_base_radius the two where it meets the wall. The wall is then the same ground
 * ring with the ridged outline as its hole (see ridgedPoly), the cutoff and Zpv/Z_TE
 * come from the field solve with V taken across the gap, and kc_analytic, fc and fc2
 * are transverse-resonance estimates (see ridgeCutoffs).
 */
class RectWaveguideSolver extends FieldSolver2D {
    constructor(options) {
        super();

        this._validate_parameters(options);

        // Inner dimensions. `a` is the broad wall by convention, but nothing requires
        // a >= b: max(a, b) picks the fundamental either way (TE10 or TE01).
        this.a = options.width;
        this.b = options.height;
        this.corner_radius = Math.min(options.corner_radius ?? 0, options.width / 2, options.height / 2);
        // Ridges: none, one (single ridge) or both (double ridge), of equal height.
        const nRidges = (options.ridge_top ? 1 : 0) + (options.ridge_bottom ? 1 : 0);
        this.ridge = nRidges ? {
            top: !!options.ridge_top, bottom: !!options.ridge_bottom,
            width: options.ridge_width, gap: options.ridge_gap,
            height: (this.b - options.ridge_gap) / nRidges,
            tip_radius: options.ridge_tip_radius ?? 0, base_radius: options.ridge_base_radius ?? 0,
        } : null;
        // The wall is a meshed ground ring and no closed form applies.
        this.wall_shaped = this.corner_radius > 0 || !!this.ridge;

        this.epsilon_r = options.epsilon_r ?? 1.0;
        this.tan_delta = options.tan_delta ?? 0;
        this.sigma_cond = options.sigma_cond ?? 5.8e7;
        this.rq = options.rq ?? 0;
        this.freq = options.freq ?? 10e9;
        // Wall thickness: bounds the wall's internal inductance once the skin depth
        // exceeds it (far below any propagating frequency for a metal guide).
        this.wall_thickness = options.wall_thickness ?? 1e-3;

        // Full-wave only. The UI locks the solver dropdown and buildSolverFromParams
        // overrides it; this is the backstop for a hand-edited link or an API caller.
        this.mesh_backend = options.mesh_backend ?? 'triangular';
        if (this.mesh_backend !== 'triangular') {
            throw new Error(
                'Rectangular waveguides require the full-wave solver — the quasi-static ' +
                'backend solves Laplace for a TEM mode, and a hollow waveguide has no TEM ' +
                'mode (no second conductor, so no static drive).');
        }

        this.is_differential = false;
        // Fully enclosed: every wall is PEC. modeConfig() then emits an empty abc, so the
        // eigensolve stays all-real (the fast Arnoldi path) and never escalates to the
        // radiating ABC — a closed structure has no open wall.
        this.boundaries = ['gnd', 'gnd', 'gnd', 'gnd'];

        // --- Analytic reference -------------------------------------------------
        // kc is purely GEOMETRIC: it does not depend on er, so causal materials can move
        // eps_r across the sweep without ever invalidating it. That is what lets the
        // backend solve the eigenproblem ONCE and propagate beta(f) analytically.
        //
        // Rounded corners raise the cutoffs, by the cavity perturbation formula
        //   dkc/kc = integral over the removed corners of (mu |H|^2 - eps |E|^2) / (2 W),
        // which for a TE mode with half-period lam along one side is 4 J(lam)/(a b),
        // J = integral of cos(2 pi u/lam) over one corner, u the distance from the wall.
        // An estimate, within 1% of the field solve up to the full radius on a 2:1 guide
        // and 2.5% low on a square one: it places the eigensolve and the pre-solve
        // messages, the reported fc is the solved one.
        const L = Math.max(this.a, this.b);
        const rc = this.corner_radius;
        const rise = (lam) => {
            if (!(rc > 0)) return 1;
            const N = 200;
            let J = 0;
            for (let i = 0; i < N; i++) {
                const u = (i + 0.5) / N * rc;
                J += Math.cos(2 * Math.PI * u / lam) * (rc - Math.sqrt(rc * rc - (rc - u) * (rc - u))) * rc / N;
            }
            return 1 + 4 * J / (this.a * this.b);
        };
        this.kc_analytic = Math.PI / L * rise(L);
        this.fc = C0 * this.kc_analytic / (2 * Math.PI * Math.sqrt(this.epsilon_r));
        // Second cutoff: the fundamental is TE along the longer side L, the next mode is
        // either its second harmonic (2*pi/L) or the fundamental along the shorter side
        // (pi/S), whichever is lower. Above it the guide is over-moded and this solver
        // still reports only the fundamental.
        const S = Math.min(this.a, this.b);
        this.kc2_analytic = Math.min(2 * Math.PI / L * rise(L / 2), Math.PI / S * rise(S));
        if (this.ridge) {
            [this.kc_analytic, this.kc2_analytic] = ridgeCutoffs(this.a, this.b, this.ridge.width,
                this.ridge.gap, nRidges);
            this.fc = C0 * this.kc_analytic / (2 * Math.PI * Math.sqrt(this.epsilon_r));
        }
        this.fc2 = C0 * this.kc2_analytic / (2 * Math.PI * Math.sqrt(this.epsilon_r));

        // --- Backend dispatch flags ---------------------------------------------
        this.mode_type = 'waveguide';    // TriBackend switches on this
        // Half-domain symmetry would be VALID here (the fundamental's symmetry plane is a
        // magnetic wall), but resampleModeField has no parity/mirroring support the way
        // resampleStatic does, so the plotted mode field would be blank for x < 0. An
        // empty box meshes cheaply, so the full domain costs little.
        this.tri_symmetry = false;
        this.has_potential = false;      // no static potential to plot
        this.allow_dc = false;           // a guide is a DC block; the f=0 limit is degenerate
        this.dc_block_reason = 'a waveguide does not propagate at DC';

        // Element size, see the sizing notes below.
        const h = Math.min(this.a, this.b) / 12;
        // Wall element size: a ridge needs a few elements across its gap and its width.
        const hWall = this.ridge ? Math.min(h, this.ridge.gap / 4, this.ridge.width / 4) : h;

        // --- Geometry ------------------------------------------------------------
        // Drawn wall thickness. The walls are a lossy surface impedance with no DC
        // resistance, so the value changes no result.
        const tWall = 0.06 * Math.min(this.a, this.b);
        const r = this.corner_radius;
        // Domain (tri_backend derives it as x in [-w/2, w/2], y in [-t_gnd, h]). With
        // rounded corners it includes the wall ring.
        const pad = this.wall_shaped ? tWall : 0;
        this.domain_width = this.a + 2 * pad;
        this.domain_height = this.b + pad;
        this.t_gnd = pad;

        this.dielectrics = [
            new Dielectric(-this.a / 2, 0, this.a, this.b, this.epsilon_r, this.tan_delta),
        ];
        // Sharp corners: no conductors, the walls are boundary conditions. Rounded
        // corners: the wall is one ground ring whose hole is the guide interior.
        this.conductors = [];
        let inner = null;
        if (this.wall_shaped) {
            const x0 = -this.a / 2 - pad, x1 = this.a / 2 + pad, y0 = -pad, y1 = this.b + pad;
            // Chords per quarter arc, about a quarter element each. The wall loss is the
            // quantity that needs them: on a full-radius square guide (a circle) it is
            // 0.27% high at 19 chords and 0.15% at 38, the cutoff within 0.02% at either.
            const chords = (rad) => options.corner_segments ?? Math.min(48, Math.max(8, Math.ceil(2 * Math.PI * rad / h)));
            inner = this.ridge
                ? ridgedPoly(this.a, this.b, r, this.ridge, chords)
                : roundedRectPoly(this.a, this.b, r, chords(r));
            this.conductors.push(new Conductor(x0, y0, x1 - x0, y1 - y0, false, 0, null, {
                type: 'ring', poly: new Float64Array([x0, y0, x1, y0, x1, y1, x0, y1]), hole: inner,
            }));
        }

        // Sharp ridge tips are 270-degree metal corners with a field singularity: the
        // conductor-loss corner model takes these rectangles, whose other two corners
        // lie outside the meshed domain.
        this.wall_corner_rects = [];
        if (this.ridge && !(this.ridge.tip_radius > 0)) {
            const hs = this.ridge.width / 2, hr = this.ridge.height, far = this.b + 2 * pad;
            if (this.ridge.bottom) this.wall_corner_rects.push({ xmin: -hs, xmax: hs, ymin: -far, ymax: hr, is_signal: false });
            if (this.ridge.top) this.wall_corner_rects.push({ xmin: -hs, xmax: hs, ymin: this.b - hr, ymax: this.b + far, is_signal: false });
        }

        // Guide interior and wall thickness for the plot. `inner` is the interior outline
        // when the wall is a meshed conductor, which the plot then draws as such.
        this.enclosure_walls = {
            x_min: -this.a / 2, x_max: this.a / 2, y_min: 0, y_max: this.b,
            thickness: tWall, inner,
        };

        // --- Plating --------------------------------------------------------------
        // The wall is ONE continuous surface, so the per-face top/sides/bottom model has
        // nothing to select between: any enabled face means "plate the whole perimeter".
        // `all: true` is what the surface-impedance classifiers key on. thick_corners is
        // dropped — the interior corners are 90-degree wedges with no field singularity.
        const pl = options.plating;
        const platingOn = pl && pl.sigma > 0 && (pl.all || pl.top || pl.sides || pl.bottom);
        this.plating = platingOn
            ? { ...pl, top: true, sides: true, bottom: true, all: true, thick_corners: false }
            : null;

        // Element sizing. With no conductor curves the mesher installs no background size
        // field (buildOccMeshFromGeometry only builds one from conductor boundary curves),
        // so hFine and hCoarse are set EQUAL and the box meshes uniformly. That is the right
        // shape here: there is no feature to grade towards, only a half-sine to resolve.
        //
        // Measured on WR-90 in air through solve_adaptive() — h = min(a,b)/div:
        //   div  tris  build   per-point   kc err     eps_eff err   alpha_c
        //     8   528  1040ms      37ms   -0.0186%       0.0439%    0.10841
        //    12  1169  1178ms      51ms   -0.0083%       0.0283%    0.10841
        //    16  2042  1716ms      91ms   -0.0047%       0.0228%    0.10839
        //    24  4633  3979ms     228ms   -0.0021%       0.0189%    0.10839
        //
        // Unlike every other medium here, alpha_c is NOT the mesh-limited quantity: the
        // walls are straight and the mode is a smooth sinusoid, so there is no corner
        // singularity and no polygonized curve — alpha_c is converged to five figures on
        // the coarsest mesh tried. kc is the one that moves, and it is already at 1e-4 by
        // div=12. Past that the cost roughly doubles per step for a few 1e-5 of kc.
        //
        // A shaped conductor's curves are painted at occSurfScale (0.35) of hFine, so the
        // ring keeps the wall at h with hFine scaled up by that factor.
        this.tri_mesh_hints = { hFine: this.wall_shaped ? hWall / 0.35 : h, hCoarse: h };

        // The wall loss at a ridge converges slowly and the waveguide path has no
        // certificate behind its pass-to-pass gate.
        if (this.ridge) this.tri_min_converged_passes = 2;

        // w/t are read by generic code (mesh sizing fallbacks, plot axis fallback).
        this.w = this.a;
        this.t = this.b;

        this.mesh_generated = false;
    }

    // Non-fatal conditions worth telling the user about, evaluated at `freq`. Returned as
    // strings so app_solver can log them alongside openBoundaryWarnings().
    // The over-moded case also stands in for the electrically-large mesh guard, which
    // _check_meshability skips entirely when there are no conductors.
    waveguideWarnings(freq = this.freq) {
        const out = [];
        const g = (f) => (f / 1e9).toFixed(3) + ' GHz';
        if (freq <= this.fc) {
            out.push(`Frequency ${g(freq)} is at or below the ${g(this.fc)} cutoff — ` +
                `the mode is evanescent and carries no power.`);
        } else if (freq >= this.fc2) {
            out.push(`Frequency ${g(freq)} is at or above the ${g(this.fc2)} second cutoff — ` +
                `the guide is over-moded. Only the fundamental mode is reported; use the ` +
                `Modes tab to inspect the higher-order modes.`);
        }
        return out;
    }

    _validate_parameters(options) {
        const errors = [];
        const { isNum, positive, nonneg } = paramChecks(errors);

        positive(options.width, 'width');
        positive(options.height, 'height');
        if (isNum(options.width) && isNum(options.height) &&
            options.width > 0 && options.height > 0) {
            const ratio = Math.max(options.width, options.height) /
                Math.min(options.width, options.height);
            // Past this the uniform mesh needs an impractical number of elements across
            // the long dimension to keep the short one resolved.
            if (ratio > 100) {
                errors.push(`width / height aspect ratio ${ratio.toFixed(1)} is too extreme ` +
                    `to mesh (need <= 100)`);
            }
        }
        if (options.epsilon_r != null) {
            if (!isNum(options.epsilon_r)) errors.push(`epsilon_r must be a valid number (got ${options.epsilon_r})`);
            else if (options.epsilon_r < 1) errors.push(`epsilon_r must be at least 1, got ${options.epsilon_r}`);
        }
        nonneg(options.tan_delta, 'tan_delta');
        nonneg(options.rq, 'rq');
        if (options.sigma_cond != null) positive(options.sigma_cond, 'sigma_cond');
        if (options.corner_radius != null) {
            nonneg(options.corner_radius, 'corner_radius');
            const rMax = Math.min(options.width, options.height) / 2;
            // A hair of slack so a radius typed as exactly half the side survives the
            // unit conversion.
            if (isNum(options.corner_radius) && rMax > 0 && options.corner_radius > rMax * (1 + 1e-9)) {
                errors.push(`corner_radius (${options.corner_radius}) must be at most half the ` +
                    `shorter side (${rMax})`);
            }
        }

        this._validate_ridge(options, errors);

        throwIfErrors(errors);
    }

    // A ridge must leave a gap and a trough on each side, and each rounded corner must
    // fit on the two faces it joins.
    _validate_ridge(options, errors) {
        const { isNum, positive, nonneg } = paramChecks(errors);
        if (!options.ridge_top && !options.ridge_bottom) return;
        const n0 = errors.length;
        positive(options.ridge_width, 'ridge_width');
        positive(options.ridge_gap, 'ridge_gap');
        if (options.ridge_tip_radius != null) nonneg(options.ridge_tip_radius, 'ridge_tip_radius');
        if (options.ridge_base_radius != null) nonneg(options.ridge_base_radius, 'ridge_base_radius');
        if (errors.length > n0 || !(isNum(options.width) && isNum(options.height))
            || !(options.width > 0 && options.height > 0)) return;
        const a = options.width, b = options.height, s = options.ridge_width, d = options.ridge_gap;
        const slack = 1 + 1e-9;
        if (!(s < a)) errors.push(`ridge_width (${s}) must be less than the guide width (${a})`);
        if (!(d < b)) errors.push(`ridge_gap (${d}) must be less than the guide height (${b})`);
        if (!(s < a && d < b)) return;
        const hr = (b - d) / ((options.ridge_top ? 1 : 0) + (options.ridge_bottom ? 1 : 0));
        const rt = options.ridge_tip_radius ?? 0, rb = options.ridge_base_radius ?? 0;
        const r0 = options.corner_radius ?? 0, trough = (a - s) / 2;
        if (rt > s / 2 * slack) errors.push(`ridge_tip_radius (${rt}) must be at most half the ridge width (${s / 2})`);
        if (rt + rb > hr * slack) errors.push(`ridge_tip_radius + ridge_base_radius (${rt + rb}) must be at most the ridge height (${hr})`);
        if (rb + r0 > trough * slack) errors.push(`ridge_base_radius + corner_radius (${rb + r0}) must be at most the wall beside the ridge (${trough})`);
        // Features this small against the guide cannot be meshed within the budget.
        const small = Math.min(a, b) / 2000;
        if (d < small) errors.push(`ridge_gap (${d}) is too small against the guide to mesh (need >= ${small})`);
        if (s < small) errors.push(`ridge_width (${s}) is too small against the guide to mesh (need >= ${small})`);
        if (trough < small) errors.push(`the wall beside the ridge (${trough}) is too small against the guide to mesh (need >= ${small})`);
    }

    // Frequency model for the interpolating sweep, of the solved guide. The shunt C
    // crosses zero at cutoff, so the RLGC set is not splined: the wall-loss integral is,
    // the one per-frequency quantity that is not closed form (TriBackend.wgSweepModel).
    sweepModel() {
        if (!this._triBackend) throw new Error('The waveguide must be solved before it is swept.');
        return this._triBackend.wgSweepModel();
    }

    // The triangular backend builds and owns its own mesh in TriBackend, and it is the
    // only backend a waveguide supports, so there is nothing to do here (and no Mesher).
    ensure_mesh() {
        return;
    }
}

// Outline of an a x b rectangle on x in [-a/2, a/2], y in [0, b] with corners of radius
// r, as a convex CCW polygon (Float64Array of x, y pairs). Each quarter arc is n >= 3
// chords. Its end vertices are the tangent points on the walls and the ones between sit
// at the radius that gives the polygon the area of the rounded rectangle, which removes
// the leading chord error of the cutoff (see polyRadiusForArea). The outline is exactly
// mirror-symmetric in x and about y = b/2, and a straight side of zero length (r equal
// to half the side) is dropped.
function roundedRectPoly(a, b, r, n) {
    r = Math.min(r, a / 2, b / 2);
    n = Math.max(3, Math.round(n));
    const cx = a / 2 - r, cy = b - r;
    // Fan area about the arc centre: sin(dth)/2 * (2 r ri + (n - 2) ri^2) = pi r^2 / 4.
    const dth = Math.PI / (2 * n);
    const ri = r * (Math.sqrt(1 + (n - 2) * Math.PI / (2 * Math.sin(dth))) - 1) / (n - 2);
    // Top-right quarter from (a/2, cy) to (cx, b).
    const q = [];
    for (let k = 0; k <= n; k++) {
        const th = k * dth;
        q.push(k === 0 ? [a / 2, cy] : k === n ? [cx, b] : [cx + ri * Math.cos(th), cy + ri * Math.sin(th)]);
    }
    const rev = q.slice().reverse();
    const loop = [
        ...rev.map(([x, y]) => [x, b - y]),     // bottom-right
        ...q,                                   // top-right
        ...rev.map(([x, y]) => [-x, y]),        // top-left
        ...q.map(([x, y]) => [-x, b - y]),      // bottom-left
    ];
    const tol = 1e-12 * Math.max(a, b);
    const same = (p, s) => Math.abs(p[0] - s[0]) < tol && Math.abs(p[1] - s[1]) < tol;
    const pts = loop.filter((p, i) => !same(p, loop[(i + loop.length - 1) % loop.length]));
    return new Float64Array(pts.flat());
}

// Outline of a ridged a x b guide interior on x in [-a/2, a/2], y in [0, b] as a CCW
// polygon (Float64Array of x, y pairs). r0 rounds the four guide corners, ridge.tip_radius
// the corners at the free end of each ridge and ridge.base_radius those where it meets
// the wall. chords(r) is the chord count of a quarter arc of radius r. Arcs are built as
// in roundedRectPoly, and the outline is exactly mirror-symmetric in x.
function ridgedPoly(a, b, r0, ridge, chords) {
    const hs = ridge.width / 2, hr = ridge.height, rt = ridge.tip_radius, rb = ridge.base_radius;
    // Corners of the right half, from the bottom of the symmetry plane to its top.
    const yb = ridge.bottom ? hr : 0, yt = ridge.top ? b - hr : b;
    const c = [[0, yb, 0]];
    if (ridge.bottom) c.push([hs, hr, rt], [hs, 0, rb]);
    c.push([a / 2, 0, r0], [a / 2, b, r0]);
    if (ridge.top) c.push([hs, b, rb], [hs, b - hr, rt]);
    c.push([0, yt, 0]);
    const right = [];
    for (let i = 1; i < c.length - 1; i++) {
        const [x, y, r] = c[i];
        if (!(r > 0)) { right.push([x, y]); continue; }
        const dir = (p, q) => { const l = Math.hypot(q[0] - p[0], q[1] - p[1]); return [(q[0] - p[0]) / l, (q[1] - p[1]) / l]; };
        const u = dir(c[i - 1], c[i]), w = dir(c[i], c[i + 1]);
        const t1 = [x - r * u[0], y - r * u[1]], t2 = [x + r * w[0], y + r * w[1]];
        const cx = t1[0] + r * w[0], cy = t1[1] + r * w[1];
        // A left turn is an arc that runs counterclockwise about its centre.
        const turn = Math.sign(u[0] * w[1] - u[1] * w[0]);
        const n = Math.max(3, Math.round(chords(r)));
        const dth = Math.PI / (2 * n);
        const ri = r * (Math.sqrt(1 + (n - 2) * Math.PI / (2 * Math.sin(dth))) - 1) / (n - 2);
        const th0 = Math.atan2(t1[1] - cy, t1[0] - cx);
        right.push(t1);
        for (let k = 1; k < n; k++) right.push([cx + ri * Math.cos(th0 + turn * k * dth), cy + ri * Math.sin(th0 + turn * k * dth)]);
        right.push(t2);
    }
    const loop = [...right, ...right.slice().reverse().map(([x, y]) => [-x, y])];
    const tol = 1e-12 * Math.max(a, b);
    const same = (p, s) => Math.abs(p[0] - s[0]) < tol && Math.abs(p[1] - s[1]) < tol;
    const pts = loop.filter((p, i) => !same(p, loop[(i + loop.length - 1) % loop.length]));
    return new Float64Array(pts.flat());
}

// Estimates of the two lowest cutoff wavenumbers of a ridged guide, [kc, kc2].
//
// Transverse resonance of the modes with E across the gap: the gap is a parallel-plate
// line of height d and half-length s/2, each trough one of height b shorted after
// l = (a - s)/2, and the step between them a shunt susceptance
//   B/Y0 = m (b kc/pi) ln(csc(pi d/(2b))),   m = 1 for two ridges, 2 for one
// (Y0 that of the trough line). With a magnetic wall on the symmetry plane (the
// fundamental)
//   (b/d) tan(kc s/2) + B/Y0 = cot(kc l)
// and with an electric wall (the next mode of that family)
//   -(b/d) cot(kc s/2) + B/Y0 = cot(kc l).
// The lowest mode with E along the broad wall stays near pi/b. Within about 2% of the
// field solve for the fundamental: it places the eigensolve and the pre-solve messages.
function ridgeCutoffs(a, b, s, d, nRidges) {
    const l = (a - s) / 2;
    const B = (kc) => (nRidges === 1 ? 2 : 1) * b * kc / Math.PI * Math.log(1 / Math.sin(Math.PI * d / (2 * b)));
    // Each residual rises monotonically from -inf to its first pole.
    const root = (fn, hi) => {
        let lo = 0;
        for (let i = 0; i < 80; i++) {
            const mid = (lo + hi) / 2;
            if (fn(mid) > 0) hi = mid; else lo = mid;
        }
        return (lo + hi) / 2;
    };
    const even = root((kc) => b / d * Math.tan(kc * s / 2) + B(kc) - 1 / Math.tan(kc * l), Math.min(Math.PI / s, Math.PI / l));
    const odd = root((kc) => -b / d / Math.tan(kc * s / 2) + B(kc) - 1 / Math.tan(kc * l), Math.min(2 * Math.PI / s, Math.PI / l));
    const all = [even, odd, Math.PI / b].sort((p, q) => p - q);
    return [all[0], all[1]];
}

export { RectWaveguideSolver, roundedRectPoly, ridgedPoly, ridgeCutoffs };
