// Line parameters of the package entry point, in SI units (m, S/m, Hz). The keys are
// the flat keys of solver_factory.buildSolverFromParams, the values the defaults of
// the app's inputs. `undefined` means automatic (full-width coplanar ground, enclosure
// sized by the solver, interface roughness equal to the plating roughness).
const mm = 1e-3, um = 1e-6;

export const LINE_DEFAULTS = {
    tl_type: 'microstrip',
    mesh_backend: 'rectilinear',
    w: 0.35 * mm, h: 0.21 * mm, t: 35 * um, er: 4.4, tand: 0.02, sigma: 5.8e7,
    trace_spacing: 0.2 * mm,
    gap: 0.1 * mm, via_gap: 0.1 * mm, gnd_width: undefined,
    stripline_top_h: 0.4 * mm, er_top: 4.5, tand_top: 0.02,
    use_sm: false, sm_t_sub: 20 * um, sm_t_trace: 20 * um, sm_t_side: 20 * um, sm_er: 3.5, sm_tand: 0.02,
    use_top_diel: false, top_diel_h: 0.2 * mm, top_diel_er: 4.5, top_diel_tand: 0.02,
    use_gnd_cut: false, gnd_cut_w: 0.5 * mm, gnd_cut_h: 0.5 * mm,
    use_enclosure: false, use_side_gnd: false, use_top_gnd: false, enclosure_width: undefined, enclosure_height: undefined,
    rq: 0,
    use_plating: false, plating_sigma: 1e7, plating_t: 4 * um, plating_rq: 0, plating_rq_iface: undefined,
    plating_top: true, plating_sides: true, plating_bottom: false, plating_thick_corners: true,
    // Broadside coupled stripline
    bs_w: 0.2 * mm, bs_t: 35 * um, bs_x_offset: 0, bs_sigma: 5.8e7,
    bs_h_bottom: 0.2 * mm, bs_er_bottom: 4.4, bs_tand_bottom: 0.02,
    bs_h_middle: 0.2 * mm, bs_er_middle: 4.4, bs_tand_middle: 0.02,
    bs_h_top: 0.2 * mm, bs_er_top: 4.4, bs_tand_top: 0.02,
    // Coaxial line, RG-402-like
    coax_d: 0.92 * mm, coax_D: 2.95 * mm, coax_er: 2.1, coax_tand: 0.0002, coax_sigma: 5.8e7,
    coax_plating_inner: true, coax_plating_outer: false,
    // Rectangular waveguide, WR-90, with optional ridges
    wg_a: 22.86 * mm, wg_b: 10.16 * mm, wg_r: 0, wg_er: 1, wg_tand: 0, wg_sigma: 5.8e7,
    wg_ridge: false, wg_ridge_top: true, wg_ridge_bottom: true, wg_ridge_w: 5 * mm, wg_ridge_gap: 3 * mm,
    wg_ridge_r_tip: 0, wg_ridge_r_base: 0,
    // Custom geometry: the text and parameter overrides
    custom_geom: '', custom_overrides: {},
};

export const LINE_TYPES = ['microstrip', 'diff_microstrip', 'stripline', 'diff_stripline', 'gcpw', 'diff_gcpw',
    'broadside_stripline', 'coax', 'rect_waveguide', 'custom'];

// Names accepted in the first argument of createLine besides the keys above.
const ALIASES = { type: 'tl_type', backend: 'mesh_backend', geometry: 'custom_geom', overrides: 'custom_overrides' };
const EXTRA = ['gnd_thickness'];

function distance(a, b) {
    const d = Array.from({ length: a.length + 1 }, (_, i) => [i, ...new Array(b.length).fill(0)]);
    for (let j = 1; j <= b.length; j++) d[0][j] = j;
    for (let i = 1; i <= a.length; i++) for (let j = 1; j <= b.length; j++)
        d[i][j] = Math.min(d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (a[i - 1] === b[j - 1] ? 0 : 1));
    return d[a.length][b.length];
}

// Throws on a key that is not in `known`, naming the nearest one.
export function checkKeys(obj, known, what) {
    for (const k of Object.keys(obj)) {
        if (known.includes(k)) continue;
        const near = known.map(n => [distance(k, n), n]).sort((a, b) => a[0] - b[0])[0];
        const hint = near && near[0] <= Math.max(2, k.length / 2) ? ` Did you mean "${near[1]}"?` : '';
        throw new TypeError(`Unknown ${what} "${k}".${hint}`);
    }
}

// The flat factory parameters of a createLine parameter object.
export function resolveLineParams(user) {
    checkKeys(user, [...Object.keys(ALIASES), ...EXTRA, ...Object.keys(LINE_DEFAULTS)], 'line parameter');
    const p = { ...LINE_DEFAULTS };
    for (const [k, v] of Object.entries(user)) {
        if (v === undefined || EXTRA.includes(k)) continue;
        p[ALIASES[k] || k] = v;
    }
    if (!LINE_TYPES.includes(p.tl_type))
        throw new TypeError(`Unknown line type "${p.tl_type}". Use one of: ${LINE_TYPES.join(', ')}.`);
    const backends = { quasistatic: 'rectilinear', fullwave: 'fullwave_mqs', rectilinear: 'rectilinear', fullwave_mqs: 'fullwave_mqs' };
    if (!backends[p.mesh_backend]) throw new TypeError(`Unknown backend "${p.mesh_backend}". Use "quasistatic" or "fullwave".`);
    p.mesh_backend = backends[p.mesh_backend];
    return p;
}
