// createLine: a transmission line cross-section and the solves on it, for scripts.
//
// A line keeps its adaptive mesh solve. The top frequency of a call sizes the mesh, so
// calls at or below it reuse the solve and a higher one solves again.
import { buildSolverFromParams, validateParams, DIFFERENTIAL_TYPES } from '../solver_factory.js';
import { InterpolatingSweep } from '../interpolating_sweep.js';
import { sparamsForPoint, computeSParamsDiffAuto } from '../sparameters.js';
import { generateS2P, generateS4P } from '../snp_export.js';
import { resolveLineParams, checkKeys } from './defaults.js';
import { InvalidGeometryError } from './errors.js';
import { makeLink } from './link.js';

export const linspace = (a, b, n) => Array.from({ length: n }, (_, i) => n === 1 ? a : a + (b - a) * i / (n - 1));
export const logspace = (a, b, n) => Array.from({ length: n }, (_, i) => i === n - 1 ? b : a * Math.pow(b / a, i / (n - 1)));

const SETTINGS = ['tolerance', 'maxIterations', 'maxNodes', 'certify', 'minConvergedPasses', 'causal', 'z0Definition',
    'log', 'onProgress', 'signal', 'advanced'];
const ADVANCED = ['solver', 'adaptive', 'fullwave'];

// Whether a full-wave mesh covers the right half of a symmetric line only.
function isHalfMesh(solver) {
    const m = solver.triMesh;
    if (!m || solver.tri_symmetry === false) return false;
    let xmin = Infinity, xmax = -Infinity;
    for (let i = 0; i < m.nodes.length; i += 2) { if (m.nodes[i] < xmin) xmin = m.nodes[i]; if (m.nodes[i] > xmax) xmax = m.nodes[i]; }
    return Math.abs(xmin) < 1e-9 * (xmax - xmin);
}

const geometryOf = (solver) => ({ conductors: solver.conductors || [], dielectrics: solver.dielectrics || [],
    walls: solver.enclosure_walls || null, boundaries: solver.boundaries || null });

/**
 * A line from its parameters (SI units, the keys of LINE_DEFAULTS plus type, backend,
 * geometry, overrides and gnd_thickness) and solver settings:
 *   tolerance            energy error at which adaptive refinement stops (0.01)
 *   maxIterations        most adaptive passes (10)
 *   maxNodes             mesh size budget, grid nodes or triangles (20000)
 *   certify              false skips the error estimate (true)
 *   minConvergedPasses   passes in a row that must meet the tolerance (2)
 *   causal               Djordjevic-Sarkar dielectric dispersion (true)
 *   z0Definition         full-wave impedance definition: 'pi', 'pv' or 'static' ('pi')
 *   log                  'warnings' (default: each distinct warning once on stderr),
 *                        'silent', 'all' (solver progress notes too), or a function
 *                        called with every entry { level, message, warning }
 *   onProgress           called per adaptive pass and per sweep solve
 *   signal               AbortSignal, checked between solver calls
 *   advanced             three dictionaries passed to the solver as they are, under the
 *                        solver's own option names: solver (constructor options),
 *                        adaptive (solve_adaptive options), fullwave (backend options)
 */
export function createLine(params = {}, settings = {}) {
    checkKeys(settings, SETTINGS, 'solver setting');
    const adv = settings.advanced || {};
    checkKeys(adv, ADVANCED, 'advanced group');
    const p = resolveLineParams(params);
    p.nx = 30; p.ny = 30;
    p.use_causal_materials = settings.causal ?? true;
    p.z0_definition = settings.z0Definition ?? 'pi';
    p.solver_options = { ...(params.gnd_thickness !== undefined ? { gnd_thickness: params.gnd_thickness } : {}), ...adv.solver };
    if (adv.fullwave) p.tri_opts = adv.fullwave;

    const tolerance = settings.tolerance ?? 0.01;
    const shouldStop = settings.signal ? () => settings.signal.aborted : null;
    const adaptive = { max_iters: settings.maxIterations ?? 10, energy_tol: tolerance, max_nodes: settings.maxNodes ?? 20000,
        min_converged_passes: settings.minConvergedPasses ?? 2, certify: settings.certify ?? true, param_tol: 0.05, ...adv.adaptive };

    const logMode = settings.log ?? 'warnings';
    const seen = new Set();
    const note = (message) => {
        if (typeof logMode === 'function') logMode({ level: 'info', message });
        else if (logMode === 'all') console.error(message);
    };
    // Reports warnings once each, returns them.
    const report = (warnings) => {
        const list = warnings || [];
        for (const w of list) {
            const key = `${w.type}/${w.reason}/${w.mode}`;
            if (seen.has(key)) continue;
            seen.add(key);
            if (typeof logMode === 'function') logMode({ level: 'warning', message: w.message, warning: w });
            else if (logMode !== 'silent') console.error(`warning [${w.reason || w.type}] ${w.message}`);
        }
        return list;
    };
    const checkAbort = () => { if (shouldStop && shouldStop()) throw new DOMException('The solve was aborted.', 'AbortError'); };

    const make = (freq) => {
        // The solver classes read a pair without a positive spacing as a single line.
        if (DIFFERENTIAL_TYPES.has(p.tl_type) && !(p.trace_spacing > 0))
            throw new InvalidGeometryError(`trace_spacing must be positive (> 0), got ${p.trace_spacing}`);
        let err = null;
        const solver = buildSolverFromParams({ ...p, freq }, (m) => { err = m; });
        if (!solver) throw new InvalidGeometryError((err || 'Invalid line parameters.').replace(/^ERROR: /, ''));
        try { validateParams(p); } catch (e) { throw new InvalidGeometryError(e.message); }
        solver.log = note;
        return solver;
    };

    let st = null;   // { solver, cached, fMax, info }
    const meshSolve = async (fMax) => {
        if (st && st.fMax === fMax) return st;
        const solver = make(fMax);
        solver.plot_freq_target = fMax;
        solver.defer_plot_currents = true;
        solver.ensure_mesh();
        const t0 = Date.now();
        const cached = await solver.solve_adaptive({ ...adaptive, shouldStop,
            onProgress: (i) => { if (settings.onProgress) settings.onProgress({ stage: 'mesh', ...i }); } });
        checkAbort();
        const a = solver.adaptive_stats || {}, c = solver.certification || null, tri = solver.mesh_backend === 'triangular';
        const info = {
            backend: tri ? 'fullwave' : 'quasistatic',
            passes: a.passes ?? null, maxPasses: adaptive.max_iters,
            converged: a.stop === 'converged', stop: a.stop ?? null,
            energyError: a.energy_error ?? null, paramError: a.param_error ?? null,
            mesh: tri ? { triangles: solver.triMesh ? solver.triMesh.nTris : null, nodes: solver.triMesh ? solver.triMesh.nodes.length / 2 : null }
                      : { nodes: solver.x.length * solver.y.length, nx: solver.x.length, ny: solver.y.length },
            halfDomain: tri ? isHalfMesh(solver) : !!solver.sym_half,
            certificate: c ? { error: c.err, pass: c.pass, tolerance, levels: c.levels, safety: c.safety } : null,
            meshQuality: solver.meshQuality || null,
            seconds: (Date.now() - t0) / 1000,
        };
        st = { solver, cached, fMax, info };
        line.info = info;
        line.warnings = report(cached.warnings);
        return st;
    };
    const withInfo = (result, info) => ({ ...result, warnings: report(result.warnings), info });

    const line = {
        /** Warnings and the report of the last mesh solve. */
        warnings: [],
        info: null,
        /** The resolved flat parameters. */
        params: p,
        /** The solver class instance of the last mesh solve, or null. */
        get solver() { return st && st.solver; },

        /** Result at one frequency. */
        async solve(freq) {
            const { solver, cached, info } = await meshSolve(freq);
            return withInfo(solver.use_causal_materials ? await solver.computeAtFrequency(freq, cached) : cached, info);
        },

        /**
         * Frequency sweep: { fMin, fMax, points, scale: 'lin' | 'log' } or { frequencies },
         * dc adds a 0 Hz row, tolerance is the interpolation tolerance (0.005),
         * interpolate: false solves every point.
         */
        async sweep(o) {
            const freqs = (o.frequencies ?? (o.scale === 'log' ? logspace(o.fMin, o.fMax, o.points) : linspace(o.fMin, o.fMax, o.points)))
                .filter(f => f > 0);
            if (!freqs.length) throw new TypeError('A sweep needs at least one frequency above 0.');
            const fMax = Math.max(...freqs), fMin = Math.min(...freqs);
            const { solver, cached, info } = await meshSolve(fMax);
            const wantDc = !!o.dc || (o.frequencies || []).includes(0);
            if (wantDc && solver.allow_dc === false)
                throw new Error(solver.dc_block_reason || 'This line type does not propagate at DC.');
            const rows = [], warnings = [...(cached.warnings || [])];
            let solves = 0;
            if (wantDc) {
                const dc = await solver.computeAtFrequency(0, cached);
                warnings.push(...(dc.warnings || []));
                rows.push({ freq: 0, result: dc });
                solves++;
            }
            const interpolate = (o.interpolate ?? true) && solver.allow_interp_sweep !== false && freqs.length > 1 && fMax > fMin;
            if (interpolate) {
                const sw = new InterpolatingSweep(solver, cached, { tolerance: o.tolerance ?? 0.005 });
                solves += await sw.run(fMin, fMax, { shouldStop,
                    onProgress: (i) => { if (settings.onProgress) settings.onProgress({ stage: 'sweep', ...i }); } });
                checkAbort();
                rows.push(...sw.buildResults(freqs));
                warnings.push(...(sw.warnings || []));
            } else {
                for (const f of freqs) {
                    checkAbort();
                    const r = await solver.computeAtFrequency(f, cached);
                    warnings.push(...(r.warnings || []));
                    rows.push({ freq: f, result: r });
                    solves++;
                    if (settings.onProgress) settings.onProgress({ stage: 'sweep', totalSamples: solves });
                    await new Promise(res => setTimeout(res, 0));
                }
            }
            rows.sort((a, b) => a.freq - b.freq);
            return makeSweep(rows, solves, info, report(warnings));
        },

        /** Fields at one frequency, with the current density when `currents` is set. */
        async fields(freq, o = {}) {
            if (!st || (st.solver.plotFreqLimit(st.fMax) < freq)) await meshSolve(freq);
            const { solver, cached, info } = st;
            solver.defer_plot_currents = !o.currents;
            solver.plot_freq_target = freq;
            const result = await solver.computeAtFrequency(freq, cached);
            await solver.plotFieldsAt(freq, cached);
            if (o.currents && solver.plotCurrentsPending && solver.plotCurrentsPending()) solver.refinePlotCurrents();
            const pf = solver.getPlotFields();
            return {
                freq, kind: pf.fieldKind, result: withInfo(result, info), info,
                geometry: geometryOf(solver),
                mesh: pf.triMesh || null,
                modes: result.modes.map((m, i) => ({
                    name: m.mode,
                    E: pf.fieldMesh && pf.fieldMesh[i] ? { tris: pf.fieldMesh[i].tris, mag: pf.fieldMesh[i].E } : null,
                    grid: { x: pf.x, y: pf.y, V: pf.V[i], Ex: pf.Ex[i], Ey: pf.Ey[i], ExIm: pf.ExIm && pf.ExIm[i], EyIm: pf.EyIm && pf.EyIm[i] },
                    J: (pf.currentJ && pf.currentJ[i]) || [],
                    K: (pf.surfaceK && pf.surfaceK[i]) || [],
                    currentMesh: (pf.currentMesh && pf.currentMesh[i]) || null,
                })),
            };
        },

        /** Propagating modes at one frequency (full-wave). `all` keeps the spurious ones. */
        async modes(freq, o = {}) {
            const solver = make(freq);
            const r = await solver.solveModes(freq, o.count ?? 6, null,
                { shrinkDomain: o.shrinkDomain ?? true, wavelengthDensity: o.density ?? 8, shouldStop });
            if (r.error) throw new Error(r.error);
            const all = r.modes;
            return { ...r, modes: all.filter(m => o.all || m.status === 'propagating' || m.status === 'continuum'),
                warnings: report(r.warnings),
                domain: solver._modesBackend ? solver._modesBackend.domain : null,
                field: (idx) => solver.getModeField(all.findIndex(m => m.idx === idx)) };
        },

        /** Propagating modes over a frequency list (full-wave). */
        async modeSweep(freqs, o = {}) {
            const solver = make(Math.max(...freqs));
            const r = await solver.sweepModes(freqs, o.count ?? 6, null,
                { shrinkDomain: o.shrinkDomain ?? true, wavelengthDensity: o.density ?? 8, shouldStop });
            if (r.error) throw new Error(r.error);
            return r;
        },

        /** The cross-section, without solving anything. */
        geometry: () => geometryOf(st ? st.solver : make(1e9)),

        /** A link over a length of this line, for time-domain runs. */
        link: (cfg) => makeLink({ make, adaptive, shouldStop, report, causal: !!p.use_causal_materials }, cfg),
    };
    return line;
}

function makeSweep(rows, solves, info, warnings) {
    const get = (o, path) => path.split('.').reduce((a, k) => a == null ? a : a[k], o);
    const diff = rows[0].result.modes.length === 2;
    const sweep = {
        freqs: rows.map(r => r.freq), results: rows.map(r => r.result), rows, solves, info, warnings,
        /** One quantity of a mode over frequency: 'Z0', 'RLGC.R', ... */
        column: (path, mode = 0) => rows.map(r => get(r.result.modes[mode], path)),
        /** The result at the nearest frequency. */
        at: (f) => rows.reduce((b, r) => Math.abs(r.freq - f) < Math.abs(b.freq - f) ? r : b).result,
        /**
         * S-parameters of a length of the line, complex, per frequency: S11, S21, S12,
         * S22 for a single line; for a pair the 4x4 matrix S and `mixed` (SDD21, ...).
         */
        sparameters({ length, zRef = 50 }) {
            const out = { freqs: sweep.freqs };
            const push = (o, S) => { for (const [k, v] of Object.entries(S)) (o[k] ??= []).push(v); };
            for (const { freq, result } of rows) {
                if (!diff) { push(out, sparamsForPoint(freq, result, length, zRef)); continue; }
                const [odd, even] = result.modes;
                const S = computeSParamsDiffAuto(freq, odd.RLGC, even.RLGC, result.RLGC_matrix, length, zRef);
                (out.S ??= []).push(S.S);
                push(out.mixed ??= {}, Object.fromEntries(Object.entries(S).filter(([k]) => /^S[DC][DC]\d\d$/.test(k))));
            }
            return out;
        },
        /** Touchstone text of a length of the line: .s2p, or .s4p for a pair. */
        touchstone: ({ length, zRef = 50 }) => (diff ? generateS4P : generateS2P)(rows, length, zRef),
    };
    return sweep;
}

/**
 * One parameter over a list of values at one frequency: [{ value, result }] or
 * { value, error } for a point that failed. A custom geometry sweeps a parameter of
 * its text. The error estimate runs on the first point only unless certifyAll is set.
 */
export async function sweepParameter(params, key, values, { freq, settings = {}, certifyAll = false, onPoint = null } = {}) {
    if (!(freq > 0)) throw new TypeError('sweepParameter needs a frequency: { freq }.');
    const custom = (params.type ?? params.tl_type) === 'custom' && !(key in params);
    const out = [];
    for (let i = 0; i < values.length; i++) {
        const value = values[i];
        const point = custom ? { ...params, overrides: { ...params.overrides, [key]: value } } : { ...params, [key]: value };
        let row;
        try {
            const certify = (settings.certify ?? true) && (certifyAll || i === 0);
            row = { value, result: await createLine(point, { ...settings, certify }).solve(freq) };
        } catch (e) {
            if (e.name === 'AbortError' || e instanceof TypeError) throw e;
            row = { value, error: e };
        }
        out.push(row);
        if (onPoint) onPoint(row, i);
    }
    return out;
}
