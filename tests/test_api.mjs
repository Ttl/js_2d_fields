// The package entry point (createLine and what hangs off it), imported by package name
// so the exports map is exercised too.
import assert from 'assert';
import fs from 'fs';
import { createLine, sweepParameter, linkPreset, LINK_PRESETS, InvalidGeometryError, MicrostripSolver, LINE_DEFAULTS } from 'js-2d-fields';
import { PRESETS, INPUT_DEFAULTS } from '../src/eye/config.js';
import { plotGeometry, plotField } from 'js-2d-fields/render';

let failed = 0;
async function test(name, fn) {
    try { await fn(); console.log(`ok   ${name}`); }
    catch (e) { failed++; console.log(`FAIL ${name}\n     ${e && e.stack || e}`); }
}
const near = (a, b, rel, what) => assert(Math.abs(a - b) <= rel * Math.abs(b), `${what}: ${a} vs ${b}`);
const ms = { type: 'microstrip', w: 0.35e-3, h: 0.21e-3, t: 35e-6, er: 4.4, tand: 0.02 };
const pair = { type: 'diff_microstrip', w: 0.15e-3, h: 0.1e-3, t: 35e-6, er: 3.6, tand: 0.008, trace_spacing: 0.12e-3 };

// Nothing of a solve may reach stdout: a script's own output is the only output.
const printed = [];
const realLog = console.log;
const capture = async (fn) => { console.log = (...a) => printed.push(a.join(' ')); try { return await fn(); } finally { console.log = realLog; } };

await test('solve matches the solver class and reports the solve', async () => {
    const r = await capture(() => createLine(ms, { log: 'silent' }).solve(1e9));
    assert.deepStrictEqual(printed, [], 'solver output on stdout');
    const s = new MicrostripSolver({ trace_width: ms.w, substrate_height: ms.h, trace_thickness: ms.t, epsilon_r: ms.er, tan_delta: ms.tand,
        sigma_cond: 5.8e7, freq: 1e9, nx: 30, ny: 30, boundaries: ['open', 'open', 'open', 'gnd'], rq: 0 });
    s.use_causal_materials = true; s.log = () => {};
    s.ensure_mesh();
    const c = await s.solve_adaptive({ max_iters: 10, energy_tol: 0.01, param_tol: 0.05, max_nodes: 20000, min_converged_passes: 2, certify: true });
    const ref = await s.computeAtFrequency(1e9, c);
    assert.strictEqual(r.modes[0].Z0, ref.modes[0].Z0);
    assert.strictEqual(r.modes[0].RLGC.R, ref.modes[0].RLGC.R);
    const i = r.info;
    assert.strictEqual(i.backend, 'quasistatic');
    assert(i.passes >= 2 && i.passes <= 10 && i.converged && i.stop === 'converged', JSON.stringify(i));
    assert.strictEqual(i.mesh.nodes, i.mesh.nx * i.mesh.ny);
    assert(i.certificate && i.certificate.pass && i.certificate.error > 0 && i.certificate.error < 0.01);
    assert(i.halfDomain === true);
});

await test('settings: tolerance, limits, certify and the advanced dictionaries', async () => {
    const z = async (settings) => await createLine(pair, { log: 'silent', ...settings }).solve(5e9);
    const base = await z({});
    const loose = await z({ tolerance: 0.05 });
    assert(loose.info.mesh.nodes < base.info.mesh.nodes && loose.info.passes < base.info.passes);
    const capped = await z({ tolerance: 0.001, maxIterations: 3 });
    assert(capped.info.passes === 3 && !capped.info.converged && capped.info.stop === 'iterations');
    assert(capped.warnings.some(w => w.reason === 'certificate'), 'certificate warning');
    assert.strictEqual((await z({ certify: false })).info.certificate, null);
    const full = await z({ advanced: { solver: { symmetry: false } } });
    assert(!full.info.halfDomain && full.info.mesh.nodes > 1.8 * base.info.mesh.nodes);
    near(full.Z_diff, base.Z_diff, 1e-6, 'full vs half domain');
    const coarse = await z({ advanced: { solver: { nx: 16, ny: 16 } } });
    assert(coarse.info.mesh.nodes !== base.info.mesh.nodes);
    const thin = await createLine({ ...ms, gnd_thickness: 5e-6 }, { log: 'silent' }).solve(1e6);
    const thick = await createLine({ ...ms, gnd_thickness: 105e-6 }, { log: 'silent' }).solve(1e6);
    assert(thin.modes[0].RLGC.R > 1.2 * thick.modes[0].RLGC.R, 'gnd_thickness reaches the solver');
});

await test('full-wave solve reports triangles and takes backend options', async () => {
    const r = await createLine({ ...ms, backend: 'fullwave' }, { log: 'silent', advanced: { fullwave: { dispTol: 1e-3 } } }).solve(5e9);
    assert.strictEqual(r.info.backend, 'fullwave');
    assert(r.info.mesh.triangles > 100 && r.info.passes >= 1 && r.info.certificate);
    near(r.modes[0].Z0, 50, 0.05, 'Z0');
});

await test('warnings: on the result, once through log, silent on request', async () => {
    const film = { type: 'microstrip', w: 0.2e-3, h: 0.1e-3, t: 2e-6, er: 3.6, tand: 0.008 };
    const entries = [];
    const line = createLine(film, { log: (e) => entries.push(e) });
    const r = await line.solve(50e6);
    assert(r.warnings.some(w => w.reason === 'skin-transition'));
    await line.solve(50e6);
    const warned = entries.filter(e => e.level === 'warning');
    assert.strictEqual(warned.length, new Set(warned.map(e => e.warning.reason)).size, 'each warning once');
    assert(entries.some(e => e.level === 'info'), 'progress notes reach a log function');
});

await test('errors: invalid geometry, unknown keys', async () => {
    await assert.rejects(() => createLine({ ...ms, type: 'gcpw', gap: -1e-6 }).solve(1e9),
        (e) => e instanceof InvalidGeometryError && e.messages.length === 1 && /gap/.test(e.messages[0]));
    await assert.rejects(() => createLine({ ...ms, sigma: 10 }).solve(1e9), InvalidGeometryError);
    assert.throws(() => createLine({ ...ms, tan_d: 0.01 }), /Unknown line parameter "tan_d".*"tand"/);
    assert.throws(() => createLine(ms, { tolerence: 0.01 }), /Unknown solver setting "tolerence".*"tolerance"/);
    assert.throws(() => createLine(ms, { advanced: { nx: 10 } }), /Unknown advanced group "nx"/);
    assert.throws(() => createLine({ type: 'microstrp' }), /Unknown line type/);
});

await test('every line type solves with its defaults', async () => {
    for (const type of ['microstrip', 'diff_microstrip', 'stripline', 'diff_stripline', 'gcpw', 'diff_gcpw', 'broadside_stripline']) {
        const r = await createLine({ type }, { log: 'silent', tolerance: 0.05 }).solve(1e9);
        assert(r.modes.every(m => m.Z0 > 5 && m.Z0 < 300), `${type}: ${r.modes.map(m => m.Z0)}`);
    }
    const coax = await createLine({ type: 'coax' }, { log: 'silent' }).solve(1e9);
    near(coax.modes[0].Z0, 60 / Math.sqrt(LINE_DEFAULTS.coax_er) * Math.log(LINE_DEFAULTS.coax_D / LINE_DEFAULTS.coax_d), 0.01, 'coax Z0');
    const opts = await createLine({ type: 'gcpw', use_sm: true, use_plating: true, gnd_width: 0.5e-3, use_enclosure: true, use_top_gnd: true },
        { log: 'silent', tolerance: 0.05 }).solve(1e9);
    assert(opts.modes[0].Z0 > 5);
});

await test('sweep: interpolated against discrete, S-parameters, Touchstone', async () => {
    const line = createLine(ms, { log: 'silent' });
    const sw = await line.sweep({ fMin: 0.1e9, fMax: 10e9, points: 41, scale: 'log', dc: true });
    assert.strictEqual(sw.freqs.length, 42);
    assert(sw.freqs[0] === 0 && sw.solves < 30 && sw.info.certificate);
    const exact = await line.sweep({ frequencies: [0.5e9, 2e9, 7e9], interpolate: false });
    for (const [k, f] of [0.5e9, 2e9, 7e9].entries()) {
        const a = sw.at(f).modes[0], b = exact.results[k].modes[0];
        near(a.Z0, b.Z0, 0.01, `Z0 at ${f}`); near(a.RLGC.R, b.RLGC.R, 0.02, `R at ${f}`);
    }
    assert.strictEqual(sw.column('RLGC.R').length, 42);
    const S = sw.sparameters({ length: 0.05 });
    assert(S.S21.length === 42 && S.S21[41].abs() < 1 && S.S21[41].abs() > 0.5);
    assert(/^# Hz S RI R 50|^!/m.test(sw.touchstone({ length: 0.05 })));
    const d = await createLine(pair, { log: 'silent' }).sweep({ fMin: 1e9, fMax: 10e9, points: 11 });
    const S4 = d.sparameters({ length: 0.05 });
    assert(S4.mixed.SDD21.length === 11 && S4.S.length === 11 && S4.S[0].length === 4);
});

await test('fields and plots', async () => {
    const line = createLine({ ...ms, backend: 'fullwave' }, { log: 'silent' });
    const f = await line.fields(5e9, { currents: true });
    assert(f.kind === 'fullwave' && f.mesh.nTris > 100 && f.modes[0].E.tris.length === 6 * f.modes[0].E.mag.length / 3);
    assert(f.modes[0].J.length > 0 && f.info && f.result.modes[0].Z0 > 40);
    const png = plotField(f).png();
    assert(png[0] === 0x89 && png.length > 2000);
    assert(/^<svg/.test(plotGeometry(line.geometry()).svg()));
    const q = await createLine(ms, { log: 'silent' }).fields(1e9);
    assert(q.kind === 'static' && q.modes[0].grid.V.length > 10);
});

await test('modes', async () => {
    const wg = createLine({ type: 'rect_waveguide' }, { log: 'silent' });
    const r = await wg.modes(10e9, { count: 3 });
    assert(r.modes.length >= 1);
    // TE10 of WR-90: eps_eff = 1 - (fc / f)^2 with fc = c / (2 a).
    const fc = 299792458 / (2 * LINE_DEFAULTS.wg_a);
    near(r.modes[0].eps_eff, 1 - (fc / 10e9) ** 2, 0.01, 'TE10 eps_eff');
    assert(r.field(r.modes[0].idx).mesh);
});

await test('parameter sweep keeps going over a bad point', async () => {
    const rows = await sweepParameter(pair, 'trace_spacing', [0.1e-3, -1e-6, 0.2e-3], { freq: 5e9, settings: { log: 'silent' } });
    assert(rows[0].result.Z_diff < rows[2].result.Z_diff);
    assert(rows[1].error instanceof InvalidGeometryError);
    assert(rows[0].result.info.certificate && !rows[2].result.info.certificate, 'error estimate on the first point only');
});

await test('link: pulse with numeric metrics', async () => {
    const link = createLine(ms, { log: 'silent' }).link({ length: 0.05 });
    const r = await link.pulse({ width: 200e-12, tr: 40e-12 });
    assert(r.t.length > 100 && link.channel.solves > 3 && Array.isArray(r.metrics));
    // Delay of 50 mm at eps_eff about 3.3: roughly 300 ps.
    const d = r.metric('Delay');
    assert(d.unit === 's' && d.value > 250e-12 && d.value < 350e-12 && /ps$/.test(d.text), JSON.stringify(d));
    const w = r.metric('Width (50 %)');
    near(w.value, 200e-12, 0.1, 'pulse width');
});

await test('link presets come from the tables of the Eye tab', async () => {
    assert.deepStrictEqual(LINK_PRESETS, Object.keys(PRESETS));
    for (const name of LINK_PRESETS) {
        const p = linkPreset(name);
        assert(p[p.stimulus] && p.network.termination.type, name);
    }
    const p = linkPreset('pcie5');
    assert(p.differential && p.stimulus === 'pattern' && p.pattern.bitRate === 32e9 && p.pattern.pattern === 'prbs15');
    near(p.pattern.tr, 10.94e-12, 1e-9, 'tr'); near(p.network.tx.c, 220e-9, 1e-9, 'AC cap');
    assert(p.pattern.rxEq.ctle.order === 2 && p.pattern.rxEq.dfeTaps === 3 && p.pattern.rxEq.dfeLimits[0].rel === 0.8);
    near(p.pattern.statEye.mask.eh, 15e-3, 1e-9, 'mask');
    assert(p.network.pkgTx.z0 === 38.8 && linkPreset('lvds').network.driver.type === 'current');
    assert.throws(() => linkPreset('usb9'), /Unknown link preset/);
    // The input values a preset is read over are the ones the page starts with.
    const html = fs.readFileSync(new URL('../src/field_solver.html', import.meta.url), 'utf8');
    for (const [id, v] of Object.entries(INPUT_DEFAULTS)) {
        const tag = html.match(new RegExp(`<(input|select)[^>]*id="${id}"[^>]*>`));
        assert(tag, `input ${id} not on the page`);
        let page;
        if (tag[1] === 'select') {
            const block = html.slice(tag.index, html.indexOf('</select>', tag.index));
            page = (block.match(/<option[^>]*value="([^"]*)"[^>]*selected/) || block.match(/<option[^>]*value="([^"]*)"/))[1];
        } else if (/type="checkbox"/.test(tag[0])) page = / checked/.test(tag[0]);
        else page = (tag[0].match(/value="([^"]*)"/) || [, ''])[1];
        assert.strictEqual(v, page, `default of ${id}`);
    }
});

await test('link: a preset runs', async () => {
    const p = linkPreset('lvcmos33');
    const link = createLine(ms, { log: 'silent' }).link({ length: 0.05, ...p.network });
    const r = await link.clock(p.clock);
    near(r.metric('Swing').value, 3.3, 0.6, 'swing into an open end');
});

await test('defaults equal the app defaults', () => {
    // The app keeps its defaults in display units, the unit in a comment on the line.
    const src = fs.readFileSync(new URL('../src/app_solver.js', import.meta.url), 'utf8');
    const block = src.slice(src.indexOf('const DEFAULT_SETTINGS = {'), src.indexOf('// Eye tab (SI numbers'));
    const app = {};
    for (const m of block.matchAll(/^\s*(\w+):\s*([^,]+),\s*(?:\/\/\s*(mm|\u03bcm)?.*)?$/gm)) {
        const raw = m[2].trim(), scale = m[3] === 'mm' ? 1e-3 : m[3] ? 1e-6 : 1;
        app[m[1]] = /^'/.test(raw) ? raw.slice(1, -1) : raw === 'NaN' ? undefined : raw === 'true' ? 1 : Number(raw) * scale;
    }
    let compared = 0;
    for (const [key, want] of Object.entries(LINE_DEFAULTS)) {
        if (key === 'custom_overrides') continue;
        assert(key in app, `${key} is not an app setting`);
        const got = app[key];
        if (typeof want === 'boolean') assert.strictEqual(!!got, want, key);
        else if (typeof want === 'number') assert(Math.abs(got - want) <= 1e-12 * Math.abs(want), `${key}: app ${got}, package ${want}`);
        else assert.strictEqual(got, want, key);
        compared++;
    }
    assert(compared > 70, `${compared} keys compared`);
});

await test('abort', async () => {
    const ac = new AbortController();
    const line = createLine(pair, { log: 'silent', tolerance: 0.001, signal: ac.signal, onProgress: () => ac.abort() });
    await assert.rejects(() => line.solve(5e9), (e) => e.name === 'AbortError');
});

console.log(failed ? `\n${failed} test(s) failed` : '\nAll tests passed');
process.exit(failed ? 1 : 0);
