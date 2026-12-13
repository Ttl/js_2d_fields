// Solver settings, what a solve reports, a parameter sweep and an optimization loop.
//
// The second argument of createLine holds the solver settings. Three matter in normal
// use: tolerance, maxIterations and maxNodes. certify and minConvergedPasses sit next
// to them. Everything else goes through the `advanced` dictionaries (solver, adaptive,
// fullwave), which are passed to the solver under its own option names and normally
// stay empty.
//
// Every result carries `info` (adaptive passes, final mesh, estimated error) and
// `warnings` (objects with stable `type` and `reason` codes). Warnings are also printed
// once on stderr unless `log` says otherwise. Invalid geometry throws
// InvalidGeometryError.
//
// Run: node examples/10_solver_settings.mjs
import { createLine, InvalidGeometryError, linspace } from 'js-2d-fields';

const pct = (x) => x == null ? 'n/a' : (100 * x).toFixed(2) + ' %';
const describe = (r) => {
    const i = r.info, m = i.mesh;
    const mesh = m.triangles != null ? `${m.triangles} triangles` : `${m.nodes} nodes (${m.nx} x ${m.ny})`;
    return `${i.passes}/${i.maxPasses} passes, ${i.converged ? 'converged' : 'not converged'}, ${mesh}` +
        `${i.halfDomain ? ', half domain' : ''}, estimated error ${i.certificate ? pct(i.certificate.error) : 'n/a'}` +
        `${i.certificate && !i.certificate.pass ? ' (above tolerance)' : ''}, ${i.seconds.toFixed(2)} s`;
};

// ---- the three common settings
const pair = { type: 'diff_microstrip', w: 0.15e-3, h: 0.1e-3, t: 35e-6, er: 3.6, tand: 0.008, trace_spacing: 0.12e-3 };
console.log('Tolerance, differential microstrip at 5 GHz:');
for (const tolerance of [0.05, 0.01, 0.002]) {
    const r = await createLine(pair, { tolerance }).solve(5e9);
    console.log(`  tolerance ${pct(tolerance)}: Z_diff ${r.Z_diff.toFixed(3)} ohm, ${describe(r)}`);
}

// A budget too small for the tolerance: the solve stops early and says so.
const tight = await createLine(pair, { tolerance: 0.001, maxIterations: 3, maxNodes: 3000 }).solve(5e9);
console.log(`\nmaxIterations 3, maxNodes 3000: Z_diff ${tight.Z_diff.toFixed(3)} ohm, ${describe(tight)}`);

// ---- other settings
console.log('\nOther settings:');
const variants = {
    'defaults': {},
    'no error estimate': { certify: false },
    'one converged pass': { minConvergedPasses: 1 },
    'full domain (symmetry off)': { advanced: { solver: { symmetry: false } } },
    'coarse initial grid 16 x 16': { advanced: { solver: { nx: 16, ny: 16 } } },
    'loose impedance tolerance': { advanced: { adaptive: { param_tol: 0.2 } } },
};
for (const [name, settings] of Object.entries(variants)) {
    const r = await createLine(pair, settings).solve(5e9);
    console.log(`  ${name}: Z_diff ${r.Z_diff.toFixed(3)} ohm, ${describe(r)}`);
}
const fw = await createLine({ ...pair, backend: 'fullwave' }, { advanced: { fullwave: { dispTol: 1e-3 } } }).solve(5e9);
console.log(`  full-wave, dispTol 1e-3: Z_diff ${fw.Z_diff.toFixed(3)} ohm, ${describe(fw)}`);

// ---- warnings and errors
// A thin film at low frequency: the quasi-static loss model is outside its range.
// log: 'silent' keeps stderr clean, the warnings are still on the result.
const film = await createLine({ type: 'microstrip', w: 0.2e-3, h: 0.1e-3, t: 2e-6, er: 3.6, tand: 0.008 }, { log: 'silent' }).solve(50e6);
console.log(`\n${film.warnings.length} warning(s) on a 2 um film at 50 MHz:`);
for (const w of film.warnings) console.log(`  [${w.type}/${w.reason}] ${w.message.slice(0, 90)}...`);

try {
    await createLine({ type: 'gcpw', w: 0.2e-3, h: 0.1e-3, t: 35e-6, er: 3.6, tand: 0.008, gap: -1e-6 }).solve(1e9);
} catch (e) {
    if (!(e instanceof InvalidGeometryError)) throw e;
    console.log(`\nInvalid geometry: ${e.message}`);
}

// ---- parameter sweep
// One line per value. A failed point would be caught here and the sweep goes on.
console.log('\nSpacing sweep at 5 GHz:');
const rows = [];
for (const s of linspace(0.08e-3, 0.3e-3, 12)) {
    try {
        const r = await createLine({ ...pair, trace_spacing: s }, { log: 'silent' }).solve(5e9);
        rows.push({ s, z: r.Z_diff, err: r.info.certificate.error, warnings: r.warnings.length });
    } catch (e) { rows.push({ s, error: e.message }); }
}
for (const r of rows) console.log(r.error ? `  s ${(r.s * 1e6).toFixed(0)} um: ${r.error}`
    : `  s ${(r.s * 1e6).toFixed(0)} um: Z_diff ${r.z.toFixed(2)} ohm, estimated error ${pct(r.err)}`);

// ---- optimization
// Width and spacing for Z_diff 100 ohm and Z_common 30 ohm, by Newton's method with a
// finite-difference Jacobian. Any optimizer works the same way: it calls solve().
const target = [100, 30];
const evaluate = async ([w, s]) => {
    const r = await createLine({ ...pair, w, trace_spacing: s }, { log: 'silent' }).solve(5e9);
    return [r.Z_diff, r.Z_common];
};
let x = [0.15e-3, 0.12e-3], solves = 0;
console.log('\nWidth and spacing for Z_diff 100 ohm, Z_common 30 ohm:');
for (let it = 0; it < 8; it++) {
    const f = await evaluate(x); solves++;
    const res = [f[0] - target[0], f[1] - target[1]];
    console.log(`  ${it}: w ${(x[0] * 1e6).toFixed(2)} um, s ${(x[1] * 1e6).toFixed(2)} um, Z_diff ${f[0].toFixed(3)}, Z_common ${f[1].toFixed(3)}`);
    if (Math.hypot(...res) < 0.02) break;
    // 1 % steps: well above the mesh noise of separately refined solves.
    const J = [[0, 0], [0, 0]];
    for (let k = 0; k < 2; k++) {
        const xp = [...x]; xp[k] *= 1.01;
        const fp = await evaluate(xp); solves++;
        for (let r = 0; r < 2; r++) J[r][k] = (fp[r] - f[r]) / (xp[k] - x[k]);
    }
    const det = J[0][0] * J[1][1] - J[0][1] * J[1][0];
    x = [x[0] - (J[1][1] * res[0] - J[0][1] * res[1]) / det, x[1] - (J[0][0] * res[1] - J[1][0] * res[0]) / det];
}
console.log(`  ${solves} solves`);
process.exit(0);
