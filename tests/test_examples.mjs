// Runs every example script and compares the numbers it prints with stored values.
// The examples are the acceptance tests of the package entry point: this catches a
// result that moved as well as a script that no longer runs. Output files go to a
// temporary copy of the examples directory.
import { execFile } from 'child_process';
import fs from 'fs';
import os from 'os';
import path from 'path';
import { fileURLToPath } from 'url';

const root = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const only = process.argv[2] || '';

// Per example: [pattern with one capture group, expected value, relative tolerance].
// Tolerances are loose against solver changes (1 % on impedances, more on losses and
// eye openings), not against a broken script.
const CHECKS = {
    '01_basic_lines': [
        [/full-wave Z0 ([\d.]+) ohm/, 52.69, 0.01],
        [/Coax at 20 GHz: Z0 ([\d.]+) ohm/, 49.09, 0.005],
        [/Differential GCPW at 20 GHz: Z_diff ([\d.]+) ohm/, 120.28, 0.01],
        [/50 mm at 10 GHz: S11 -[\d.]+ dB, S21 (-[\d.]+) dB/, -1.88, 0.05],
    ],
    '02_custom_geometry': [
        [/Full-wave, etch angle 0 deg: Z_diff ([\d.]+) ohm/, 85.40, 0.01],
        [/Full-wave, etch angle 15 deg: Z_diff ([\d.]+) ohm/, 87.57, 0.01],
    ],
    '03_sparameters': [
        [/50 mm at [\d.]+ GHz: S11 -[\d.]+ dB, S21 (-[\d.]+) dB/, -1.89, 0.05],
        [/Pair at 1 GHz: Z_diff ([\d.]+) ohm/, 110.50, 0.01],
        [/mesh error estimate ([\d.]+) %/, 0.48, 0.5],
    ],
    '04_field_animation': [
        [/110\.00 GHz\s+fullwave eps_eff ([\d.]+)/, 8.077, 0.01],
        [/Wrote (\d+) frames/, 6, 0],
    ],
    '05_modes': [
        [/#0\s+eps_eff ([\d.]+)/, 8.9856, 0.005],
        [/WR-10 at 75 GHz: eps_eff [\d.]+ \(cutoff ([\d.]+) GHz\)/, 59.0, 0.005],
    ],
    '06_time_domain_pulse': [
        [/Delay \(50 %\): ([\d.]+) ps/, 900.1, 0.01],
    ],
    '07_time_domain_clock': [
        [/Swing in the last period: ([\d.]+) V/, 1.248, 0.03],
        [/Line model to ([\d.]+) GHz/, 16.7, 0.01],
    ],
    '08_pcie_stat_eye': [
        [/Eye at BER 1e-12: height ([\d.]+) mV/, 77.1, 0.1],
        [/Eye at BER 1e-12: height [\d.]+ mV, width ([\d.]+) UI/, 0.501, 0.06],
        [/Mask (pass)/, 'pass', 0],
    ],
    '09_plots': [
        [/Wrote (\d+) files/, 19, 0],
    ],
    '11_solver_classes': [
        [/Coax at 20 GHz: Z0 ([\d.]+) ohm/, 49.09, 0.005],
        [/Differential GCPW at 20 GHz: Z_diff ([\d.]+) ohm/, 120.28, 0.01],
        [/50 mm at 10 GHz: S11 -[\d.]+ dB, S21 (-[\d.]+) dB/, -1.88, 0.05],
    ],
    '10_solver_settings': [
        [/defaults: Z_diff ([\d.]+) ohm/, 95.858, 0.005],
        [/4: w [\d.]+ um, s [\d.]+ um, Z_diff ([\d.]+)/, 100.0, 0.001],
        [/Invalid geometry: .*\n.*(gap must be positive)/, 'gap must be positive', 0],
    ],
};

const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'js2dfields-examples-'));
// The copies sit inside the repository tree so the package name resolves to it.
const work = path.join(root, 'examples', `.test-${path.basename(tmp)}`);
fs.mkdirSync(work);

const run = (name) => new Promise((resolve) => {
    fs.copyFileSync(path.join(root, 'examples', name + '.mjs'), path.join(work, name + '.mjs'));
    const t0 = Date.now();
    execFile('node', [path.join(work, name + '.mjs')], { cwd: root, env: { ...process.env, FRAMES: '3' }, maxBuffer: 1 << 26 },
        (err, stdout, stderr) => resolve({ name, err, stdout, stderr, seconds: (Date.now() - t0) / 1000 }));
});

let failed = 0;
try {
    const names = Object.keys(CHECKS).filter(n => n.includes(only));
    for (const r of await Promise.all(names.map(run))) {
        const problems = [];
        if (r.err) problems.push(`exit ${r.err.code}: ${String(r.stderr).split('\n').slice(0, 6).join('\n')}`);
        for (const [re, want, tol] of CHECKS[r.name]) {
            const m = r.stdout.match(re);
            if (!m) { problems.push(`no line matching ${re}`); continue; }
            if (typeof want === 'string') { if (m[1] !== want) problems.push(`${re}: "${m[1]}", expected "${want}"`); continue; }
            const got = parseFloat(m[1]);
            if (!(Math.abs(got - want) <= tol * Math.abs(want) + 1e-12)) problems.push(`${re}: ${got}, expected ${want} within ${100 * tol} %`);
        }
        if (problems.length) failed++;
        console.log(`${problems.length ? 'FAIL' : 'ok  '} ${r.name}  (${r.seconds.toFixed(0)} s)`);
        for (const p of problems) console.log('     ' + p);
    }
} finally {
    fs.rmSync(work, { recursive: true, force: true });
    fs.rmSync(tmp, { recursive: true, force: true });
}
console.log(failed ? `\n${failed} example(s) failed` : '\nAll examples passed');
process.exit(failed ? 1 : 0);
