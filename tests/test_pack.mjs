// Packs the package, installs the tarball into an empty project and runs two examples
// there. Catches a source file or WASM binary missing from `files` in package.json.
import { execFileSync } from 'child_process';
import fs from 'fs';
import os from 'os';
import path from 'path';
import { fileURLToPath } from 'url';

const root = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'js2dfields-pack-'));
const run = (cmd, args, cwd) => execFileSync(cmd, args, { cwd, encoding: 'utf8', stdio: ['ignore', 'pipe', 'pipe'] });
let ok = false;
try {
    const packed = JSON.parse(run('npm', ['pack', '--json', '--pack-destination', dir], root))[0];
    const files = packed.files.map(f => f.path);
    console.log(`Tarball: ${packed.filename}, ${files.length} files, ${(packed.unpackedSize / 1e6).toFixed(1)} MB unpacked`);
    const unwanted = files.filter(f => /app_solver|plot\.js$|eye_ui|worker|plotly|\.html$|\.css$|prototype|^tests\/|^test_dev\//.test(f));
    if (unwanted.length) throw new Error('Files that should not ship: ' + unwanted.join(', '));
    const app = path.join(dir, 'app');
    fs.mkdirSync(app);
    fs.writeFileSync(path.join(app, 'package.json'), JSON.stringify({ name: 'pack-test', type: 'module', private: true }));
    run('npm', ['install', '--no-audit', '--no-fund', '--ignore-scripts', path.join(dir, packed.filename)], app);
    const pkg = path.join(app, 'node_modules', packed.name);
    // Quasi-static and full-wave (gmsh) through the classes, then the render module.
    const out1 = run('node', [path.join(pkg, 'examples', '01_predefined_classes.mjs')], app);
    if (!/Coax at 20 GHz: Z0 49\.\d+ ohm/.test(out1)) throw new Error('Example 01 output not as expected:\n' + out1);
    const out9 = run('node', [path.join(pkg, 'examples', '09_plots.mjs')], app);
    if (!/Wrote \d+ files/.test(out9)) throw new Error('Example 09 output not as expected:\n' + out9);
    console.log('Examples 01 and 09 ran from the installed package.');
    ok = true;
} catch (e) {
    console.error('FAIL: ' + ((e.stderr && String(e.stderr)) || e.message));
} finally {
    fs.rmSync(dir, { recursive: true, force: true });
}
process.exit(ok ? 0 : 1);
