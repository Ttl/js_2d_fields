// Type check of index.d.ts and src/render.d.ts against tests/types/use.mts, a script
// that uses every public call of the package. Needs the typescript dev dependency.
import { spawnSync } from 'child_process';
import fs from 'fs';
import path from 'path';
import { fileURLToPath } from 'url';

const root = path.dirname(path.dirname(fileURLToPath(import.meta.url)));
const tsc = path.join(root, 'node_modules', 'typescript', 'bin', 'tsc');
if (!fs.existsSync(tsc)) {
    console.log('FAIL typescript is not installed: run npm install');
    process.exit(1);
}
const r = spawnSync(process.execPath, [tsc, '-p', path.join(root, 'tests', 'types')], { cwd: root, encoding: 'utf8' });
if (r.status !== 0) {
    console.log((r.stdout || '') + (r.stderr || ''));
    console.log('FAIL type declarations');
    process.exit(1);
}
console.log('ok   type declarations\n\nAll tests passed');
