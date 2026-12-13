// Run before packing: the WASM binaries are not in git, so a tarball built from a tree
// without them would install and then fail. A binary older than its source is reported
// but does not stop the pack: git checkouts touch the sources, so the dates alone do
// not prove the binary stale.
import fs from 'fs';
const dir = new URL('../src/wasm_solver/', import.meta.url);
const mtime = (f) => fs.statSync(new URL(f, dir)).mtimeMs;
const exists = (f) => fs.existsSync(new URL(f, dir));
const modules = { solver: 'solver.cpp', eigen_solver: 'eigen_solver.cpp', fft: 'fft.cpp', gmsh: null };
const problems = [], stale = [];
for (const [name, source] of Object.entries(modules)) {
    for (const ext of ['js', 'wasm']) {
        const f = `${name}.${ext}`;
        if (!exists(f)) problems.push(`${f} is missing`);
        else if (source && mtime(f) < mtime(source)) stale.push(`${f} is older than ${source}`);
    }
}
if (stale.length) {
    console.error('Check that these WASM binaries were built from the current sources:');
    for (const p of stale) console.error('  ' + p);
}
if (problems.length) {
    console.error('WASM binaries are not ready to pack (build them with make in src/wasm_solver):');
    for (const p of problems) console.error('  ' + p);
    process.exit(1);
}
