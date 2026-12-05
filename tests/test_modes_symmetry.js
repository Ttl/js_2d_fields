// Modes tab on the half domain of a mirror-symmetric line.
//
// Every mode of a line that is symmetric about x = 0 is even (magnetic wall on the
// plane) or odd (electric wall), so solveModes meshes the right half and solves once per
// wall type. The merged list has to be the list of the full domain: same quasi-TEM
// modes, same box modes, each labelled with its parity, and the plotted field mirrored
// onto x < 0 with the sign of that parity.
import { MicrostripSolver } from '../src/microstrip.js';
import { CustomGeometrySolver } from '../src/custom_geometry.js';
import { check, quiet, rel, done } from './helpers.js';

const base = { trace_width: 0.35e-3, substrate_height: 0.21e-3, trace_thickness: 35e-6, epsilon_r: 4.4, tan_delta: 0.02 };
const box = { enclosure_width: 3e-3, enclosure_height: 1.5e-3, boundaries: ['gnd', 'gnd', 'gnd', 'gnd'] };
const VERBOSE = !!process.env.VERBOSE;

async function solve(opts, f, nev, modesOpts = {}) {
    const s = new MicrostripSolver({ ...opts, freq: f });
    s.mesh_backend = 'triangular';
    const r = await quiet(() => s.solveModes(f, nev, null, modesOpts));
    return { s, r };
}
const quasiTem = r => r.modes.filter(m => m.status === 'propagating' && m.overlap >= 0.5);
const propagating = r => r.modes.filter(m => m.status === 'propagating');
const fmtModes = r => r.modes.map(m => `${m.status.slice(0, 4)} ${(m.eps_eff ?? NaN).toFixed(3)} ${m.overlap.toFixed(2)}${m.parity ? ' ' + m.parity : ''}`).join(' | ');

// Mirror error of a gridded field component about x = 0, relative to its rms:
// sign +1 for a component that keeps its sign in the image, -1 for one that flips.
function mirrorError(a, sign) {
    let err = 0, tot = 0;
    for (const row of a) {
        const n = row.length;
        for (let i = 0; i < n; i++) { err += (row[i] - sign * row[n - 1 - i]) ** 2; tot += row[i] ** 2; }
    }
    return Math.sqrt(err / (tot || 1));
}
// rms difference of two |E| grids after normalising each to unit rms.
function fieldDifference(a, b) {
    const norm = g => Math.sqrt(g.reduce((s, row) => s + row.reduce((t, v) => t + v * v, 0), 0));
    const na = norm(a), nb = norm(b);
    let d = 0;
    for (let j = 0; j < a.length; j++) for (let i = 0; i < a[j].length; i++) d += (a[j][i] / na - b[j][i] / nb) ** 2;
    return Math.sqrt(d);
}

// Full and half solves of one line. expected lists the parities of its quasi-TEM modes.
async function compare(name, opts, f, nev, expected, { epsTol = 0.005, allModesTol = null, fieldTol = 0.1 } = {}) {
    console.log(`\n-- ${name}`);
    const F = await solve(opts, f, nev, { symmetry: false });
    const H = await solve(opts, f, nev);
    if (VERBOSE) { console.log('  full: ' + fmtModes(F.r)); console.log('  half: ' + fmtModes(H.r)); }

    check(`${name}: half domain is the default`, H.r.symmetry === true && F.r.symmetry === false && !H.r.error && !F.r.error,
        `symmetry ${H.r.symmetry} / ${F.r.symmetry}`);
    // The initial meshes: the refined ones follow the number of passes each solve
    // needed to settle every listed mode, which the two domains do not share.
    const tH = H.s._modesBackend.initialTris, tF = F.s._modesBackend.initialTris;
    check(`${name}: half mesh is smaller`, tH < 0.75 * tF, `${tH} vs ${tF} initial triangles`);
    check(`${name}: parity on every half-domain mode, none on the full domain`,
        H.r.modes.every(m => m.parity === 'even' || m.parity === 'odd') && F.r.modes.every(m => !m.parity));
    check(`${name}: same number of modes, at most the number asked for`,
        H.r.modes.length === F.r.modes.length && H.r.modes.length >= 1 && H.r.modes.length <= nev,
        `${H.r.modes.length} vs ${F.r.modes.length}, asked ${nev}`);

    // Quasi-TEM modes: one per drive, with the parity of that drive.
    const qF = quasiTem(F.r).sort((a, b) => b.eps_eff - a.eps_eff), qH = quasiTem(H.r).sort((a, b) => b.eps_eff - a.eps_eff);
    check(`${name}: quasi-TEM modes listed on both domains`, qF.length === expected.length && qH.length === expected.length,
        `${qH.length} half, ${qF.length} full, expected ${expected.length}`);
    check(`${name}: quasi-TEM parities`, qH.map(m => m.parity).sort().join() === [...expected].sort().join(),
        qH.map(m => m.parity).join());
    if (qF.length === qH.length) {
        const worst = Math.max(...qH.map((m, i) => rel(m.eps_eff, qF[i].eps_eff)));
        check(`${name}: quasi-TEM eps_eff matches the full domain`, worst < epsTol,
            `worst ${(100 * worst).toFixed(3)} %, ${qH.map(m => m.eps_eff.toFixed(4)).join(' ')} vs ${qF.map(m => m.eps_eff.toFixed(4)).join(' ')}`);
    }

    // A closed box has no radiating wall modes: the whole propagating list must match.
    if (allModesTol != null) {
        const pF = propagating(F.r).map(m => m.eps_eff).sort((a, b) => b - a), pH = propagating(H.r).map(m => m.eps_eff).sort((a, b) => b - a);
        const worst = pF.length === pH.length ? Math.max(...pH.map((e, i) => rel(e, pF[i]))) : Infinity;
        check(`${name}: every propagating mode matches the full domain`, worst < allModesTol,
            `${pH.length} vs ${pF.length} modes, worst ${(100 * worst).toFixed(3)} %`);
    }

    // Plotted field of each quasi-TEM mode: mirrored with its parity and close to the full solve.
    for (let k = 0; k < qH.length && k < qF.length; k++) {
        const gH = H.s.getModeField(H.r.modes.indexOf(qH[k])), gF = F.s.getModeField(F.r.modes.indexOf(qF[k]));
        // getModeField takes the position in the returned list.
        const even = qH[k].parity === 'even', tag = `${name}: ${qH[k].parity} quasi-TEM field`;
        // Magnetic wall: Ex odd in x, Ey even. Electric wall: the reverse.
        const eE = mirrorError(gH.E, 1), eX = mirrorError(gH.Ex, even ? -1 : 1), eY = mirrorError(gH.Ey, even ? 1 : -1);
        check(`${tag} mirrors with its parity`, eE < 1e-9 && eX < 1e-9 && eY < 1e-9,
            `|E| ${eE.toExponential(1)}, Ex ${eX.toExponential(1)}, Ey ${eY.toExponential(1)}`);
        const same = gF.x.length === gH.x.length && gF.E.length === gH.E.length;
        const d = same ? fieldDifference(gH.E, gF.E) : Infinity;
        check(`${tag} matches the full domain`, d < fieldTol, `rms difference ${d.toExponential(2)}`);
        // The triangle block the plot draws covers both halves.
        const M = gH.mesh;
        let xmin = Infinity, xmax = -Infinity, finite = true;
        for (let i = 0; i < M.tris.length; i += 2) { xmin = Math.min(xmin, M.tris[i]); xmax = Math.max(xmax, M.tris[i]); }
        for (const v of M.E) if (!isFinite(v)) finite = false;
        const w = gH.x[gH.x.length - 1] - gH.x[0];
        check(`${tag} mesh block spans both halves`, finite && M.tris.length === 2 * M.E.length
            && rel(-xmin, xmax) < 1e-9 && xmax - xmin > 0.9 * w,
            `x ${xmin.toExponential(2)} .. ${xmax.toExponential(2)}, ${M.E.length / 3} sub-triangles vs ${gF.mesh.E.length / 3} full`);
    }
    return { F, H };
}

await compare('microstrip 20 GHz', base, 20e9, 8, ['even']);
await compare('diff microstrip 20 GHz', { ...base, trace_spacing: 0.2e-3 }, 20e9, 8, ['even', 'odd']);
await compare('GCPW with vias 20 GHz', { ...base, use_coplanar_gnd: true, gap: 0.2e-3, use_vias: true, via_gap: 0.3e-3 }, 20e9, 8, ['even']);
await compare('boxed microstrip 60 GHz', { ...base, ...box }, 60e9, 12, ['even'], { allModesTol: 0.01 });

// Shrunken open domain: the box stays centred, so the half domain is kept.
{
    console.log('\n-- options');
    const { r } = await solve(base, 150e9, 8, { shrinkDomain: true });
    check('shrunken open domain stays on the half domain', r.symmetry === true && quasiTem(r).length === 1 && quasiTem(r)[0].parity === 'even',
        `symmetry ${r.symmetry}, ${quasiTem(r).length} quasi-TEM`);
}

// An asymmetric pair has no symmetry plane: full domain, no parity column.
{
    const text = `units mm
bounds gnd gnd gnd gnd
domain -1.5 1.5 0 1.2604
diel x=-inf w=inf y=0 h=0.2104 er=4.4 tand=0.02
sig+ x=-0.6 w=0.35 y=0.2104 h=0.05
sig- x=0.25 w=0.5 y=0.2104 h=0.05
`;
    const s = new CustomGeometrySolver({ text, sigma_cond: 5.8e7, freq: 20e9, nx: 10, ny: 10, mesh_backend: 'triangular' });
    const r = await quiet(() => s.solveModes(20e9, 8));
    check('asymmetric pair solves on the full domain', r.symmetry === false && r.modes.length > 0 && r.modes.every(m => !m.parity),
        `symmetry ${r.symmetry}, ${r.modes.length} modes`);
    check('asymmetric pair lists both quasi-TEM modes', quasiTem(r).length === 2, `${quasiTem(r).length}: ` + fmtModes(r));
}

done();
