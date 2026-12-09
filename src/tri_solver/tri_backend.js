// Triangular full-wave FEM backend.
//
// Takes the same geometry as the rectilinear FDM solver (solver.conductors and
// solver.dielectrics), meshes it with gmsh/OpenCASCADE (occ_to_mesh.js), and returns
// the same result shape as field_solver.js ({ modes, Z_diff, Z_common, RLGC_matrix,
// physMatrix, warnings }), so the UI, plotting and export code serve both backends.
//
// Per mode (single, or odd/even; an asymmetric pair uses its modal decomposition):
//   - static P2 FEM: C, C0, static eps_eff and Z0, the drive field and the mesh
//     refinement indicator. buildMesh refines adaptively until the static energies
//     converge and certifies the result on a nested refinement (_certifyStatic).
//   - full-wave eigenmode above F_STATIC_MAX: the dispersive eps_eff(f), the quasi-TEM
//     mode picked by overlap with the static field (_eigenPick), and anchored to the
//     static solve at the switch frequency (_eigenBias).
//   - dielectric loss G from the lossy-permittivity energy; a conductive dielectric
//     takes C and G from a complex static solve.
//   - conductor loss and internal inductance: by default the MQS eddy-current solve on
//     a skin-depth mesh (mqs_loss.js), with roughness and plating as surface terms and
//     thick plating meshed as metal. The perturbation surface integral
//     (conductor_loss.js) covers what MQS cannot solve and is the waveguide loss.
//
// The mesh, freedom maps and static solves are built once and reused across a sweep;
// per frequency only the materials (causal model), the eigensolve and the loss are
// redone, with anchor caches interpolating eps and the loss between solved points.
// A rectangular waveguide has no static drive and takes its own path (_isWG).
// solveModes and getModeField serve the Modes tab.

import { eigenWasm } from './eigen_module.js';
import { buildOccMeshFromGeometry, estimateOccTriCount, tagMaterials, validateTriMesh, _clipDomain,
         groundBodyCount, initGmsh } from './occ_to_mesh.js';
import { shapeSignedDist, shapeFaceAt, shapeContains, bodyDistance,
         platedThrough, insideRingHole } from '../shapes.js';
import { buildTriFreedomMap, solveTriStatic, computeTriEnergy, refineTriMesh, refineTriMeshNested,
         solveTriStaticComplex, computeTriEnergyComplex,
         markTrianglesForRefinement, triP2Stiffness,
         triCoefficients, lvGrad, leGrad,
         staticToEdgeDofs, analyticSeedDofs, assembleTriFEM, assembleTriFEMDecomposed,
         femFromDecomposition, decompositionClassEps, eigenEpsSensitivity, eigenLossShare, buildTriGauge, gaugeSeed, gaugeExpand,
         evalFieldsAtPoint, computeTriP2Matrices, getLzOffsets } from './tri_fem.js';
import { sweepPencil } from './mode_sweep.js';
import { staticConductorLoss, solveConductorLoss, computeHtZZMetric,
         projectH, projectHMulti, computePoyntingFromProjectedH, surfaceHSegments } from './conductor_loss.js';
import { csqrt } from './fem_core.js';
import { mqsConductorLoss, mqsPecInductance, refineSkinBand, condThinDim } from './mqs_loss.js';
import { checkMeshQuality } from './tri_mesh.js';

// Below this frequency use the static solve. Above it, the full-wave eigenmode
// for the dispersive effective permittivity, anchored to the static solve at
// this frequency (see TriBackend._eigenBias) so the two agree at the switch.
const F_STATIC_MAX = 100e6;
const Z0_DEFS = Object.keys(Z0_DEFINITIONS);
import { calculate_Zrough, calculate_Zrough_layered, slabCoth, SPREAD_U_MIN, spreadBlendWeight,
    spreadWidthFloor } from '../surface_roughness.js';
import { resampleStatic, resampleModeField, buildGridFromMesh, buildLocator, surfaceCurrentPoints, sampleMqsCurrent,
    mqsSurfaceCurrent, staticFieldOnMesh, meshFieldBlock, recoverNodalModeField, modeFieldMeshBlock,
    buildTriRegions } from './resample.js';
import { Complex } from '../complex.js';
import { dcLineParameters } from '../dc_inductance.js';
import { classifyModalDecomposition, halfDomainSymmetry, modalCurrents } from '../geometry_symmetry.js';
import { buildPhysicalRLGC } from '../sparameters.js';
import { djordjevic_sarkar, causalModelWarning } from '../djordjevic_sarkar.js';
import { hasConductiveDielectric, conductiveOmega, conductiveDielectricWarning, dcConductance,
    dcConductanceMatrix } from '../conductive_dielectric.js';
import { dcLineLimit, lineAttenuation, Z0_DEFINITIONS, Z0_DEFAULT } from '../line_params.js';

const c0 = 299792458;
const eps0 = 8.854187817e-12;
const MU0 = 4 * Math.PI * 1e-7;
const NP_TO_DB = 8.685889638;

// Phase effective permittivity (beta/k0)^2 of a line with series impedance Zser =
// R + jwL and shunt admittance Ysh = G + jwC per unit length, beta = Im(gamma).
function phaseEpsEff(Zser, Ysh, omega) {
    const beta = Zser.mul(Ysh).sqrt().im;
    const k0 = omega / c0;
    return (beta / k0) * (beta / k0);
}


// ---- Mesh-size budget ----
// The eigensolve factorizes a complex matrix over edge DOFs (~1.5 per triangle), about
// 1.5 * 2 (complex) * 1.4 (sparsity) = 4x the bytes the FDM solver spends per node, so
// a budget of maxNodes/4 triangles keeps the two backends at about the same memory for
// the same Max Nodes setting. The budget is also capped at the triangle count the
// eigensolve memory guard admits (MAX_SOLVE_BYTES / EIG_BYTES_PER_TRI), above which
// every eigensolve would fail. plainPencil: the Modes tab and waveguide solves assemble
// the ungauged pencil, 1/GAUGED_NNZ_SCALE more entries per triangle.
const FW_NODES_PER_TRI = 4;
// Share of the triangle budget the initial mesh is sized to (TriBackend.buildMesh),
// and the smallest refinement fraction a final budget-filling pass is run with.
const INITIAL_MESH_SHARE = 0.3;
const MIN_LAST_PASS_FRAC = 0.04;
function maxTrisForBudget(maxNodes, plainPencil = false) {
    return Math.max(800, Math.min(maxSolveTris(plainPencil), Math.floor((maxNodes || 18000) / FW_NODES_PER_TRI)));
}
function maxSolveTris(plainPencil = false) {
    return Math.floor(MAX_SOLVE_BYTES * (plainPencil ? GAUGED_NNZ_SCALE : 1) / EIG_BYTES_PER_TRI);
}

// Absolute backend ceiling, mirroring the FDM solver's "Problem too large" guard
// (field_solver.js throws above 1 GB). Refuse a solve whose complex matrices would not
// fit the eigensolver's WASM heap (2 GB hard cap) with a clean error instead of an opaque
// eigensolver abort(). bytes ≈ complex (2×) sparse-factorization estimate, same shape as
// the FDM estimate 10·(12·nnz + 20·N). With the triangle budget above this never trips in
// normal use; it backstops direct/programmatic misuse and extreme Max Nodes settings.
const MAX_SOLVE_BYTES = 1e9;
// The eigensolver factorizes C = A - σB, whose sparsity pattern is the union of
// the A and B patterns, and B (with the g2 coupling blocks) is typically ~2.6x
// denser than A. Size the estimate on the denser of the two patterns.
// nnzScale: the tree-cotree gauged pencil (fullwaveMode) carries ~20% more B entries
// than the plain one for the same factor size (measured L+U fill 21.9M vs 22.1M on a
// 12k-triangle mesh), so its estimate is scaled back to keep the guard at parity.
function eigenSolveBytes(N, fem, nnzScale = 1) {
    const nnz = nnzScale * Math.max(fem.csrA.colIdx.length, fem.csrB.colIdx.length);
    return 2 * 10 * (12 * nnz + 20 * N);
}
const GAUGED_NNZ_SCALE = 1 / 1.2;
// Gauged eigensolve estimate per triangle: 34-41 kB on microstrip, differential, GCPW
// and coax meshes of 300 to 27k triangles, creeping up with size (test_dev/eig_bytes.mjs).
const EIG_BYTES_PER_TRI = 42e3;

// ---- WASM context (lazy singleton) ----
let _ctxPromise = null;
export function initTriBackend() {
    if (!_ctxPromise) {
        _ctxPromise = (async () => {
            const { M, helpers } = await eigenWasm();
            const G = await initGmsh();
            const wasmSolver = (N, csr, rhsArrays) => helpers.solveSparseMulti(N, csr, rhsArrays);
            return { M, helpers, G, wasmSolver };
        })();
    }
    return _ctxPromise;
}

// Build a loss-edge mask: conductor SURFACE edges + grounded-wall edges.
function buildLossEdges(mesh, fm, condRect) {
    const { nodes, edges, nEdges, nTris, triEdges } = mesh;
    const TOL = 1e-12;
    const isLoss = new Uint8Array(nEdges);
    const touchesExt = new Uint8Array(nEdges);
    for (let t = 0; t < nTris; t++) {
        if (fm.faceF && fm.faceF[2 * t] < 0) continue;  // skip conductor-interior tris
        for (let k = 0; k < 3; k++) touchesExt[triEdges[3 * t + k]] = 1;
    }
    const w = condRect.wallPEC || {};
    const X0 = condRect.xmin_domain, X1 = condRect.xmax_domain;
    const Y0 = condRect.ymin_domain, Y1 = condRect.ymax_domain;
    const symX = condRect.symmetry > 1 ? X0 : null;  // symmetry plane: not a real surface
    const onWall = (x, y) => (
        (w.bottom && Math.abs(y - Y0) < TOL) || (w.top && Math.abs(y - Y1) < TOL) ||
        (w.left && Math.abs(x - X0) < TOL) || (w.right && Math.abs(x - X1) < TOL));
    for (let e = 0; e < nEdges; e++) {
        const n0 = edges[2 * e], n1 = edges[2 * e + 1];
        const x0 = nodes[2 * n0], y0 = nodes[2 * n0 + 1];
        const x1 = nodes[2 * n1], y1 = nodes[2 * n1 + 1];
        if (symX !== null && Math.abs(x0 - symX) < TOL && Math.abs(x1 - symX) < TOL) continue;
        if (fm.isCondEdge && fm.isCondEdge[e] && touchesExt[e]) { isLoss[e] = 1; continue; }
        if (onWall(x0, y0) && onWall(x1, y1)) isLoss[e] = 1;
    }
    return isLoss;
}

// Complex permittivity map for the Modes-tab eigensolve: the dielectric loss folded into
// eps (im = -eps_r*tand). The small imaginary part damps the spurious vector-FEM modes
// off the real-gamma^2 axis, so they do not pass for propagating modes. tagMaterials keeps
// eps real and the loss separate (for the energy-based G), so the map is rebuilt here.
function lossyEpsMap(mesh, tandFloor = 0.002) {
    const { epsMap, lossMap } = mesh;
    const out = new Array(epsMap.length);
    for (let t = 0; t < epsMap.length; t++) {
        const er = epsMap[t].re;
        // Floor a tiny loss so the spurious-mode damping still works for (near-)lossless
        // dielectrics; negligible vs a real tanδ and it barely moves ε_eff=−Re(γ²)/k².
        const loss = Math.max(lossMap ? lossMap[t].re : 0, er * tandFloor);
        out[t] = { re: er, im: -loss };
    }
    return out;
}

// A triangle of each material class of a decomposition.
function classTriangles(dec) {
    const out = new Int32Array(dec.classes.length).fill(-1);
    for (let t = 0; t < dec.clsOf.length; t++) if (out[dec.clsOf[t]] < 0) out[dec.clsOf[t]] = t;
    return out;
}

// Effective conductor surface impedance σ/Rq: plating coats the current-carrying
// surface, so when any signal conductor is ACTIVELY plated (σ set AND at least one
// face selected — the top/sides/bottom checkboxes can all be off, which means bare
// metal, matching the FDM backend) use its plating σ/Rq; else base.
function effectiveSurface(solver) {
    let sigma = solver.sigma_cond ?? 5.8e7;
    let rq = solver.rq ?? 0;
    for (const c of solver.conductors) {
        if (c.is_signal && c.plating && c.plating.sigma > 0 &&
            (c.plating.top || c.plating.sides || c.plating.bottom)) {
            sigma = c.plating.sigma;
            rq = c.plating.rq ?? rq;
            break;
        }
    }
    return { sigma, rq };
}

// Per-face surface impedance: plated faces take the layered (plating over bulk)
// gradient impedance of the FDM backend's per-face model, bare faces and grounded
// walls the base metal, and thick-corner plating wraps the side plating onto the
// bottom face (zAt). Returns the bare-metal Zbare and the resolvers zForFace(ri,
// face) and zAt(ri, face, x, y). Used by buildSurfaceGroups (perturbation path, loss
// edges grouped by impedance) and buildFaceZs (MQS path, Zs at a face midpoint).
function makePlatingZs(solver, condRect, freq) {
    const roles = condRect.rectRoles || [];
    const rects = condRect.rects || [];
    const sigmaBase = solver.sigma_cond ?? 5.8e7;
    const rqBase = solver.rq ?? 0;
    const Zbare = calculate_Zrough(freq, sigmaBase, rqBase);    // Complex (.re/.im)
    const layeredCache = new Map();
    const singleCache = new Map();
    // face is 'top' | 'bottom' | 'sides' | 'all'. 'all' is a shape edge without a face
    // name (an n-gon or ring surface), plated when the plating covers the whole boundary
    // (pl.all, which the coax geometry text sets).
    // Bare metal of rect ri: its own conductivity and roughness when it has them, else
    // the base metal.
    const rqOf = (ri) => {
        const r = roles[ri] && roles[ri].rq;
        return (r === null || r === undefined) ? rqBase : r;
    };
    const sigmaOf = (ri) => (roles[ri] && roles[ri].sigma) || sigmaBase;
    const bareOf = (ri) => ((rqOf(ri) === rqBase && sigmaOf(ri) === sigmaBase)
        ? Zbare : zSingle(sigmaOf(ri), rqOf(ri)));
    // Layered plating over the bulk of rect ri, outer roughness rqOut.
    const zLayered = (ri, rqOut) => {
        const pl = roles[ri].plating;
        const key = `${pl.sigma}|${rqOut}|${pl.rq_interface}|${pl.thickness}|${sigmaOf(ri)}`;
        let z = layeredCache.get(key);
        if (!z) {
            z = calculate_Zrough_layered(freq, sigmaOf(ri), rqOut, pl.sigma, pl.thickness ?? 0,
                pl.rq_interface ?? rqOut);
            layeredCache.set(key, z);
        }
        return z;
    };
    const zForFace = (ri, face) => {
        const pl = roles[ri] && roles[ri].plating;
        if (solidPlated(roles[ri])) return zSingle(pl.sigma, pl.rq ?? 0);
        if (!(pl && pl[face] && pl.sigma > 0)) return bareOf(ri);
        return zLayered(ri, pl.rq ?? 0);
    };
    // Single-layer plating impedance (no bulk underneath) for wrap-around regions.
    const zSingle = (sigma, rq) => {
        const key = `${sigma}|${rq}`;
        let z = singleCache.get(key);
        if (!z) { z = calculate_Zrough(freq, sigma, rq); singleCache.set(key, z); }
        return z;
    };
    // zForFace plus the thick-corner wrap of the FDM backend (getZsurf in
    // field_solver.js): with the sides plated, the bottom bare and thick_corners on,
    // the side plating covers the bottom face within one plating thickness of each
    // corner, as layered plating with the bulk roughness. Unlike getZsurf the
    // wrap is a step at the query point rather than a fractional cell coverage, and
    // top-only plating does not extend down the sides.
    const zAt = (ri, face, x, y) => {
        const pl = roles[ri] && roles[ri].plating;
        const r = rects[ri];
        if (pl && pl.sigma > 0 && r && !r.shape && (pl.thickness ?? 0) > 0 && !solidPlated(roles[ri]) &&
            face === 'bottom' && pl.sides && !pl.bottom && pl.thick_corners) {
            const d = Math.min(x - r.xmin, r.xmax - x);
            if (d <= pl.thickness) return zLayered(ri, rqOf(ri));
        }
        return zForFace(ri, face);
    };
    return { Zbare, zForFace, zAt };
}

// Conductor list of the MQS loss with plating meshed: each plated entry becomes the
// entry itself as plating metal (plating sigma and roughness, no plating) followed by
// its core (bulk metal, own sigma and roughness). The later of overlapping rects wins,
// so a triangle in the core is bulk and one in the layer is plating. A face the
// plating leaves bare is a face of the core. The layer keeps its plated faces and
// the material under it in `platingIface`, for the plating/bulk interface roughness
// the mesh holds smooth (buildFaceDZ), and its thickness in `platingLayer`. A core carries `coreOf`, the index of its layer,
// so the plots draw the two as one conductor. rqBase is the roughness of metal without
// its own. null without plating cores.
function meshedPlatingCR(cr, rqBase = 0) {
    const cores = cr.platingCores;
    if (!cores) return null;
    const rects = [], rectRoles = [];
    cr.rects.forEach((r, i) => {
        const role = cr.rectRoles[i], core = cores[i];
        if (!core) { rects.push(r); rectRoles.push(role); return; }
        const pl = role.plating;
        const outer = rects.length;
        rects.push(r);
        const rqIface = pl.rq_interface ?? pl.rq ?? 0;
        // The roughness of the layer's faces is all in the additive term (buildFaceDZ),
        // the layer itself is smooth metal.
        const rqBulk = role.rq ?? null;
        const platingIface = (rqIface > 0 || (pl.rq ?? 0) > 0 || (rqBulk ?? rqBase) > 0)
            ? { ...pl, rq: pl.rq ?? 0, rq_interface: rqIface, sigmaBulk: role.sigma || null, rqBulk,
                rqIfaceOwn: pl.rq_interface ?? null } : null;
        rectRoles.push({ ...role, plating: null, sigma: pl.sigma, rq: 0, platingIface,
            platingLayer: pl.thickness });
        for (const k of core) {
            rects.push({ ...k, symmetry: r.symmetry, xmin_domain: r.xmin_domain, ymin_domain: r.ymin_domain, is_signal: r.is_signal,
                coreOf: outer });
            rectRoles.push({ ...role, plating: null });
        }
    });
    return { ...cr, rects, rectRoles };
}

// Plating through a conductor's whole cross-section (at least as thick as it, or
// filling its width): it is plating metal, and the layered model has no bulk. Taken
// from the rect's role, which decides it on the unclipped conductor.
function solidPlated(role) {
    return !!(role && role.plating && role.platedThrough);
}

// Thickness a conductor's surface reactance saturates on: the slab reactance
// (1+j) coth((1+j) d/delta) tends to omega mu0 d/3 once delta > d. A signal rect
// carries current on both faces, so each face sees half its thinner dimension; a
// ground rect is a one-sided slab of its full thinner dimension; a round wire of
// radius r has the DC internal inductance mu0/(8 pi), which the slab form
// reproduces with d = 3r/4.
function slabThickness(r, role) {
    const dim = condThinDim(r);
    if (r.shape && (r.shape.round || !r.shape.thickness)) return 0.75 * dim / 2;
    return role && role.is_signal ? dim / 2 : dim;
}


// Face-classification tolerance: a fraction of the domain, capped so the thinnest
// conductor's faces stay distinct (a 100 nm trace in a 50 mm enclosure).
function platingTol(condRect) {
    const diag = Math.hypot((condRect.xmax_domain ?? condRect.xmax) - (condRect.xmin_domain ?? condRect.xmin),
                            (condRect.ymax_domain ?? condRect.ymax) - (condRect.ymin_domain ?? condRect.ymin));
    let tol = (diag > 0 ? diag : 1) * 1e-6;
    for (const r of condRect.rects || []) {
        if (r.shape) continue;
        const dim = Math.min(r.xmax - r.xmin, r.ymax - r.ymin);
        if (dim > 0) tol = Math.min(tol, dim / 4);
    }
    return tol;
}

// Point-based per-face surface impedance: Zs at a face midpoint (x, y) with edge
// orientation 'h' (top/bottom face) or 'v' (side face). Mesh-independent — used by
// the MQS loss to weight each face's smooth current by its plating impedance.
// Returns bare metal off any conductor face (e.g. grounded walls).
function buildFaceZs(solver, condRect, freq) {
    const rects = condRect.rects || [];
    const tol = platingTol(condRect);
    const { Zbare, zForFace, zAt } = makePlatingZs(solver, condRect, freq);
    // Later rects first: where rects of one kind overlap the later one is the metal.
    return (x, y, orient) => {
        for (let ri = rects.length - 1; ri >= 0; ri--) {
            const r = rects[ri];
            if (r.shape) {
                // Curved surface: orientation carries no face information. A point on
                // the boundary is on THE surface. A polygon names its faces per edge.
                if (Math.abs(shapeSignedDist(r.shape, x, y)) > tol) continue;
                return r.shape.faces ? zAt(ri, shapeFaceAt(r.shape, x, y).face, x, y) : zForFace(ri, 'all');
            }
            if (x < r.xmin - tol || x > r.xmax + tol || y < r.ymin - tol || y > r.ymax + tol) continue;
            let face = null;
            if (orient === 'h') {
                if (Math.abs(y - r.ymax) < tol) face = 'top';
                else if (Math.abs(y - r.ymin) < tol) face = 'bottom';
            } else if (Math.abs(x - r.xmin) < tol || Math.abs(x - r.xmax) < tol) {
                face = 'sides';
            }
            if (!face) continue;
            return zAt(ri, face, x, y);
        }
        return Zbare;
    };
}

// Surface impedance added on the faces of a meshed plating layer for its roughness,
// which the mesh holds smooth: the layered model with the outer surface and the
// plating/bulk interface rough minus the same smooth, the 1D increment over a bulk
// under the plating. It is not the plating metal's own roughness factor: on a layer
// thinner than its skin depth the plating loss goes as t^3, and the thickness the two
// rough surfaces leave varies. A face of the layer the plating leaves bare (the bottom
// strip under thick-corner side plating) takes the bulk roughness, as the QS backend.
// null where the layer has no roughness (bare faces are faces of the core).
function buildFaceDZ(solver, condRect, freq) {
    const rects = condRect.rects || [], roles = condRect.rectRoles || [];
    if (!roles.some(r => r && r.platingIface)) return null;
    const tol = platingTol(condRect);
    const sigmaBase = solver.sigma_cond ?? 5.8e7;
    const cache = new Map();
    const dzOf = (pi, rq, rqi) => {
        const sb = pi.sigmaBulk || sigmaBase;
        const key = `${pi.sigma}|${pi.thickness}|${rq}|${rqi}|${sb}`;
        let z = cache.get(key);
        if (!z) {
            const rough = calculate_Zrough_layered(freq, sb, rq, pi.sigma, pi.thickness, rqi);
            const smooth = calculate_Zrough_layered(freq, sb, 0, pi.sigma, pi.thickness, 0);
            z = { re: rough.re - smooth.re, im: rough.im - smooth.im };
            cache.set(key, z);
        }
        return z;
    };
    // Later rects first, as in buildFaceZs.
    return (x, y, orient) => {
        for (let ri = rects.length - 1; ri >= 0; ri--) {
            const r = rects[ri];
            let face = null;
            if (r.shape) {
                if (Math.abs(shapeSignedDist(r.shape, x, y)) > tol) continue;
                face = r.shape.faces ? shapeFaceAt(r.shape, x, y).face : 'all';
            } else {
                if (x < r.xmin - tol || x > r.xmax + tol || y < r.ymin - tol || y > r.ymax + tol) continue;
                if (orient === 'h') {
                    if (Math.abs(y - r.ymax) < tol) face = 'top';
                    else if (Math.abs(y - r.ymin) < tol) face = 'bottom';
                } else if (Math.abs(x - r.xmin) < tol || Math.abs(x - r.xmax) < tol) {
                    face = 'sides';
                }
                if (!face) continue;
            }
            const pi = roles[ri] && roles[ri].platingIface;
            if (!pi) return null;
            if (pi.all || pi[face]) return dzOf(pi, pi.rq, pi.rq_interface);
            const rqB = pi.rqBulk ?? solver.rq ?? 0;
            return rqB > 0 ? dzOf(pi, rqB, pi.rqIfaceOwn ?? rqB) : null;
        }
        return null;
    };
}

function buildSurfaceGroups(solver, mesh, fm, condRect, baseMask, freq, cache = null) {
    const { nodes, edges, nEdges } = mesh;
    const rects = condRect.rects || [];
    const tol = platingTol(condRect);
    const { Zbare, zForFace, zAt } = makePlatingZs(solver, condRect, freq);
    // 4 slots, not 3: shaped conductors add 'all' (one continuous curved surface).
    const FACES = ['top', 'bottom', 'sides', 'all'];
    const NFACE = FACES.length;

    // Geometric classification: loss edge → (rectIndex, face) or bare (−1).
    // Frequency-INVARIANT, so it's cached per (mesh, fm, baseMask); only the
    // Zs values (and thus the grouping) are re-evaluated per frequency.
    let edgeFace = (cache && cache.clsMesh === mesh && cache.clsFm === fm &&
                    cache.clsMask === baseMask) ? cache.edgeFace : null;
    if (!edgeFace) {
        edgeFace = new Int32Array(nEdges).fill(-1);
        for (let e = 0; e < nEdges; e++) {
            if (!baseMask[e]) continue;
            if (!(fm.isCondEdge && fm.isCondEdge[e])) continue;   // grounded walls → bare
            const n0 = edges[2 * e], n1 = edges[2 * e + 1];
            const x0 = nodes[2 * n0], y0 = nodes[2 * n0 + 1];
            const x1 = nodes[2 * n1], y1 = nodes[2 * n1 + 1];
            for (let ri = rects.length - 1; ri >= 0; ri--) {
                const r = rects[ri];
                if (r.shape) {
                    // Both endpoints on the curved boundary => a surface edge. There is
                    // only one face, so no orientation test. A polygon names its faces
                    // per edge.
                    if (Math.abs(shapeSignedDist(r.shape, x0, y0)) > tol) continue;
                    if (Math.abs(shapeSignedDist(r.shape, x1, y1)) > tol) continue;
                    const face = r.shape.faces ? FACES.indexOf(shapeFaceAt(r.shape, (x0 + x1) / 2, (y0 + y1) / 2).face) : 3;
                    edgeFace[e] = ri * NFACE + (face >= 0 ? face : 3);
                    break;
                }
                if (x0 < r.xmin - tol || x0 > r.xmax + tol || x1 < r.xmin - tol || x1 > r.xmax + tol) continue;
                if (y0 < r.ymin - tol || y0 > r.ymax + tol || y1 < r.ymin - tol || y1 > r.ymax + tol) continue;
                let face = -1;
                if (Math.abs(y0 - r.ymax) < tol && Math.abs(y1 - r.ymax) < tol) face = 0;         // top
                else if (Math.abs(y0 - r.ymin) < tol && Math.abs(y1 - r.ymin) < tol) face = 1;    // bottom
                else if ((Math.abs(x0 - r.xmin) < tol && Math.abs(x1 - r.xmin) < tol) ||
                         (Math.abs(x0 - r.xmax) < tol && Math.abs(x1 - r.xmax) < tol)) face = 2;  // sides
                if (face < 0) continue;
                edgeFace[e] = ri * NFACE + face;
                break;
            }
        }
        if (cache) { cache.clsMesh = mesh; cache.clsFm = fm; cache.clsMask = baseMask; cache.edgeFace = edgeFace; }
    }

    // Groups are keyed by surface impedance and by the slab thickness the
    // reactance saturates on (per conductor), so the internal inductance can take
    // its finite-thickness factor per group. Bare wall edges (fid < 0) belong to
    // the PEC walls, semi-infinite here.
    // A conductor of its own metal also keys on its bulk sigma: the loss routines are
    // evaluated at the sigma of the group they integrate.
    const roles = condRect.rectRoles || [];
    const keyOf = (z, d, sg) => `${z.re.toExponential(6)}|${z.im.toExponential(6)}|${d}|${sg}`;
    const groupIdx = new Map();
    const groupZ = [], groupD = [], groupSigma = [];
    const edgeGroup = new Int32Array(nEdges).fill(-1);
    for (let e = 0; e < nEdges; e++) {
        if (!baseMask[e]) continue;
        const fid = edgeFace[e];
        // Position-aware Zs (zAt): the thick-corner / top-only wrap regions get the
        // single-layer plating impedance, resolved at the edge midpoint. 'all'
        // (shaped) faces have no wrap geometry, zAt falls through to zForFace.
        const n0 = edges[2 * e], n1 = edges[2 * e + 1];
        const ri = fid < 0 ? -1 : (fid / NFACE) | 0;
        const z = fid < 0 ? Zbare
            : zAt(ri, FACES[fid % NFACE],
                  (nodes[2 * n0] + nodes[2 * n1]) / 2, (nodes[2 * n0 + 1] + nodes[2 * n1 + 1]) / 2);
        const d = ri < 0 ? Infinity : slabThickness(rects[ri], roles[ri]);
        const sg = (ri >= 0 && roles[ri] && roles[ri].sigma) || null;
        const k = keyOf(z, d, sg);
        let gi = groupIdx.get(k);
        if (gi === undefined) { gi = groupZ.length; groupIdx.set(k, gi); groupZ.push(z); groupD.push(d); groupSigma.push(sg); }
        edgeGroup[e] = gi;
    }
    const groups = groupZ.map((z, gi) => {
        const mask = new Uint8Array(nEdges);
        for (let e = 0; e < nEdges; e++) if (edgeGroup[e] === gi) mask[e] = 1;
        return { Zs: z, mask, slab: groupD[gi], sigma: groupSigma[gi] };
    });
    return { uniform: groups.length <= 1, groups };
}

// Per-triangle electrostatic energy eps*int(|grad phi|^2), the fallback refinement
// metric when perElementKelly degenerates. It refines where the field is strong, not
// where the discretization error is.
function perElementEnergy(phi, mesh, epsMap) {
    const { nodes, tris, nTris, triEdges } = mesh;
    const m = new Float64Array(nTris);
    const lp = new Float64Array(6);
    const Sz = new Float64Array(36);
    for (let t = 0; t < nTris; t++) {
        const v0 = tris[3 * t], v1 = tris[3 * t + 1], v2 = tris[3 * t + 2];
        triP2Stiffness(nodes, v0, v1, v2, Sz);
        lp[0] = phi.phiVertex[v0]; lp[1] = phi.phiVertex[v1]; lp[2] = phi.phiVertex[v2];
        lp[3] = phi.phiEdge[triEdges[3 * t]]; lp[4] = phi.phiEdge[triEdges[3 * t + 1]]; lp[5] = phi.phiEdge[triEdges[3 * t + 2]];
        let e = 0;
        for (let li = 0; li < 6; li++) for (let lj = 0; lj < 6; lj++) e += Sz[li * 6 + lj] * lp[li] * lp[lj];
        m[t] = epsMap[t].re * Math.abs(e);
    }
    return m;
}

// Per-triangle Kelly (flux-jump) error indicator for the P2 static solve:
//   η_T² = Σ_{edges e of T} w_e · h_e · ∫_e [[ε ∂φ/∂n]]² ds
// The exact solution has a continuous normal flux ε∂φ/∂n across element interfaces, so
// the discrete jump measures the local discretization error. Interior
// edges split the contribution between their two triangles (w = 0.5). Edges
// whose midpoint DOF is constrained (fm.edgeNodeF < 0: conductor surfaces and
// interiors, PEC walls) are skipped because the flux jump at a Dirichlet
// surface is the physical surface charge, not an error.
// cplx = { phiIm, epsRe(t), epsIm(t) }: phi is the real part of a complex potential under
// a complex permittivity (conductive dielectrics), the jump is that of the complex flux.
function perElementKelly(phi, mesh, epsMap, fm, cplx = null) {
    const { nodes, tris, triEdges, edges, nTris, nEdges } = mesh;
    const { phiVertex, phiEdge } = phi;
    const edgeVerts = [[0, 1], [1, 2], [2, 0]];

    // edge → adjacent triangles
    const edgeT = new Int32Array(2 * nEdges).fill(-1);
    for (let t = 0; t < nTris; t++)
        for (let k = 0; k < 3; k++) {
            const e = triEdges[3 * t + k];
            if (edgeT[2 * e] < 0) edgeT[2 * e] = t; else edgeT[2 * e + 1] = t;
        }

    // Per-triangle barycentric coefficients, computed once (gradAt is called up to
    // 4× per edge below).
    const coeffs = new Array(nTris);
    const coeffOf = t => coeffs[t] ??
        (coeffs[t] = triCoefficients(nodes, tris[3 * t], tris[3 * t + 1], tris[3 * t + 2]).coeff);

    // ∇φ of triangle t's P2 solution at (x, y)
    const gradAt = (t, x, y, phiVertex = phi.phiVertex, phiEdge = phi.phiEdge) => {
        const coeff = coeffOf(t);
        let gx = 0, gy = 0;
        for (let k = 0; k < 3; k++) {
            const p = phiVertex[tris[3 * t + k]];
            if (p !== 0) { const g = lvGrad(coeff, k, x, y); gx += p * g[0]; gy += p * g[1]; }
        }
        for (let k = 0; k < 3; k++) {
            const p = phiEdge[triEdges[3 * t + k]];
            if (p !== 0) {
                const [i, j] = edgeVerts[k];
                const g = leGrad(coeff, i, j, x, y); gx += p * g[0]; gy += p * g[1];
            }
        }
        return [gx, gy];
    };

    // 2-point Gauss on the edge (P2, the normal flux is linear along the edge, so this
    // integrates J^2 exactly on straight edges).
    const GP = [0.5 - 0.5 / Math.sqrt(3), 0.5 + 0.5 / Math.sqrt(3)];
    const m = new Float64Array(nTris);
    for (let e = 0; e < nEdges; e++) {
        if (fm.edgeNodeF[e] < 0) continue;           // Dirichlet-constrained: physical flux, skip
        const t1 = edgeT[2 * e], t2 = edgeT[2 * e + 1];
        if (t1 < 0) continue;
        const n0 = edges[2 * e], n1 = edges[2 * e + 1];
        const x0 = nodes[2 * n0], y0 = nodes[2 * n0 + 1];
        const ex = nodes[2 * n1] - x0, ey = nodes[2 * n1 + 1] - y0;
        const h = Math.hypot(ex, ey);
        if (!(h > 0)) continue;
        const nxu = ey / h, nyu = -ex / h;           // unit normal (orientation cancels in J²)
        let I = 0;
        if (cplx) {
            const { phiIm, epsRe, epsIm } = cplx;
            const flux = (t, x, y) => {
                const g = gradAt(t, x, y), h = gradAt(t, x, y, phiIm.phiVertex, phiIm.phiEdge);
                const gn = g[0] * nxu + g[1] * nyu, hn = h[0] * nxu + h[1] * nyu;
                const a = epsRe(t), b = epsIm(t);
                return [a * gn - b * hn, a * hn + b * gn];
            };
            for (const s of GP) {
                const x = x0 + s * ex, y = y0 + s * ey;
                const f1 = flux(t1, x, y);
                let Jr = f1[0], Ji = f1[1];
                if (t2 >= 0) { const f2 = flux(t2, x, y); Jr -= f2[0]; Ji -= f2[1]; }
                I += 0.5 * (Jr * Jr + Ji * Ji);
            }
            const eta2 = h * h * I;
            if (t2 >= 0) { m[t1] += 0.5 * eta2; m[t2] += 0.5 * eta2; }
            else m[t1] += eta2;
            continue;
        }
        const e1 = epsMap ? epsMap[t1].re : 1;
        const e2 = (t2 >= 0 && epsMap) ? epsMap[t2].re : 1;
        for (const s of GP) {
            const x = x0 + s * ex, y = y0 + s * ey;
            const g1 = gradAt(t1, x, y);
            let J = e1 * (g1[0] * nxu + g1[1] * nyu);
            if (t2 >= 0) {
                const g2 = gradAt(t2, x, y);
                J -= e2 * (g2[0] * nxu + g2[1] * nyu);
            }
            I += 0.5 * J * J;                        // Gauss weights ½ each
        }
        const eta2 = h * h * I;                      // h_e · ∫ J² ds
        if (t2 >= 0) { m[t1] += 0.5 * eta2; m[t2] += 0.5 * eta2; }
        else m[t1] += eta2;
    }
    return m;
}

// Full-wave eigenmode at frequency f via the Lee-Jin eigensolve. Robust mode
// selection: among physical modes (γ²<0, eps not near cutoff), pick the one with
// the HIGHEST overlap to the static drive (the static field is the quasi-TEM shape) —
// reliable even when several modes cluster at eps ≈ ε_r (homogeneous/stripline fills).
// Returns { eps, vRe, vIm, g2Re, g2Im } for the chosen mode, or null.
// Throws on assembly/eigensolver failure (callers catch and surface a warning);
// returns null when the eigensolve converged but no quasi-TEM candidate passed
// the physicality gates.
function fullwaveMode(ctx, mesh, fm, abc, condRect, epsMap, f, phiEps, eps_static, cache = null, pickOpts = {}) {
    const k2 = (2 * Math.PI * f / c0) ** 2;
    // pickOpts.epsShift: eps_eff the shift-invert is centred on and the tie-break
    // reference (default the static eps_eff, the caller's shift ladder moves it toward
    // max eps_r when the quasi-TEM has dispersed far above the static value).
    // pickOpts.nev: eigenpairs requested (default 8).
    const epsRef = pickOpts.epsShift ?? eps_static;
    // The system is affine in k² with the ABC term linear in k₀, so the expensive
    // quadrature assembly is done ONCE per (mesh, fm, epsMap, abc) as a
    // decomposition A0 + k²·A1 + j·k0·Ar and combined per frequency in O(nnz).
    // The cache self-validates on object identity (a refinement pass or a causal
    // epsMap rebuild changes the objects → clean recompute).
    // The pencil is assembled in the tree-cotree gauge (buildTriGauge): the gradient
    // part of e_t is an explicit nodal variable, so the O(k^2) terms the quasi-TEM lives
    // on never sit inside the roundoff of the 1/h^2 curl-curl entries. Without it the
    // solve on a finely graded mesh returned nothing below ~200 MHz (the true mode's
    // Ritz residual at the gate) and fell back from LDL^T to LU at every frequency.
    // A rebuilt material map (the causal model re-tags the same layout with new
    // values at every frequency) keeps the decomposition and only changes the
    // per-class permittivities it is combined with (decompositionClassEps).
    let dec = null, gauge, classEps = null;
    const abcKey = JSON.stringify(abc);
    if (cache && cache.dec && cache.mesh === mesh && cache.fm === fm && cache.abcKey === abcKey) {
        classEps = cache.epsMap === epsMap ? cache.classEps : decompositionClassEps(cache.dec, epsMap);
        if (classEps) { dec = cache.dec; gauge = cache.gauge; cache.epsMap = epsMap; cache.classEps = classEps; }
    }
    if (!dec) {
        gauge = (cache && cache.mesh === mesh && cache.fm === fm && cache.gauge)
            ? cache.gauge : buildTriGauge(mesh, fm);
        dec = assembleTriFEMDecomposed(mesh, fm, epsMap, abc, condRect, gauge);
        classEps = dec.classes;
        if (cache) {
            cache.mesh = mesh; cache.fm = fm; cache.epsMap = epsMap; cache.classEps = classEps;
            cache.abcKey = abcKey; cache.dec = dec; cache.gauge = gauge;
        }
    }
    const fem = femFromDecomposition(dec, k2, classEps);
    if (!fem) return null;
    const N = fem.N;
    // Seed the Arnoldi from the static-field projection (the quasi-TEM shape), in the
    // gauged layout. The mode-pick below overlaps every candidate against the same
    // static drive in the original layout (staticSeed).
    const staticSeed = staticToEdgeDofs(phiEps, mesh, fm);
    const seed = gaugeSeed(gauge, phiEps, mesh, fm);
    // Request enough eigenpairs that the quasi-TEM is in the returned set even when it has
    // DISPERSED away from the shift. Shift-invert is centered on -k2·eps_static, so the
    // solver returns the `nev` modes nearest that shift. At high frequency on an inhomogeneous
    // line the quasi-TEM ε_eff disperses well ABOVE eps_static (e.g. a wide GCPW at 40 GHz:
    // eps_static 3.6 but the quasi-TEM has risen to ~5), so with too small an `nev` the only
    // modes near the shift are spurious/lower ones and the pick mode-hops to a wrong, lower ε.
    // nev=8 keeps the dispersed quasi-TEM in the candidate set; the overlap-with-static-drive
    // selection below then picks it (it carries the highest overlap, ~0.7, vs ~0.6 for the
    // spurious neighbours). (Was 4, which mode-hopped a wide-GCPW case at 40 GHz to ε≈2.7.)
    // For the radiating-ABC pick path ncv is already floored at 20 (the non-Hermitian matrix
    // needs the wider Krylov subspace), so raising nev 4→8 there costs nothing — the same
    // 20-vector subspace, just more Ritz pairs extracted. The closed 'pmc' assembly
    // (refinement metric, enclosed structures) pays the modest ncv 9→17.
    const hasRadiatingAbc = abc && Object.values(abc).some(v => v === true);
    // Clamp nev to the problem size (a tiny mesh can have N ≤ 8).
    const nev = Math.max(1, Math.min(pickOpts.nev ?? 8, N - 1));
    const ncv = Math.min(hasRadiatingAbc ? Math.max(2 * nev + 1, 20) : 2 * nev + 1, N - 1);
    // Absolute ceiling (mirrors the FDM "Problem too large" guard): refuse a solve that
    // would overrun the eigensolver heap with a clear error rather than an opaque abort().
    // The triangle budget keeps normal solves well under this; this backstops misuse.
    const solveBytes = eigenSolveBytes(N, fem, GAUGED_NNZ_SCALE);
    if (cache) cache.solveBytes = solveBytes;
    if (globalThis.__EIG_BYTES__) globalThis.__EIG_BYTES__.push([mesh.nTris, solveBytes]);
    if (solveBytes > MAX_SOLVE_BYTES)
        throw new Error(`Problem too large for the full-wave solver (~${(solveBytes / 1e9).toFixed(1)} GB). Reduce Max Nodes or the domain/frequency.`);
    // solveGeneralized throws on solver failure (negative return code) — let it
    // propagate so the caller can warn. nconv === 0 (nothing converged) → null.
    // The shift sits a little off epsRef. A sweep guesses epsRef from a neighbouring
    // anchor, which at low frequency or at an already solved frequency is the
    // eigenvalue itself to 1e-6 or better: A - sigma*B is then numerically singular,
    // the unpivoted LDL^T fails its probe and the solve falls back to a pivoted LU at
    // about five times the cost. At 1e-3 the wanted eigenvalue is still by far the
    // nearest, so the Arnoldi converges as fast.
    const res = ctx.helpers.solveGeneralized(N, fem.csrA, fem.csrB, [-k2 * epsRef * (1 + 1e-3), 0], nev, ncv, seed);
    if (!res || res.nconv <= 0) return null;
    // Pick the quasi-TEM mode by overlap with the static drive (the static field IS the
    // quasi-TEM shape), with a tie-break by proximity to eps_static. A loose eps gate drops
    // near-cutoff / continuum modes (eps ≪ eps_static) that can score a deceptively high
    // overlap. Collect every physical candidate, then select.
    // Physical upper bound for a guided quasi-TEM mode: its phase velocity cannot be slower
    // than light in the densest dielectric, so ε_eff ≤ max(ε_r). A mode above that is a
    // spurious discrete-FEM eigenvector (same rule solveModes uses to classify spurious). This
    // gate matters specifically with the larger nev needed to catch the dispersed quasi-TEM:
    // the wider candidate set can surface a spurious high-ε mode with deceptively high overlap
    // (e.g. a near-degenerate broadside stripline produced ε≈15 with εr≤6) that would otherwise
    // win the pick. The 1.01 slack mirrors solveModes.
    let epsRMax = 1;
    for (let t = 0; t < epsMap.length; t++) if (epsMap[t].re > epsRMax) epsRMax = epsMap[t].re;
    const cands = [];
    globalThis.__TRI_DEBUG__ && console.log(`    eigen nev=${nev} nconv=${res.nconv} abc=${JSON.stringify(abc)} `
        + `shift=${epsRef.toFixed(3)} eps=[${Array.from(res.evalsRe.slice(0, res.nconv)).map(v => (-v / k2).toFixed(3)).join(', ')}]`);
    for (let i = 0; i < res.nconv; i++) {
        if (res.evalsRe[i] >= 0) continue;                 // physical: γ² < 0
        const epsMode = -res.evalsRe[i] / k2;
        if (epsMode < 0.5 * eps_static) continue;          // drop near-cutoff / lateral-continuum modes
        if (epsMode > epsRMax * 1.01) continue;            // drop spurious super-dense modes (ε_eff > max εr)
        const vR = gaugeExpand(gauge, res.evecsRe.subarray(i * N, (i + 1) * N));
        const vI = gaugeExpand(gauge, res.evecsIm.subarray(i * N, (i + 1) * N));
        // Complex overlap: with radiating walls the eigenvector is complex with an
        // arbitrary phase, and its real part alone changes shape with that phase.
        let dotR = 0, dotI = 0, nS = 0, nV = 0;
        for (let k = 0; k < fm.nFreeTransverse; k++) {
            dotR += staticSeed[k] * vR[k]; dotI += staticSeed[k] * vI[k];
            nS += staticSeed[k] ** 2; nV += vR[k] ** 2 + vI[k] ** 2;
        }
        const ovl = nS > 0 && nV > 0 ? Math.hypot(dotR, dotI) / Math.sqrt(nS * nV) : 0;
        globalThis.__TRI_DEBUG__ && console.log(`    cand ${i}: eps=${epsMode.toFixed(4)} ovl=${ovl.toFixed(3)} (shift ${epsRef.toFixed(4)})`);
        if (ovl > 0.3) cands.push({ i, eps: epsMode, ovl, vR });   // require overlap > 0.3
    }
    if (!cands.length) return null;
    // Among the overlap-COMPETITIVE candidates (within 0.05 of the best overlap), pick the one
    // CLOSEST to eps_static. The quasi-TEM disperses smoothly from eps_static, so it stays near
    // it, whereas a box/cavity resonance can transiently MATCH the overlap (a near-tie) while
    // sitting far from eps_static. Pure max-overlap then coin-flips between them right at the
    // crossing — so the reported eps jumps to the resonance depending on the mesh. The tie-break
    // tracks the quasi-TEM robustly, and reduces to max-overlap whenever there is no tie.
    const maxOvl = Math.max(...cands.map(c => c.ovl));
    const competitive = cands.filter(c => c.ovl >= maxOvl - 0.05);
    let pick = competitive[0];
    for (const c of competitive) if (Math.abs(c.eps - epsRef) < Math.abs(pick.eps - epsRef)) pick = c;
    const bestIdx = pick.i, bestEps = pick.eps, bestOvl = pick.ovl;
    // Ambiguity: a competitive runner-up carries comparable overlap but a very different ε
    // (near-degenerate modes). The pick is now robust, but the closeness is still worth flagging.
    const runner = cands.filter(c => c.i !== bestIdx).sort((a, b) => b.ovl - a.ovl)[0] || { ovl: 0, eps: bestEps };
    const altOvl = runner.ovl, altEps = runner.eps;
    // Ambiguity: a runner-up mode carries comparable overlap with the static drive but a
    // very different ε. That means the quasi-TEM has fragmented across degenerate modes
    // (inhomogeneous fill, esp. two-ground / differential geometries) and the single-mode
    // pick is unreliable — the eigenvalue is one fragment, not the true quasi-TEM ε. See
    // the broadside-stripline open-side case. Distinct from a clean near-degenerate pair
    // that AGREES on ε (e.g. embedded microstrip), which is harmless.
    const ambiguous = altOvl >= 0.4 && altOvl >= 0.6 * bestOvl
        && Math.abs(altEps - bestEps) / Math.max(bestEps, 1e-9) >= 0.02;
    return {
        eps: -res.evalsRe[bestIdx] / k2,
        vRe: pick.vR,
        vIm: gaugeExpand(gauge, res.evecsIm.subarray(bestIdx * N, (bestIdx + 1) * N)),
        g2Re: res.evalsRe[bestIdx], g2Im: res.evalsIm[bestIdx],
        ambiguous, bestOvl, altOvl, bestEps, altEps,
        lossFill: classLossFill(dec, k2, classEps, res, bestIdx, N),
    };
}

// Loss filling factors of eigenpair i of res: per material class, the imaginary part of
// eps_eff per unit imaginary part of the class permittivity (the eigenvalue sensitivity,
// in the layout of the decomposition), with a triangle of each class.
function classLossFill(dec, k2, classEps, res, i, N) {
    const d = eigenEpsSensitivity(dec, k2, classEps, res.evalsRe[i], res.evalsIm[i],
        res.evecsRe.subarray(i * N, (i + 1) * N), res.evecsIm.subarray(i * N, (i + 1) * N));
    return { q: d.map(v => -v.re / k2), tri: classTriangles(dec) };
}

// Straight voltage path of a static drive w: from the conductor node at the largest
// |w| nearest a grounded edge (w = 0 on a conductor, a PEC wall or an electric symmetry
// plane) to the nearest point of that edge. Of the nodes at about that distance the
// one on the symmetry plane is taken, else the middle one. Returns [x0, y0, x1, y1],
// or null without a ground.
function voltagePath(mesh, fm, w, condRect) {
    const { nodes, edges, nEdges, nNodes } = mesh;
    const { nodeF } = fm, pv = w.phiVertex;
    let wMax = 0;
    for (let n = 0; n < nNodes; n++) if (nodeF[n] < 0 && Math.abs(pv[n]) > wMax) wMax = Math.abs(pv[n]);
    if (!(wMax > 0)) return null;
    const gnd = [];
    for (let e = 0; e < nEdges; e++) {
        const a = edges[2 * e], b = edges[2 * e + 1];
        if (nodeF[a] < 0 && nodeF[b] < 0 && Math.abs(pv[a]) < 1e-9 * wMax && Math.abs(pv[b]) < 1e-9 * wMax && Math.abs(w.phiEdge[e]) < 1e-9 * wMax) gnd.push(a, b);
    }
    if (!gnd.length) return null;
    // Nearest point of the grounded edges to (x, y).
    const nearest = (x, y) => {
        let best = Infinity, bx = 0, by = 0;
        for (let k = 0; k < gnd.length; k += 2) {
            const ax = nodes[2 * gnd[k]], ay = nodes[2 * gnd[k] + 1], dx = nodes[2 * gnd[k + 1]] - ax, dy = nodes[2 * gnd[k + 1] + 1] - ay;
            const t = Math.max(0, Math.min(1, ((x - ax) * dx + (y - ay) * dy) / (dx * dx + dy * dy)));
            const px = ax + t * dx, py = ay + t * dy, d = Math.hypot(x - px, y - py);
            if (d < best) { best = d; bx = px; by = py; }
        }
        return [best, bx, by];
    };
    const cand = [];
    let dMin = Infinity;
    for (let n = 0; n < nNodes; n++) {
        if (nodeF[n] >= 0 || Math.abs(pv[n]) < 0.999 * wMax) continue;
        const [d, bx, by] = nearest(nodes[2 * n], nodes[2 * n + 1]);
        cand.push([d, nodes[2 * n], nodes[2 * n + 1], bx, by]);
        if (d < dMin) dMin = d;
    }
    const near = cand.filter(c => c[0] <= 1.001 * dMin);
    if (!near.length || !(dMin > 0)) return null;
    const symX = condRect.symmetry > 1 ? condRect.xmin_domain : null;
    let pick = symX !== null ? near.find(c => Math.abs(c[1] - symX) < 1e-9 * dMin && Math.abs(c[3] - symX) < 1e-9 * dMin) : null;
    if (!pick) {
        const cx = near.reduce((a, c) => a + c[1], 0) / near.length, cy = near.reduce((a, c) => a + c[2], 0) / near.length;
        pick = near.reduce((a, c) => Math.hypot(c[1] - cx, c[2] - cy) < Math.hypot(a[1] - cx, a[2] - cy) ? c : a);
    }
    return pick.slice(1);
}

// Impedance of an eigenmode against the static drive w (potential 1 on the driven
// conductors, 0 on the grounds), in ohm up to the symmetry factor of the domain.
// 'pi', power-current: 2 P / |I|^2. P is the quadratic form of the transverse block of
// the pencil, et^H (Wtt et + Dzt^T ez), and I the reaction of the longitudinal equation
// on the conductor nodes, tested with w: int grad w . (et + grad ez) - k^2 int eps w ez.
// Neither integrates a field on the conductor surface.
// 'pv', power-voltage: |V|^2 / (2 P), V the integral of Et along `path`.
// 'vi', voltage-current: |V| / |I|, the geometric mean of the two.
// Returns { pi, pv, vi }, pv and vi NaN without a path or with one that leaves the mesh.
function modeImpedance(mesh, fm, fw, f, w, epsMap, path) {
    const { nodes, tris, triEdges, triSigns, nTris } = mesh;
    const { edgeF, faceF, nodeF, edgeNodeF } = fm;
    const { lzOff, lzEdgeMidOff } = getLzOffsets(fm);
    const k2 = (2 * Math.PI * f / c0) ** 2, beta = Math.sqrt(-fw.g2Re), omu = 2 * Math.PI * f * MU0;
    const etR = new Float64Array(8), etI = new Float64Array(8), ezR = new Float64Array(6), ezI = new Float64Array(6);
    const wl = new Float64Array(6);
    const vRe = fw.vRe, vIm = fw.vIm;
    let pt = 0, rRe = 0, rIm = 0;
    for (let t = 0; t < nTris; t++) {
        if (faceF[2 * t] < 0) continue;
        const v0 = tris[3 * t], v1 = tris[3 * t + 1], v2 = tris[3 * t + 2];
        for (let k = 0; k < 3; k++) {
            const e = triEdges[3 * t + k], g1 = edgeF[2 * e], g2 = edgeF[2 * e + 1], sg = triSigns[3 * t + k];
            etR[k] = g1 >= 0 ? sg * vRe[g1] : 0; etI[k] = g1 >= 0 ? sg * vIm[g1] : 0;
            etR[k + 4] = g2 >= 0 ? vRe[g2] : 0; etI[k + 4] = g2 >= 0 ? vIm[g2] : 0;
            const nf = nodeF[tris[3 * t + k]], enf = edgeNodeF[e];
            ezR[k] = nf >= 0 ? vRe[lzOff + nf] : 0; ezI[k] = nf >= 0 ? vIm[lzOff + nf] : 0;
            ezR[k + 3] = enf >= 0 ? vRe[lzEdgeMidOff + enf] : 0; ezI[k + 3] = enf >= 0 ? vIm[lzEdgeMidOff + enf] : 0;
            wl[k] = w.phiVertex[tris[3 * t + k]]; wl[k + 3] = w.phiEdge[e];
        }
        const f1 = faceF[2 * t], f2 = faceF[2 * t + 1];
        etR[3] = f1 >= 0 ? vRe[f1] : 0; etI[3] = f1 >= 0 ? vIm[f1] : 0;
        etR[7] = f2 >= 0 ? vRe[f2] : 0; etI[7] = f2 >= 0 ? vIm[f2] : 0;
        // Unit permittivity: BttRe is the full transverse mass, Dzz2Re the nodal mass.
        const m = computeTriP2Matrices(nodes, v0, v1, v2, 1, 0);
        for (let i = 0; i < 8; i++) {
            let sr = 0, si = 0;
            for (let j = 0; j < 8; j++) { const a = m.BttRe[i * 8 + j]; sr += a * etR[j]; si += a * etI[j]; }
            for (let j = 0; j < 6; j++) { const a = m.Dzt[j * 8 + i]; sr += a * ezR[j]; si += a * ezI[j]; }
            pt += etR[i] * sr + etI[i] * si;
        }
        const ke = k2 * epsMap[t].re;
        for (let i = 0; i < 6; i++) {
            if (wl[i] === 0) continue;
            let sr = 0, si = 0;
            for (let j = 0; j < 8; j++) { const a = m.Dzt[i * 8 + j]; sr += a * etR[j]; si += a * etI[j]; }
            for (let j = 0; j < 6; j++) { const a = m.Dzz1[i * 6 + j] - ke * m.Dzz2Re[i * 6 + j]; sr += a * ezR[j]; si += a * ezI[j]; }
            rRe += wl[i] * sr; rIm += wl[i] * si;
        }
    }
    const zpi = omu * pt / (beta * (rRe * rRe + rIm * rIm));
    const out = { pi: zpi, pv: NaN, vi: NaN };
    if (!path) return out;
    // Midpoint rule along the path, the ends pulled in off the conductor faces.
    const { locate } = buildLocator(mesh);
    const [x0, y0, x1, y1] = path, n = 200;
    let vr = 0, vi = 0;
    for (let k = 0; k < n; k++) {
        const u = (k + 0.5) / n, x = x0 + (x1 - x0) * u, y = y0 + (y1 - y0) * u;
        let t = locate(x, y);
        // On a domain edge (symmetry plane) the point is located just inside.
        if (t < 0) t = locate(x + 1e-9 * Math.hypot(x1 - x0, y1 - y0), y);
        if (t < 0 || faceF[2 * t] < 0) return out;
        const e = evalFieldsAtPoint(t, x, y, mesh, fm, vRe, vIm);
        vr += e.exr * (x1 - x0) + e.eyr * (y1 - y0); vi += e.exi * (x1 - x0) + e.eyi * (y1 - y0);
    }
    out.pv = (vr * vr + vi * vi) / (n * n) * omu / (beta * pt);
    out.vi = Math.sqrt(out.pv * zpi);
    return out;
}

// Imaginary part of eps_eff of a mode with the loss filling factors `fill` on lossMap,
// conduction (at omega) included.
function lossEps(fill, lossMap, omega) {
    let e = 0;
    for (let c = 0; c < fill.q.length; c++) {
        const l = lossMap[fill.tri[c]];
        e += fill.q[c] * (l.re + (l.sigma || 0) / (omega * eps0));
    }
    return e;
}

// Rectangular waveguide
//
// A hollow guide has no driven conductor, so there is no static solve to seed the Arnoldi
// from, no eps_eff_static to centre the shift on, and no quasi-TEM mode to overlap
// against. What replaces all three is the analytic cutoff wavenumber: kc is purely
// geometric, so the target eigenvalue γ² = kc² - k0²*eps_r is known before the solve. A
// shift placed exactly there converges in a handful of Arnoldi steps and cannot mode-hop.

// Largest real permittivity on the mesh.
// Triangles of the dielectric connected to a radiating wall (abc: { left, right, top,
// bottom }) without crossing metal, as a 0/1 mask. A region closed off by a conductor
// (the inside of a coax shield) is not part of it.
function openRegionMask(mesh, abc) {
    const { nodes, tris, nTris, triEdges } = mesh;
    const { regionOf, condRegion } = buildTriRegions(mesh);
    let x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (let i = 0; i < nodes.length; i += 2) {
        x0 = Math.min(x0, nodes[i]); x1 = Math.max(x1, nodes[i]);
        y0 = Math.min(y0, nodes[i + 1]); y1 = Math.max(y1, nodes[i + 1]);
    }
    const tol = 1e-9 * Math.max(x1 - x0, y1 - y0);
    const onWall = v => {
        const x = nodes[2 * v], y = nodes[2 * v + 1];
        return (abc.left && x - x0 < tol) || (abc.right && x1 - x < tol)
            || (abc.bottom && y - y0 < tol) || (abc.top && y1 - y < tol);
    };
    const edgeTris = new Int32Array(2 * mesh.nEdges).fill(-1);
    for (let t = 0; t < nTris; t++) {
        for (let a = 0; a < 3; a++) {
            const e = triEdges[3 * t + a];
            edgeTris[2 * e + (edgeTris[2 * e] < 0 ? 0 : 1)] = t;
        }
    }
    const mask = new Uint8Array(nTris), stack = [];
    for (let t = 0; t < nTris; t++) {
        if (regionOf[t] === condRegion) continue;
        for (let a = 0; a < 3; a++) {
            if (onWall(tris[3 * t + a]) && onWall(tris[3 * t + (a + 1) % 3])) { mask[t] = 1; stack.push(t); break; }
        }
    }
    while (stack.length) {
        const t = stack.pop();
        for (let a = 0; a < 3; a++) {
            const e = triEdges[3 * t + a];
            for (const u of [edgeTris[2 * e], edgeTris[2 * e + 1]]) {
                if (u >= 0 && !mask[u] && regionOf[u] !== condRegion) { mask[u] = 1; stack.push(u); }
            }
        }
    }
    return mask;
}

// Fraction of a mode's transverse field energy (the integral of |e_t|^2, edge-midpoint
// rule) in the triangles of mask.
function maskedEnergyFraction(mesh, fm, vRe, vIm, mask) {
    const { nodes, tris, nTris } = mesh;
    let inMask = 0, total = 0;
    for (let t = 0; t < nTris; t++) {
        const v = [tris[3 * t], tris[3 * t + 1], tris[3 * t + 2]];
        const area = Math.abs((nodes[2 * v[1]] - nodes[2 * v[0]]) * (nodes[2 * v[2] + 1] - nodes[2 * v[0] + 1])
            - (nodes[2 * v[2]] - nodes[2 * v[0]]) * (nodes[2 * v[1] + 1] - nodes[2 * v[0] + 1])) / 2;
        let w = 0;
        for (let a = 0; a < 3; a++) {
            const b = (a + 1) % 3;
            const f = evalFieldsAtPoint(t, (nodes[2 * v[a]] + nodes[2 * v[b]]) / 2,
                (nodes[2 * v[a] + 1] + nodes[2 * v[b] + 1]) / 2, mesh, fm, vRe, vIm);
            w += f.exr * f.exr + f.exi * f.exi + f.eyr * f.eyr + f.eyi * f.eyi;
        }
        w *= area / 3;
        total += w;
        if (mask[t]) inMask += w;
    }
    return total > 0 ? inMask / total : 0;
}

function maxEpsRe(epsMap) {
    let m = 1;
    for (let t = 0; t < epsMap.length; t++) if (epsMap[t].re > m) m = epsMap[t].re;
    return m;
}

// Loss tangent of the (homogeneous) fill, lossMap carries eps_r*tand per triangle.
function wgFillTand(mesh) {
    let t = 0;
    for (let i = 0; i < mesh.nTris; i++) {
        const e = mesh.epsMap[i].re, l = mesh.lossMap[i].re;
        if (e > 0 && l / e > t) t = l / e;
    }
    return t;
}

// Guide interior (x in [X0, X0 + a], y in [Y0, Y0 + b]) and the Zpv/Z_TE ratio of the
// sharp-cornered guide.
//
// κ = Zpv/Z_TE = 2*(extent along E)/(extent along the sinusoid) = 2*min/max, for either
// orientation: TE10 has E along y over b and varies along x over a (κ = 2b/a). TE01 has E
// along x over a and varies along y over b (κ = 2a/b).
function wgGeom(solver) {
    const { a, b } = solver;
    return { X0: -a / 2, Y0: 0, a, b, kappa: 2 * Math.min(a, b) / Math.max(a, b) };
}

// Analytic fundamental-mode field of the sharp-cornered guide, for the Arnoldi seed.
//   broad wall along x -> TE10, E = ŷ·sin(π(x−X0)/a)
//   broad wall along y -> TE01, E = x̂·sin(π(y−Y0)/b)
function wgFundamentalEfun(solver) {
    const { X0, Y0, a, b } = wgGeom(solver);
    if (a >= b) return (x) => [0, Math.sin(Math.PI * (x - X0) / a)];
    return (x, y) => [Math.sin(Math.PI * (y - Y0) / b), 0];
}

// Zpv/Z_TE of a TE mode from its field: |V|^2 / integral(|E_t|^2 dA), which follows from
// Zpv = |V|^2/(2P) and P = integral(|E_t|^2 dA)/(2 Z_TE). V is the line integral of E
// across the guide through its centre. Both centre lines are taken and their |V|^2
// added: on a symmetric guide E is normal to one of them, and a degenerate pair (square
// guide) may come out of the eigensolve rotated.
function wgKappaFromField(mesh, fm, vRe, vIm, solver) {
    const { nodes, tris, nTris } = mesh;
    const { X0, Y0, a, b } = wgGeom(solver);
    // Degree-4 six-point triangle rule.
    const A1 = 0.445948490915965, B1 = 0.108103018168070, W1 = 0.223381589678011;
    const A2 = 0.091576213509771, B2 = 0.816847572980459, W2 = 0.109951743655322;
    const rule = [[A1, A1, B1, W1], [A1, B1, A1, W1], [B1, A1, A1, W1],
                  [A2, A2, B2, W2], [A2, B2, A2, W2], [B2, A2, A2, W2]];
    let W = 0;
    for (let t = 0; t < nTris; t++) {
        if (fm.faceF && fm.faceF[2 * t] < 0) continue;
        const v = [tris[3 * t], tris[3 * t + 1], tris[3 * t + 2]];
        const x = v.map(n => nodes[2 * n]), y = v.map(n => nodes[2 * n + 1]);
        const area = Math.abs((x[1] - x[0]) * (y[2] - y[0]) - (x[2] - x[0]) * (y[1] - y[0])) / 2;
        for (const [l0, l1, l2, w] of rule) {
            const f = evalFieldsAtPoint(t, l0 * x[0] + l1 * x[1] + l2 * x[2],
                l0 * y[0] + l1 * y[1] + l2 * y[2], mesh, fm, vRe, vIm);
            W += w * area * (f.exr * f.exr + f.exi * f.exi + f.eyr * f.eyr + f.eyi * f.eyi);
        }
    }
    const { locate } = buildLocator(mesh);
    const M = 2048;
    let vyr = 0, vyi = 0, vxr = 0, vxi = 0;
    for (let i = 0; i < M; i++) {
        const u = (i + 0.5) / M;
        let px = X0 + a / 2, py = Y0 + u * b;
        let t = locate(px, py);
        if (t >= 0) {
            const f = evalFieldsAtPoint(t, px, py, mesh, fm, vRe, vIm);
            vyr += f.eyr * b / M; vyi += f.eyi * b / M;
        }
        px = X0 + u * a; py = Y0 + b / 2;
        t = locate(px, py);
        if (t >= 0) {
            const f = evalFieldsAtPoint(t, px, py, mesh, fm, vRe, vIm);
            vxr += f.exr * a / M; vxi += f.exi * a / M;
        }
    }
    return W > 0 ? (vyr * vyr + vyi * vyi + vxr * vxr + vxi * vxi) / W : 0;
}

// Fundamental guided mode of an enclosed PEC cross-section at frequency f.
//
// Unlike fullwaveMode the pick is not an overlap test but an ordering: γ² = kc² - k0²*eps_r
// is monotone increasing in kc, so the smallest γ² is always the lower cutoff, the
// fundamental at any frequency, including above the second cutoff where several modes
// propagate. That is the whole of "solve only the lowest mode", with no per-frequency
// special case. (solveModes sorts on the same key.)
//
// Returns { kc, vRe, vIm, g2Re, g2Im } or null when nothing physical converged.
//
// No assembly cache: there is one eigensolve per refinement pass and one on the final
// mesh, each on a new freedom map, and the sweep propagates beta(f) analytically from
// the cached eigenvector (_waveguideModeAtFreq).
function waveguideEigen(ctx, mesh, fm, abc, condRect, epsMap, f, seed, kcAnalytic) {
    const k2 = (2 * Math.PI * f / c0) ** 2;
    const erMax = maxEpsRe(epsMap);
    // Same affine-in-k² decomposition as fullwaveMode.
    const dec = assembleTriFEMDecomposed(mesh, fm, epsMap, abc, condRect);
    const fem = femFromDecomposition(dec, k2);
    if (!fem) return null;
    const N = fem.N;
    if (eigenSolveBytes(N, fem) > MAX_SOLVE_BYTES)
        throw new Error(`Problem too large for the full-wave solver (~${(eigenSolveBytes(N, fem) / 1e9).toFixed(1)} GB). Reduce Max Nodes or the guide dimensions.`);
    // The shift IS the analytic target eigenvalue for a homogeneous fill.
    const sigma = kcAnalytic * kcAnalytic - k2 * erMax;
    const nev = Math.max(1, Math.min(6, N - 1));
    const ncv = Math.min(2 * nev + 1, N - 1);
    const res = ctx.helpers.solveGeneralized(N, fem.csrA, fem.csrB, [sigma, 0], nev, ncv, seed || null);
    if (!res || res.nconv <= 0) return null;
    // Physicality gates, same thresholds solveModes uses: drop the discrete null space and
    // anything faster than light in the densest medium.
    const nullThresh = k2 * 1e-6;
    let best = -1, bestG2 = Infinity;
    for (let i = 0; i < res.nconv; i++) {
        const g2 = res.evalsRe[i];
        if (Math.abs(g2) < nullThresh) continue;
        if (g2 < -k2 * erMax * 1.01) continue;
        if (g2 < bestG2) { bestG2 = g2; best = i; }
    }
    if (best < 0) return null;
    return {
        kc: Math.sqrt(Math.max(bestG2 + k2 * erMax, 0)),
        vRe: res.evecsRe.slice(best * N, (best + 1) * N),
        vIm: res.evecsIm.slice(best * N, (best + 1) * N),
        g2Re: bestG2, g2Im: res.evalsIm[best],
    };
}

// ---- Propagating modes by spectrum slicing ----
// Start vector of a slicing eigensolve: pseudo-random, so it has no symmetry that
// would leave a mode of the cross-section out of the Krylov space.
function sliceStart(N, seed) {
    const v = new Float64Array(N);
    let a = Math.imul(0x9E3779B9, seed + 1) >>> 0;
    for (let i = 0; i < N; i++) {
        a = (a + 0x6D2B79F5) >>> 0;
        let t = Math.imul(a ^ (a >>> 15), 1 | a);
        t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
        v[i] = ((t ^ (t >>> 14)) >>> 0) / 4294967296 - 0.5;
    }
    return v;
}

// Every eigenpair of the pencil with eps_eff = -Re(gamma^2)/k^2 in (eLo, eHi], highest
// eps_eff first, or the `cap` highest when there are more.
//
// A strict shift-invert solve returns the eigenvalues nearest its shift with none
// skipped, so every eigenvalue inside the disc through the farthest returned one is
// known. The first shift is eFirst, the next ones sit in the middle of the gaps the
// discs leave on the real axis, from the top down, until the window is covered or the
// cap-th mode has nothing uncovered above it. The interval a disc settles is its chord
// at the largest |Im gamma^2| the solve returned, so that a mode as lossy as those is
// still inside the disc.
//
// Returns { modes: [{ g2Re, g2Im, e, vRe, vIm }], complete, solves }. complete is false
// when a gap could not be settled (no eigenvalue converged there, or the solve count
// ran out). ncvGrow: Krylov size a solve may grow to when the small subspace
// converges nothing, which is what a gap far from every eigenvalue costs.
function sliceModes(ctx, fem, k2, eLo, eHi, eFirst, cap, ncvGrow = 320) {
    const N = fem.N, SG = ctx.helpers.solveGeneralized;
    const found = [], covered = [];
    const minGap = 1e-4 * (eHi - eLo), ncv = Math.min(20, N - 1), ncvMax = Math.min(ncvGrow, N - 1);
    const MAX_SOLVES = 40;
    let nSolves = 0, complete = true;
    const dot = (a, b) => {   // conj(a) . b
        let re = 0, im = 0;
        for (let i = 0; i < N; i++) {
            re += a.vRe[i] * b.vRe[i] + a.vIm[i] * b.vIm[i];
            im += a.vRe[i] * b.vIm[i] - a.vIm[i] * b.vRe[i];
        }
        return [re, im];
    };
    // A pair two shifts both return is one mode, the two vectors of a double eigenvalue
    // are two: a pair is new unless it lies in the span of those held at its eigenvalue.
    const isNew = (m, old) => {
        const tol = 1e-4 * k2 * Math.max(1, Math.abs(m.e));
        const near = old.filter(o => Math.hypot(o.g2Re - m.g2Re, o.g2Im - m.g2Im) < tol);
        if (!near.length) return true;
        const basis = [];
        const reduce = v => {
            const w = { vRe: Float64Array.from(v.vRe), vIm: Float64Array.from(v.vIm) };
            for (const q of basis) {
                const [cr, ci] = dot(q, w);
                for (let i = 0; i < N; i++) {
                    w.vRe[i] -= cr * q.vRe[i] - ci * q.vIm[i];
                    w.vIm[i] -= cr * q.vIm[i] + ci * q.vRe[i];
                }
            }
            return w;
        };
        for (const o of near) {
            const w = reduce(o), n = dot(w, w)[0];
            if (!(n > 1e-6 * dot(o, o)[0])) continue;
            const sc = 1 / Math.sqrt(n);
            for (let i = 0; i < N; i++) { w.vRe[i] *= sc; w.vIm[i] *= sc; }
            basis.push(w);
        }
        const w = reduce(m);
        return dot(w, w)[0] > 0.25 * dot(m, m)[0];
    };
    // One shift: half-width of the real-axis interval it settles, 0 when nothing converged.
    const solve = e0 => {
        const sigma = -k2 * e0, start = sliceStart(N, nSolves++);
        let res = SG(N, fem.csrA, fem.csrB, [sigma, 0], Math.min(8, N - 1), ncv, start, 0, true);
        // Nothing within reach of the small subspace: grow it until the nearest converges.
        if (!res || !res.nconv) res = SG(N, fem.csrA, fem.csrB, [sigma, 0], 1, ncv, start, ncvMax, true);
        if (!res || !res.nconv) return 0;
        const old = found.slice();
        let r = 0, y = 0;
        for (let i = 0; i < res.nconv; i++) {
            const g2Re = res.evalsRe[i], g2Im = res.evalsIm[i], e = -g2Re / k2;
            r = Math.max(r, Math.hypot(g2Re - sigma, g2Im) / k2);
            if (!(e > eLo && e <= eHi)) continue;
            y = Math.max(y, Math.abs(g2Im) / k2);
            const m = { g2Re, g2Im, e, vRe: res.evecsRe.slice(i * N, (i + 1) * N), vIm: res.evecsIm.slice(i * N, (i + 1) * N) };
            if (isNew(m, old)) found.push(m);
        }
        y = Math.min(y, 0.8 * r);
        return Math.sqrt(r * r - y * y);
    };
    // Uncovered parts of the window, top first.
    const gaps = () => {
        const out = [];
        let top = eHi;
        for (const [a, b] of covered.slice().sort((p, q) => q[1] - p[1])) {
            if (top <= eLo) break;
            if (b < top) out.push([Math.max(b, eLo), top]);
            top = Math.min(top, a);
        }
        if (top > eLo) out.push([eLo, top]);
        return out.filter(g => g[1] - g[0] > minGap);
    };
    const first = Math.min(Math.max(eFirst, eLo), eHi);
    const h0 = solve(first);
    if (h0 > 0) covered.push([first - h0, first + h0]);
    for (;;) {
        const g = gaps();
        if (!g.length) break;
        if (found.length >= cap) {
            const eCut = found.map(m => m.e).sort((a, b) => b - a)[cap - 1];
            if (g[0][1] <= eCut) break;
        }
        if (nSolves >= MAX_SOLVES) { complete = false; break; }
        const [a, b] = g[0], e0 = (a + b) / 2, h = solve(e0);
        if (h > 0) covered.push([e0 - h, e0 + h]);
        else { covered.push([a, b]); complete = false; }
    }
    found.sort((a, b) => b.e - a.e);
    return { modes: found.slice(0, cap), complete, solves: nSolves };
}

// ---- Anchor caches (interpolation between exact solves along a sweep) ----
// Three per-mode scalars are smooth, slowly varying functions of ln f on the MQS
// loss path: the full-wave eps_d (quasi-TEM dispersion) and the MQS R and
// L_internal. Sweep points between exact anchors interpolate them with a
// monotone piecewise cubic (PCHIP, Fritsch-Carlson slopes, no overshoot) over
// x = ln f once a leave-one-out check says the local interpolation is within
// tolerance. A cache with `log` set stores ln(value), so power laws such as the
// skin-regime R ~ sqrt(f) are straight lines the cubic reproduces exactly and
// the check only reacts to genuine curvature (the skin transition).
function pchipEval(xs, ys, x) {
    const n = xs.length;
    if (n < 2 || x < xs[0] || x > xs[n - 1]) return null;
    // slopes
    const h = new Array(n - 1), del = new Array(n - 1);
    for (let i = 0; i < n - 1; i++) { h[i] = xs[i + 1] - xs[i]; del[i] = (ys[i + 1] - ys[i]) / h[i]; }
    const d = new Array(n).fill(0);
    for (let i = 1; i < n - 1; i++) {
        if (del[i - 1] * del[i] > 0) {
            const w1 = 2 * h[i] + h[i - 1], w2 = h[i] + 2 * h[i - 1];
            d[i] = (w1 + w2) / (w1 / del[i - 1] + w2 / del[i]);
        }
    }
    const endSlope = (h0, h1, d0, d1) => {
        let dd = ((2 * h0 + h1) * d0 - h0 * d1) / (h0 + h1);
        if (dd * d0 <= 0) dd = 0;
        else if (d0 * d1 <= 0 && Math.abs(dd) > 3 * Math.abs(d0)) dd = 3 * d0;
        return dd;
    };
    if (n >= 3) {
        d[0] = endSlope(h[0], h[1], del[0], del[1]);
        d[n - 1] = endSlope(h[n - 2], h[n - 3], del[n - 2], del[n - 3]);
    } else { d[0] = d[1] = del[0]; }
    // bracket + cubic Hermite
    let lo = 0, hi = n - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (xs[m] <= x) lo = m; else hi = m; }
    const hh = xs[lo + 1] - xs[lo], t = (x - xs[lo]) / hh;
    const t2 = t * t, t3 = t2 * t;
    return ys[lo] * (2 * t3 - 3 * t2 + 1) + hh * d[lo] * (t3 - 2 * t2 + t)
         + ys[lo + 1] * (-2 * t3 + 3 * t2) + hh * d[lo + 1] * (t3 - t2);
}

// Insert an exact anchor (keeps xs ascending; ignores duplicate frequencies and
// values a log cache cannot hold).
function dispersionInsert(dc, f, v) {
    const y = dc.log ? Math.log(v) : v;
    if (!Number.isFinite(y)) return;
    const x = Math.log(f);
    let lo = 0, hi = dc.xs.length;
    while (lo < hi) { const m = (lo + hi) >> 1; if (dc.xs[m] < x) lo = m + 1; else hi = m; }
    if (lo < dc.xs.length && Math.abs(dc.xs[lo] - x) < 1e-12) return;
    dc.xs.splice(lo, 0, x); dc.ys.splice(lo, 0, y);
}

// Value of the anchor at exactly f, or null.
function dispersionAt(dc, f) {
    const x = Math.log(f);
    let lo = 0, hi = dc.xs.length;
    while (lo < hi) { const m = (lo + hi) >> 1; if (dc.xs[m] < x) lo = m + 1; else hi = m; }
    if (lo < dc.xs.length && Math.abs(dc.xs[lo] - x) < 1e-12) return dc.log ? Math.exp(dc.ys[lo]) : dc.ys[lo];
    return null;
}

// Value of the anchor nearest to f in log-frequency, or null with no anchors: the
// starting shift for an eigensolve at a new sweep point.
function dispersionNearest(dc, f) {
    if (!dc || !dc.xs.length) return null;
    const x = Math.log(f);
    let best = 0;
    for (let i = 1; i < dc.xs.length; i++) if (Math.abs(dc.xs[i] - x) < Math.abs(dc.xs[best] - x)) best = i;
    const y = dc.ys[best];
    return dc.log ? Math.exp(y) : y;
}

// Interpolate at f, or null when not (yet) trustworthy. Trust requires >= 5
// anchors, f strictly interior, and a leave-one-out check on each interior
// anchor bracketing f: removing that anchor and predicting it from the rest must
// land within tol (relative). The check only says something about the gap it
// is made across when the removed anchor sits well inside that gap: a cubic is
// always accurate next to its own end points, so an anchor at the edge of a wide
// gap (a frequency list ascending towards an anchor solved first at f_max)
// would pass while the interpolant is wrong in the middle. The two intervals
// meeting at the removed anchor may differ by at most 2x, which is what
// bisection produces; anything more lopsided fails outright, which sends the
// point to an exact solve and narrows the gap.
function dispersionInterp(dc, f, tol) {
    const n = dc.xs.length;
    // A frequency solved before on this mesh is its own answer.
    const hit = dispersionAt(dc, f);
    if (hit !== null) return hit;
    if (n < 5) return null;
    const x = Math.log(f);
    if (x <= dc.xs[0] || x >= dc.xs[n - 1]) return null;
    let lo = 0, hi = n - 1;
    while (hi - lo > 1) { const m = (lo + hi) >> 1; if (dc.xs[m] <= x) lo = m; else hi = m; }
    for (const j of new Set([Math.max(1, lo), Math.min(n - 2, hi)])) {
        const tj = (dc.xs[j] - dc.xs[j - 1]) / (dc.xs[j + 1] - dc.xs[j - 1]);
        if (tj < 1 / 3 - 1e-9 || tj > 2 / 3 + 1e-9) return null;
        const xsL = dc.xs.slice(0, j).concat(dc.xs.slice(j + 1));
        const ysL = dc.ys.slice(0, j).concat(dc.ys.slice(j + 1));
        const pred = pchipEval(xsL, ysL, dc.xs[j]);
        if (pred === null) return null;
        const err = dc.log ? Math.abs(pred - dc.ys[j]) : Math.abs(pred - dc.ys[j]) / Math.abs(dc.ys[j]);
        if (!(err <= tol)) return null;
    }
    const y = pchipEval(dc.xs, dc.ys, x);
    return dc.log ? Math.exp(y) : y;
}

// Per-mode solve config: wall boundary conditions + energy→capacitance factor kC.
//   full domain : single kC=2, diff kC=1 (even=[1,1], odd=[1,-1] drives)
//   half domain : single kC=4, diff kC=2 (even/odd via abc.left; signal=1)
//
// Wall BCs are driven by the wall types so the triangular backend matches the
// rectilinear quasi-static solver: 'gnd' walls are PEC (Dirichlet V=0), 'open' walls
// are natural/Neumann (the FDM sets zero off-domain flux there). buildTriFreedomMap
// makes a wall PEC unless abc.{left,right,top,bottom} is truthy; 'pmc' selects the
// natural BC WITHOUT the full-wave radiation Robin term (which only fires on === true).
// Far 'open' walls give the same answer either way (the field has decayed), but a
// close wall (small enclosure) needs the matching natural BC.  wallPEC.X === true ⇒ gnd.
function modeConfig(mode, isDiff, symmetry, wallPEC) {
    const kC = (isDiff ? 1 : 2) * (symmetry ? 2 : 1);
    const abc = {};
    if (wallPEC) {
        if (!wallPEC.right) abc.right = 'pmc';
        if (!wallPEC.top) abc.top = 'pmc';
        if (!wallPEC.bottom) abc.bottom = 'pmc';
        if (!wallPEC.left) abc.left = 'pmc';
    }
    // Symmetry plane at x=0 overrides the left wall: PMC (even/single) or PEC (odd).
    if (symmetry) { if (mode === 'odd') delete abc.left; else abc.left = 'pmc'; }
    return { abc, kC };
}

function drivePotentials(condRect, mode, symmetry) {
    return condRect.rectRoles.map(r => {
        if (!r.is_signal) return 0;
        if (symmetry) return 1;            // one trace in the half domain; mode via abc
        if (mode === 'even') return 1;
        if (mode === 'odd') return r.polarity || 1;
        return 1;
    });
}

// --- Helpers for general (asymmetric) two-conductor modal analysis -----------
// Linear combination a·A + b·B of two static field objects (every component is
// linear in the conductor drive, so the field for a combined drive is the same
// combination of the per-trace fields). Used to synthesise the modal-eigenvector
// field from the per-trace solves without re-solving.
function combineStatic(a, A, b, B) {
    const comb = (x, y) => {
        if (!x || !y) return x || y || null;
        const out = new Float64Array(x.length);
        for (let i = 0; i < x.length; i++) out[i] = a * x[i] + b * y[i];
        return out;
    };
    return {
        phiVertex: comb(A.phiVertex, B.phiVertex),
        phiEdge: comb(A.phiEdge, B.phiEdge),
    };
}

export class TriBackend {
    constructor(ctx, solver, opts = {}) {
        this.ctx = ctx;
        this.solver = solver;
        this.opts = opts;
        this.mesh = null;
        this.fm = null;
        this.domain = null;
        this._static = null;   // per-mode cached static solve + resampled fields
        // Plot data of the solve at the plot frequency (solver.plot_freq_target), per mode:
        // the static fields at the materials of f, the eigenmode and the MQS field, so
        // plotFieldsAt at that frequency repeats none of the solves. See _plotSlot.
        this._plotCache = null;
        // Source-free waveguide medium: no driven conductor, so no static solve exists.
        // Every stage that would normally consume _prepareStatic takes a waveguide branch.
        this._isWG = !!(solver && solver.mode_type === 'waveguide');
        this._wg = null;       // cached fundamental eigenmode (see _prepareWaveguide)
    }

    get modeNames() { return this.solver.is_differential ? ['odd', 'even'] : ['single']; }

    // Cap a bulk element size to a fraction of the free-space wavelength at the
    // mode-viewer frequency (opts.modesFreq), so high-frequency cavity / higher-order modes
    // are actually resolved. Without this, a genuine high-f mode is under-resolved on the
    // geometry-scale mesh, drifts between the fine and coarse solves, and the mesh-convergence
    // test mis-flags it as spurious. No effect in the quasi-TEM regime (λ/N ≫ geometry hCoarse).
    // opts.wavelengthDensity sets the cells-per-wavelength N (default 8); lower values trade
    // higher-order-mode reliability for a much smaller mesh (nTris ∝ N²). The dielectrics
    // are capped at their own shorter wavelength by _bulkCaps.
    _wavelengthCap(h) {
        const f = this.opts.modesFreq;
        if (!f) return h;
        const nLambda = this.opts.wavelengthDensity > 0 ? this.opts.wavelengthDensity : 8;
        return Math.min(h, c0 / f / nLambda);
    }

    // Size caps of the dielectrics for the Modes mesh, as occ_to_mesh bulkCaps: each
    // dielectric at N cells per wavelength in it, relative to the bulk size hCoarse.
    // blend: the layer outside a dielectric over which the size returns to hCoarse. The
    // field in the air next to a dielectric varies along the interface as it does in
    // the dielectric and decays over 1 / (k0 * sqrt(eps_eff - 1)), about a tenth of the
    // free-space wavelength, so a quarter wavelength covers it.
    // opts.materialWavelength = false: every region at the shortest wavelength.
    _bulkCaps(hCoarse) {
        const f = this.opts.modesFreq;
        if (!f) return null;
        const nLambda = this.opts.wavelengthDensity > 0 ? this.opts.wavelengthDensity : 8;
        const diels = this.solver.dielectrics.filter(d => (d.epsilon_r || 1) > 1.001);
        if (this.opts.materialWavelength === false) {
            const size = c0 / f / nLambda / Math.sqrt(Math.max(1, ...diels.map(d => d.epsilon_r)));
            const dom = this.domain;
            return size < hCoarse
                ? { caps: [{ x0: dom.x_min, x1: dom.x_max, y0: dom.y_min, y1: dom.y_max, ratio: size / hCoarse }], blend: 0 }
                : null;
        }
        const caps = [];
        for (const d of diels) {
            const size = c0 / f / nLambda / Math.sqrt(d.epsilon_r);
            if (size < hCoarse) caps.push({ x0: d.x_min, x1: d.x_max, y0: d.y_min, y1: d.y_max, ratio: size / hCoarse });
        }
        return caps.length ? { caps, blend: (this.opts.capBlend ?? 0.25) * c0 / f } : null;
    }

    // Triangles the wavelength sizing of the Modes mesh costs (bulk at hCoarse, each
    // capped dielectric with its blend layer at its own size), 0 while the geometric
    // bulk size hGeom already resolves the wavelength. Counted as in estimateOccTriCount.
    _modesWaveTris(hCoarse, bulkCaps, hGeom) {
        if (!this.opts.modesFreq || (!bulkCaps && hCoarse >= hGeom)) return 0;
        const K = 0.33, dom = this.domain, x0 = this.symmetry ? 0 : dom.x_min;
        let rest = (dom.x_max - x0) * (dom.y_max - dom.y_min), tris = 0;
        for (const c of (bulkCaps ? bulkCaps.caps : [])) {
            const b = bulkCaps.blend;
            const a = Math.min(rest, Math.max(0, Math.min(c.x1 + b, dom.x_max) - Math.max(c.x0 - b, x0))
                * Math.max(0, Math.min(c.y1 + b, dom.y_max) - Math.max(c.y0 - b, dom.y_min)));
            rest -= a;
            tris += a / (K * (hCoarse * c.ratio) ** 2);
        }
        return tris + rest / (K * hCoarse * hCoarse);
    }

    // Wavelength cap for the main solve at the highest frequency the solve will see
    // (the sweep maximum): the whole domain at 3 cells per wavelength plus a
    // near-field patch at lamMin/N within three substrate-stack heights of the
    // signal conductors, where the quasi-TEM field lives. Sized against the triangle
    // budget: the patch density drops as far as 3 cells per wavelength to fit. When
    // the bulk floor does not fit, the patch is kept on its own: with the eigenPick
    // shift ladder it resolves the mode (1 THz microstrip: same eps_eff and field
    // above the trace as with the floor), where the geometric mesh leaves the air
    // around the trace at several wavelengths per element.
    // Returns null when the geometric sizing already resolves the wavelength.
    _nearFieldCap(hCoarse, maxTris) {
        if (this.opts.modesFreq || this.opts.nearFieldCap === false) return null;
        const s = this.solver;
        const f = Math.max(s.freq || 0, s._sweepFmax || 0);
        if (!(f > 0)) return null;
        const epsMax = Math.max(1, ...s.dielectrics.map(d => d.epsilon_r || 1));
        const lamMin = c0 / (f * Math.sqrt(epsMax));
        // Field scale: the conductor + substrate stack height, as in
        // FieldSolver2D._check_meshability; the patch pads the signal cluster by 3 G.
        const stack = [...s.conductors, ...s.dielectrics.filter(d => (d.epsilon_r || 1) > 1.001)];
        let yLo = Infinity, yHi = -Infinity, xLo = Infinity, xHi = -Infinity;
        for (const r of stack) { yLo = Math.min(yLo, r.y_min); yHi = Math.max(yHi, r.y_max); }
        for (const c of s.conductors) {
            if (!c.is_signal) continue;
            xLo = Math.min(xLo, c.x_min); xHi = Math.max(xHi, c.x_max);
        }
        if (!(yHi > yLo) || !(xHi > xLo)) return null;
        const G = yHi - yLo, dist = 3 * G;
        const dom = this.domain;
        const half = this.symmetry ? 0.5 : 1;
        const patchArea = half * (Math.min(xHi + dist, dom.x_max) - Math.max(xLo - dist, dom.x_min))
            * (Math.min(yHi + dist, dom.y_max) - Math.max(yLo - dist, dom.y_min));
        const domainArea = (dom.x_max - dom.x_min) * (dom.y_max - dom.y_min) * half;
        let bulk = lamMin / 3;
        let nLambda = this.opts.nearFieldDensity ?? 8;
        let size = lamMin / nLambda;
        if (size >= hCoarse) return null;
        const trisFor = (h, area) => 2 * area / (h * h);
        // Bulk floor first: if it alone takes over half the budget, the patch only.
        if (bulk < hCoarse && trisFor(bulk, domainArea) > maxTris / 2) bulk = hCoarse;
        // Then the patch at or below a third of the budget; coarsen its density if needed.
        while (nLambda > 3 && trisFor(size, patchArea) > maxTris / 3) { nLambda -= 1; size = lamMin / nLambda; }
        if (trisFor(size, patchArea) > maxTris / 3) return null;
        // tris: what the wavelength sizing alone costs (patch and bulk floor).
        const tris = trisFor(size, patchArea) + (bulk < hCoarse ? trisFor(bulk, domainArea) : 0);
        return { size, dist, nLambda, bulk: Math.min(bulk, hCoarse), tris };
    }

    // Build mesh (with symmetry + adaptive refinement), then solve & cache the
    // (frequency-independent) static problem per mode and resample fields.
    // onProgress({iteration, max_iterations, energy_error, param_error, nodes_x,
    // nodes_y}) is called once per adaptive refinement pass (same shape the
    // rectilinear backend reports, so the UI shows real passes for both).
    // shouldStop: optional callback polled between refinement passes (the UI Stop
    // button). Like the FDM backend, a stop request ends refinement gracefully —
    // the current mesh is kept and the solve proceeds on it.
    async buildMesh(onProgress = null, shouldStop = null) {
        const s = this.solver;
        // opts.domainBox: a smaller box to mesh instead of the solver's domain (the
        // Modes tab shrinks an open domain to the field region at high frequency);
        // rects and dielectrics outside it are clipped by the OCC builder.
        const dom = this.opts.domainBox
            ? { ...this.opts.domainBox }
            : { x_min: -s.domain_width / 2, x_max: s.domain_width / 2,
                y_min: s.domain_y_min, y_max: s.domain_height };
        this.domain = dom;
        // The top of the solve range the mesh is sized and refined for (plotFieldsAt).
        this.meshFreq = Math.max(s.freq || 0, s._sweepFmax || 0);
        // Use a half-domain symmetry solve when the geometry is mirror-symmetric (the
        // shared halfDomainSymmetry disables symmetry for broadside).
        // A medium may also veto the half domain outright. A rectangular waveguide is
        // mirror-symmetric and its fundamental has a magnetic wall at x=0, so the half
        // solve would be valid, but its analytic seed and plot path are full-domain only.
        // (Routed through the solver, not tri_opts: app_solver overwrites tri_opts wholesale
        // after construction. MicrostripSolver also sets it for {symmetry: false}.)
        const boxCentred = !this.opts.domainBox
            || Math.abs(dom.x_min + dom.x_max) < 1e-9 * (dom.x_max - dom.x_min);
        this.symmetry = (this.opts.symmetry ?? true) && s.tri_symmetry !== false && boxCentred &&
            halfDomainSymmetry(s.conductors, s.dielectrics, s.domain_width, s.is_differential).ok;

        const tAbs = Math.max(Math.abs(s.t ?? 35e-6), 1e-9);
        const wRef = Math.max(s.w ?? (dom.x_max - dom.x_min) / 10, 1e-9);
        // Base mesh: graded, fine at the conductors and coarse in the bulk, and the
        // adaptive passes add resolution where the field needs it. hFine is 1.5 times a
        // thickness term, capped at w/4. The term is 2t on the MQS loss path, where the
        // skin band (refineSkinBand) re-resolves the conductors for the loss solve, and t
        // on the perturbation path, whose surface |H|^2 integral is only as good as this
        // mesh's edge resolution. On the MQS path it is floored at min(w, 2*gapRef)/4,
        // gapRef the clearance to the nearest other conductor or PEC wall, so a thin film
        // is not meshed along its whole perimeter at its thickness (a 1 um trace: R within
        // 0.1% of the thickness-sized mesh on a tenth of the triangles). mqsPre repeats
        // the loss-path choice of _modeAtFreq before the mesh exists.
        const lmPre = this.opts.lossMethod ?? 'auto';
        const clip = _clipDomain(dom, s.conductors, s.boundaries, s.domain_width * 1e-9);
        const survives = c => Math.min(c.x_max, clip.X1) - Math.max(c.x_min, clip.X0) > 0
                          && Math.min(c.y_max, clip.Y1) - Math.max(c.y_min, clip.Y0) > 0;
        // MQS handles explicit ground rects as passive (C = 0) return
        // conductors, and a surviving signal conductor must exist to drive.
        const sigCondPre = s.conductors.some(c => c.is_signal && survives(c));
        // A differential pair without the symmetry-plane mode walls runs the
        // per-conductor-drive MQS (modeCurrents) when both polarity groups
        // are in the meshed domain, broadside/asymmetric pairs and
        // symmetry-disabled solves included. Only when a polarity group is
        // missing does it fall back to perturbation, whose corner-dominated R
        // needs the finer 1.5t sizing.
        const diffMultiPre = s.is_differential
            && s.conductors.some(c => c.is_signal && (c.polarity || 1) > 0 && survives(c))
            && s.conductors.some(c => c.is_signal && (c.polarity || 1) < 0 && survives(c));
        const mqsPre = ((lmPre === 'mqs' && sigCondPre)
            || (lmPre === 'auto' && (this.symmetry || diffMultiPre || !s.is_differential) && sigCondPre))
            && (!s.is_differential || this.symmetry || diffMultiPre);
        // A medium may supply its own base sizing (rectangular waveguide: w/t have no
        // meaning for a hollow guide).
        const hints = s.tri_mesh_hints || {};
        // Clearance from the signal rects to the nearest other conductor rect or
        // PEC wall. Absorbed wall slabs do not survive the clip, the wall they
        // became does. A touching pair is one conductor as far as sizing goes
        // and does not count as a gap.
        let gapRef = Infinity;
        const rectsPre = s.conductors.filter(survives);
        for (const a of rectsPre) {
            if (!a.is_signal) continue;
            for (const b of rectsPre) {
                if (b === a) continue;
                const dx = Math.max(0, Math.max(a.x_min, b.x_min) - Math.min(a.x_max, b.x_max));
                const dy = Math.max(0, Math.max(a.y_min, b.y_min) - Math.min(a.y_max, b.y_max));
                const dAB = (a.shape || b.shape) ? bodyDistance(a, b) : Math.hypot(dx, dy);
                if (dAB > 0) gapRef = Math.min(gapRef, dAB);
            }
            if (clip.wallPEC.left) gapRef = Math.min(gapRef, a.x_min - clip.X0);
            if (clip.wallPEC.right) gapRef = Math.min(gapRef, clip.X1 - a.x_max);
            if (clip.wallPEC.bottom) gapRef = Math.min(gapRef, a.y_min - clip.Y0);
            if (clip.wallPEC.top) gapRef = Math.min(gapRef, clip.Y1 - a.y_max);
        }
        const hFineFloor = (mqsPre && gapRef > 0) ? Math.min(wRef, 2 * gapRef) / 4 : 0;
        let hFine = this.opts.hFine ?? hints.hFine
            ?? Math.min(Math.max((mqsPre ? 2 : 1) * tAbs, hFineFloor), wRef / 4) * 1.5;
        const hCoarseGeom = this.opts.hCoarse ?? hints.hCoarse ?? (dom.y_max - dom.y_min) / 5;
        let hCoarse = this._wavelengthCap(hCoarseGeom);
        // Triangle budget derived from the Max Nodes setting (memory parity with the FDM
        // backend — see maxTrisForBudget). Cap the INITIAL mesh here: element count ∝ 1/h²,
        // so if the feature-/wavelength-sized start overshoots its target (initTris: thin
        // trace → tiny hFine, or a high modesFreq → fine bulk), coarsen hFine/hCoarse and rebuild.
        // The refinement loop below also stops at this budget; capping the initial mesh too is
        // what prevents the very first eigensolve from running on an unbounded mesh.
        const plainPencil = !!this.opts.modesFreq || this._isWG;
        const maxTris = maxTrisForBudget(this.opts.maxNodes ?? 18000, plainPencil);
        const solveTris = maxSolveTris(plainPencil);
        const nearField = this._nearFieldCap(hCoarse, maxTris);
        this.nearField = nearField;
        if (nearField) hCoarse = nearField.bulk;
        const bulkCaps = this._bulkCaps(hCoarse);
        // The initial mesh is sized to a share of the budget: the refiner only splits,
        // so triangles the initial mesh spends where the field turns out not to need
        // them are never recovered, and the adaptive passes need the rest of the
        // budget to put elements where the error indicators say. A wavelength cap adds
        // its own cost on top, the passes do not refine for the wavelength.
        const initTris = Math.min(maxTris, Math.round(maxTris * (this.opts.initialMeshShare ?? INITIAL_MESH_SHARE)
            + (nearField ? nearField.tris : 0) + this._modesWaveTris(hCoarse, bulkCaps, hCoarseGeom)));
        let mesh, prevAtt = null;   // previous attempt's (h, nTris), for the scaling fit
        // Over budget, the initial mesh first coarsens the surface size on passive-ground
        // curves (gndScale, see occ_to_mesh gndSizeScale) and only then hFine/hCoarse
        // globally: a large ground can cost more triangles than the whole signal region,
        // and the signal resolution is what the results depend on. The two get separate
        // pass counts, so ground relaxation cannot use up the passes the global
        // coarsening needs to get under initTris. At most
        // COARSEN_MAX_PASSES + GND_MAX_PASSES + 1 gmsh runs.
        const COARSEN_MAX_PASSES = 4, GND_MAX_PASSES = 3;
        let gndScale = 1, gndStalled = false, gndPrevN = null;
        let coarsenPasses = 0, gndPasses = 0;
        // Accept a near-budget mesh rather than pay a rebuild to shave it (see the loop).
        const OVERSHOOT_OK = 1.3;
        const surfScaleB = this.opts.occSurfScale ?? 0.35;
        const occBase = {
            conductors: s.conductors, dielectrics: s.dielectrics,
            domain: dom, boundaries: s.boundaries, symmetry: this.symmetry, nearField,
            bulkCaps: bulkCaps && bulkCaps.caps, bulkCapBlend: bulkCaps && bulkCaps.blend,
            // Conductor interiors are meshed only for the MQS volume eddy-current
            // solve. mqsPre is the same applicability test _modeAtFreq uses. On
            // the perturbation path those elements carry no DOFs, every
            // node/edge inside metal is PEC, so meshing them is pure cost.
            meshConductorInterior: mqsPre,
            // The MQS loss solves plating as a layer of metal, which needs the inside of
            // each plating layer as a mesh interface.
            meshPlating: mqsPre,
            occSurfScale: this.opts.occSurfScale, gradeRate: this.opts.gradeRate, gndGradeRate: this.opts.gndGradeRate,
            gmshOptions: this.opts.gmshOptions,
        };
        // Pre-mesh budget sizing
        //
        // Predict the triangle count of the feature-sized start from the size-field
        // statistics (estimateOccTriCount: the OCC model is built and classified, but
        // not meshed, ~0.1 s) and apply the loop's own relaxation policy analytically,
        // passive grounds first, then global, before the first gmsh run. The estimate
        // is good to ~±30%, so it only takes over when the start is far enough over
        // budget (PRESIZE_MIN_OVERSHOOT) that the loop would need two or more extra
        // builds. A moderately over-budget start keeps the loop's trial coarsening
        // and its exact meshes, and a start that fits is untouched. The loop stays as
        // the safety net for a misestimate either way.
        // opts.preMeshSizing = false disables it (diagnostics).
        const PRESIZE_MIN_OVERSHOOT = 2.5;
        if (this.opts.preMeshSizing !== false) try {
            const pre = buildOccMeshFromGeometry(this.ctx.G, { ...occBase, hFine, hCoarse, statsOnly: true });
            const est = (hF, hC, gS) => estimateOccTriCount(pre.sizeStats, {
                sizeMin: hF * surfScaleB, sizeMinGnd: Math.min(hF * surfScaleB * Math.max(1, gS), hC),
                hCoarse: hC, gradeRate: this.opts.gradeRate ?? 0.35 });
            // Aim at the initial target itself: the loop accepts up to OVERSHOOT_OK×,
            // and an over-estimate (the common error direction) then lands under it.
            const target = initTris;
            const bisect = (f) => {   // largest x in [0, 1] with f(x) > target, log-scale
                let lo = 0, hi = 1;
                for (let k = 0; k < 40; k++) { const mid = (lo + hi) / 2; if (f(mid) > target) lo = mid; else hi = mid; }
                return hi;
            };
            const est0 = est(hFine, hCoarse, 1);
            if (est0 > PRESIZE_MIN_OVERSHOOT * initTris) {
                // Ground relaxation up to the loop's cap (the ground field is inert at
                // hCoarse): the smallest scale that fits, or the cap.
                const gndCap = hCoarse / (hFine * surfScaleB);
                if (pre.nGndCurves > 0 && gndCap > 1) {
                    if (est(hFine, hCoarse, gndCap) > target) gndScale = gndCap;
                    else gndScale = Math.exp(bisect(x => est(hFine, hCoarse, Math.exp(x * Math.log(gndCap)))) * Math.log(gndCap));
                }
                // Global coarsening (hFine and hCoarse together, as the loop does),
                // bounded at 64x: beyond that the geometry is so far over budget that
                // the loop's measured exponent is the better guide.
                if (est(hFine, hCoarse, gndScale) > target) {
                    const lnMax = Math.log(64);
                    const x = est(hFine * 64, hCoarse * 64, gndScale) > target ? 1
                        : bisect(x => est(hFine * Math.exp(x * lnMax), hCoarse * Math.exp(x * lnMax), gndScale));
                    const f = Math.exp(x * lnMax);
                    hFine *= f; hCoarse *= f;
                }
                if (globalThis.__OCC_DEBUG__)
                    console.error('[tri] pre-mesh sizing', { est0, est: est(hFine, hCoarse, gndScale), initTris, hFine, hCoarse, gndScale });
            }
        } catch (e) {
            // Estimate unavailable: the loop below sizes by trial.
            globalThis.__OCC_DEBUG__ && console.error('[tri] pre-mesh sizing failed', e);
        }
        for (;;) {
            mesh = buildOccMeshFromGeometry(this.ctx.G, { ...occBase, hFine, hCoarse, gndSizeScale: gndScale });
            if (globalThis.__OCC_DEBUG__)
                console.error('[tri] initial mesh attempt', { nTris: mesh.nTris, initTris, hFine, hCoarse, gndScale, coarsenPasses, gndPasses,
                    est: estimateOccTriCount(mesh.sizeStats, mesh.sizeStats) });
            if (mesh.nTris <= initTris || coarsenPasses >= COARSEN_MAX_PASSES) break;
            // Accept a mesh within OVERSHOOT_OK of the target rather than pay a rebuild.
            // The test is on the overshoot in triangles, the unit maxTris guards.
            if (mesh.nTris < initTris * OVERSHOOT_OK && mesh.nTris <= solveTris) break;
            // Ground relaxation first (only when there are relaxable ground curves and
            // headroom below the hCoarse cap). Element count along a painted curve is
            // ~1/size, so scale by the overshoot, +5% to land under. If a relaxation
            // pass cut the mesh by less than 10%, the grounds were not the cost, stop
            // relaxing and let the global path take over.
            const gndCap = hCoarse / (hFine * surfScaleB);
            if (!gndStalled && gndPasses < GND_MAX_PASSES && mesh.nGndCurves > 0 && gndScale < gndCap) {
                if (gndPrevN !== null && mesh.nTris > gndPrevN * 0.9) {
                    gndStalled = true;
                } else {
                    gndPrevN = mesh.nTris;
                    gndScale = Math.min(gndScale * (mesh.nTris / initTris) * 1.05, gndCap);
                    gndPasses++;
                    continue;
                }
            }
            // The triangle count does not scale as 1/h^2: the mesh is a graded band
            // around the metal and the exponent is shallower (about 0.75 on coax, where
            // assuming 2 under-coarsens and uses up every pass). It is fitted from the
            // last two attempts, the first step assumes 1/h^2.
            let p = 2;
            if (prevAtt) {
                const e = Math.log(prevAtt.n / mesh.nTris) / Math.log(hFine / prevAtt.h);
                if (Number.isFinite(e) && e > 0.3) p = Math.min(e, 3);
            }
            const factor = Math.pow(mesh.nTris / initTris, 1 / p) * 1.05;   // +5% to land under
            // Give up once coarsening stops paying (some geometries floor out).
            if (mesh.nTris > (prevAtt ? prevAtt.n : Infinity) * 0.9) break;
            prevAtt = { h: hFine, n: mesh.nTris };
            hFine *= factor; hCoarse *= factor;
            coarsenPasses++;
        }
        // The initial mesh and the budget, for diagnostics and tests.
        Object.assign(this, { initialTris: mesh.nTris, maxTris, initialSizeStats: mesh.sizeStats });
        this.condRect = mesh.condRect;

        // Per-rect metadata for the loss routines: .symmetry scales the half-domain
        // integral, .xmin_domain/.ymin_domain locate the symmetry plane and the bottom
        // wall, .is_signal separates signal from ground rects in the DC resistance.
        this.condRect.rects.forEach((r, i) => {
            r.symmetry = this.condRect.symmetry;
            r.xmin_domain = this.condRect.xmin_domain;
            r.ymin_domain = this.condRect.ymin_domain;
            const role = this.condRect.rectRoles && this.condRect.rectRoles[i];
            r.is_signal = role ? !!role.is_signal : true;
        });

        // ---- Adaptive mesh refinement ----
        // Each pass solves the statics and the full-wave eigenmode at fRef of every mode
        // (odd and even: the odd mode needs the gap between the traces) and refines
        // refineFrac of the triangles, marked on the sum of two normalized indicators,
        // the flux-jump (Kelly) error of the static field and the Zienkiewicz-Zhu
        // estimate on the eigenmode's projected H (conductor surfaces and corners),
        // taking the larger mark over the modes. The gate tests the reported quantities,
        // the eigenmode eps_eff and the loss integrals (the static energies settle a
        // pass or two earlier), and a tripped gate is certified by _certifyStatic.
        const maxIters = this.opts.maxRefineIters ??
            (typeof process !== 'undefined' && process.env && process.env.TRI_MAXREF !== undefined
                ? +process.env.TRI_MAXREF : 6);
        const refTol = this.opts.refineTol ?? 0.003;
        const refineFrac = this.opts.refineFrac ?? 0.15;   // matches the FDM backend's fraction
        const minRefineNodes = this.opts.minRefineNodes ?? 0;
        // Certify the tolerance against a controlled uniform-refinement solve before
        // accepting the (optimistic) pass-to-pass convergence gate. See _certifyStatic.
        const certify = this.opts.certify ?? true;
        this.certification = null;
        this._certWarn = null;
        this._modesPassHist = [];   // propagating modes of the last two passes (Modes solve)
        this._modesCache = null;
        // Fallbacks of the refinement passes, surfaced with every solve on this mesh.
        this._buildNotes = new Map();
        const buildNote = (type, message) => {
            if (!this._buildNotes.has(type)) this._buildNotes.set(type, { type: 'accuracy', reason: type, mode: 'all', message });
        };
        // Require the convergence test to hold for this many CONSECUTIVE passes before
        // stopping (matches the FDM backend's min_converged_passes / UI "Min Converged
        // Passes"): guards against a premature stop on a single lucky pass.
        // A medium may ask for more (ridged waveguide: no certificate, and the ridge
        // corners converge slowly enough for one pass to meet the tolerance by chance).
        const minConvergedPasses = Math.max(1, this.opts.minConvergedPasses ?? 1, s.tri_min_converged_passes ?? 1);
        let convergedCount = 0;
        const refModes = this.modeNames;
        const fRef = Math.max(s.freq || 1e9, 1e9);               // full-wave eval frequency
        let prev = null, prevEnergy = null;
        // How the loop ended, for diagnostics: passes run, the stop reason and the
        // number of certificates a tripped gate asked for.
        const refineStats = { passes: 0, stop: null, gateCerts: 0, change: null, tol: refTol };
        this.refineStats = refineStats;
        for (let it = 0; it <= maxIters; it++) {
            refineStats.passes = it;
            let metric = null;
            const conv = [];   // convergence quantities (eps + loss surface integral per mode)
            const convScale = [];   // lower bound of a quantity's reference size, where set
            const energy = []; // total field energy per mode (for the reported energy error)
            const certQ0 = []; // this pass's (W_eps, W_air) per mode, for the certificate
            this._passEnergies = null;
            // Per-mode work of this pass (freedom map, statics, pencil decomposition,
            // eigenmode at fRef). When this turns out to be the final mesh,
            // _prepareStatic and the first solveAt would redo all of it on the same
            // objects, so it is handed over instead (see this._passWork).
            const passWork = { mesh, byMode: {} };
            // An asymmetric pair reports its line modes (the modal vectors of this mesh),
            // so the gate, the marking and the certificate follow those drives.
            const modal = this._isWG ? null : this._passModal(mesh);
            // Source-free waveguide: there is no static solve, so the whole per-mode body
            // in the else branch is replaced, see _wgRefinePass.
            if (this._isWG) {
                const p = this._wgRefinePass(mesh);
                metric = p.metric; conv.push(...p.conv); energy.push(...p.energy);
            } else for (const rm of refModes) {
                const { abc } = modeConfig(rm, s.is_differential, this.symmetry, this.condRect.wallPEC);
                let pot, fm, phiEps, phiAir;
                if (modal) {
                    const [a, b] = modal.vecs[rm === 'odd' ? 0 : 1];
                    pot = this._modePotentials(rm, null, [a, b]);
                    fm = modal.fm;
                    phiEps = combineStatic(a, modal.phiA, b, modal.phiB);
                    phiAir = combineStatic(a, modal.phiAa, b, modal.phiBa);
                } else {
                    pot = drivePotentials(this.condRect, rm, this.symmetry);
                    fm = buildTriFreedomMap(mesh, this.condRect, abc);
                    phiEps = solveTriStatic(mesh, fm, mesh.epsMap, pot, this.ctx.wasmSolver);
                    phiAir = solveTriStatic(mesh, fm, null, pot, this.ctx.wasmSolver);
                }
                const W_eps = computeTriEnergy(phiEps, mesh, mesh.epsMap);
                const W_air = computeTriEnergy(phiAir, mesh, null);
                const eps_static = W_eps / W_air;
                // A conductive dielectric: the reported C and G come from the complex
                // static solve, which the gate, the static marking metric and the
                // certificate follow in place of the real one.
                const cs = this._conductiveFill() ? this._conductiveSolve(fm, pot, s.freq || 0, mesh) : null;
                const Wc = cs ? cs.energy(cs.sol.re, cs.sol.im) : null;
                energy.push(Wc ? Wc.re : W_eps);
                // Same (mesh, mode, drive) pair _staticEnergies would recompute as the
                // certificate's level-0 solve, hand it over instead (see _certifyStatic).
                if (Wc) certQ0.push(Wc.re, W_air, Wc.im);
                else certQ0.push(W_eps, W_air);
                // Full-wave eigenmode at fRef: source of the reported dispersive ε_eff
                // (fw.eps) and the H-field for the ZZ refinement metric. Computed every pass.
                let fw = null;
                const femCache = {};
                try { fw = fullwaveMode(this.ctx, mesh, fm, this._eigenAbc(abc, mesh.epsMap), this.condRect, mesh.epsMap, fRef, phiEps, eps_static, femCache); } catch { fw = null; }
                // Far above the quasi-TEM regime (1 THz microstrip) the modes nearest the
                // static shift can all be surface-wave modes: walk the shift ladder.
                if (!fw) {
                    const floating = this._eigenRadiates(abc, mesh.epsMap);
                    const pseudo = { fm, abc, femCache: floating ? {} : femCache, femCacheAbc: floating ? femCache : {} };
                    try { fw = this._eigenPick(pseudo, fRef, phiEps, eps_static, null, mesh).fw; } catch { fw = null; }
                }
                if (!fw) buildNote('refine-eigen', 'The full-wave eigensolve failed on a mesh refinement pass: that pass ' +
                    'refined on the static field alone, without the H-field metric of the loss.');
                passWork.byMode[rm] = { fm, phiEps, phiAir, W_eps, W_air, femCache, fw, fRef, epsMap: mesh.epsMap };
                // Converge on the REPORTED quantities, not a static proxy:
                //   • static characteristic impedance Z0 = sqrt(L/C) ∝ 1/sqrt(W_eps·W_air)
                //   • full-wave effective permittivity ε_eff = fw.eps (what _modeAtFreq reports)
                // The eigenmode ε_eff lags the static energy, so including it is what makes the
                // adaptive keep refining until the number the user sees has settled. Fall back
                // to the static C-ratio when the eigensolve fails on a pass, so the convergence
                // vector keeps a consistent length across passes.
                conv.push(1 / Math.sqrt(Math.max((Wc ? Wc.re : W_eps) * W_air, 1e-300)));
                conv.push(fw && fw.eps > 0 ? fw.eps : eps_static);
                if (Wc) { conv.push(Wc.im); convScale[conv.length - 1] = 1e-3 * Math.hypot(Wc.re, Wc.im); }
                // Static marking metric: Kelly flux-jump error indicator (refines where
                // the discretization error is), falling back to the field energy
                // if it degenerates (e.g. every edge constrained).
                let metricS = null;
                try {
                    metricS = cs ? perElementKelly(cs.sol.re, mesh, null, fm, { phiIm: cs.sol.im, epsRe: cs.epsRe, epsIm: cs.epsIm })
                        : perElementKelly(phiEps, mesh, mesh.epsMap, fm);
                } catch { metricS = null; }
                if (!metricS || !metricS.some(v => v > 0)) {
                    metricS = perElementEnergy(phiEps, mesh, mesh.epsMap);
                    buildNote('refine-metric', 'The flux-jump error indicator failed on a mesh refinement pass, which ' +
                        'refined on the field energy instead: the mesh may be less efficient for its size.');
                }
                let zz = null;
                if (fw) { try { zz = computeHtZZMetric(mesh, fm, fw.vRe, fw.vIm, fw.g2Re, fw.g2Im, fRef, this.condRect.rects, null, this.ctx.wasmSolver); } catch { zz = null; } }
                if (fw && !zz) buildNote('refine-h-metric', 'The H-field refinement metric failed on a mesh refinement ' +
                    'pass, which refined on the static field alone: conductor surfaces may be less resolved.');
                let mS = 0, mZ = 0;
                for (let i = 0; i < metricS.length; i++) { if (metricS[i] > mS) mS = metricS[i]; if (zz && zz[i] > mZ) mZ = zz[i]; }
                if (!metric) metric = new Float64Array(metricS.length);
                for (let i = 0; i < metric.length; i++) {
                    const v = (mS > 0 ? metricS[i] / mS : 0) + (zz && mZ > 0 ? zz[i] / mZ : 0);
                    if (v > metric[i]) metric[i] = v;   // union across modes
                }
            }
            // Modes solve: every propagating mode at the Modes frequency joins the gate
            // (eps_eff, against a scale of at least 1 so that a mode near cutoff is held
            // to an absolute change) and the marking, at the weight of the two
            // indicators of a quasi-TEM drive.
            if (this.opts.modesFreq) {
                const known = {};
                for (const [rm, w] of Object.entries(passWork.byMode)) known[rm] = w.fm;
                const k2m = (2 * Math.PI * this.opts.modesFreq / c0) ** 2;
                const first = Object.values(passWork.byMode)[0];
                const eFirst = this._isWG ? maxEpsRe(mesh.epsMap) - conv[0] * conv[0] / k2m
                    : first.W_eps / first.W_air;
                const mp = this._modesRefinePass(mesh, known, eFirst);
                if (!mp) buildNote('refine-modes', 'The search for propagating modes failed on a mesh refinement ' +
                    'pass: that pass refined on the fundamental mode alone.');
                else {
                    for (const e of mp.eps) { conv.push(e); convScale[conv.length - 1] = 1; }
                    if (mp.metric) {
                        const wt = this._isWG ? 1 : 2;
                        if (!metric) metric = new Float64Array(mp.metric.length);
                        for (let i = 0; i < metric.length; i++) { const v = wt * mp.metric[i]; if (v > metric[i]) metric[i] = v; }
                    }
                }
            }
            // converged only when ALL quantities (eps + loss integrals) are stable
            let maxRel = Infinity, energyRel = Infinity;
            if (prev && prev.length === conv.length) {
                maxRel = 0;
                for (let i = 0; i < conv.length; i++) maxRel = Math.max(maxRel, Math.abs(conv[i] - prev[i]) / Math.max(Math.abs(prev[i]), convScale[i] || 0, 1e-300));
            }
            if (prevEnergy && prevEnergy.length === energy.length) {
                energyRel = 0;
                for (let i = 0; i < energy.length; i++) energyRel = Math.max(energyRel, Math.abs(energy[i] - prevEnergy[i]) / Math.max(Math.abs(prevEnergy[i]), 1e-300));
            }
            prev = conv; prevEnergy = energy;
            refineStats.change = isFinite(maxRel) ? maxRel : null;
            if (certQ0.length) this._passEnergies = { mesh, q: certQ0 };
            this._passWork = this._isWG ? null : passWork;
            // Report the pass and yield, so the UI paints each pass as it happens.
            if (onProgress) {
                onProgress({
                    iteration: it + 1, max_iterations: maxIters + 1,
                    energy_error: isFinite(energyRel) ? energyRel : 1,
                    param_error: isFinite(maxRel) ? maxRel : 1,
                    n_tris: mesh.nTris, nodes_x: mesh.nNodes, nodes_y: 0,
                });
                await new Promise(r => setTimeout(r, 0));
            }
            // The mutual resistance R[12] of a coupled pair converges slower than
            // eps (it needs the inter-trace gap resolved), so for differential pairs
            // keep refining past eps-convergence until a node floor is reached.
            const enoughNodes = mesh.nNodes >= minRefineNodes;
            // Count consecutive converged passes; only stop once minConvergedPasses in a
            // row meet the tolerance (reset the streak on any non-converged pass).
            if (maxRel < refTol && enoughNodes) convergedCount++; else convergedCount = 0;
            // Stop before the next pass would exceed the triangle budget: it splits
            // refineFrac of the triangles into about 4 each.
            const projTris = Math.round(mesh.nTris * (1 + 3 * refineFrac));
            if (shouldStop && shouldStop()) {
                console.log('Adaptive refinement stopped by user');
                refineStats.stop = 'user';
                break;
            }
            // The pass-to-pass gate measures the rate of approach, not the error: with
            // a per-pass error decay r near 1 the remaining error is (change)*r/(1 - r).
            // A tripped gate is certified first (_certifyStatic) and refinement goes on
            // if the certificate fails. A waveguide (no static solve) and a mesh past
            // certifyMaxTris (cert === null) stop on the gate alone.
            if (convergedCount >= minConvergedPasses) {
                let cert = null;
                if (certify && !this._isWG) {
                    try { cert = this._certifyStatic(mesh, refTol); } catch { cert = null; }
                    if (cert) this.certification = cert;
                    refineStats.gateCerts++;
                }
                if (!certify || this._isWG || !cert || cert.pass) { refineStats.stop = 'converged'; break; }
                convergedCount = 0;   // gate was optimistic — keep refining
            }
            if (it === maxIters) { refineStats.stop = 'iterations'; break; }
            // A full pass that would overrun the budget is cut down to the fraction that
            // fills it, unless that is too small a pass to be worth a solve.
            let passFrac = refineFrac, passTris = projTris;
            if (projTris > maxTris) {
                passFrac = (maxTris / mesh.nTris - 1) / 3;
                if (passFrac < MIN_LAST_PASS_FRAC) { refineStats.stop = 'budget'; break; }
                passTris = maxTris;
            }
            // The same projection against the eigensolve memory guard, from this pass's
            // own estimate: the per-triangle cost varies with the geometry.
            let passBytes = 0;
            for (const w of Object.values(passWork.byMode)) passBytes = Math.max(passBytes, (w.femCache && w.femCache.solveBytes) || 0);
            if (passTris * passBytes / mesh.nTris > MAX_SOLVE_BYTES) { refineStats.stop = 'memory'; break; }
            const marked = markTrianglesForRefinement(metric, passFrac);
            const refined = refineTriMesh(mesh, marked);
            refined.condRect = this.condRect;
            const mats = tagMaterials(refined, s.dielectrics);
            refined.epsMap = mats.epsMap; refined.lossMap = mats.lossMap;
            mesh = refined;
        }

        this.mesh = mesh;
        // Accuracy report: if refinement ended without a passing certificate
        // (iteration cap, triangle budget), measure the final mesh once so the
        // user gets an estimated error. A certificate that already covered this
        // mesh (pass or fail) is not recomputed.
        if (certify && !this._isWG) {
            let cert = this.certification;
            if (!cert || (!cert.pass && cert.tris !== mesh.nTris)) {
                try { cert = this._certifyStatic(mesh, refTol); this.certification = cert; }
                catch { /* keep whatever we had */ }
            }
            if (!cert) {
                this._certWarn = { type: 'accuracy', reason: 'certificate', mode: 'all', message:
                    `Full-wave mesh refinement stopped without an error estimate: the certificate ` +
                    `mesh is over its size cap or the check failed. The requested tolerance ` +
                    `(${(100 * refTol).toFixed(2)}%) is not verified.` };
            } else if (!cert.pass) {
                // Three failure regimes need three phrasings: pre-asymptotic (estimate
                // is only a lower bound), estimate over the tolerance, and estimate
                // under the tolerance but without the safety margin the certificate
                // requires (saying "stopped before reaching 1%: error is 0.7%" would
                // read as a contradiction).
                const pct = (x) => (100 * x).toFixed(2);
                const estStr = cert.preAsymptotic
                    ? `at least ${pct(cert.err)}% (mesh still pre-asymptotic — the estimate is a lower bound)`
                    : cert.err < refTol
                        ? `about ${pct(cert.err)}%, within the tolerance but without the ` +
                          `×${cert.safety ?? 1.5} margin needed to certify it`
                        : `about ${pct(cert.err)}%`;
                // `reason` matches the rectilinear backend's certificate warning: machine
                // consumers (the fuzzer's R-gate relaxation, the UI's warning dedup) key
                // on it to tell a certificate note from a loss-accuracy note.
                this._certWarn = { type: 'accuracy', reason: 'certificate', mode: 'all', message:
                    `Full-wave mesh refinement could not verify the requested tolerance ` +
                    `(${pct(refTol)}%): estimated remaining error is ${estStr}. ` +
                    `Increase Max Nodes / Max Iterations, or relax Tolerance.` };
                globalThis.__TRI_DEBUG__ && console.warn('[tri] ' + this._certWarn.message);
            }
        }
        this.solver.certification = this.certification;
        // Mesh quality of the final (post-refinement) mesh. Q = circumradius/(2·inradius),
        // ideal 1; a very high Qmax means a sliver that ill-conditions the FEM solve.
        // Surfaced to the UI as a warning (empty constraint args → quality metrics only).
        // Conductor-interior triangles are left out: they carry no field DOFs (every
        // node and edge inside metal is PEC in the static and eigen solves) and the
        // skin band re-refines them before the MQS solve, so their shape says nothing
        // about this mesh's accuracy. A rect thinner than its surface element size
        // (a 1 um trace on the thick-copper sizing) holds flat slivers of Q in the
        // hundreds that would otherwise trip the UI warning.
        // Nor the triangles squeezed between two geometry lines closer than their longest
        // edge: a layer thinner than the element size (a solder mask, or the thin cap of
        // a dielectric left over a trace) is meshed as slivers spanning it, its faces
        // held by the refiner, and their shape is the layer's aspect, which the field
        // along the layer does not need resolved. The lines are the edges of the
        // dielectric and conductor rects, each over its own span, and of the meshed box
        // (a layer under a ground wall).
        try {
            const skip = new Uint8Array(mesh.nTris);
            const cr = this.condRect, rects = cr.rects || [];
            const tolL = 1e-9 * (this.domain.x_max - this.domain.x_min);
            const boxes = (this.solver.dielectrics || []).filter(d => !d.shape)
                .map(d => [d.x_min, d.x_max, d.y_min, d.y_max])
                .concat(rects.filter(r => !r.shape).map(r => [r.xmin, r.xmax, r.ymin, r.ymax]));
            if ([cr.xmin_domain, cr.xmax_domain, cr.ymin_domain, cr.ymax_domain].every(Number.isFinite))
                boxes.push([cr.xmin_domain, cr.xmax_domain, cr.ymin_domain, cr.ymax_domain]);
            // Lines along axis a (0: horizontal, y = const; 1: vertical, x = const) as
            // [position, span lo, span hi].
            const lines = [0, 1].map(a => boxes.flatMap(b => a === 0
                ? [[b[2], b[0], b[1]], [b[3], b[0], b[1]]]
                : [[b[0], b[2], b[3]], [b[1], b[2], b[3]]]));
            // Gap between the nearest lines below and above [lo, hi] whose span overlaps
            // [c0, c1], the triangle's extent along the line.
            const gapAround = (a, lo, hi, c0, c1) => {
                let below = -Infinity, above = Infinity;
                for (const [p, s0, s1] of lines[a]) {
                    if (c1 < s0 - tolL || c0 > s1 + tolL) continue;
                    if (p <= lo + tolL && p > below) below = p;
                    if (p >= hi - tolL && p < above) above = p;
                }
                return above - below;
            };
            for (let t = 0; t < mesh.nTris; t++) {
                const v0 = mesh.tris[3 * t], v1 = mesh.tris[3 * t + 1], v2 = mesh.tris[3 * t + 2];
                const xs = [mesh.nodes[2 * v0], mesh.nodes[2 * v1], mesh.nodes[2 * v2]];
                const ys = [mesh.nodes[2 * v0 + 1], mesh.nodes[2 * v1 + 1], mesh.nodes[2 * v2 + 1]];
                const xc = (xs[0] + xs[1] + xs[2]) / 3, yc = (ys[0] + ys[1] + ys[2]) / 3;
                for (const r of rects) {
                    if (r.shape ? shapeContains(r, xc, yc, 0)
                        : (xc > r.xmin && xc < r.xmax && yc > r.ymin && yc < r.ymax)) { skip[t] = 1; break; }
                }
                if (skip[t]) continue;
                const edge = Math.max(Math.hypot(xs[1] - xs[0], ys[1] - ys[0]), Math.hypot(xs[2] - xs[1], ys[2] - ys[1]),
                    Math.hypot(xs[0] - xs[2], ys[0] - ys[2]));
                const x0 = Math.min(...xs), x1 = Math.max(...xs), y0 = Math.min(...ys), y1 = Math.max(...ys);
                if (gapAround(0, y0, y1, x0, x1) < edge || gapAround(1, x0, x1, y0, y1) < edge) skip[t] = 1;
            }
            const mq = checkMeshQuality(mesh, { skip });
            this.meshQuality = mq.metrics;
            if (this.solver) this.solver.meshQuality = mq.metrics;
        } catch { this.meshQuality = null; }
        // Reject a degenerate/collapsed mesh up front (the full-wave analogue of the
        // rectilinear validate_laplace_inputs guard) rather than producing NaN/Inf in the
        // eigensolve.
        const meshErrors = validateTriMesh(mesh, this.condRect);
        if (meshErrors.length)
            throw new Error('Full-wave mesh validation failed:\n' + meshErrors.map(e => ' - ' + e).join('\n'));
        if (this._isWG) this._prepareWaveguide(); else this._prepareStatic();
        this._materialKey = 'nominal';
        return mesh;
    }

    // Uniform nested refinement of a mesh for the certificate, see _certifyStatic.
    _nestedRefine(mesh) {
        const refined = refineTriMeshNested(mesh);
        refined.condRect = this.condRect;
        // Inherit the parent's material map (children 4t..4t+3 of parent t): the
        // certificate must solve the same problem on nested spaces.
        const epsMap = new Array(refined.nTris), lossMap = new Array(refined.nTris);
        for (let t = 0; t < mesh.nTris; t++) {
            for (let k = 0; k < 4; k++) { epsMap[4 * t + k] = mesh.epsMap[t]; lossMap[4 * t + k] = mesh.lossMap[t]; }
        }
        refined.epsMap = epsMap; refined.lossMap = lossMap;
        return refined;
    }

    // Static energies per mode on mesh. vecs: the modal vectors of an asymmetric pair
    // on the certified mesh. The modes of this mesh are then decomposed again and their
    // energies taken with its own vectors, as the reported modal C and C0 are: the
    // vectors move with the mesh too. A conductive fill takes the fixed vecs as drives.
    _staticEnergies(mesh, vecs = null) {
        const s = this.solver;
        const out = [];
        if (vecs && !this._conductiveFill()) {
            const m = this._modalStatics(mesh);
            const v2 = m ? m.vecs : vecs;
            const quad = (E, v) => v[0] * v[0] * E[0][0] + 2 * v[0] * v[1] * E[0][1] + v[1] * v[1] * E[1][1];
            for (const rm of this.modeNames) {
                const v = v2[rm === 'odd' ? 0 : 1];
                if (m) { out.push(quad(m.Ee, v), quad(m.Ea, v)); continue; }
                // Degenerate on this level: the fixed drive.
                const { abc } = modeConfig(rm, s.is_differential, this.symmetry, this.condRect.wallPEC);
                const fm = buildTriFreedomMap(mesh, this.condRect, abc), pot = this._modePotentials(rm, null, v);
                out.push(computeTriEnergy(solveTriStatic(mesh, fm, mesh.epsMap, pot, this.ctx.wasmSolver), mesh, mesh.epsMap),
                    computeTriEnergy(solveTriStatic(mesh, fm, null, pot, this.ctx.wasmSolver), mesh, null));
            }
            return out;
        }
        for (const rm of this.modeNames) {
            const { abc } = modeConfig(rm, s.is_differential, this.symmetry, this.condRect.wallPEC);
            const pot = vecs ? this._modePotentials(rm, null, vecs[rm === 'odd' ? 0 : 1])
                : drivePotentials(this.condRect, rm, this.symmetry);
            const fm = buildTriFreedomMap(mesh, this.condRect, abc);
            const phiAir = solveTriStatic(mesh, fm, null, pot, this.ctx.wasmSolver);
            // A conductive dielectric reports C' and G = omega C'' of the complex solve,
            // which are certified in place of the real-permittivity energy.
            if (this._conductiveFill()) {
                const cs = this._conductiveSolve(fm, pot, s.freq || 0, mesh);
                const W = cs.energy(cs.sol.re, cs.sol.im);
                out.push(W.re, computeTriEnergy(phiAir, mesh, null), W.im);
                continue;
            }
            const phiEps = solveTriStatic(mesh, fm, mesh.epsMap, pot, this.ctx.wasmSolver);
            out.push(computeTriEnergy(phiEps, mesh, mesh.epsMap), computeTriEnergy(phiAir, mesh, null));
        }
        return out;
    }

    _conductiveFill() {
        return !this._isWG && hasConductiveDielectric(this.solver.dielectrics);
    }

    // Reference size of static quantity i of q (_staticEnergies order) for relative
    // changes. The imaginary energy of a conductive solve is taken against at least
    // 1e-3 |W*|: a nearly lossless fill must not hold up convergence on its tiny
    // imaginary part.
    _staticScale(q, i) {
        if (!this._conductiveFill() || i % 3 !== 2) return Math.abs(q[i]);
        return Math.max(Math.abs(q[i]), 1e-3 * Math.hypot(q[i - 2], q[i]));
    }

    // Verification certificate. The mesh is refined uniformly and nested
    // (refineTriMeshNested, red split) and the statics re-solved:
    //   d1 = max relative change of (W_eps, W_air) over the modes, mesh -> level 1
    //   error = d1 / (1 - r), r the level-to-level error ratio
    // On a nested P2 hierarchy r is set by the strongest field singularity: the energy
    // error goes as h^(2*lambda), r ~0.40 at a conductor corner (lambda = 2/3) and 0.5
    // at a knife edge (lambda = 1/2), so R_BOUND = 0.5 bounds it from one level. Every
    // reported static quantity is a combination of W_eps and W_air, and the eigensolve
    // is anchored to the statics (_eigenBias), so this is the error of the results.
    //   d1 < 5e-5             -> pass on the bound, below the linear-solver reproducibility
    //   d1*safety >= tol      -> fail without a second level
    //   2*d1*safety < tol     -> pass on the bound (rSource 'bound')
    //   otherwise a level 2 (16x the base mesh) measures r when it fits certifyMaxTris:
    //     r >= certifyRMax is pre-asymptotic and fails, else err = d1/(1 - r) decides.
    //     Over the cap it fails on the bound, and a base whose level 1 is over the cap
    //     returns null.
    // safety (certifySafety, 1.5) applies to the decision only, err is the estimate.
    // The result has the shape of FieldSolver2D._certifyStatic:
    //   { pass, err, d1, r, rSource, levels, safety, preAsymptotic?, tris }
    // rSource is 'bound', 'measured' (level-2 ratio) or null (no r used).
    _certifyStatic(mesh, tol) {
        const maxDiff = (a, b) => {
            let m = 0;
            for (let i = 0; i < a.length; i++)
                m = Math.max(m, Math.abs(a[i] - b[i]) / Math.max(this._staticScale(b, i), 1e-300));
            return m;
        };
        const GROW = 4;                                   // red split: 4 children per triangle
        const cap = this.opts.certifyMaxTris ?? 150000;
        if (mesh.nTris * GROW > cap) return null;
        const rMax = this.opts.certifyRMax ?? 0.7;
        const safety = this.opts.certifySafety ?? 1.5;
        const R_BOUND = 0.5;                              // knife-edge rate, worst singularity
        // Level 0 is exactly what the refinement pass on this mesh already solved
        // (same freedom map, same drives), reuse it rather than re-solving.
        // An asymmetric pair is certified on its modal quantities, see _staticEnergies.
        const vecs = (this._certModal && this._certModal.mesh === mesh) ? this._certModal.vecs : null;
        const pe = this._passEnergies;
        const q0 = (pe && pe.mesh === mesh) ? pe.q : this._staticEnergies(mesh, vecs);
        const m1 = this._nestedRefine(mesh);
        const q1 = this._staticEnergies(m1, vecs);
        const d1 = maxDiff(q0, q1);
        const base = { tris: mesh.nTris, d1, safety };
        const errBound = d1 / (1 - R_BOUND);
        if (d1 < 5e-5) return { ...base, pass: true, err: errBound, r: R_BOUND, rSource: 'bound', levels: 1 };
        if (d1 * safety >= tol)
            return { ...base, pass: false, err: d1, r: null, rSource: null, levels: 1 };
        if (errBound * safety < tol)
            return { ...base, pass: true, err: errBound, r: R_BOUND, rSource: 'bound', levels: 1 };
        // Borderline: only a measured ratio below the bound can still certify this mesh.
        if (m1.nTris * GROW > cap)
            return { ...base, pass: false, err: errBound, r: R_BOUND, rSource: 'bound', levels: 1 };
        const m2 = this._nestedRefine(m1);
        const q2 = this._staticEnergies(m2, vecs);
        const r = maxDiff(q1, q2) / d1;
        if (r >= rMax)
            return { ...base, pass: false, err: d1, r, rSource: 'measured', levels: 2, preAsymptotic: true };
        const err = d1 / (1 - Math.min(r, rMax));
        return { ...base, pass: err * safety < tol, err, r, rSource: 'measured', levels: 2 };
    }

    // Rectangular waveguide path
    //
    // Reference frequency for the one eigensolve this medium runs: 1.5x cutoff.
    //
    // kc² = γ² + k0²·εr is a cancellation of two large numbers, so the relative error in
    // γ² is amplified by (f/fc)² into kc², x100 at 10*fc, only x2.25 at 1.5*fc. Pinning
    // it to a multiple of fc rather than the user's frequency also makes the refined mesh
    // independent of the sweep range.
    wgRefFreq() { return 1.5 * this.solver.fc; }

    // One adaptive-refinement pass for the waveguide. Replaces the static energy /
    // quasi-TEM eps_eff pair with the two quantities that actually have an analytic answer
    // here, and refines on the projected-Ht ZZ metric alone (there is no static field to
    // blend in, and the walls are where the loss integral lives anyway).
    _wgRefinePass(mesh) {
        const s = this.solver;
        const f = this.wgRefFreq();
        const { abc } = modeConfig('single', false, this.symmetry, this.condRect.wallPEC);
        const fm = buildTriFreedomMap(mesh, this.condRect, abc);
        const seed = analyticSeedDofs(mesh, fm, wgFundamentalEfun(s));
        let wg = null;
        try {
            wg = waveguideEigen(this.ctx, mesh, fm, abc, this.condRect, mesh.epsMap, f,
                seed, s.kc_analytic);
        } catch { wg = null; }
        // Keep the convergence vector a consistent length across passes when a pass fails.
        if (!wg) return { metric: null, conv: [s.kc_analytic, 0], energy: [s.kc_analytic] };

        // Converge on kc and on alpha_c. The two quantities with an exact analytic answer
        // here, both evaluated at the same fRef every pass so this is a relative test.
        //
        // kc is the binding one. alpha_c is a pure SURFACE integral, which is what makes it
        // converge last on every other medium, but
        // a waveguide has straight walls and a smooth sinusoidal mode, no
        // corner singularities or polygonized curve, so measured it is
        // converged to five figures on the coarsest usable mesh while kc is
        // still moving. It stays in the vector anyway: it is cheap next to the
        // eigensolve, and it is the only thing that would notice a mesh
        // resolving the bulk field but not the wall currents.
        const beta = Math.sqrt(Math.max(-wg.g2Re, 0));
        // alpha_c does not depend on the impedance normalization, so the sharp-cornered
        // ratio serves a rounded guide too.
        const { kappa } = wgGeom(s);
        const Zpv = beta > 0 ? kappa * 2 * Math.PI * f * MU0 / beta : 1;
        const wgState = { fm, vRe: wg.vRe, vIm: wg.vIm, projCache: {},
            lossMask: buildLossEdges(mesh, fm, this.condRect) };
        const conv = [wg.kc, this._wgConductorLoss(mesh, wgState, f, beta, Zpv).alpha_c_np];

        let zz = null;
        try {
            zz = computeHtZZMetric(mesh, fm, wg.vRe, wg.vIm, wg.g2Re, wg.g2Im, f,
                this.condRect.rects, null, this.ctx.wasmSolver);
        } catch { zz = null; }
        let metric = null;
        if (zz) {
            let mZ = 0;
            for (let i = 0; i < zz.length; i++) if (zz[i] > mZ) mZ = zz[i];
            metric = new Float64Array(zz.length);
            if (mZ > 0) for (let i = 0; i < zz.length; i++) metric[i] = zz[i] / mZ;
        }
        return { metric, conv, energy: [wg.kc] };
    }

    // Waveguide substitute for _prepareStatic. What the rest of the backend actually needs
    // from that method is a freedom map, a resampled field for plotting, and something to
    // centre the eigen shift on; all three come from ONE eigensolve of the fundamental.
    //
    // The eigenvector is then reused at every sweep frequency, exactly rather than
    // approximately: kc is geometric, and projectH builds Ht from (Et, ∇Ez, γ) with
    // Ez ≡ 0 for a TE mode, so the only frequency dependence is through γ and ω, both
    // passed as arguments. The eigenvector's arbitrary scale cancels in h2dl/P.
    _prepareWaveguide() {
        const s = this.solver, mesh = this.mesh;
        const { abc } = modeConfig('single', false, this.symmetry, this.condRect.wallPEC);
        const fm = buildTriFreedomMap(mesh, this.condRect, abc);
        const seed = analyticSeedDofs(mesh, fm, wgFundamentalEfun(s));
        const wg = waveguideEigen(this.ctx, mesh, fm, abc, this.condRect, mesh.epsMap,
            this.wgRefFreq(), seed, s.kc_analytic);
        if (!wg) throw new Error(
            'Waveguide eigensolve failed: no physical mode converged at the reference ' +
            'frequency. Check the guide dimensions and the Max Nodes budget.');

        // Sanity gate against the closed form. Outside it the mesh, the boundary conditions
        // or the pick went wrong, and the analytic kc is the honest fallback, unlike the
        // quasi-static eps the quasi-TEM path falls back to, which is meaningless here.
        // Rounded corners and ridges have no closed form (kc_analytic is an estimate), so the
        // solved kc stands and Zpv/Z_TE comes from the field.
        const rounded = !!s.wall_shaped;
        const gated = !rounded && Math.abs(wg.kc / s.kc_analytic - 1) > 0.02;
        const kc = gated ? s.kc_analytic : wg.kc;
        const kappa = rounded ? wgKappaFromField(mesh, fm, wg.vRe, wg.vIm, s) : wgGeom(s).kappa;

        this._staticGrid = buildGridFromMesh(mesh, this.domain, { resolution: this.opts.resolution });
        this._plotRects = [];   // no conductors to clamp the resampler's E baseline against
        const fields = resampleModeField(mesh, fm, wg.vRe, wg.vIm, this.domain,
            { resolution: this.opts.resolution, grid: this._staticGrid });
        // Without a closed form the second cutoff is solved as well.
        const kc2 = rounded ? this._wgSecondCutoff(mesh, fm, abc, kc) : null;
        this._wg = { fm, abc, seed, kc, kc2, kcRaw: wg.kc, gated, kappa,
            vRe: wg.vRe, vIm: wg.vIm, g2Re: wg.g2Re, g2Im: wg.g2Im,
            fields, projCache: {}, lossMask: buildLossEdges(mesh, fm, this.condRect) };
        // solveModes and solveAt's plotting writeback both index _static by mode name;
        // populating it here keeps them branch-free. modeNames is ['single'] (a waveguide
        // is never differential), and `fields` is the SAME object as _wg.fields.
        this._static = { single: { fm, abc, kC: 2, phiEps: null, C0: null, W_loss: null,
            eps_eff_static: null, Z_static: null, fields } };
    }

    // Cutoff wavenumber of the second mode of the guide, null when the search fails.
    // The two modes of highest eps_eff are sliced out at a frequency above the estimated
    // second cutoff, raised until two propagate. A degenerate pair gives kc itself.
    _wgSecondCutoff(mesh, fm, abc, kc) {
        const er = maxEpsRe(mesh.epsMap);
        try {
            const dec = assembleTriFEMDecomposed(mesh, fm, mesh.epsMap, abc, this.condRect);
            let kTop = 1.3 * Math.max(this.solver.kc2_analytic, kc);
            for (let i = 0; i < 4; i++, kTop *= 1.4) {
                // k^2 er = kTop^2: a mode of cutoff kc has eps_eff = er (1 - (kc/kTop)^2).
                const k2 = kTop * kTop / er;
                const fem = femFromDecomposition(dec, k2);
                if (!fem || eigenSolveBytes(fem.N, fem) > MAX_SOLVE_BYTES) return null;
                const e1 = er * (1 - (kc / kTop) ** 2);
                const sl = sliceModes(this.ctx, fem, k2, 1e-3 * er, 1.01 * er, e1 * (1 + 1e-3), 2);
                if (sl.modes.length >= 2) return Math.sqrt(Math.max(er - sl.modes[1].e, 0) * k2);
            }
        } catch { /* the estimate stands */ }
        return null;
    }

    // H of the waveguide mode projected at f and propagation constant beta, and the
    // power it carries: { projH, P }, P = 0 when the projection fails.
    _wgProjectH(mesh, wg, f, beta) {
        try {
            const projH = projectH(mesh, wg.fm, wg.vRe, wg.vIm, { re: 0, im: beta }, f,
                this.ctx.wasmSolver, wg.projCache);
            const P = Math.abs(computePoyntingFromProjectedH(mesh, wg.fm, wg.vRe, wg.vIm,
                projH.htRe, projH.htIm, 2 * Math.PI * f * MU0, projH.hDofs));
            return { projH, P };
        } catch {
            return { projH: null, P: 0 };
        }
    }

    // Surface impedance of the waveguide wall at f, with its roughness and plating.
    _wgWallZs(f) {
        const s = this.solver, sigma = s.sigma_cond ?? 5.8e7, pl = s.plating;
        return (pl && pl.sigma > 0)
            ? calculate_Zrough_layered(f, sigma, pl.rq ?? s.rq ?? 0, pl.sigma, pl.thickness ?? 0,
                pl.rq_interface ?? pl.rq ?? s.rq ?? 0)
            : calculate_Zrough(f, sigma, s.rq ?? 0);
    }

    // Conductor loss of a waveguide mode at f. Returns { alpha_c_np, R_ac }.
    //
    // solveConductorLoss needs NO waveguide special-casing: with an empty rect list
    // signal_area is 0, so R_dc = 0, R_combined = R_ac, and alpha_c = R_ac/(2·Z0) is
    // exactly the Z0-independent alpha_c_ac = Rs*h2dl/(4*P), the Z0 passed in cancels.
    // Passing Zpv makes the R_ac it returns the series resistance this medium's equivalent
    // circuit wants, so one call yields both numbers.
    //
    // Roughness and plating are applied HERE rather than through buildSurfaceGroups: that
    // path resolves a surface impedance per (rect, face), and a waveguide has no rects at
    // all, so every wall edge would silently fall through to bare metal. The wall is ONE
    // continuous surface, so a single scalar Zs.re/Rs scaling is exact, the same
    // convention the per-face groups use on the quasi-TEM path.
    //
    // lossW, when given, replaces the wall integral: the smooth-metal R_ac * beta^2 / Rs
    // (returned as lossW by an evaluated call). For a fixed mode pattern H_z scales as
    // 1/omega and H_t as beta/omega, so this is c1 + c2*beta^2 up to the corner model of
    // sharp ridge tips, finite at cutoff and smooth in f: the quantity the interpolating
    // sweep splines (see wgSweepModel).
    _wgConductorLoss(mesh, wg, f, beta, Zpv, lossW = null) {
        const s = this.solver;
        const sigma = s.sigma_cond ?? 5.8e7;
        const omega = 2 * Math.PI * f;
        if (!(beta > 0)) return { alpha_c_np: 0, R_ac: 0, X_ac: 0, lossW: 0 };
        const delta = Math.sqrt(2 / (omega * MU0 * sigma));
        const Rs = 1 / (sigma * delta);
        let loss;
        if (lossW != null) {
            const R_ac = lossW * Rs / (beta * beta);
            loss = { R_ac, alpha_c: R_ac / (2 * Zpv) };
        } else {
            const { projH, P } = this._wgProjectH(mesh, wg, f, beta);
            if (!(P > 1e-30)) {
                this._warnOnce({ type: 'wg-loss-failed', freq: f, message:
                    'The waveguide conductor-loss evaluation failed at this frequency: the reported ' +
                    'conductor loss is zero.' });
                return { alpha_c_np: 0, R_ac: 0, X_ac: 0, lossW: 0 };
            }
            // The wall ring is a ground with no DC term and is not passed. Its only corners
            // with a field singularity are sharp ridge tips, which the solver lists.
            loss = solveConductorLoss(s.wall_corner_rects || [], f, sigma, mesh, wg.fm,
                wg.vRe, wg.vIm, -beta * beta, 0, P, Zpv, mesh.epsMap, wg.lossMask,
                projH, this.ctx.wasmSolver);
            lossW = loss.R_ac * beta * beta / Rs;
        }
        // Surface finish: smooth-metal Rs is what solveConductorLoss assumed.
        const Zs = this._wgWallZs(f);
        // Re(Zs) carries the loss and Im(Zs) the internal inductance; solveConductorLoss
        // evaluated BOTH at the smooth Rs, so each is recovered by its own scaling of the
        // same integral. Smooth metal has Zs = Rs(1+j) => fX = fR, which is why a bare
        // guide is unchanged by carrying X_ac.
        const fR = Rs > 0 ? Zs.re / Rs : 1;
        const fX = Rs > 0 ? Zs.im / Rs : 1;
        return { alpha_c_np: loss.alpha_c * fR, R_ac: loss.R_ac * fR, X_ac: loss.R_ac * fX, lossW };
    }

    // Per-frequency result for the waveguide fundamental. Everything here is analytic in f
    // on top of the single cached eigensolve: kc is geometric, so beta, the impedances and
    // alpha_d follow in closed form, and alpha_c reuses the cached eigenvector.
    //
    // The reported impedance is the POWER-VOLTAGE definition Zpv = kappa*Z_TE, which for
    // TE10 follows exactly from V = E0*b and P = E0²ab/(4*Z_TE). Waveguide impedance is not
    // unique, the choice is a normalization, and every normalization-independent quantity
    // here (gamma, eps_eff, alpha) is unaffected by it.
    //
    // lossW: the wall-loss factor to use in place of the wall integral (interpolating
    // sweep), see _wgConductorLoss.
    _waveguideModeAtFreq(f, lossW = null) {
        const s = this.solver, mesh = this.mesh, wg = this._wg;
        const kc = wg.kc;
        const omega = 2 * Math.PI * f;
        const k0 = omega / c0;
        // Read the fill from the MESH so causal materials are tracked automatically.
        const er = maxEpsRe(mesh.epsMap);
        const tand = wgFillTand(mesh);
        const kappa = wg.kappa;
        const fc = c0 * kc / (2 * Math.PI * Math.sqrt(er));
        const fc2 = wg.kc2 ? c0 * wg.kc2 / (2 * Math.PI * Math.sqrt(er)) : s.fc2;
        const warn = (type, message) => this._warnOnce({ type, mode: 'single', freq: f, message });
        if (wg.gated) {
            warn('wg-kc-gate',
                `Waveguide cutoff from the field solve (${(wg.kcRaw / (2 * Math.PI) * c0 / 1e9).toFixed(3)} GHz) ` +
                `disagrees with the closed form by more than 2%, the mesh is too coarse. ` +
                `Falling back to the analytic cutoff. Increase Max Nodes.`);
        }
        if (fc2 && f >= fc2) {
            warn('wg-overmoded',
                `${(f / 1e9).toFixed(3)} GHz is at or above the ${(fc2 / 1e9).toFixed(3)} GHz second ` +
                `cutoff, the guide is over-moded. Only the fundamental mode is reported. ` +
                `Use the Modes tab to inspect the higher-order modes.`);
        }

        const g2 = kc * kc - k0 * k0 * er;
        if (g2 >= 0) {
            // Below cutoff. Only the attenuation is meaningful. Everything else is reported
            // as NaN so the Results traces break cleanly at cutoff instead of autoscaling
            // around the (correct, but large and negative) evanescent shunt capacitance.
            warn('wg-cutoff',
                `${(f / 1e9).toFixed(3)} GHz is below the ${(fc / 1e9).toFixed(3)} GHz cutoff. ` +
                `The mode is evanescent, so only the attenuation is reported.`);
            return {
                mode: 'single', Z0: NaN, eps_eff: NaN, eps_eff_mode: NaN, C: NaN, C0: NaN,
                RLGC: { R: NaN, L: NaN, G: NaN, C: NaN },
                Zc: new Complex(NaN, NaN),
                alpha_c: NaN, alpha_d: NaN, alpha_total: NP_TO_DB * Math.sqrt(g2),
                L_internal: NaN, L_external: NaN,
                kc, fc, fc2, beta: 0, Z_TE: NaN, Zpv: NaN, belowCutoff: true,
                self_referenced: true,
                V: null, Ex: wg.fields.Ex, Ey: wg.fields.Ey,
            };
        }

        const beta = Math.sqrt(-g2);
        const Z_TE = omega * MU0 / beta;          // = k0·eta0/beta, independent of er
        const Zpv = kappa * Z_TE;
        const { alpha_c_np, R_ac, X_ac, lossW: wg_loss_w } = this._wgConductorLoss(mesh, wg, f, beta, Zpv, lossW);
        const alpha_d_np = k0 * k0 * er * tand / (2 * beta);

        // Exact per-unit-length equivalent circuit of the mode, normalized to Zpv:
        //   series Z = j*omega*mu0*kappa  (+ the wall surface resistance)
        //   shunt  Y = (omega*eps0*er*tand + j*omega*eps0*er − j*kc²/(omega*mu0)) / kappa
        // It reproduces gamma and Zc exactly, and c0²*L*C = er - (kc/k0)² falls out with
        // kappa cancelling. The R/G split is normalization-dependent, gamma is not, so the
        // reported eps_eff is the phase value (beta/k0)² from gamma.
        const L_external = kappa * MU0;
        // The wall's internal inductance is its surface REACTANCE over omega, not its
        // resistance: those coincide only while Zs = Rs(1+j), which a rough or plated
        // wall breaks (Im(Zs)/Re(Zs) reaches ~5 at 1 um rms). Bare walls are unchanged.
        const wallDelta = Math.sqrt(2 / (omega * MU0 * (s.sigma_cond ?? 5.8e7)));
        const L_internal = omega > 0
            ? X_ac / omega * slabCoth((s.wall_thickness ?? 1e-3) / wallDelta).im : 0;
        const L = L_external + L_internal;
        const C = (eps0 * er - kc * kc / (omega * omega * MU0)) / kappa;
        const G = omega * eps0 * er * tand / kappa;
        const R = R_ac;
        const Zser = new Complex(R, omega * L), Zsh = new Complex(G, omega * C);
        const Zc = Zser.div(Zsh).sqrt();
        return {
            mode: 'single',
            Z0: Zpv,
            eps_eff: phaseEpsEff(Zser, Zsh, omega), eps_eff_mode: er - (kc / k0) ** 2,
            C, C0: eps0,
            RLGC: { R, L, G, C },
            Zc,
            alpha_c: NP_TO_DB * alpha_c_np, alpha_d: NP_TO_DB * alpha_d_np,
            alpha_total: NP_TO_DB * (alpha_c_np + alpha_d_np),
            L_internal, L_external,
            kc, fc, fc2, beta, Z_TE, Zpv, belowCutoff: false, wg_loss_w,
            // There is no external TEM reference for a guide: the S-parameter paths
            // normalize each point to Zc, giving S11 = 0 and S21 = exp(-gamma*L).
            self_referenced: true,
            V: null, Ex: wg.fields.Ex, Ey: wg.fields.Ey,
        };
    }

    // Lowest propagating frequency of the fundamental under the active material model.
    // The causal fill permittivity moves with f, so the cutoff is a fixed point.
    _wgCutoffFreq() {
        const d = this.solver.dielectrics[0], kc = this._wg.kc;
        const causal = !!this.solver.use_causal_materials;
        const er0 = d.epsilon_r, td = d.tan_delta || 0;
        const erAt = (f) => (!causal || Math.abs(er0 - 1) < 1e-6 || Math.abs(td) < 1e-10) ? er0
            : djordjevic_sarkar(f, er0, td, this.opts.causalFref ?? 1e9).eps_real;
        let fc = c0 * kc / (2 * Math.PI * Math.sqrt(er0));
        for (let i = 0; i < 8; i++) fc = c0 * kc / (2 * Math.PI * Math.sqrt(erAt(fc)));
        return fc;
    }

    // Frequency model of the waveguide for the interpolating sweep (ModelSweep). Above
    // cutoff the only quantity that is not closed form is the wall-loss factor
    // wg_loss_w: it is sampled and splined, and every output point is then evaluated
    // in closed form around it. C (zero at cutoff) and the below-cutoff points never
    // reach a spline.
    wgSweepModel() {
        return {
            // Samples start a hair above cutoff, where the factor is already flat.
            range: (fMin, fMax) => {
                const fc = this._wgCutoffFreq();
                if (!(fMax > fc)) return null;
                return [Math.min(fMax, Math.max(fMin, fc * (1 + 1e-4))), fMax];
            },
            sample: (result) => ({ w: result.modes[0].wg_loss_w ?? 0 }),
            // The factor is c1 + c2*beta^2, a straight line in f^2 for a fixed fill.
            axis: (f) => f * f * 1e-18,
            evaluate: (f, v) => this.solveAt(f, { skipFieldResample: true, wgLossW: v ? v.w : null }),
        };
    }

    _prepareStatic() {
        const { mesh } = this;
        const s = this.solver;
        this._static = {};
        this._plotCache = null;
        // Resample fields onto a graded grid derived from the triangle mesh itself:
        // grid-line density follows the adaptively refined mesh (fine at corners,
        // surfaces and gaps — exactly where the solution needed resolution), with the
        // conductor/dielectric interface lines forced in so sub-grid-thickness features
        // keep crisp plateaus instead of aliasing into spurious contour bands. This
        // replaces the FDM mesher's geometry-heuristic grid, which knew nothing about
        // where the field actually concentrates.
        const forcedX = [], forcedY = [];
        for (const r of [...(s.conductors || []), ...(s.dielectrics || [])]) {
            // A shaped body has no axis-aligned interfaces to force lines onto.
            if (r.shape) continue;
            forcedX.push(r.x_min, r.x_max);
            forcedY.push(r.y_min, r.y_max);
        }
        // Near-surface companion lines (the FDM mesher's "boundary line" trick): one
        // grid line a conductor-dimension/20 outside each face. The row ON a face
        // carries the one-sided surface gradient; without a nearby second row the
        // segment down to it spans the whole first (coarse-mesh) cell and any surface
        // bias shows as a visible kink where contours meet the ground. With the
        // companion line the segment is ~µm-scale and the join renders clean.
        for (const r of (s.conductors || [])) {
            if (r.shape) continue;   // no flat faces to place a companion line beside
            const off = Math.min(r.x_max - r.x_min, r.y_max - r.y_min) / 20;
            if (!(off > 0)) continue;
            forcedX.push(r.x_min - off, r.x_max + off);
            forcedY.push(r.y_min - off, r.y_max + off);
        }
        const grid = buildGridFromMesh(mesh, this.domain, {
            resolution: this.opts.resolution, forcedX, forcedY, mirrorX: this.symmetry,
        });
        // Cached for the per-frequency causal-materials rebuild (_applyMaterials), which re-runs
        // the same static preparation under the updated permittivity.
        this._staticGrid = grid;
        // Conductor rects in full-domain coordinates for the resampler's E-baseline
        // clamping — taken from the solver geometry because it includes the ground
        // planes (mesh.condRect.rects only carries the non-wall conductors).
        this._plotRects = (s.conductors || [])
            .map(c => ({ xmin: c.x_min, xmax: c.x_max, ymin: c.y_min, ymax: c.y_max, shape: c.shape || null }));
        // Asymmetric differential pair on the full domain: the odd/even excitation basis is
        // NOT the modal basis (the two traces sit in different environments), so driving
        // odd/even and picking one eigenmode per drive can return the SAME eigenmode twice
        // (e.g. broadside stripline with an unequal er stack). Use the genuine line modes
        // instead — the eigenvectors of [C0]⁻¹[C] from per-trace drives.
        // The last refinement pass solved exactly these statics (same mesh, freedom
        // map, drives and material map) and assembled the pencil for its eigensolve
        // at fRef; reuse them rather than recompute (this._passWork, buildMesh). The
        // modal path below derives its own basis and does not use them.
        const pw = (this._passWork && this._passWork.mesh === mesh) ? this._passWork.byMode : null;
        this._passWork = null;
        if (s.is_differential && !this.symmetry &&
            this._prepareStaticModal(grid, s.use_causal_materials ? 'defer' : 'build')) return;
        for (const mode of this.modeNames) {
            const { abc, kC } = modeConfig(mode, s.is_differential, this.symmetry, this.condRect.wallPEC);
            const w = (pw && pw[mode] && pw[mode].epsMap === mesh.epsMap) ? pw[mode] : null;
            const fm = w ? w.fm : buildTriFreedomMap(mesh, this.condRect, abc);
            const pot = drivePotentials(this.condRect, mode, this.symmetry);
            const phiEps = w ? w.phiEps : solveTriStatic(mesh, fm, mesh.epsMap, pot, this.ctx.wasmSolver);
            const phiAir = w ? w.phiAir : solveTriStatic(mesh, fm, null, pot, this.ctx.wasmSolver);
            const W_eps = w ? w.W_eps : computeTriEnergy(phiEps, mesh, mesh.epsMap);
            const W_air = w ? w.W_air : computeTriEnergy(phiAir, mesh, null);
            const W_loss = computeTriEnergy(phiEps, mesh, mesh.lossMap);
            const C0 = kC * eps0 * W_air;                 // vacuum cap (geometric)
            const eps_eff_static = W_eps / W_air;
            const parity = this.symmetry ? (mode === 'odd' ? 'odd' : 'even') : null;
            // With causal materials the first solveAt immediately re-solves the statics
            // under eps(f) and resamples again, so resampling here would be thrown away.
            // _applyMaterials fills st.fields in whenever it is still missing.
            const fields = s.use_causal_materials ? null : resampleStatic(mesh, phiEps, this.domain,
                { resolution: this.opts.resolution, parity, grid, rects: this._plotRects });
            this._static[mode] = {
                fm, abc, kC, phiEps, phiAir, C0, W_loss, eps_eff_static,
                Z_static: 1 / (c0 * Math.sqrt(C0 * eps_eff_static * C0)),
                fields,
                // Closed-pick pencil decomposition from the pass (fullwaveMode's own
                // identity-validated cache) and its eigenmode at fRef, which the first
                // solveAt asks for again (_eigenPick).
                femCache: w ? w.femCache : undefined,
                fwSeed: (w && w.fw) ? { f: w.fRef, fw: w.fw, epsMap: w.epsMap, phiEps: w.phiEps } : undefined,
            };
        }
    }

    // General two-conductor modal analysis for an asymmetric differential pair (full domain).
    // Drives each trace independently to assemble the full 2×2 capacitance matrices [C]
    // (dielectric) and [C0] (vacuum), diagonalises [C0]⁻¹[C] to get the two genuine line
    // modes (eps_eff = eigenvalues, modal voltage ratios = eigenvectors), and builds each
    // mode's static field as the eigenvector combination of the per-trace fields. The two
    // modes are labelled odd/even by differential character (opposite-sign components → odd)
    // so the downstream result assembly is unchanged. For a symmetric pair the eigenvectors
    // come out as [1,∓1], reproducing the existing odd/even basis exactly.
    // fieldsMode: 'build' resamples the plot fields, 'defer' leaves them null (the
    // causal re-solve in _applyMaterials supersedes them immediately), 'reuse' keeps the
    // ones already there (mid-sweep: nothing displays them, see _applyMaterials).
    _prepareStaticModal(grid, fieldsMode = 'build') {
        const { mesh } = this;
        const s = this.solver;
        const roles = this.condRect.rectRoles;
        const { abc, kC } = modeConfig('odd', true, false, this.condRect.wallPEC);
        const fm = buildTriFreedomMap(mesh, this.condRect, abc);
        // Per-trace drives (positive- and negative-polarity signal conductors).
        const potA = roles.map(r => (r.is_signal && (r.polarity || 1) > 0) ? 1 : 0);
        const potB = roles.map(r => (r.is_signal && (r.polarity || 1) < 0) ? 1 : 0);
        // Both polarities must actually be present in the meshed domain — a missing
        // group (both traces tagged +, or one clipped out) makes phiB ≡ 0 and C0m
        // singular, producing a silent NaN cascade in the classifier. Fall back to
        // the odd/even drive instead.
        if (!potA.some(v => v) || !potB.some(v => v)) { this._modalPhys = null; return false; }
        const phiA = solveTriStatic(mesh, fm, mesh.epsMap, potA, this.ctx.wasmSolver);
        const phiB = solveTriStatic(mesh, fm, mesh.epsMap, potB, this.ctx.wasmSolver);
        const phiAa = solveTriStatic(mesh, fm, null, potA, this.ctx.wasmSolver);
        const phiBa = solveTriStatic(mesh, fm, null, potB, this.ctx.wasmSolver);
        // 2×2 capacitance matrices via the energy form W = ½·vᵀ·C·v.
        const We = X => computeTriEnergy(X, mesh, mesh.epsMap);
        const Wa = X => computeTriEnergy(X, mesh, null);
        const eaa = We(phiA), ebb = We(phiB), eab = We(combineStatic(1, phiA, 1, phiB));
        const aaa = Wa(phiAa), abb = Wa(phiBa), aab = Wa(combineStatic(1, phiAa, 1, phiBa));
        const C = [[2 * eaa, eab - eaa - ebb], [eab - eaa - ebb, 2 * ebb]];
        const C0m = [[2 * aaa, aab - aaa - abb], [aab - aaa - abb, 2 * abb]];
        // Shared symmetric/degenerate/modal decision (thresholds, ordering — see
        // classifyModalDecomposition; the rectilinear backend uses the identical guard).
        // The energy-form matrices are scaled to physical F/m by kC·ε0 first (same factor
        // as the per-mode C0 = kC·ε0·W_air), so physMatrix comes out in SI units.
        // Symmetric: return false and let _prepareStatic do the odd/even prep, with no
        // physMatrix. Degenerate: physMatrix without Tv still drives the asymmetric
        // 4-port S-matrix while _prepareStatic builds the odd/even per-mode static.
        const ksc = kC * eps0;
        const sc2 = (M, s) => [[M[0][0] * s, M[0][1] * s], [M[1][0] * s, M[1][1] * s]];
        const { physMatrix, modalVecs } = classifyModalDecomposition(
            sc2(C, ksc), sc2(C0m, ksc), s.conductors, s.dielectrics);
        this._modalPhys = physMatrix;
        // Vacuum [C0] for the per-frequency decomposition of a conductive fill (_conductiveModal).
        this._modalC0 = sc2(C0m, ksc);
        this._condModalCache = null;
        // Dielectric loss matrix over omega, [G11, G12, G22] / omega, the same energy form
        // on the loss map (G = omega kC eps0 W_loss per mode).
        if (physMatrix) {
            const Wl = X => computeTriEnergy(X, mesh, mesh.lossMap);
            const laa = Wl(phiA), lbb = Wl(phiB), lab = Wl(combineStatic(1, phiA, 1, phiB));
            physMatrix.Gw = [2 * laa * ksc, (lab - laa - lbb) * ksc, 2 * lbb * ksc];
        }
        if (!modalVecs) return false;
        ['odd', 'even'].forEach((label, li) => {
            const v = modalVecs[li];
            const phiEps = combineStatic(v[0], phiA, v[1], phiB);
            const phiAir = combineStatic(v[0], phiAa, v[1], phiBa);
            const W_air = Wa(phiAir);
            const C0 = kC * eps0 * W_air;
            const eps_eff_static = We(phiEps) / W_air;
            const prevFields = this._static[label] && this._static[label].fields;
            const fields = fieldsMode === 'defer' ? null
                : (fieldsMode === 'reuse' && prevFields) ? prevFields
                : resampleStatic(mesh, phiEps, this.domain,
                    { resolution: this.opts.resolution, parity: null, grid, rects: this._plotRects });
            this._static[label] = {
                fm, abc, kC, phiEps, phiAir, C0, W_loss: computeTriEnergy(phiEps, mesh, mesh.lossMap),
                eps_eff_static,
                Z_static: 1 / (c0 * Math.sqrt(C0 * eps_eff_static * C0)),
                fields, modalVec: v,
            };
        });
        return true;
    }

    // Line modes of an asymmetric pair on a refinement-pass mesh (see _modalStatics).
    // The vectors are kept for the certificate.
    _passModal(mesh) {
        const m = this._modalStatics(mesh);
        this._certModal = m ? { mesh, vecs: m.vecs } : null;
        return m;
    }

    // Per-trace statics of a full-domain pair on the shared freedom map and the modal
    // vectors of [C0]^-1 [C], the decomposition _prepareStaticModal makes on the final
    // mesh, with the energy matrices Ee / Ea (energy of drive v = v^T E v). Null when
    // the pair is symmetric or degenerate (the odd/even drives are then the reported
    // modes) and for anything but a full-domain pair.
    _modalStatics(mesh) {
        const s = this.solver;
        if (!s.is_differential || this.symmetry) return null;
        const roles = this.condRect.rectRoles;
        const potA = roles.map(r => (r.is_signal && (r.polarity || 1) > 0) ? 1 : 0);
        const potB = roles.map(r => (r.is_signal && (r.polarity || 1) < 0) ? 1 : 0);
        if (!potA.some(v => v) || !potB.some(v => v)) return null;
        const { abc, kC } = modeConfig('odd', true, false, this.condRect.wallPEC);
        const fm = buildTriFreedomMap(mesh, this.condRect, abc);
        const w = this.ctx.wasmSolver;
        const phiA = solveTriStatic(mesh, fm, mesh.epsMap, potA, w), phiB = solveTriStatic(mesh, fm, mesh.epsMap, potB, w);
        const phiAa = solveTriStatic(mesh, fm, null, potA, w), phiBa = solveTriStatic(mesh, fm, null, potB, w);
        const energies = (X, Y, eps) => {
            const aa = computeTriEnergy(X, mesh, eps), bb = computeTriEnergy(Y, mesh, eps);
            const ab = (computeTriEnergy(combineStatic(1, X, 1, Y), mesh, eps) - aa - bb) / 2;
            return [[aa, ab], [ab, bb]];
        };
        const Ee = energies(phiA, phiB, mesh.epsMap), Ea = energies(phiAa, phiBa, null);
        const k = 2 * kC * eps0;
        const sc = E => E.map(row => row.map(v => k * v));
        const { modalVecs } = classifyModalDecomposition(sc(Ee), sc(Ea), s.conductors, s.dielectrics);
        if (!modalVecs) return null;
        return { fm, vecs: modalVecs, phiA, phiB, phiAa, phiBa, Ee, Ea };
    }

    // Conductor potentials of a mode's drive: the modal voltages v of an asymmetric pair.
    _modePotentials(mode, st, v = st.modalVec) {
        return v ? this.condRect.rectRoles.map(r => (!r.is_signal ? 0 : (r.polarity || 1) > 0 ? v[0] : v[1]))
            : drivePotentials(this.condRect, mode, this.symmetry);
    }

    // Static potential { re, im } of a mode for the field plot at f, under the complex
    // permittivity of the current materials (_conductiveSolve). Solved in every case, a
    // lossless or uniformly lossy fill just returns im = 0. This could be made faster:
    // with no conductive dielectric and equal loss tangents the real static solve and
    // its resampled st.fields are the same field, and different loss tangents alone
    // change |E| by about dtand^2 / 2. The complex solve is cheap, the two resamples
    // and mesh evaluations in _plotMode cost about 0.2-0.4 s per mode.
    _plotStatic(mode, st, f) {
        return this._conductiveSolve(st.fm, this._modePotentials(mode, st, this._modalVecAt(mode, st, f)), f).sol;
    }

    // Conductive dielectrics (conductive_dielectric.js): the static solve of the
    // conductor potentials pot at frequency f with the complex permittivity
    // er (1 - j tand) - j sigma / (omega eps0), and its complex energy W* = ½ C* V².
    _conductiveSolve(fm, pot, f, mesh = this.mesh) {
        const omega = conductiveOmega(this.solver.dielectrics, f);
        const em = mesh.epsMap, lm = mesh.lossMap, k = 1 / (omega * eps0);
        // The DC limit solves at a small omega > 0 and leaves the loss tangent out.
        const tandScale = f > 0 ? 1 : 0;
        const epsRe = t => em[t].re;
        const epsIm = t => -(tandScale * lm[t].re + (lm[t].sigma || 0) * k);
        const sol = solveTriStaticComplex(mesh, fm, epsRe, epsIm, pot, this.ctx.helpers.solveComplexSymmetric);
        const energy = (re, im) => computeTriEnergyComplex(re, im, mesh, epsRe, epsIm);
        return { sol, energy, omega, epsRe, epsIm };
    }

    // Complex capacitance of a mode with modal vector v: { C, G } with C = Re C*,
    // G = omega C'' (C* = C' - j C'').
    _conductiveMode(mode, st, f, v) {
        const { sol, energy, omega } = this._conductiveSolve(st.fm, this._modePotentials(mode, st, v), f);
        const W = energy(sol.re, sol.im), k = st.kC * eps0;
        const C = k * W.re, G = -omega * k * W.im;
        return { C, G: f > 0 ? G : dcConductance(G, C, omega) };
    }

    // The physMatrix of an asymmetric pair with [C] and G = [G11, G12, G22] from the
    // complex per-trace solves at frequency f, the energy forms of _prepareStaticModal.
    // G itself rather than G / omega, which a conductive substrate makes infinite at DC.
    _conductivePhys(f) {
        const st = this._static.odd;
        const roles = this.condRect.rectRoles;
        const potA = roles.map(r => (r.is_signal && (r.polarity || 1) > 0) ? 1 : 0);
        const potB = roles.map(r => (r.is_signal && (r.polarity || 1) < 0) ? 1 : 0);
        const A = this._conductiveSolve(st.fm, potA, f), B = this._conductiveSolve(st.fm, potB, f);
        const wa = A.energy(A.sol.re, A.sol.im), wb = A.energy(B.sol.re, B.sol.im);
        const wab = A.energy(combineStatic(1, A.sol.re, 1, B.sol.re), combineStatic(1, A.sol.im, 1, B.sol.im));
        const ksc = st.kC * eps0;
        const m12 = { re: wab.re - wa.re - wb.re, im: wab.im - wa.im - wb.im };
        const C = [[2 * wa.re * ksc, m12.re * ksc], [m12.re * ksc, 2 * wb.re * ksc]];
        // G = omega C'' at the solve's omega (the DC limit solves at a small omega).
        const g = -A.omega * ksc;
        const G = [2 * wa.im * g, m12.im * g, 2 * wb.im * g];
        const { Gw, ...phys } = this._modalPhys;
        return { ...phys, C, G: f > 0 ? G : dcConductanceMatrix(G, C, A.omega) };
    }

    // Asymmetric pair with a conductive dielectric at f: { phys, vecs } with the physMatrix
    // of _conductivePhys and the modal vectors of its [C](f) against the vacuum [C0]. The
    // screening changes [C] with frequency and the modes with it, the real-permittivity
    // vectors of _prepareStaticModal do not follow. vecs is null when the decomposition is
    // degenerate. Null without an asymmetric pair or a conductive dielectric.
    _conductiveModal(f) {
        if (!this._modalPhys || !this._modalC0 || !hasConductiveDielectric(this.solver.dielectrics)) return null;
        const c = this._condModalCache;
        if (c && c.f === f && c.mesh === this.mesh) return c.value;
        const phys = this._conductivePhys(f);
        const { modalVecs } = classifyModalDecomposition(phys.C, this._modalC0,
            this.solver.conductors, this.solver.dielectrics);
        delete phys.Tv;
        if (modalVecs) phys.Tv = modalVecs;
        const value = { phys, vecs: modalVecs, C0: this._modalC0 };
        this._condModalCache = { f, mesh: this.mesh, value };
        return value;
    }

    // Modal vector of a mode at f: the conductive decomposition where there is one, else
    // the static one (null for an odd/even drive).
    _modalVecAt(mode, st, f) {
        const cm = this._conductiveModal(f);
        return cm && cm.vecs ? cm.vecs[mode === 'odd' ? 0 : 1] : st.modalVec;
    }

    // Per-line loss data of a pair from the eddy-current solve driven per trace (line 1 =
    // the positive trace), null when not needed or when the loss did not come from that
    // solve. Loss and internal inductance are quadratic forms in the trace currents.
    //   - mirror-symmetric geometry whose traces differ in metal or finish:
    //     { dR, dL } = R11 - R22 and L11 - L22. The modes supply R11 + R22 and R12.
    //   - asymmetric geometry (physMatrix): { Rm, Lim } = [X11, X12, X22] of R and of the
    //     internal L, with X12 from a third drive of equal currents.
    // Anchored and interpolated over frequency like the mode R and L (every cached value
    // is positive, the caches are log-space).
    _lineAsymmetry(f, modes) {
        const full = !!this._modalPhys;
        if (!(f > 0) || !(full || this._pairFinishDiffers()) || modes.some(m => m.lossVia !== 'mqs')) return null;
        const ev = this._lineEval;
        if (!ev) return null;
        const drives = full ? [0, 1, 2] : [0, 1];
        const lc = (this._lineCache && this._lineCache.mesh === ev.mesh) ? this._lineCache
            : (this._lineCache = { mesh: ev.mesh, c: [0, 1, 2, 3, 4, 5].map(() => ({ xs: [], ys: [], log: true })) });
        const tol = this.opts.mqsInterpTol ?? 2e-3;
        // v[2k] = R of drive k, v[2k+1] = its internal L.
        let v = drives.flatMap(k => [dispersionInterp(lc.c[2 * k], f, tol), dispersionInterp(lc.c[2 * k + 1], f, tol)]);
        if (v.some(x => x === null || !(x > 0))) {
            if (ev.f !== f) return null;
            try {
                v = drives.flatMap(k => { const r = ev.run(k); return [r.R, r.L_internal]; });
            } catch { return null; }
            if (v.some(x => !Number.isFinite(x) || !(x > 0))) return null;
            v.forEach((x, i) => dispersionInsert(lc.c[i], f, x));
        }
        if (!full) return { dR: v[0] - v[2], dL: v[1] - v[3] };
        // Equal currents [1, 1] read (X11 + X22 + 2 X12) / 2.
        return { Rm: [v[0], v[4] - (v[0] + v[2]) / 2, v[2]], Lim: [v[1], v[5] - (v[1] + v[3]) / 2, v[3]] };
    }

    // Trace currents of a mode of an asymmetric pair at f (modalCurrents), null for an
    // odd/even drive.
    _modalCurrentsAt(mode, st, f) {
        const cm = this._conductiveModal(f);
        const v = this._modalVecAt(mode, st, f), Cm = cm ? cm.phys.C : this._modalPhys && this._modalPhys.C;
        return v && Cm ? modalCurrents(Cm, v) : null;
    }

    _pairFinishDiffers() {
        return !!this.solver.is_differential && this.solver._pair_finish_differs();
    }

    // Target net currents for the full-domain (per-conductor-drive) MQS solve,
    // ordered [positive-polarity group, negative-polarity group] to match
    // mqsPrecompute's group order. Symmetric pair: the odd/even unit vectors.
    // Asymmetric pair with a modal decomposition (_prepareStaticModal): the
    // genuine modal current vector i \propto C*v (v = the modal voltage eigenvector,
    // C = the SI capacitance matrix, γI = YV makes i an eigenvector of YZ), in the
    // power convention of the mode's Z0 (modalCurrents).
    _mqsModeCurrents(mode, st, f) {
        return this._modalCurrentsAt(mode, st, f) || (mode === 'odd' ? [1, -1] : [1, 1]);
    }

    // Ground bodies under a solve's wall map: a wall is PEC when its abc entry is absent
    // (Dirichlet), so the odd mode's PEC symmetry plane counts as a tie. Memoized per
    // conductor map (set on every refinement pass, unlike this.mesh) and wall map.
    // dropSides: count as if the outer side walls were not metal (the symmetry plane
    // stays as it is), see _groundsWallTied.
    _groundsFloat(abc, dropSides = false) {
        const side = k => dropSides && (k === 'right' || (k === 'left' && !this.symmetry));
        const isPEC = k => abc[k] === undefined && !side(k);
        const key = ['left', 'right', 'top', 'bottom'].map(k => (isPEC(k) ? 1 : 0)).join('');
        const cr = this.condRect;
        if (!this._groundBodies || this._groundBodies.condRect !== cr)
            this._groundBodies = { condRect: cr, byKey: {} };
        const cache = this._groundBodies.byKey;
        if (cache[key] === undefined) {
            const wallPEC = Object.fromEntries(['left', 'right', 'top', 'bottom'].map(k => [k, isPEC(k)]));
            cache[key] = groundBodyCount(cr.rects || [], cr.rectRoles || [], wallPEC,
                { X0: cr.xmin_domain, X1: cr.xmax_domain, Y0: cr.ymin_domain, Y1: cr.ymax_domain },
                cr.geomTol || 0) > 1;
        }
        return cache[key];
    }

    // Radiating variant of a closed wall map: every open wall becomes a first-order
    // ABC, the symmetry plane stays a natural (PMC) wall, PEC walls stay absent.
    _radiatingAbc(abc) {
        const out = {};
        for (const k of ['left', 'right', 'top', 'bottom']) {
            if (abc[k] === undefined) continue;
            out[k] = (this.symmetry && k === 'left') ? 'pmc' : true;
        }
        return out;
    }

    // True when the material map carries more than one permittivity (memoized per map).
    _fillInhomogeneous(epsMap) {
        if (!epsMap) return false;
        if (!this._fillCheck || this._fillCheck.epsMap !== epsMap) {
            let lo = Infinity, hi = -Infinity;
            for (let t = 0; t < epsMap.length; t++) { const v = epsMap[t].re; if (v < lo) lo = v; if (v > hi) hi = v; }
            this._fillCheck = { epsMap, inhomogeneous: hi - lo > 1e-9 * hi };
        }
        return this._fillCheck.inhomogeneous;
    }

    // Wall map for the eigensolves of a mode. The closed ('pmc' walls) pencil is the
    // cheap real-symmetric solve and is used whenever the grounds form one body. With
    // the grounds floating against each other (stripline or lidded line with open
    // sides) it is wrong on an inhomogeneous fill: the strip mode hybridizes with the
    // parallel-plate mode between the grounds and its eigenvalue follows the box width
    // (the odd mode is immune, its PEC symmetry plane ties the grounds). A homogeneous
    // fill keeps the closed pencil: every TEM mode is degenerate there, so the hybrid
    // has the same eigenvalue, and the radiating solve costs ~45% more per sweep.
    // Radiating walls absorb the parallel-plate wave, so the strip mode comes out as for
    // connected grounds, which is what the static solve and the quasi-static backend
    // assume.
    _eigenAbc(abc, epsMap) {
        return this._eigenRadiates(abc, epsMap) ? this._radiatingAbc(abc) : abc;
    }

    _eigenRadiates(abc, epsMap) {
        return this._groundsFloat(abc) && this._fillInhomogeneous(epsMap);
    }

    // Grounds that form one body only through the outer side walls (a stripline or a
    // lidded line in a side-walled enclosure) on an inhomogeneous fill: the mode drives
    // the parallel-plate wave between the grounds as with floating grounds, and the
    // side walls turn it into box modes, so eps_eff at frequency depends on the wall
    // spacing (_warnFloatingGrounds).
    _groundsWallTied(abc, epsMap) {
        return !this._groundsFloat(abc) && this._groundsFloat(abc, true) && this._fillInhomogeneous(epsMap);
    }

    // One exact quasi-TEM eigensolve at f for a prepared mode. Returns { fw, fwErr }.
    // The pencil has closed walls, or radiating ones when the grounds float on an
    // inhomogeneous fill (_eigenAbc), and a failed or ambiguous closed pick is retried
    // with radiating walls. Shift-invert finds the eigenpairs nearest its centre, and
    // far above the quasi-TEM regime the quasi-TEM eps_eff has moved towards max eps_r
    // behind a dense cluster of surface-wave and box modes near the static value. So
    // the shift walks a ladder, the caller's guess (a neighbouring sweep anchor), the
    // static eps_eff, then steps towards max eps_r, with 8 and then 16 eigenpairs,
    // stopping at the first candidate that clearly overlaps the static field.
    // mesh: a refinement pass picks on its own mesh (this.mesh is set after the loop).
    _eigenPick(st, f, phiEps, eps_eff_static, epsGuess = null, mesh = this.mesh) {
        const cr = this.condRect, fm = st.fm;
        const floating = this._eigenRadiates(st.abc, mesh.epsMap);
        const tryShift = (epsShift, nev) => {
            let fw = null, fwErr = null;
            const pickOpts = { epsShift, nev };
            // The pick at this exact frequency, material map and static field may already
            // exist from the final refinement pass (st.fwSeed, see _prepareStatic).
            const seed = st.fwSeed;
            if (epsShift === eps_eff_static && nev === 8 && seed && seed.f === f
                && seed.epsMap === mesh.epsMap && seed.phiEps === phiEps) {
                fw = seed.fw;
            } else {
                const abc = floating ? this._radiatingAbc(st.abc) : st.abc;
                const cache = floating ? (st.femCacheAbc || (st.femCacheAbc = {})) : (st.femCache || (st.femCache = {}));
                try {
                    fw = fullwaveMode(this.ctx, mesh, fm, abc, cr, mesh.epsMap, f, phiEps, eps_eff_static, cache, pickOpts);
                } catch (e) { fw = null; fwErr = e; }
            }
            // A failed or ambiguous closed pick is retried with radiating walls.
            if (!floating && (!fw || fw.ambiguous)) {
                const pickAbc = this._radiatingAbc(st.abc);
                if (Object.values(pickAbc).some(v => v === true)) {
                    try {
                        const fw2 = fullwaveMode(this.ctx, mesh, fm, pickAbc, cr, mesh.epsMap, f,
                            phiEps, eps_eff_static, st.femCacheAbc || (st.femCacheAbc = {}), pickOpts);
                        if (fw2) { fw = fw2; fwErr = null; }
                    } catch (e) { if (!fw) fwErr = e; }
                }
            }
            return { fw, fwErr };
        };
        const epsRMax = maxEpsRe(mesh.epsMap);
        const span = epsRMax - eps_eff_static;
        const ladder = [];
        const add = (v) => { if (v > 0 && !ladder.some(u => Math.abs(u - v) < 0.01 * v)) ladder.push(v); };
        if (epsGuess > 0) add(Math.min(epsGuess, epsRMax * 0.985));
        add(eps_eff_static);
        if (span > 0.05 * eps_eff_static) {
            add(eps_eff_static + 0.5 * span);
            add(eps_eff_static + 0.8 * span);
            add(Math.min(epsRMax * 0.985, eps_eff_static + 0.97 * span));
        }
        let best = { fw: null, fwErr: null };
        for (const nev of [8, 16]) {
            for (const epsShift of ladder) {
                const r = tryShift(epsShift, nev);
                if (r.fw && (!best.fw || r.fw.bestOvl > best.fw.bestOvl)) best = r;
                else if (!best.fw && r.fwErr && !best.fwErr) best.fwErr = r.fwErr;
                if (best.fw && best.fw.bestOvl >= 0.5) return best;
            }
        }
        return best;
    }

    // Static anchoring of the eigensolve. On a given mesh the quasi-TEM
    // eigenvalue sits above the variational static solve of the same mesh by
    // a discretization bias that is flat in frequency below a few GHz, while
    // the dispersion ratio eps_fw(f)/eps_fw(F_STATIC_MAX) is mesh-independent
    // to 1e-4. So the reported eps_d is
    //     eps_static * eps_fw(f) / eps_fw(F_STATIC_MAX)
    // the static energies (which the certificate covers) set the level and the
    // eigensolve only the dispersion, and eps_eff is continuous at the switch. One extra
    // eigensolve per (mesh, mode), cached by mesh (causal material changes move the bias
    // only in the noise). Without a usable anchor solve, or with |bias - 1| > 5% (another
    // mode was picked), the raw eigenvalue stays and a warning is surfaced once.
    // fwAtAnchor hands over a solve already done at F_STATIC_MAX.
    _eigenBias(mode, st, phiEps, eps_eff_static, fwAtAnchor = null) {
        if (!this._eigenBiasCache || this._eigenBiasCache.mesh !== this.mesh)
            this._eigenBiasCache = { mesh: this.mesh, byMode: {}, fill: {}, fw: {}, z: {} };
        const cache = this._eigenBiasCache.byMode;
        if (cache[mode] !== undefined) return cache[mode];
        // Safety net: walk up to 1 GHz if the anchor solve returns no quasi-TEM candidate.
        // This shouldn't be needed with the tree-cotree gauge.
        const ANCHORS = [F_STATIC_MAX, 2e8, 5e8, 1e9];
        let bias = 1, ok = false;
        const reasons = [];
        const accept = (fw, fwErr, fa) => {
            const label = `${(fa / 1e6).toFixed(0)} MHz`;
            if (!fw) { reasons.push(`${label}: ${fwErr ? `eigensolver error: ${fwErr.message || fwErr}` : 'no converged quasi-TEM candidate'}`); return false; }
            if (!(fw.eps > 0 && eps_eff_static > 0)) { reasons.push(`${label}: non-physical eigenvalue`); return false; }
            const b = fw.eps / eps_eff_static;
            if (Math.abs(b - 1) > 0.05) {
                reasons.push(`${label}: ε_eff=${fw.eps.toFixed(3)} is ${((b - 1) * 100).toFixed(1)}% off the static ε_eff=${eps_eff_static.toFixed(3)}, not a discretization bias`);
                return false;
            }
            bias = b; this._eigenBiasCache.fill[mode] = fw.lossFill; this._eigenBiasCache.fw[mode] = { ...fw, f: fa }; return true;
        };
        if (fwAtAnchor) ok = accept(fwAtAnchor, null, F_STATIC_MAX);
        for (const fa of (fwAtAnchor ? ANCHORS.slice(1) : ANCHORS)) {
            if (ok) break;
            const { fw, fwErr } = this._eigenPick(st, fa, phiEps, eps_eff_static);
            ok = accept(fw, fwErr, fa);
            // An accepted exact eigensolve like any sweep point's: the dispersion cache
            // keeps it. Not a rejected or ambiguous pick (it may be another mode, and a
            // sweep point at fa would reuse it without warning), and not with causal
            // materials, the material map is the one of the current frequency, not fa's.
            if (ok && st.disp && !fw.ambiguous && !this.solver.use_causal_materials) {
                dispersionInsert(st.disp, fa, fw.eps);
                if (st.disp.g) dispersionInsert(st.disp.g, fa, 1);
                if (st.disp.z) for (const d of Z0_DEFS) dispersionInsert(st.disp.z[d], fa, 1);
            }
        }
        if (!ok) {
            const msg = `${mode} mode: no usable full-wave anchor eigensolve (${reasons.join('; ')}) — reported `
                + `ε_eff keeps the raw eigenvalue, which can sit up to ~1% above the static ε_eff on a coarse mesh.`;
            if (this._warnOnce({ type: 'eigen-anchor', mode, freq: F_STATIC_MAX, message: msg },
                w => w.mode === mode && w.type === 'eigen-anchor'))
                globalThis.__TRI_DEBUG__ && console.warn('[tri full-wave] ' + msg);
        }
        cache[mode] = bias;
        return bias;
    }

    // Adds warning w to this solve's list unless one matching dup is already there
    // (by default one of its type). Returns whether it was added.
    _warnOnce(w, dup = o => o.type === w.type) {
        if (!this._modeWarnings || this._modeWarnings.some(dup)) return false;
        this._modeWarnings.push(w);
        return true;
    }

    // Per-mode result at frequency f, reusing the cached static solve.
    // eps_eff comes from the full-wave eigenmode (f ≥ 100 MHz), anchored to the
    // static solve (_eigenBias), or the static solve alone (below), conductor loss is
    // from the robust static-field method.
    // Internal inductance at DC. For rectangular conductors driven odd/even or single,
    // the exact free-space value of uniform current in the conductors carrying it,
    // with the grounds of unlimited width as ideal returns (dcLineParameters), plus
    // what roughness and thin plating add as a surface layer, the increment the loss
    // solve carries at every frequency (thin plating is that layer, not a conductor
    // of its own). Otherwise the loss solve evaluated where the skin depth is 100x
    // the thickest conductor, so the current is uniform across every cross-section
    // and L_internal sits on its low-frequency plateau.
    _dcInternalInductance(mode, cr) {
        const s = this.solver;
        let tMax = 0;
        for (const c of cr.rects) tMax = Math.max(tMax, condThinDim(c));
        const sigma = s.sigma_cond ?? 5.8e7;
        const delta = 100 * tMax;
        const fDc = tMax > 0 ? 2 / (2 * Math.PI * MU0 * sigma * delta * delta) : 0;
        if (!this._modalPhys && s._ground_classes) {
            const key = s.conductors;
            if (!this._dcExact || this._dcExact.key !== key || this._dcExact.sigma !== sigma)
                this._dcExact = { key, sigma, byMode: {} };
            const byMode = this._dcExact.byMode;
            if (!(mode in byMode)) {
                const thin = c => c.plating && !c.plating.thick_corners && !platedThrough(c, c.plating);
                const dc = dcLineParameters(s.conductors.map(c => (thin(c) ? { ...c, plating: null } : c)), mode, {
                    sigmaDefault: sigma, unlimited: s._unlimited_grounds(), walls: s._wall_grounds(),
                    box: { x_min: -s.domain_width / 2, x_max: s.domain_width / 2, y_min: s.domain_y_min, y_max: s.domain_height } });
                let Ls = 0;
                const finish = (s.rq ?? 0) > 0 || cr.rectRoles.some(r => r && ((r.rq ?? 0) > 0
                    || (r.plating && r.plating.sigma > 0 && !r.plating.thick_corners)));
                if (dc && finish && fDc > 0) {
                    this._modeAtFreq(mode, fDc);
                    const sf = this._static[mode].mqsSurface;
                    if (sf && sf.f === fDc) Ls = sf.L;
                }
                byMode[mode] = dc ? { Lint: dc.Lint + Ls } : null;
            }
            if (byMode[mode]) return Math.max(0, byMode[mode].Lint);
        }
        if (!(fDc > 0)) return 0;
        this._warnOnce({ type: 'dc-inductance-approx', mode, freq: 0, message:
            'The exact DC internal inductance covers rectangular conductors on a single line or a ' +
            'symmetric pair. Here it is the loss solve at a frequency where the skin depth is 100 ' +
            'times the conductor thickness.' });
        const r = this._modeAtFreq(mode, fDc);
        return r.L_internal > 0 ? r.L_internal : 0;
    }

    // MQS conductor loss with the meshed grounds of unlimited width (reaching an open
    // domain edge, _unlimited_grounds) as ideal returns towards DC. Once their spreading
    // parameter delta^2 / (d W_K) passes 0.02 they are solved as perfect conductors with
    // a surface term like the walls (opts.idealRects), fully from 0.2, blended on
    // log(u) in between with the volume solve that holds them as finite eddy-current
    // conductors: the range the quasi-static thin-sheet model uses. `idealCache` holds
    // the assembly of the ideal-ground system.
    _mqsSolve(mesh, cr, f, sigma, opts, idealCache) {
        const s = this.solver, solve = this.ctx.helpers.solveComplexSymmetric;
        const U = s._unlimited_grounds ? s._unlimited_grounds() : null;
        const roles = cr.rectRoles || [];
        const ideal = roles.map(r => !!(U && r && !r.is_signal && U.has(r.ci)));
        if (!ideal.some(v => v)) return mqsConductorLoss(mesh, cr, f, sigma, solve, 0, opts);
        // Skip the ideal solve while u cannot reach the blend range: W_K is at least a
        // quarter of the narrowest trace.
        const traces = s.conductors.filter(c => c.is_signal).map(c => Math.abs(c.x_max - c.x_min));
        const wLo = spreadWidthFloor(traces);
        const omega = 2 * Math.PI * f;
        const uMax = Math.max(...cr.rects.map((r, i) => {
            if (!ideal[i]) return 0;
            const sg = roles[i].sigma || s.sigma_cond || sigma;
            return 2 / (omega * MU0 * sg) / condThinDim(r) / wLo;
        }));
        if (!(uMax > SPREAD_U_MIN)) return mqsConductorLoss(mesh, cr, f, sigma, solve, 0, opts);
        // A plot takes the field of the ground model with the larger blend weight.
        const idealField = opts.fieldOut ? {} : undefined;
        const useIdealField = () => {
            for (const k of Object.keys(opts.fieldOut)) delete opts.fieldOut[k];
            Object.assign(opts.fieldOut, idealField, { idealGrounds: true });
        };
        let b;
        try {
            b = mqsConductorLoss(mesh, cr, f, sigma, solve, 0, { ...opts, idealRects: ideal, cache: idealCache, fieldOut: idealField });
        } catch (e) {
            this._warnOnce({ type: 'ideal-ground-failed', freq: f, message:
                `The low-frequency loss solve with the grounds reaching the domain edge as ideal returns ` +
                `failed (${String((e && e.message) || e).slice(0, 120)}). Those grounds are solved as ` +
                `finite conductors of the domain width instead: R and L near DC depend on the domain size.` });
            return mqsConductorLoss(mesh, cr, f, sigma, solve, 0, opts);
        }
        const w = spreadBlendWeight(b.uIdeal);
        if (w >= 1) {
            if (idealField) useIdealField();
            return b;
        }
        const a = mqsConductorLoss(mesh, cr, f, sigma, solve, 0, opts);
        if (idealField && w >= 0.5) useIdealField();
        const mix = k => w * b[k] + (1 - w) * a[k];
        return { ...a, R_total: mix('R_total'), X_total: mix('X_total'), L_loop: mix('L_loop'), L_wall: mix('L_wall'),
                 L_surface: mix('L_surface'), R_trace: mix('R_trace'), R_gnd: mix('R_gnd') };
    }

    // meshedPlatingCR of this.condRect, built once per mesh.
    _meshedPlatingCR() {
        const cr = this.condRect;
        const rq = this.solver.rq ?? 0;
        if (!this._mpc || this._mpc.src !== cr || this._mpc.rq !== rq) this._mpc = { src: cr, rq, cr: meshedPlatingCR(cr, rq) };
        return this._mpc.cr;
    }

    _modeAtFreq(mode, f) {
        const { mesh } = this;
        const s = this.solver;
        const cr = this.condRect;
        const st = this._static[mode];
        const { fm, kC, phiEps, C0, eps_eff_static, W_loss } = st;
        const omega = 2 * Math.PI * f;
        // At the plot frequency the solves below keep their fields for plotFieldsAt, once:
        // a repeat of the frequency may take the anchors and the fields it kept.
        const slot = this._plotSlot(mode, f);
        if (slot && !slot.fields) {
            slot.st = st; slot.fields = st.fields; slot.phiEps = st.phiEps;
            slot.plotPhi = this._plotStatic(mode, st, f);
        }

        // Full-wave eigenmode above 100 MHz (dispersive eps + the mode field used
        // for the perturbation conductor loss); static solve near DC.
        // Conductor-loss method (UI "Solver" dropdown for the full-wave backend):
        //   'auto'         — MQS volume eddy-current where applicable (symmetric,
        //                    rectangular conductors), else the blended perturbation.
        //                    Most accurate; default ("Full-wave (MQS)").
        //   'perturbation' — blended perturbation (static-field in the skin transition,
        //                    SIBC eigenmode at deep skin); much cheaper than MQS per
        //                    point, smooth across frequency. ("Full-wave (perturbation)").
        //   'static'       — static-field perturbation only (no SIBC blend).
        const lossMethod = this.opts.lossMethod ?? 'auto';
        // Impedance definition of the mode above the quasi-static range: 'pi', 'pv' and
        // 'vi' take the power-current, power-voltage and voltage-current impedance of the
        // eigenmode, 'static' keeps the vacuum inductance (Z0 falls as 1 / sqrt(eps_eff)).
        // An asymmetric pair is 'static': its [L] and [C] matrices come from the static
        // solve. So is a mode whose impedance could not be evaluated.
        // zFac holds the impedance in each of the three over the static one, so a result
        // can change definition without a solve (applyZ0Definition). They are 1 in the
        // quasi-static range.
        const zDef = this._modalPhys ? 'static' : (s.z0_definition ?? Z0_DEFAULT);
        let zFac = this._modalPhys ? null : f >= F_STATIC_MAX ? {} : { pi: 1, pv: 1, vi: 1 };
        // MQS applicability, hoisted ABOVE the eigensolve: the MQS loss path consumes
        // only the scalar eps_d from the full-wave solve (never the eigenvector), which
        // is what makes the dispersion-cache fast path below safe on that path. MQS
        // applies to rectangular conductors, explicit ground rects (coplanar GCPW
        // grounds, via slabs, cutout remnants) are handled inside the solve as passive
        // C = 0 return conductors. On 'auto' a differential pair needs a way to select
        // the mode (the symmetry-plane BC or the per-conductor drives below), a
        // single-ended line has one mode and runs on a full domain too.
        // Per-face plating is handled inside MQS (surfaceZs weights each face's smooth
        // current by its own impedance), so plating doesn't force perturbation.
        const mqsOk = cr.rects.length > 0 && cr.rectRoles.some(r => r.is_signal);
        // Refuse a forced 'mqs' override where it cannot apply (with a warning)
        // rather than produce garbage.
        if (lossMethod === 'mqs' && !mqsOk) {
            this._warnOnce({ type: 'mqs-shape', mode, freq: f,
                message: 'MQS conductor loss needs a signal conductor in the solved domain, ' +
                         'using the perturbation method instead.' });
        }
        // A differential pair without the symmetry-plane mode walls uses the
        // per-conductor-drive MQS: one unit solve per polarity group and an NxN
        // current-matrix solve for the drives realizing the target mode currents
        // (mqs_loss opts.modeCurrents). A single shared drive there would make
        // the two traces one parallel conductor.
        // The multi-drive path needs both polarity groups present in the meshed
        // domain. If one was clipped away, refuse rather than mis-normalize.
        const hasPol = p => cr.rectRoles.some(r => r.is_signal && (r.polarity || 1) * p > 0);
        const mqsMulti = this.solver.is_differential && !this.symmetry
            && mqsOk && hasPol(1) && hasPol(-1);
        const mqsModeSelectable = !this.solver.is_differential || this.symmetry || mqsMulti;
        if (lossMethod === 'mqs' && mqsOk && !mqsModeSelectable) {
            this._warnOnce({ type: 'mqs-asym-pair', mode, freq: f,
                message: 'MQS conductor loss on a full-domain differential pair needs both ' +
                         'traces present in the solved domain, but one polarity group is ' +
                         'missing. Using the perturbation method instead.' });
        }
        // The volume eddy-current solve reads the elements INSIDE the metal, which the
        // mesher only emits when buildMesh's own applicability test (mqsPre) said MQS
        // could apply. That test is derived from the pre-mesh geometry and this one from
        // the built condRect, so they are computed independently and could in principle
        // disagree, on a mesh with no conductor interior MQS would return a plausible
        // but wrong R rather than fail, so fall back to perturbation and say so.
        let useMQS = (lossMethod === 'mqs' || lossMethod === 'auto') && mqsOk && mqsModeSelectable;
        // Both modes need to use MQS if one uses it. Otherwise R12 could be
        // non-physical.
        if (this._noMqsThisSolve) useMQS = false;
        if (useMQS && mesh.condInteriorMeshed === false) {
            useMQS = false;
            this._warnOnce({ type: 'mqs-no-interior', mode, freq: f,
                message: 'MQS conductor loss needs the conductor interiors meshed, but this ' +
                         'mesh was built without it. Using the perturbation method instead.' });
        }
        // The perturbation integral has a corner model for rectangles only.
        if (!useMQS && f > 0 && cr.rects.some(r => r.shape)) {
            this._warnOnce({ type: 'pert-shape', mode, freq: f, message:
                'Conductor loss of the trapezoids and n-gons comes from the perturbation method, which does ' +
                'not model the field singularity at their corners, so R is less accurate at sharp corners ' +
                '(trapezoids, n-gons with few sides). The MQS loss method, the default, solves them accurately.' });
        }
        // Any other geometry the default MQS method passes to the perturbation method.
        if (lossMethod === 'auto' && !useMQS && f > 0 && cr.rects.length > 0 && !this._noMqsThisSolve) {
            this._warnOnce({ type: 'mqs-perturbation', mode, freq: f, message:
                'The MQS conductor-loss solve does not apply here (' + (!mqsOk
                    ? 'no signal conductor in the solved domain'
                    : 'a differential pair with one trace outside the solved domain') + '). Conductor loss and ' +
                'internal inductance come from the perturbation method, which is less accurate in the skin ' +
                'transition and at conductor corners.' },
                w => ['pert-shape', 'mqs-no-interior', 'mqs-perturbation'].includes(w.type));
        }
        let eps_d = eps_eff_static, fw = null, eigen_bias = 1, gDisp = 1, zDisp = 1;
        if (f >= F_STATIC_MAX) {
            // The eigensolve is seeded with the static field, not the eigenvector of the
            // previous frequency, so the pick does not depend on the order of the sweep
            // points (a near-degenerate cluster would otherwise converge to different
            // mixtures). _eigenPick uses the cheap closed (natural wall) pencil, radiating
            // walls when the grounds float on an inhomogeneous fill, retries a failed or
            // ambiguous closed pick with radiating walls, and walks the shift towards the
            // largest eps_r when the quasi-TEM mode hides behind other modes. The FEM is
            // affine in k^2 (plus k0 for the radiating term), so fullwaveMode reuses a
            // cached decomposition per wall set (st.femCache, st.femCacheAbc).
            //
            // Dispersion cache (MQS loss path only, where only eps_d is used): exact
            // eigensolves are stored as (f, eps_d) anchors in st.disp, and a point between
            // anchors takes the log-frequency PCHIP value once leave-one-out checks on
            // the neighbouring anchors pass dispTol (dispersionInterp). The perturbation
            // path needs the eigenvector and always solves.
            const dispTol = this.opts.dispTol ?? 1e-3;
            const dc = useMQS ? (st.disp || (st.disp = { xs: [], ys: [], g: { xs: [], ys: [] },
                z: Object.fromEntries(Z0_DEFS.map(d => [d, { xs: [], ys: [] }])), zBad: {} })) : null;
            // dc.z: the impedance factors at the same anchors. dc.zBad: the definitions
            // that could not be evaluated at one of them.
            // dc.g: the dispersion of the dielectric loss at the same anchors (gDisp below).
            const lossy = W_loss > 0 || hasConductiveDielectric(s.dielectrics);
            let epsI = dc && !(slot && !('fw' in slot)) ? dispersionInterp(dc, f, dispTol) : null;
            const gI = epsI !== null && lossy ? dispersionInterp(dc.g, f, 5 * dispTol) : null;
            if (lossy && gI === null) epsI = null;
            const zI = {};
            if (zFac) for (const d of Z0_DEFS) {
                if (epsI === null) break;
                if (dc.zBad[d]) continue;
                zI[d] = dispersionInterp(dc.z[d], f, dispTol);
                if (zI[d] === null) epsI = null;
            }
            // Raw eigenvalue (exact or interpolated); anchored to the static solve below.
            let haveEigen = false;
            if (epsI !== null) {
                eps_d = epsI; haveEigen = true;
                if (gI !== null) gDisp = gI;
                if (zFac) zFac = zI;
            } else {
            let fwErr = null;
            ({ fw, fwErr } = this._eigenPick(st, f, phiEps, eps_eff_static, dc ? dispersionNearest(dc, f) : null));
            if (fw && fw.eps > 0) {
                eps_d = fw.eps; haveEigen = true;
                // An ambiguous pick may be another mode: not an anchor, which a later
                // solve at the same f would reuse without the ambiguity warning.
                if (dc && !fw.ambiguous) dispersionInsert(dc, f, fw.eps);
            }
            if (slot) {
                slot.fw = fw;
                // The same mode at F_STATIC_MAX with the same materials: the plot takes
                // the change of the mode field from there, see _plotMode.
                // At F_STATIC_MAX the mode is its own reference.
                slot.fwRef = f === F_STATIC_MAX ? fw : null;
                if (fw && f > F_STATIC_MAX) {
                    try { slot.fwRef = this._eigenPick(st, F_STATIC_MAX, phiEps, eps_eff_static).fw; } catch { slot.fwRef = null; }
                }
            }
            // The eigensolve failed (or converged to no physical quasi-TEM) at this
            // frequency: the point silently degrades to the quasi-static ε, which
            // kinks the sweep. Surface it — one warning per mode, like the
            // ambiguity warning below.
            if (!fw && this._modeWarnings) {
                const reason = fwErr ? `eigensolver error: ${fwErr.message || fwErr}`
                                     : 'no converged quasi-TEM candidate';
                const msg = `${mode} mode: full-wave eigensolve failed at ${(f / 1e9).toFixed(2)} GHz `
                    + `(${reason}), falling back to the quasi-static ε_eff=${eps_eff_static.toFixed(3)} `
                    + `for this point. The dispersion curve may show a kink here.`;
                if (this._warnOnce({ type: 'eigensolve', mode, freq: f, message: msg },
                    w => w.mode === mode && w.type === 'eigensolve'))
                    globalThis.__TRI_DEBUG__ && console.warn('[tri full-wave] ' + msg);
            }
            if (fw && fw.ambiguous && this._modeWarnings) {
                const msg = `${mode} mode: full-wave quasi-TEM pick is ambiguous at ${(f / 1e9).toFixed(2)} GHz. `
                    + `Picked ε_eff=${fw.bestEps.toFixed(3)} (overlap ${fw.bestOvl.toFixed(2)}) but a competing mode `
                    + `ε_eff=${fw.altEps.toFixed(3)} (overlap ${fw.altOvl.toFixed(2)}) carries comparable weight. `
                    + `Static ε_eff=${eps_eff_static.toFixed(3)}. The quasi-TEM has likely fragmented across degenerate `
                    + `modes (inhomogeneous fill), reported ε_eff/Z0 may be unreliable.`;
                // Surfaced to the UI via result.warnings / solver.modeWarnings; the console
                // line is dev-only (avoid duplicate user-facing noise).
                if (this._warnOnce({ type: 'eigen-ambiguous', mode, freq: f, bestEps: fw.bestEps, altEps: fw.altEps,
                    bestOvl: fw.bestOvl, altOvl: fw.altOvl, staticEps: eps_eff_static, message: msg },
                    w => w.type === 'eigen-ambiguous' && w.mode === mode))
                    globalThis.__TRI_DEBUG__ && console.warn('[tri full-wave] ' + msg);
            }
            }   // end exact-eigensolve branch (dispersion-cache miss)
            if (haveEigen) {
                eigen_bias = this._eigenBias(mode, st, phiEps, eps_eff_static,
                    (f === F_STATIC_MAX && fw && fw.eps > 0) ? fw : null);
                eps_d /= eigen_bias;
                // Dielectric loss of the mode against that of the anchor mode, both on
                // the loss map of this frequency: the field moving into the denser
                // dielectrics with frequency raises G above the static value.
                const fill0 = this._eigenBiasCache.fill[mode];
                if (lossy && fw && fw.eps > 0 && !fw.ambiguous && fill0 && fill0.q.length === fw.lossFill.q.length) {
                    const g = lossEps(fw.lossFill, mesh.lossMap, omega) / lossEps(fill0, mesh.lossMap, omega);
                    if (g > 0 && Number.isFinite(g)) {
                        gDisp = g;
                        if (dc) dispersionInsert(dc.g, f, g);
                    }
                }
                // Impedance of the mode in the chosen definition against that of the
                // anchor mode, over the 1 / sqrt(eps) the static inductance gives.
                const fw0 = this._eigenBiasCache.fw[mode];
                if (zFac && fw && fw.eps > 0 && !fw.ambiguous) {
                    const zc = this._eigenBiasCache.z;
                    const path = st.vPath !== undefined && st.vPathMesh === mesh ? st.vPath
                        : (st.vPathMesh = mesh, st.vPath = voltagePath(mesh, fm, st.phiAir, cr));
                    const zOf = (m, fq) => modeImpedance(mesh, fm, m, fq, st.phiAir, mesh.epsMap, path);
                    const z1 = fw0 ? zOf(fw, f) : null;
                    if (fw0) zc[mode] ??= zOf(fw0, fw0.f);
                    for (const d of Z0_DEFS) {
                        const z = fw0 ? z1[d] / zc[mode][d] * Math.sqrt(fw.eps / fw0.eps) : NaN;
                        if (z > 0 && Number.isFinite(z)) {
                            zFac[d] = z;
                            if (dc) dispersionInsert(dc.z[d], f, z);
                        } else if (dc) dc.zBad[d] = true;
                    }
                    if (zDef !== 'static' && !(zFac[zDef] > 0)) this._warnOnce({ type: 'z0-definition', mode, freq: f, message:
                        `${mode} mode: the ${Z0_DEFINITIONS[zDef]} impedance could not be evaluated` +
                        `${zDef !== 'pi' && !path ? ' (no ground to take the voltage to)' : ''}. Z0 keeps the static inductance.` },
                        w => w.type === 'z0-definition' && w.mode === mode);
                }
                // Grounds that float on an inhomogeneous fill (a stripline whose cover
                // differs from the substrate, open sides) let the mode drive the
                // parallel-plate wave between them. Its lateral tail sets eps_eff at
                // frequency, so the result depends on the board width and leaves the
                // stitched-ground (quasi-static) value, and below the parallel-plate eps
                // the mode leaks and has no well-defined eps_eff at all.
                if (this._modeWarnings && Math.abs(eps_d / eps_eff_static - 1) > 0.02
                    && this._eigenRadiates(st.abc, this.mesh.epsMap)) {
                    this._warnOnce({ type: 'floating-grounds', mode, freq: f, message:
                        `${mode} mode: the grounds are not connected in this cross-section and the dielectric ` +
                        `differs between them, so at ${(f / 1e9).toFixed(2)} GHz the mode couples to the ` +
                        `parallel-plate wave between the grounds (full-wave ε_eff ${eps_d.toFixed(3)} vs ` +
                        `${eps_eff_static.toFixed(3)} static). This depends on the board width and is not the ` +
                        `stitched-ground line the quasi-static solver models. Enclosure side walls at the ` +
                        `via-fence spacing connect the grounds.` },
                        w => w.type === 'floating-grounds' && w.mode === mode);
                } else if (this._modeWarnings && Math.abs(eps_d / eps_eff_static - 1) > 0.05
                    && this._groundsWallTied(st.abc, this.mesh.epsMap)) {
                    // Ordinary dispersion moves eps_eff a few percent at these
                    // frequencies, hence the wider margin than for floating grounds.
                    this._warnOnce({ type: 'wall-tied-grounds', mode, freq: f, message:
                        `${mode} mode: the grounds are connected only through the enclosure side walls and the ` +
                        `dielectric differs between them, so at ${(f / 1e9).toFixed(2)} GHz the mode couples to the ` +
                        `parallel-plate wave between the grounds, which the side walls turn into box modes ` +
                        `(full-wave ε_eff ${eps_d.toFixed(3)} vs ${eps_eff_static.toFixed(3)} static). This depends ` +
                        `on the side-wall spacing and is not modelled by the quasi-static solver.` },
                        w => w.type === 'wall-tied-grounds' && w.mode === mode);
                }
            }
        }
        // Dielectric dispersion is a capacitance effect: C = eps_d·C0 (geometric
        // L_external = 1/(c²C0)). Reduces to the static result when eps_d = eps_static.
        // dielectric loss: G from the lossy-permittivity energy integral
        let G = omega * kC * eps0 * W_loss * gDisp;
        // Conductive dielectrics: C and G from the complex static solve. They scale the
        // dispersion the eigensolve found for the real permittivity. An asymmetric pair
        // takes the modal vector of the conductive [C] at f and the vacuum C0 of that vector.
        let C0f = C0;
        if (hasConductiveDielectric(s.dielectrics)) {
            const v = this._modalVecAt(mode, st, f);
            const cd = this._conductiveMode(mode, st, f, v);
            const cm = this._conductiveModal(f);
            if (cm && v) C0f = 0.5 * (v[0] * v[0] * cm.C0[0][0] + 2 * v[0] * v[1] * cm.C0[0][1] + v[1] * v[1] * cm.C0[1][1]);
            eps_d *= cd.C / (eps_eff_static * C0f);
            G = cd.G * gDisp;
        }
        let C = eps_d * C0f;
        let L_external = 1 / (c0 * c0 * C0f);
        let Z0 = 1 / (c0 * C0f * Math.sqrt(eps_d));

        // Conductor loss → R_total and the internal inductance L_internal (which adds
        // the conductor-roughness/skin ΔL to the phase ε_eff). ε_eff stays anchored to
        // the (reliable) dielectric eps_d: L_internal is a clamped increment, so a bad
        // loss solve can never corrupt ε_eff.
        const { sigma, rq } = effectiveSurface(s);
        const omu = omega * MU0;
        const delta = f > 0 ? Math.sqrt(2 / (omu * sigma)) : Infinity;
        const Zr = calculate_Zrough(f > 0 ? f : 1, sigma, rq);

        // Per-face plating: split the loss surface into surface-impedance groups.
        // Used by the perturbation path below (when MQS doesn't apply) to evaluate
        // and sum the loss per group; >1 group (e.g. top/sides plated, bottom bare)
        // means a face-dependent impedance. MQS handles per-face plating itself
        // (surfaceZs).
        // The loss-edge mask and the surface-group face classification are purely
        // geometric — cache them per mode (validated against mesh/fm identity);
        // only the per-frequency Zs grouping is re-evaluated each point.
        const lc = st.lossCache || (st.lossCache = {});
        if (lc.mesh !== mesh || lc.fm !== fm) {
            lc.mesh = mesh; lc.fm = fm;
            lc.mask = buildLossEdges(mesh, fm, cr);
            lc.clsMask = null;   // invalidate the surface-group classification too
        }
        const lossEdgeMask = f > 0 ? lc.mask : null;

        // (mqsOk / useMQS are computed above the eigensolve —
        // the dispersion-cache fast path there needs the MQS applicability.)
        let R_total = 0, L_internal = 0;
        // 'mqs' only when R_total came from the eddy solve (directly or from its
        // interpolated anchors), solveAt compares this across modes.
        let lossVia = 'perturbation';
        // Smallest conductor cross-section dimension (gates the skin-band remesh and
        // the static/SIBC blend below).
        let minDim = Infinity;
        for (const c of cr.rects) {
            minDim = Math.min(minDim, c.shape ? condThinDim(c) : Math.min(c.xmax - c.xmin, c.ymax - c.ymin));
        }
        if (f > 0 && useMQS) {
            // Plating is meshed: each plated conductor is its plating layer (plating
            // metal and roughness) around its core (the bulk). The conductor list of
            // this solve carries the two as separate metals, see _meshedPlatingCR.
            const crM = this._meshedPlatingCR() || cr;
            const meshedPlating = crM !== cr;
            const anyPlatingM = crM.rectRoles.some(r => r.plating && r.plating.sigma > 0
                && (r.plating.top || r.plating.sides || r.plating.bottom));
            // A conductor with a surface roughness of its own needs the per-face surface
            // impedance just like plating does.
            const ownRqM = crM.rectRoles.some(r => r.rq !== null && r.rq !== undefined && r.rq !== (s.rq ?? 0));
            // The volume eddy solve runs the conductor BODY at the bulk metal σ;
            // plating is a SURFACE effect applied only through surfaceZs (relative to
            // the bulk Rs). So with plating, use the bulk σ here — NOT effectiveSurface's
            // plating σ (which would bake plating into the body and make surfaceZs a
            // no-op). The skin band is sized by the matching bulk skin depth.
            // Signal conductors that are solid plating metal (plating at least as
            // thick as the trace) have no bulk: the body runs at the plating sigma,
            // and the walls keep the bulk metal through wallSigma.
            const bulkSigma = s.sigma_cond ?? 5.8e7;
            const sigIdx = crM.rectRoles.map((r, i) => r.is_signal ? i : -1).filter(i => i >= 0);
            const solidSig = anyPlatingM && sigIdx.length > 0
                && sigIdx.every(i => solidPlated(crM.rectRoles[i]));
            const mqsSigma = solidSig ? crM.rectRoles[sigIdx[0]].plating.sigma
                : (anyPlatingM || meshedPlating) ? bulkSigma : sigma;
            // A conductor of another metal: its own sigma, or solid plating while the
            // solve runs at the bulk sigma.
            const ownSigmaM = crM.rectRoles.some((r, i) => (r.sigma && r.sigma !== bulkSigma)
                || (!solidSig && solidPlated(r)));
            const mqsDelta = (anyPlatingM || meshedPlating) ? Math.sqrt(2 / (omu * mqsSigma)) : delta;
            // The walls are bulk metal whenever the solve runs at another sigma.
            const wallSigma = (solidSig || meshedPlating) ? bulkSigma : undefined;
            // Conductivity of each meshed rect when any conductor has its own.
            const rectSigma = ownSigmaM ? crM.rects.map((r, i) => {
                const role = crM.rectRoles[i];
                return solidPlated(role) ? role.plating.sigma : (role.sigma || bulkSigma);
            }) : null;
            // Skin band: elements of bandDelta*delta at the conductor surfaces within
            // mqsBand*delta of them, the target relaxing with depth (mqsBandDepthSlope, see
            // buildSkin / refineSkinBand). With the depth grading R converges on the
            // grading rather than the surface size, a P2 element about a skin depth across
            // already carries exp(-d/delta) well. The anisotropic band refines the air side
            // only near corners (mqsBandAirSide) and takes a 1.0*delta target, the
            // isotropic one 1.25*delta.
            const anisoBand = this.opts.mqsBandAniso ?? true;
            const bandDelta = this.opts.mqsBandDelta ?? (anisoBand ? 1.0 : 1.25);
            // Skin-band triangle budget: how many triangles the size-aware band
            // refinement may add on top of the base mesh, a memory guard for
            // large-perimeter/small-δ geometries (hitting it leaves the band
            // partially resolved rather than aborting, see mqs-band-capped below).
            // Not an absolute cap, otherwise base mesh near the limit would not
            // get band at all.
            const mqsMaxTris = this.opts.mqsMaxTris ?? 80000;
            const mqsBand = this.opts.mqsBand ?? 1.5;
            // Skin-band refinement runs in two passes, trace first: the signal
            // band may add mqsMaxTris triangles to the base mesh, then the passive
            // ground rects (GCPW coplanar grounds, via slabs) refine on top with
            // their own additional budget and a distance-graded target, full
            // bandDelta*δ resolution only within ~Dfine of the signal, where
            // the return current concentrates at the slot edge, growing
            // linearly beyond (the ground surface current decays away from the
            // slot, and past the via fence it is negligible). The grading
            // keeps the band cost independent of how far the ground pour
            // extends, the pass order keeps a large ground perimeter from
            // eating the trace's budget (one shared budget would abort the
            // whole refinement with the trace still coarse, worse than no
            // ground band at all).
            const sigRects = [], gndRects = [];
            crM.rects.forEach((r, i) => (crM.rectRoles[i].is_signal ? sigRects : gndRects).push(r));
            let gndGrading = null;
            if (gndRects.length) {
                // Dfine keys off each ground's own clearance to the signal (the GCPW
                // slot width, the substrate height of a plane): points on the ground's
                // nearest face sit exactly that gap from the signal, so Dfine = 1.5*gap
                // keeps ~half a gap of the ground at full resolution beyond it. One
                // clearance for all grounds would grade a plane under a coplanar line
                // from the slot width, coarse where its return current peaks.
                const gapOf = new Map();
                for (const gr of gndRects) {
                    let gap = Infinity;
                    for (const sr of sigRects) {
                        const dx = Math.max(0, Math.max(gr.xmin, sr.xmin) - Math.min(gr.xmax, sr.xmax));
                        const dy = Math.max(0, Math.max(gr.ymin, sr.ymin) - Math.min(gr.ymax, sr.ymax));
                        gap = Math.min(gap, (gr.shape || sr.shape) ? bodyDistance(gr, sr) : Math.hypot(dx, dy));
                    }
                    gapOf.set(gr, isFinite(gap) ? gap : 0);
                }
                const fine = this.opts.mqsGndFine ?? 1.5;
                gndGrading = { sigRects,
                    Dfine: r => fine * (gapOf.get(r) ?? 0),
                    slope: this.opts.mqsGndSlope ?? 0.5 };
            }
            // A shield ring (around every signal) carries the whole return current and
            // gets the signal budget.
            const shieldRing = gndRects.some(r => r.shape && r.shape.type === 'ring' && sigRects.every(sr => insideRingHole(r.shape, sr)));
            const gndBudget = this.opts.mqsGndMaxTris ?? Math.floor(shieldRing ? mqsMaxTris : mqsMaxTris / 2);
            // Depth grading across the band (see refineSkinBand). The target size
            // relaxes with distance from the metal surface.
            const depthSlope = this.opts.mqsBandDepthSlope ?? 3;
            // Bisection-pass budget for the band refinement. refineSkinBand
            // stops on its own as soon as nothing is left above the size target
            // (or the triangle cap trips), so an unused pass costs nothing. The
            // triangle cap is the real bound on runaway growth.
            // Anisotropic band (refineSkinBand aniso), the default: elements stretched
            // along the surface away from corners, sized across it by delta. R within
            // ~0.1 % of the isotropic band with 2-20x fewer triangles, the more the
            // longer the perimeter / delta, so wide conductors and round shields at
            // tens of GHz stay under mqsMaxTris. One bisection per pass instead of a
            // 1-to-4 split, so it takes more passes. mqsBandAniso: false restores the
            // isotropic band.
            const bandAniso = anisoBand ? { cornerGrade: this.opts.mqsBandCornerGrade,
                maxAspect: this.opts.mqsBandMaxAspect, cornerTurn: this.opts.mqsBandCornerTurn,
                airSide: this.opts.mqsBandAirSide } : null;
            const bandPasses = this.opts.mqsBandPasses ?? (bandAniso ? 60 : 20);
            // Rects sharing a skin depth refine together: [{ k: delta / dlt, rects }],
            // one entry unless conductors have their own conductivity.
            const byDelta = (isSig) => {
                const out = new Map();
                crM.rects.forEach((r, i) => {
                    if (crM.rectRoles[i].is_signal !== isSig) return;
                    const k = rectSigma ? Math.sqrt(mqsSigma / rectSigma[i]) : 1;
                    if (!out.has(k)) out.set(k, []);
                    out.get(k).push(r);
                });
                return [...out].map(([k, rects]) => ({ k, rects }));
            };
            const sigBands = byDelta(true), gndBands = byDelta(false);
            // The half-domain cut through a conductor is not a surface.
            const symX = this._symX();
            const buildSkin = (base, dlt) => {
                // Each refineSkinBand stamps its own bandTrunc on the mesh it returns,
                // so collect them as they come and leave the merged list (or null) on
                // the mesh that gets cached.
                const trunc = [];
                let m = base;
                const sigCap = base.nTris + mqsMaxTris;
                for (const { k, rects } of sigBands) {
                    m = refineSkinBand(m, { rects, symX }, k * dlt, bandPasses, mqsBand, bandDelta * k * dlt,
                        sigCap, null, depthSlope, bandAniso);
                    if (m.bandTrunc) trunc.push({ band: 'signal', ...m.bandTrunc });
                }
                const gndCap = m.nTris + gndBudget;
                for (const { k, rects } of gndBands) {
                    m = refineSkinBand(m, { rects, symX }, k * dlt, bandPasses, mqsBand,
                        bandDelta * k * dlt, gndCap, gndGrading, depthSlope, bandAniso);
                    if (m.bandTrunc) trunc.push({ band: 'ground', ...m.bandTrunc });
                }
                m.bandTrunc = trunc.length ? trunc : null;
                return m;
            };
            // The skin mesh is built for the highest frequency seen (finest band) and
            // reused at every lower one, whose more uniform current the band plus the
            // meshed conductor interior still resolve, so R(f) comes from one mesh and
            // stays smooth. A sweep that announces its maximum (solver._sweepFmax, set by
            // solve_sweep and InterpolatingSweep) gets that mesh at its first point.
            // opts.mqsCacheMesh === false remeshes per frequency instead.
            const fBand = Math.max(f, this.solver._sweepFmax || 0);
            const deltaBand = fBand > f ? Math.sqrt(2 / (2 * Math.PI * fBand * MU0 * mqsSigma)) : mqsDelta;
            // The band is built at every skin depth. refineSkinBand is size-aware
            // and leaves the base mesh untouched where it already resolves
            // bandDelta*delta, so at delta well above the conductor dimensions it
            // costs one marking scan. Skipping it for delta >= thickness would be
            // wrong for a thin conductor on a coarse base mesh: the current is
            // uniform across the thickness but still crowds toward the edges over
            // a lateral scale of order delta^2/t, which the sliver elements inside
            // the conductor cannot follow (1 um trace at 3 GHz: R +12% without
            // the band).
            let mqsMesh, bandTrunc = null;
            if (this.opts.mqsCacheMesh === false) {
                mqsMesh = buildSkin(mesh, mqsDelta);
                bandTrunc = mqsMesh.bandTrunc;
            } else {
                // The skin mesh depends only on the geometry and the band skin depth —
                // NOT on the mode (the odd/even BC enters the MQS solve, not the mesh) —
                // so one cache on the backend serves both modes: the band refinement
                // runs once per sweep instead of once per mode.
                const sc = (this._skinCache && this._skinCache.base === mesh) ? this._skinCache
                    : (this._skinCache = { base: mesh, dB: Infinity, mesh: null });
                if (!sc.mesh || deltaBand < sc.dB * (1 - 1e-9)) {   // higher freq appeared → rebuild finer
                    sc.dB = deltaBand;
                    sc.mesh = buildSkin(mesh, deltaBand);
                }
                mqsMesh = sc.mesh;
                bandTrunc = mqsMesh.bandTrunc;
            }
            // A band that stopped short of bandDelta*δ leaves the loss integral
            // on an under-resolved skin layer, and it is invisible from the
            // outside. The answer looks converged. Read the flag off the mesh,
            // the skin mesh is cached across modes and sweep points, and
            // a point that reuses it must warn just the same.
            if (bandTrunc) {
                // The message goes straight to the UI log, so it says what is
                // degraded and what to use instead. Neither mqsMaxTris nor
                // mqsBandPasses is reachable from the UI, so naming them would
                // only be noise.
                this._warnOnce({ type: 'mqs-band-capped', mode, freq: f,
                    detail: bandTrunc, message:
                    `Conductor-loss accuracy is reduced. Fully resolving the ` +
                    `${(deltaBand * 1e6).toFixed(2)} µm skin layer on this geometry needs a ` +
                    `finer mesh than the full-wave solver's budget allows. ` +
                    `Conductor loss can be several percent high.` });
            }
            // Per-line evaluation for solveAt (_lineAsymmetry): the same eddy-current
            // solve driven with current in one trace only (line 0, 1) or the same
            // current in both (line 2). It reuses the unit solutions
            // of the mode solves at this frequency, so it adds no factorization.
            // MQS solve options. Per-face plating: weight each face's smooth current by its
            // own surface impedance (surfaceZs), otherwise the uniform roughness factor (Rq).
            const mqsOptsWith = (o) => {
                Object.assign(o, { wallPEC: crM.wallPEC || null, wallThick: crM.wallThick || null, wallSigma });
                if (rectSigma) o.rectSigmaRel = rectSigma.map(v => v / mqsSigma);
                const faceDZ = meshedPlating ? buildFaceDZ(s, crM, f) : null;
                if (anyPlatingM || ownRqM || ownSigmaM || faceDZ) o.surfaceZs = buildFaceZs(s, crM, f);
                else o.Rq = rq;
                if (faceDZ) o.surfaceDZ = faceDZ;
                if (meshedPlating) o.solveSparseMulti = this.ctx.helpers.solveSparseMulti;
                return o;
            };
            // Frequency-invariant assembly caches (validated against the mesh object inside
            // mqsConductorLoss, so a skin-mesh rebuild invalidates them automatically).
            const mqsCache = mqsMulti ? (this._mqsMultiCache || (this._mqsMultiCache = {}))
                : (st.mqsCache || (st.mqsCache = {}));
            const idealCache = mqsMulti ? (this._mqsMultiIdealCache || (this._mqsMultiIdealCache = {}))
                : (st.mqsIdealCache || (st.mqsIdealCache = {}));
            this._lineEval = mqsMulti ? { f, mesh: mqsMesh, run: (line) => {
                const o = mqsOptsWith({ oddSymmetry: false, diffPair: true, cache: mqsCache,
                    modeCurrents: line === 0 ? [Math.SQRT2, 0] : line === 1 ? [0, Math.SQRT2] : [1, 1] });
                const m = this._mqsSolve(mqsMesh, crM, f, mqsSigma, o, idealCache);
                const pl = (mqsCache.pecLine && mqsCache.pecLine.mesh === mqsMesh) ? mqsCache.pecLine
                    : (mqsCache.pecLine = { mesh: mqsMesh, L: [] });
                if (pl.L[line] === undefined) pl.L[line] = mqsPecInductance(mqsMesh, crM, this.ctx.helpers.solveSparseMulti, o);
                return { R: m.R_total / 2, L_internal: m.L_loop - pl.L[line] + m.L_wall };
            } } : null;
            // R(f) and L_internal(f) anchor caches, as the eps_d dispersion cache
            // (dispersionInterp): the MQS solve is skipped when both pass their own
            // leave-one-out check. Keyed to the skin mesh, a rebuild drops the anchors.
            const rTol = this.opts.mqsInterpTol ?? 2e-3;
            const rc = (st.mqsR && st.mqsR.mesh === mqsMesh) ? st.mqsR
                : (st.mqsR = { mesh: mqsMesh, xs: [], ys: [], log: true });
            const lc = (st.mqsL && st.mqsL.mesh === mqsMesh) ? st.mqsL
                : (st.mqsL = { mesh: mqsMesh, xs: [], ys: [], log: true });
            const rInterp = dispersionInterp(rc, f, rTol);
            const lInterp = dispersionInterp(lc, f, rTol);
            // A current plot at the plot frequency needs the solved field, not the anchors.
            const keepField = !!slot && !slot.mqs;
            // The plotted current comes from its own solve on a skin mesh built at f with
            // a band deep enough for the plot's color range (|J| down 40 dB at 4.6 delta).
            // The loss mesh is sized at the sweep's highest frequency and its band ends a
            // few of those skin depths in, so at lower f the deep current falls on the
            // coarse conductor interior, which draws a scalloped contour. R and L stay
            // on the loss mesh; null when the plot solve fails.
            const plotField = (lossOpts) => {
                try {
                    const plotBand = this.opts.mqsPlotBand ?? 5;
                    const plotSlope = this.opts.mqsPlotDepthSlope ?? 0.3;
                    const plotDelta = this.opts.mqsPlotBandDelta ?? 0.7;
                    // Like the loss mesh, the plot mesh depends on the geometry and the
                    // skin depth only: one build serves every mode at this frequency.
                    const pc = this._plotSkinCache;
                    let pm = pc && pc.base === mesh && pc.delta === mqsDelta ? pc.mesh : null;
                    if (!pm) {
                        pm = mesh;
                        const sigCap = mesh.nTris + mqsMaxTris;
                        for (const { k, rects } of sigBands) {
                            pm = refineSkinBand(pm, { rects, symX }, k * mqsDelta, bandPasses, plotBand,
                                plotDelta * k * mqsDelta, sigCap, null, plotSlope, bandAniso);
                        }
                        // The ground band is graded coarser away from the signal; past the
                        // fine zone the drawn skin layer follows the coarse elements and
                        // changes shape from one frequency to the next, so the plot widens it.
                        const plotGrading = gndGrading && { ...gndGrading,
                            Dfine: r => gndGrading.Dfine(r) * (this.opts.mqsPlotGndFine ?? 4) };
                        const gndCap = pm.nTris + gndBudget;
                        for (const { k, rects } of gndBands) {
                            pm = refineSkinBand(pm, { rects, symX }, k * mqsDelta, bandPasses, plotBand,
                                plotDelta * k * mqsDelta, gndCap, plotGrading, plotSlope, bandAniso);
                        }
                        this._plotSkinCache = { base: mesh, delta: mqsDelta, mesh: pm };
                    }
                    const o = mqsOptsWith({ oddSymmetry: lossOpts.oddSymmetry, diffPair: lossOpts.diffPair, cache: {} });
                    if (lossOpts.modeCurrents) o.modeCurrents = lossOpts.modeCurrents;
                    o.fieldOut = {};
                    const m = this._mqsSolve(pm, crM, f, mqsSigma, o, {});
                    return m && isFinite(m.R_total) && o.fieldOut.sol ? o.fieldOut : null;
                } catch (e) {
                    return null;
                }
            };
            if (!keepField && rInterp !== null && rInterp > 0 && lInterp !== null && lInterp > 0) {
                R_total = rInterp;
                L_internal = lInterp;
                lossVia = 'mqs';                      // interpolated MQS anchors
            } else {
            // oddSymmetry (the A = 0 wall at x = 0) only exists on a half-domain
            // solve, the full-domain differential path selects the mode via
            // modeCurrents instead, and shares one cache across both modes. The
            // assembly and the per-frequency unit solves are mode-independent
            // there, so the second mode at each frequency skips the factorization.
            const mqsOpts = mqsOptsWith({ oddSymmetry: this.symmetry && mode === 'odd',
                diffPair: !!s.is_differential, cache: mqsCache });
            if (mqsMulti) mqsOpts.modeCurrents = this._mqsModeCurrents(mode, st, f);
            if (keepField) mqsOpts.fieldOut = {};
            let mqs = null;
            try {
                mqs = this._mqsSolve(mqsMesh, crM, f, mqsSigma, mqsOpts, idealCache);
            } catch (e) {
                // Surface the downgrade instead of silently falling back: an MQS solve
                // failure here is almost always the factorization exhausting the WASM heap
                // on a very large skin mesh, and the perturbation estimate it falls
                // back to is markedly less accurate (corner-sensitive).
                mqs = null;
                if (this._modeWarnings) this._modeWarnings.push({ type: 'mqs-solve-failed', mode, freq: f, message:
                    `MQS conductor-loss solve failed (${String(e && e.message || e).slice(0, 120)}); ` +
                    `using the perturbation loss estimate instead. Reduce Max Nodes if this persists.` });
            }
            // Accept MQS only if physically sane. A warning is given and the
            // solver falls back to less accurate perturbation estimate.
            const mqsSane = mqs && isFinite(mqs.R_total) && mqs.R_total > 0 && isFinite(mqs.L_loop)
                && mqs.L_loop > 0 && isFinite(mqs.X_total) && mqs.X_total > 0;
            if (mqs && !mqsSane) {
                this._warnOnce({ type: 'mqs-rejected', mode, freq: f, message:
                    `MQS conductor-loss solve returned a non-physical result (R=${mqs.R_total}, ` +
                    `L=${mqs.L_loop}, X=${mqs.X_total}). Using the perturbation loss estimate instead.` });
            }
            if (mqsSane) {
                R_total = s.is_differential ? mqs.R_total / 2 : mqs.R_total;
                lossVia = 'mqs';
                // Internal inductance from the volume solve: the MQS loop inductance
                // minus the loop inductance of the same box with perfect conductors
                // (mqsPecInductance, one real solve per skin mesh), plus the skin
                // reactance of the A = 0 walls. The difference is taken on one mesh
                // with one set of walls, so the external part cancels exactly and
                // what remains holds at every skin depth. The surface reactance
                // X_total/omega would only be right for delta well below the
                // conductor thickness (Zs = Rs(1+j)); a film thinner than delta has
                // R/omega orders of magnitude above its true internal inductance.
                // Keyed by the drive too: the mode currents of an asymmetric pair follow
                // the frequency with causal materials.
                const pc = mqsOpts.cache;
                const pecKey = `${mode}|${mqsOpts.modeCurrents ? mqsOpts.modeCurrents.join(',') : ''}`;
                if (!(pc.pecMesh === mqsMesh && pc.pecMode === pecKey)) {
                    pc.Lpec = mqsPecInductance(mqsMesh, crM, this.ctx.helpers.solveSparseMulti, mqsOpts);
                    pc.pecMesh = mqsMesh; pc.pecMode = pecKey;
                }
                L_internal = Math.max(0, mqs.L_loop - pc.Lpec + mqs.L_wall);
                st.mqsSurface = { f, L: mqs.L_surface };
                // solver.defer_plot_currents leaves the plot solve for refinePlotCurrents:
                // until then the plot shows the current of the loss mesh.
                if (keepField) {
                    const defer = !!s.defer_plot_currents;
                    slot.mqs = { field: (!defer && plotField(mqsOpts)) || mqsOpts.fieldOut, cr: crM,
                        refine: defer ? () => plotField(mqsOpts) : null };
                }
                dispersionInsert(rc, f, R_total);
                dispersionInsert(lc, f, L_internal);
            }
            }   // end R-cache miss (exact MQS solve)
        }
        // Perturbation conductor loss (lossMethod 'perturbation', and 'auto' where MQS
        // does not apply) blends two estimators on delta / conductor thickness: the
        // static-field integral, smooth through the skin transition, and the SIBC
        // integral on the eigenmode, more accurate in deep skin but with a corner model
        // that misbehaves for delta near the thickness. The weight moves from the first
        // to the second over delta/t = 0.15..0.08. 'static' uses the static one only.
        // DC resistance from the conductor list, shared with the quasi-static backend
        // (cr.rects holds coplanar grounds as rects and omits wall-absorbed grounds).
        const dc = s._dc_resistance(mode, null, this._modalCurrentsAt(mode, st, f)), R_dc = dc.sig + dc.gnd;
        if (f === 0) {
            // DC point: R is the geometric DC resistance, L_internal the low-frequency
            // plateau of the loss solve (current uniform across every conductor).
            R_total = R_dc;
            L_internal = this._dcInternalInductance(mode, cr);
        }
        if (f > 0 && R_total === 0) {
            // Per-edge surface groups (one group = one surface impedance), evaluated
            // only here: the MQS path above never reads them (it handles per-face
            // plating itself via surfaceZs). The groups from buildSurfaceGroups are
            // used even when uniform: a fully-plated surface then keeps the layered
            // plating-over-bulk impedance, where effectiveSurface's solid-plating-metal
            // Zs would have no bulk underneath.
            const surf = buildSurfaceGroups(s, mesh, fm, cr, lossEdgeMask, f, lc);
            const groups = surf.groups.length ? surf.groups
                : [{ Zs: { re: Zr.re, im: Zr.im }, mask: lossEdgeMask }];
            // The loss routines run at the base bulk σ; plating/roughness enter only
            // through the per-group fRg = Re(Zs)/Rs(σ_base) scaling (the group Zs from
            // makePlatingZs is defined relative to the base metal).
            const sigmaRef = s.sigma_cond ?? 5.8e7;
            const deltaRef = Math.sqrt(2 / (omu * sigmaRef));
            const RsRef = 1 / (sigmaRef * Math.min(deltaRef, 1e30));

            const useFW = !!fw && lossMethod !== 'static';
            // Galerkin H-projection of the eigenmode, computed once per frequency and
            // shared by every plating group's SIBC evaluation.
            let projH = null, Pfw = 0;
            if (useFW) {
                let gamma = csqrt(fw.g2Re, fw.g2Im);
                if (gamma.im < 0) gamma = { re: -gamma.re, im: -gamma.im };
                try {
                    projH = projectH(mesh, fm, fw.vRe, fw.vIm, gamma, f, this.ctx.wasmSolver,
                        st.projCache || (st.projCache = {}));
                    Pfw = Math.abs(computePoyntingFromProjectedH(mesh, fm, fw.vRe, fw.vIm,
                        projH.htRe, projH.htIm, omu, projH.hDofs));
                } catch { projH = null; Pfw = 0; }
            }
            const haveFW = useFW && projH && Pfw > 1e-30 && minDim > 0;
            if (useFW && !(projH && Pfw > 1e-30)) {
                this._warnOnce({ type: 'sibc-failed', mode, freq: f, message:
                    'The eigenmode surface-impedance loss estimate failed at this frequency. Conductor ' +
                    'loss comes from the static-field estimate alone, which is less accurate in the deep ' +
                    'skin regime (rough conductors, high frequency).' });
            }
            const wFW = haveFW ? Math.max(0, Math.min(1, (0.15 - deltaRef / minDim) / (0.15 - 0.08))) : 0;

            // A differential drive carries TWICE the transmitted power of the
            // single-conductor normalization the static estimator uses (two ±1 V
            // traces), while its loss integral covers both traces — so its R_ac is
            // reported per drive pair and must be halved to the per-trace mode R
            // (same convention as the MQS mqs.R_total/2 above and the FDM backend).
            // The SIBC estimator self-normalizes by the eigenmode's own Poynting
            // power, so it needs no correction.
            const driveScale = s.is_differential ? 0.5 : 1;
            // Both halves of the surface impedance, out of one loss integral per group.
            // The perturbation integral is ∮|K|²dl/(2P) evaluated at the reference Rs and
            // is linear in the surface impedance, so the same integral scaled by
            // Re(Zs)/Rs is the resistance and scaled by Im(Zs)/Rs is the surface
            // reactance. Carrying the second scaling costs nothing, which is
            // why the reactance is accumulated here rather than reconstructed
            // from R_ac afterwards (see L_internal below).
            let R_ac = 0, X_ac = 0;
            for (const g of groups) {
                // Group of a conductor with its own metal: integral, reference Rs and
                // blend weight at that sigma.
                const sigmaG = g.sigma || sigmaRef;
                const deltaG = g.sigma ? Math.sqrt(2 / (omu * sigmaG)) : deltaRef;
                const RsG = g.sigma ? 1 / (sigmaG * Math.min(deltaG, 1e30)) : RsRef;
                const wG = (g.sigma && haveFW) ? Math.max(0, Math.min(1, (0.15 - deltaG / minDim) / (0.15 - 0.08))) : wFW;
                const lossS = staticConductorLoss(cr.rects, f, sigmaG, mesh, fm, phiEps,
                    Z0, eps_eff_static, eps_d, g.mask);
                let baseg = lossS.R_ac * driveScale;   // driveScale: static estimator only
                if (haveFW && wG > 0) {
                    const lossW = solveConductorLoss(cr.rects, f, sigmaG, mesh, fm, fw.vRe, fw.vIm,
                        fw.g2Re, fw.g2Im, Pfw, Z0, mesh.epsMap, g.mask, projH, this.ctx.wasmSolver);
                    baseg = (1 - wG) * baseg + wG * lossW.R_ac;
                }
                R_ac += baseg * (RsG > 0 ? g.Zs.re / RsG : 1);
                // The surface reactance of a finite-thickness conductor saturates at
                // omega mu0 d/3 once delta exceeds d (slabCoth), so
                // Im(Zs)/omega stays a bounded internal inductance down to DC.
                X_ac += baseg * (RsG > 0 ? g.Zs.im / RsG : 1)
                    * slabCoth((g.slab ?? Infinity) / deltaG).im;
            }
            R_total = Math.sqrt(R_dc * R_dc + R_ac * R_ac);
            // Internal (skin) inductance is the surface reactance over ω.
            // Smooth metal in the skin regime has Zs = Rs(1+j), which makes
            // that exactly R_ac/ω.  Roughness and plating tilt Zs off 45°, and
            // only X_ac follows: at 2 µm rms Im(Zs)/Re(Zs) reaches ~5.5, so
            // R_ac/ω recovered under a fifth of the true increment and the line
            // came out measurably fast.  Neither the static-field nor the SIBC
            // routine returns a usable L_int of its own across the skin
            // transition, which is why it is rebuilt here at all.
            L_internal = (omega > 0) ? Math.max(0, X_ac / omega) : 0;
        }

        // A conductor never dissipates less than its DC resistance; the volume
        // eddy solve runs at the bulk sigma and can undercut R_dc on a solid-plated
        // thin film.
        if (f > 0 && R_total < R_dc) R_total = R_dc;

        // Plating whose bulk underneath is thinner than two skin depths: the layered
        // surface impedance both loss paths weight by has no bulk to stand on.
        // The note is about the layered model: plating meshed by the MQS solve (thick
        // plating) needs no bulk behind it.
        const platingNote = (f > 0 && s._plating_transition_note)
            ? s._plating_transition_note(f, { meshedThick: lossVia === 'mqs', fullWave: true })
            : null;
        if (platingNote) this._warnOnce({ ...platingNote, mode, freq: f }, w => w.reason === 'plating-transition');

        // assemble RLGC + Zc
        // Reported eps_eff = phase ε_eff = (β/k0)², β = Im γ of the RLGC line, as on the
        // FDM backend and the interpolating sweep. It differs from c²·L·C once R/ωL or
        // G/ωC is not small (thin on-chip lines, very lossy substrates).
        // Impedance definition: Z and Y of the line scaled by zDisp and its inverse. The
        // propagation constant and the attenuation are those of the mode either way.
        const zApplied = zFac && zFac[zDef] > 0 ? zDef : 'static';
        if (zApplied !== 'static') zDisp = zFac[zDef];
        if (zDisp !== 1) {
            R_total *= zDisp; L_internal *= zDisp; L_external *= zDisp;
            G /= zDisp; C /= zDisp; Z0 *= zDisp;
        }
        const L_total = L_external + L_internal;
        let Zc, eps_eff;
        if (f > 0) {
            const Znum = new Complex(R_total, omega * L_total);
            const Zden = new Complex(G, omega * C);
            Zc = Znum.div(Zden).sqrt();
            eps_eff = phaseEpsEff(Znum, Zden, omega);
        } else {
            // DC: the f -> 0 limit of the line (line_params.js), Zc infinite without G.
            const dc = dcLineLimit(R_total, L_total, G, C);
            Zc = new Complex(dc.Zc, 0);
            eps_eff = dc.eps_eff;
        }
        // The exact attenuation Re(gamma), split between conductor and dielectric.
        const att = lineAttenuation(R_total, L_total, G, C, omega, L_external);
        const alpha_c = NP_TO_DB * att.alpha_c, alpha_d = NP_TO_DB * att.alpha_d;

        return {
            mode, Z0, eps_eff, eps_eff_mode: eps_d, C, C0,
            // The static-anchoring factor divided out of the eigensolve's eps (1 below
            // F_STATIC_MAX or when the anchor was unusable): eps_eff_mode * eigen_bias is
            // the raw eigenvalue, kept visible for diagnostics of the eigensolve itself.
            eigen_bias,
            RLGC: { R: R_total, L: L_total, G, C },
            Zc,
            alpha_c, alpha_d, alpha_total: alpha_c + alpha_d,
            L_internal, L_external, lossVia,
            ...(zFac ? { z0_factors: zFac, z0_definition: zApplied } : {}),
            V: st.fields.V, Ex: st.fields.Ex, Ey: st.fields.Ey,
        };
    }

    // Bring the materials to the state the solver asks for at frequency f. The
    // per-frequency caches (dispersion, MQS R/L and line-asymmetry anchors) hold values
    // of one material state, nominal or causal with a given f_ref, and are dropped when
    // it changes. Leaving causal materials restores the nominal maps and statics.
    _syncMaterials(f, skipFields = false) {
        const causal = !!this.solver.use_causal_materials;
        const key = causal ? `causal ${this.opts.causalFref ?? 1e9}` : 'nominal';
        if (key !== this._materialKey) {
            for (const st of Object.values(this._static || {})) {
                if (st) { st.disp = null; st.mqsR = null; st.mqsL = null; }
            }
            this._lineCache = null;
            if (!causal) this._applyMaterials(f, false, skipFields);
            this._materialKey = key;
        }
        if (causal) this._applyMaterials(f, true, skipFields);
    }

    // Per-triangle permittivity and loss maps of this.mesh at f: the causal model's
    // values, or the nominal ones.
    _materialMapsAt(f, causal) {
        const s = this.solver;
        const fref = this.opts.causalFref ?? 1e9;
        let causalInvalid = null;
        const causalDiel = s.dielectrics.map(d => {
            const er = d.epsilon_r, td = d.tan_delta || 0;
            // `shape` must ride along: without it the rebuilt dielectric is only a
            // bounding box, and the causal re-tag would label everything outside the
            // real body (the polygon's vertex "horns") as air.
            const rect = { x_min: d.x_min, x_max: d.x_max, y_min: d.y_min, y_max: d.y_max, shape: d.shape || null,
                sigma: d.sigma || 0 };
            if (!causal || Math.abs(er - 1) < 1e-6 || Math.abs(td) < 1e-10) return { ...rect, epsilon_r: er, tan_delta: td };
            const { eps_real, tand_actual, valid } = djordjevic_sarkar(f, er, td, fref);
            if (!valid && !causalInvalid) causalInvalid = { er, td };
            return { ...rect, epsilon_r: eps_real, tan_delta: tand_actual };
        });
        if (causalInvalid) {
            this._warnOnce({ ...causalModelWarning(causalInvalid.er, causalInvalid.td), freq: f },
                w => w.reason === 'causal-model');
        }
        return tagMaterials(this.mesh, causalDiel);
    }

    // Apply the Djordjevic–Sarkar causal dielectric model at frequency f (or the
    // nominal materials when `causal` is false): rebuild the per-triangle eps/loss maps
    // and re-solve the static field so eps_eff (below F_STATIC_MAX), the full-wave
    // eigensolve (which reads mesh.epsMap), C, and the dielectric-loss energy W_loss
    // all track the material model. The k2 eigensolve cache is bypassed separately in
    // _modeAtFreq.
    _applyMaterials(f, causal, skipFields = false) {
        const s = this.solver;
        const { epsMap, lossMap } = this._materialMapsAt(f, causal);
        this.mesh.epsMap = epsMap; this.mesh.lossMap = lossMap;
        // A waveguide has no static solve to redo and no field to resample: kc is purely
        // geometric, so a causal shift in εr moves beta and the losses (both read the maps
        // above per frequency) without touching the mode pattern or the cutoff.
        if (this._isWG) return;
        // Asymmetric differential pair: the odd/even drive is NOT the modal basis, so re-derive
        // the genuine line modes (and the physical [C]/[L] matrices that drive the 4-port
        // S-parameters) under the causal permittivity — exactly as the initial build does.
        // _prepareStaticModal rebuilds this._static[*] (fields, eps_eff_static, W_loss) and
        // this._modalPhys from the now-causal mesh.epsMap. It returns false for an electrically
        // symmetric or velocity-degenerate pair, in which case the odd/even drive below is the
        // correct basis (and any _modalPhys it set is already causal-consistent).
        if (s.is_differential && !this.symmetry &&
            this._prepareStaticModal(this._staticGrid, skipFields ? 'reuse' : 'build')) return;
        for (const mode of this.modeNames) {
            const st = this._static[mode];
            const pot = drivePotentials(this.condRect, mode, this.symmetry);
            const phiEps = solveTriStatic(this.mesh, st.fm, epsMap, pot, this.ctx.wasmSolver);
            // A pair whose modal split closed under eps(f) falls back from the modal
            // drive to odd/even: its vacuum field belongs to the old drive.
            if (st.modalVec) {
                st.phiAir = solveTriStatic(this.mesh, st.fm, null, pot, this.ctx.wasmSolver);
                st.C0 = st.kC * eps0 * computeTriEnergy(st.phiAir, this.mesh, null);
                delete st.modalVec;
            }
            const W_air = st.C0 / (st.kC * eps0);   // geometric, eps-independent
            st.phiEps = phiEps;
            st.eps_eff_static = computeTriEnergy(phiEps, this.mesh, epsMap) / W_air;
            st.W_loss = computeTriEnergy(phiEps, this.mesh, lossMap);
            // Refresh the resampled plot fields so contour plots track the causal ε.
            // Skipped on mid-sweep calls (skipFields): each sweep point's resample
            // is immediately overwritten by the next, and the plot the user sees
            // comes from the main solve — the physics above never depends on it.
            // (Unless nothing has resampled yet: _prepareStatic leaves fields null on
            // the causal path precisely because this call supersedes it.)
            if (!skipFields || !st.fields) {
                const parity = this.symmetry ? (mode === 'odd' ? 'odd' : 'even') : null;
                st.fields = resampleStatic(this.mesh, phiEps, this.domain,
                    { resolution: this.opts.resolution, parity, grid: this._staticGrid, rects: this._plotRects });
            }
        }
    }

    // Whether f is the plot frequency, whose solve keeps its fields (_plotSlot).
    _isPlotTarget(f) {
        const t = this.solver && this.solver.plot_freq_target;
        return typeof t === 'number' && f === t;
    }

    // Plot data slot of `mode` at the plot frequency f, null at any other frequency.
    // Filled by _modeAtFreq: st (the static solve it ran on), fields (the static plot
    // fields at the materials of f), fw (the eigenmode), mqs (the MQS field and its
    // conductors); done once solveAt has run every mode.
    _plotSlot(mode, f) {
        if (!this.mesh || !this._isPlotTarget(f)) return null;
        const c = this._plotCache;
        if (!c || c.f !== f || c.mesh !== this.mesh) this._plotCache = { f, mesh: this.mesh, modes: {} };
        const m = this._plotCache.modes;
        return m[mode] || (m[mode] = {});
    }

    // Plot fields at frequency f, written onto the solver like solveAt does: the static
    // potential at the materials of f, the transverse E of the full-wave quasi-TEM mode
    // from F_STATIC_MAX up (the static E below, or when the eigensolve finds no mode),
    // and the surface current per ampere. The solve at the plot frequency kept its
    // fields, so only another frequency solves anything.
    plotFieldsAt(f) {
        if (!this.mesh) throw new Error('TriBackend: buildMesh() must be awaited before solving (mesh not built).');
        const s = this.solver;
        s.plotNote = null;
        // The mesh resolves the full-wave fields only up to the frequency it was sized
        // and refined for: above it they are plotted there.
        const fTop = s.plotFreqLimit(this.meshFreq);
        if (f > fTop) {
            s.plotNote = `Plot frequency ${(f / 1e9).toPrecision(4)} GHz is above the solved range: the full-wave `
                + `mesh is sized for up to ${(fTop / 1e9).toPrecision(4)} GHz, fields plotted there. `
                + `Raise the stop frequency to plot higher.`;
            f = fTop;
        }
        // A waveguide's mode pattern is geometric, the same at every frequency. Its wall
        // currents are not: the axial H grows relative to the transverse H towards cutoff.
        if (this._isWG) {
            this._syncMaterials(f, false);
            s.surfaceK = [this._wgPlotCurrents(f)];
            s.currentJ = null;
            s.currentMesh = null;
            s.surfaceKSource = ['waveguide'];
            s.idealGrounds = null;
            s.fieldFreq = f; s.fieldKind = 'fullwave';
            return;
        }
        s.plot_freq_target = f;
        let slots = this.modeNames.map(mode => this._plotSlot(mode, f));
        if (!slots.every(sl => sl.done)) {
            const prevWarnings = this._modeWarnings;
            this._modeWarnings = [];
            let failed = false;
            try {
                this._syncMaterials(f, false);
                for (const mode of this.modeNames) this._modeAtFreq(mode, f);
            } catch (e) {
                failed = true;
                s.plotNote = `Plot field solve at ${(f / 1e9).toFixed(3)} GHz failed: ${(e && e.message) || e}`;
            } finally {
                this._modeWarnings = prevWarnings;
            }
            slots = this.modeNames.map(mode => this._plotSlot(mode, f));
            // A failed solve plots what it got but is not kept: the next plot at f retries.
            if (!failed) for (const sl of slots) sl.done = true;
        }
        const modes = this.modeNames.map((mode, i) => this._plotMode(mode, f, slots[i]));
        s.x = modes[0].x;
        s.y = modes[0].y;
        s.V = modes.map(m => m.V);
        s.Ex = modes.map(m => m.Ex);
        s.Ey = modes.map(m => m.Ey);
        s.ExIm = modes.map(m => m.ExIm || null);
        s.EyIm = modes.map(m => m.EyIm || null);
        s.fieldMesh = modes.map(m => m.mesh || null);
        // Surface current from the MQS solve at f where it ran, else the perfect-conductor
        // limit of the static solve.
        if (!s.defer_plot_currents) this._refineSlotCurrents(slots);
        this._pecK = modes.map(m => m.K);
        this._writePlotCurrents(f, slots);
        s.fieldFreq = f;
        s.fieldKind = modes.every(m => m.fullwave) ? 'fullwave' : 'static';
        s.triMesh = { nodes: this.mesh.nodes, tris: this.mesh.tris, nTris: this.mesh.nTris };
        s.solution_valid = true;
        s.mesh_generated = true;
    }

    // Current plot data of the slots onto the solver.
    _writePlotCurrents(f, slots) {
        const s = this.solver;
        const cur = this._plotCurrents(f, slots);
        s.currentJ = cur ? cur.J : null;
        s.currentMesh = cur ? cur.mesh : null;
        s.surfaceK = this._pecK.map((K, i) => (cur && cur.K[i]) || K);
        s.surfaceKSource = this._pecK.map((K, i) => (cur && cur.K[i]) ? 'mqs' : 'pec');
        s.idealGrounds = cur ? cur.ideal : null;
    }

    // Run the deferred current plot solves of the slots (solver.defer_plot_currents).
    // Returns whether any slot got a new field. A failed solve keeps the loss mesh one.
    _refineSlotCurrents(slots) {
        let changed = false;
        const prevWarnings = this._modeWarnings;
        this._modeWarnings = [];
        try {
            for (const sl of slots) {
                const c = sl && sl.mqs;
                if (!c || !c.refine) continue;
                const field = c.refine();
                c.refine = null;
                if (field) { c.field = field; changed = true; }
            }
        } finally {
            this._modeWarnings = prevWarnings;
        }
        return changed;
    }

    // Whether the plotted currents still wait for their own solve.
    plotCurrentsPending() {
        const c = this._plotCache, s = this.solver;
        return !!(c && c.mesh === this.mesh && c.f === s.fieldFreq
            && Object.values(c.modes).some(sl => sl.mqs && sl.mqs.refine));
    }

    // Solve the deferred current plots of the fields on the solver and write them onto
    // it. Returns false when there was nothing to solve.
    refinePlotCurrents() {
        if (!this.plotCurrentsPending()) return false;
        const f = this._plotCache.f;
        const slots = this.modeNames.map(mode => this._plotCache.modes[mode] || null);
        if (!this._refineSlotCurrents(slots)) return false;
        this._writePlotCurrents(f, slots.map(sl => sl || {}));
        return true;
    }

    // x of the half-domain symmetry plane, null on a full domain.
    _symX() {
        return this.symmetry ? this.condRect.xmin_domain : null;
    }

    // Longest surface current plot segment: 1/2000 of the domain.
    _plotSegLen() {
        const d = this.domain;
        return Math.max(d.x_max - d.x_min, d.y_max - d.y_min) / 2000;
    }

    // Surface current |K| = |H| on the waveguide walls at f per 1 W of transmitted
    // power, segments { x0, y0, x1, y1, K }. Null below cutoff, where the mode carries
    // no power.
    _wgPlotCurrents(f) {
        const wg = this._wg, mesh = this.mesh;
        const er = maxEpsRe(mesh.epsMap);
        const k0 = 2 * Math.PI * f / c0;
        const g2 = wg.kc * wg.kc - k0 * k0 * er;
        if (!(g2 < 0)) return null;
        const beta = Math.sqrt(-g2);
        const { projH, P } = this._wgProjectH(mesh, wg, f, beta);
        if (!(P > 1e-30)) {
            this.solver.plotNote = `Waveguide wall current at ${(f / 1e9).toFixed(3)} GHz failed: the H projection carries no power.`;
            return null;
        }
        const K = surfaceHSegments(mesh, wg.fm, projH, wg.lossMask, this._plotSegLen());
        const scale = 1 / Math.sqrt(P);
        for (let i = 0; i < K.K.length; i++) K.K[i] *= scale;
        return K;
    }

    // Current plots from the MQS solves kept in the plot slots, per mode: |J| in the
    // meshed conductors, the surface current |K| and the skin mesh they were solved on
    // ({ J, K, mesh, ideal }, ideal: the grounds reaching the domain edge were held as
    // ideal returns), or null where the loss did not come from that solve (perturbation
    // method, f = 0).
    _plotCurrents(f, slots) {
        if (!(f > 0)) return null;
        const maxLen = this._plotSegLen();
        const symX = this._symX();
        const J = [], K = [], mesh = [], ideal = [];
        for (const sl of slots) {
            const c = sl.mqs;
            const ok = c && c.field.sol;
            J.push(ok ? sampleMqsCurrent(c.field, c.cr.rects, 160, symX) : null);
            K.push(ok ? mqsSurfaceCurrent(c.field, maxLen, symX) : null);
            const m = ok && c.field.mesh;
            mesh.push(m ? { nodes: m.nodes, tris: m.tris, nTris: m.nTris } : null);
            ideal.push(!!(ok && c.field.idealGrounds));
        }
        return J.some(Boolean) ? { J, K, mesh, ideal } : null;
    }

    // Plot fields of one mode from its plot slot (the static solve, fields and eigenmode
    // at f), falling back to the current static solve where the slot has none.
    // The static part is the complex quasi-static field (_plotStatic): a conductive
    // dielectric screens it below its relaxation frequency. V is its real part, the
    // drive is real; ExIm, EyIm the imaginary E.
    _plotMode(mode, f, slot) {
        const st = (slot && slot.st) || this._static[mode];
        // The real static field the eigenmode is fitted to.
        const { x, y, Ex, Ey } = (slot && slot.fields) || st.fields;
        const symX = this._symX();
        const parity = this.symmetry ? (mode === 'odd' ? 'odd' : 'even') : null;
        const phi = (slot && slot.plotPhi) || this._plotStatic(mode, st, f);
        const resampled = p => resampleStatic(this.mesh, p, this.domain,
            { resolution: this.opts.resolution, parity, grid: this._staticGrid, rects: this._plotRects });
        const cRe = resampled(phi.re), cIm = resampled(phi.im);
        const V = cRe.V, ExIm = cIm.Ex, EyIm = cIm.Ey;
        // Nets at the driving potential: both traces of an even drive on the full domain.
        const pot = drivePotentials(this.condRect, mode, this.symmetry);
        const pMax = Math.max(...pot);
        const nets = st.modalVec ? 1 : new Set(this.condRect.rectRoles
            .filter((r, i) => r.is_signal && pot[i] === pMax).map(r => (r.polarity || 1) < 0)).size || 1;
        const K = st.phiAir ? surfaceCurrentPoints(this.mesh, st.fm, st.phiAir,
            buildLossEdges(this.mesh, st.fm, this.condRect), this._plotSegLen(), symX, nets,
            !this.solver.is_differential) : null;
        // |E| on the triangles for the plot (meshFieldBlock): sharp at every interface,
        // curved ones included, which the grid can only draw as a staircase.
        const sfOpts = { parity, rects: this._plotRects };
        const sf = staticFieldOnMesh(this.mesh, phi.re, this.domain, sfOpts);
        const sfIm = staticFieldOnMesh(this.mesh, phi.im, this.domain, sfOpts);
        const meshOf = combine => meshFieldBlock(this.mesh, sf, combine, !!parity, sfIm);
        const fw = f >= F_STATIC_MAX && slot ? slot.fw : null;
        const staticOnly = () => ({ x, y, V, Ex: cRe.Ex, Ey: cRe.Ey, ExIm, EyIm, K, fullwave: false, mesh: meshOf(null) });
        if (!fw) return staticOnly();
        // An eigenvector has an arbitrary complex scale: fit it to the static field of
        // the same drive by least squares, area weighted on the graded grid.
        const fitted = (w) => {
            const m = resampleModeField(this.mesh, st.fm, w.vRe, w.vIm, this.domain, { grid: this._staticGrid, parity });
            let nr = 0, ni = 0, den = 0;
            for (let j = 1; j < y.length - 1; j++) {
                const hy = y[j + 1] - y[j - 1];
                for (let i = 1; i < x.length - 1; i++) {
                    const a = (x[i + 1] - x[i - 1]) * hy;
                    const xr = m.Ex[j][i], xi = m.ExIm[j][i], yr = m.Ey[j][i], yi = m.EyIm[j][i];
                    nr += a * (Ex[j][i] * xr + Ey[j][i] * yr);
                    ni -= a * (Ex[j][i] * xi + Ey[j][i] * yi);
                    den += a * (xr * xr + xi * xi + yr * yr + yi * yi);
                }
            }
            if (!(den > 0)) return null;
            const sr = nr / den, si = ni / den;
            // The same scaled field on the mesh vertices, per material region.
            const nod = recoverNodalModeField(this.mesh, st.fm, w.vRe, w.vIm);
            const at = (t, q) => {
                const tris = this.mesh.tris, reg = nod.regionOf[t], nR = nod.nRegions;
                const ends = q < 3 ? [tris[3 * t + q]] : [tris[3 * t + q - 3], tris[3 * t + (q - 2) % 3]];
                let ex = 0, ey = 0;
                for (const v of ends) {
                    const k = v * nR + reg;
                    ex += (sr * nod.exr[k] - si * nod.exi[k]) / ends.length;
                    ey += (sr * nod.eyr[k] - si * nod.eyi[k]) / ends.length;
                }
                return [ex, ey];
            };
            return { at, Ex: m.Ex.map((row, j) => row.map((v, i) => sr * v - si * m.ExIm[j][i])),
                     Ey: m.Ey.map((row, j) => row.map((v, i) => sr * v - si * m.EyIm[j][i])) };
        };
        const m = fitted(fw);
        if (!m) return staticOnly();
        // The mode field sampled per element keeps the jumps of its normal component
        // between elements, which kink the |E| contours; the static field is smooth
        // because it is differenced from the continuous potential. So the plot is the
        // static field plus the change of the mode from F_STATIC_MAX, where it is the
        // static field up to discretization: the jumps cancel in the difference.
        // The correction (static - reference) is scaled by the local amplitude ratio
        // mode/reference, capped at 1: where the mode has left a region (the air above
        // a microstrip at THz, field 1e-5 of the substrate) the unscaled mesh mismatch
        // of the static field, ~1% of it, would be all that is plotted there.
        // Where the static field has no sample (the outermost rows and columns, the
        // metal), the mode field itself.
        // The static field here is the complex one: its real part takes the place of the
        // real static field and its imaginary part is scaled the same way. The eigenmode
        // itself is solved with real permittivity.
        const r = slot.fwRef ? fitted(slot.fwRef) : null;
        if (!r) return { x, y, V, Ex: m.Ex, Ey: m.Ey, ExIm: null, EyIm: null, K, fullwave: true,
                         mesh: meshOf((t, q) => m.at(t, q)) };
        const none = (j, i) => cRe.Ex[j][i] === 0 && cRe.Ey[j][i] === 0 && ExIm[j][i] === 0 && EyIm[j][i] === 0;
        const scale = (mx, my, rx, ry) => {
            const rm = Math.hypot(rx, ry);
            return rm > 0 ? Math.min(1, Math.hypot(mx, my) / rm) : 1;
        };
        const mesh = meshOf((t, q, sx, sy, sxi, syi) => {
            const a = m.at(t, q), b = r.at(t, q);
            const k = scale(a[0], a[1], b[0], b[1]);
            return [a[0] + k * (sx - b[0]), a[1] + k * (sy - b[1]), k * sxi, k * syi];
        });
        const grid = c => m.Ex.map((row, j) => row.map((_, i) => {
            const mx = m.Ex[j][i], my = m.Ey[j][i];
            if (none(j, i)) return c === 0 ? mx : c === 1 ? my : 0;
            const k = scale(mx, my, r.Ex[j][i], r.Ey[j][i]);
            return c === 0 ? mx + k * (cRe.Ex[j][i] - r.Ex[j][i]) : c === 1 ? my + k * (cRe.Ey[j][i] - r.Ey[j][i])
                : k * (c === 2 ? ExIm : EyIm)[j][i];
        }));
        return { x, y, V, K, fullwave: true, mesh, Ex: grid(0), Ey: grid(1), ExIm: grid(2), EyIm: grid(3) };
    }

    // Public: solve at one frequency, return the unified result object and write
    // grid fields + triangle mesh back onto the solver for plotting/export.
    solveAt(f, opts = {}) {
        if (!this.mesh) throw new Error('TriBackend: buildMesh() must be awaited before solving (mesh not built).');
        this._modeWarnings = [];
        const slot0 = this._isWG ? null : this._plotSlot(this.modeNames[0], f);
        this._syncMaterials(f, opts.skipFieldResample === true && !(slot0 && !slot0.fields));
        // Surface the buildMesh-time accuracy warning (failed verification certificate)
        // through the same per-solve channel as the mode warnings, so the UI logs it.
        if (this._certWarn) this._modeWarnings.push(this._certWarn);
        if (this._buildNotes) this._modeWarnings.push(...this._buildNotes.values());
        const spreadNote = this.solver._ground_spreading_note ? this.solver._ground_spreading_note(f) : null;
        if (spreadNote) this._modeWarnings.push({ ...spreadNote, freq: f });
        const condNote = conductiveDielectricWarning(this.solver.dielectrics, f, this.domain);
        if (condNote) this._modeWarnings.push(condNote);
        // A waveguide never reaches _modeAtFreq, so its quasi-static fallback (which would
        // be physically meaningless below cutoff) is unreachable for this medium.
        let modes = this._isWG ? [this._waveguideModeAtFreq(f, opts.wgLossW ?? null)]
            : this.modeNames.map(m => this._modeAtFreq(m, f));
        // Use the same loss (MQS or pertrubation) for both modes. Keeps R12
        // physical. If MQS fails for one mode, then use pertrubation for both.
        if (!this._isWG && modes.length > 1 && !this._noMqsThisSolve) {
            const via = modes.map(m => m.lossVia);
            if (via.some(v => v === 'mqs') && via.some(v => v !== 'mqs')) {
                // Drop the MQS R/L anchors the succeeding mode already cached
                // so that they aren't used in frequency sweep other points.
                for (const m of this.modeNames) {
                    const st = this._static && this._static[m];
                    if (st) { st.mqsR = null; st.mqsL = null; }
                    const slot = this._plotSlot(m, f);
                    if (slot) slot.mqs = null;
                }
                this._noMqsThisSolve = true;
                try {
                    modes = this.modeNames.map(m => this._modeAtFreq(m, f));
                } finally {
                    this._noMqsThisSolve = false;
                }
                this._warnOnce({ type: 'mqs-mixed-modes', freq: f, message:
                    `The MQS conductor-loss solve succeeded for some modes of this pair and ` +
                    `failed for others (${this.modeNames.map((m, i) => `${m}:${via[i]}`).join(', ')}). ` +
                    `Mixing the two estimators corrupts the mutual resistance R12, so all modes ` +
                    `were recomputed with the perturbation estimate instead.` });
            }
        }
        // The plot data of every mode at the plot frequency is complete.
        if (!this._isWG) for (const m of this.modeNames) { const slot = this._plotSlot(m, f); if (slot) slot.done = true; }
        const result = { modes };
        if (this._modeWarnings.length) result.warnings = this._modeWarnings;
        this.solver.modeWarnings = this._modeWarnings;
        if (this.solver.is_differential) {
            const odd = modes.find(m => m.mode === 'odd');
            const even = modes.find(m => m.mode === 'even');
            result.Z_diff = 2 * odd.Z0;
            result.Z_common = even.Z0 / 2;
            // Genuine asymmetric [C]/[L] (with Tv-reconstructed [R]/[G]) when an asymmetric
            // physMatrix was computed for this pair, else the symmetric odd/even reconstruction.
            // Shared with the S-parameter path so RLGC_matrix matches what drives the S-params.
            // Traces of different metal or finish: R11 - R22 and L11 - L22 from the
            // single-trace drives, carried on the mode RLGC so every consumer of the
            // pair (matrix, S-parameters, interpolating sweep) sees them.
            const asym = this._lineAsymmetry(f, modes);
            // Conductive dielectrics: [C] and [G] of the pair from the complex solve.
            const cm = this._conductiveModal(f);
            const phys = cm ? cm.phys : this._modalPhys;
            if (phys && (phys.G || phys.Gw)) {
                for (const m of [odd, even]) m.RLGC.Gm = phys.G ? phys.G.slice() : phys.Gw.map(v => v * 2 * Math.PI * f);
            }
            if (asym) for (const m of [odd, even]) Object.assign(m.RLGC, asym);
            else if (f > 0 && (this._modalPhys || this._pairFinishDiffers())
                && this._warnOnce({ type: 'line-asymmetry', freq: f, message: this._modalPhys
                    ? 'The per-line R and L of this asymmetric pair need the MQS conductor-loss solve of each ' +
                      'trace, which did not run or failed here. The R and L matrices come from the two modes alone.'
                    : 'The two traces differ in metal or finish, but the per-line R and L need the MQS ' +
                      'conductor-loss solve, which did not run here. The R and L matrices carry the mean of ' +
                      'the two traces and the S-parameters have no mode conversion.' })) {
                result.warnings = this._modeWarnings;
            }
            result.RLGC_matrix = buildPhysicalRLGC(odd.RLGC, even.RLGC, phys);
            // True physical 2×2 [C]/[L] for the asymmetric MTL 4-port S-parameter path.
            if (phys) result.physMatrix = phys;
        }
        // Write plotting state onto the solver (mirrors the FDM backend).
        const f0 = this._static[this.modeNames[0]].fields;
        this.solver.x = f0.x;
        this.solver.y = f0.y;
        this.solver.V = modes.map(m => m.V);
        this.solver.Ex = modes.map(m => m.Ex);
        this.solver.Ey = modes.map(m => m.Ey);
        this.solver.ExIm = this.solver.EyIm = null;
        this.solver.fieldMesh = null;   // the plot fields of plotFieldsAt, not these
        this.solver.triMesh = { nodes: this.mesh.nodes, tris: this.mesh.tris, nTris: this.mesh.nTris };
        this.solver.solution_valid = true;
        // Open walls are natural boundaries in the static solve too: same field check
        // as the FDM backend, on the resampled potential.
        const openWarn = this.solver.openBoundaryFieldWarning(this.solver.V);
        if (openWarn && this._warnOnce(openWarn)) result.warnings = this._modeWarnings;
        // The resampled grid (solver.x/y/Ex/Ey) is now valid — mark the mesh ready so
        // plotting paths gated on mesh_generated (e.g. the geometry-view E-field contour
        // overlay) render. ensure_mesh() is a no-op for the triangular backend, so this
        // flag would otherwise stay false.
        this.solver.mesh_generated = true;
        return result;
    }

    // ---- Mode viewer ----------------------------------------------------------
    // Solve the full-wave eigenproblem at frequency f and return the propagating modes
    // of the cross-section, the `nev` with the highest eps_eff when there are more.
    // Unlike solveAt (which picks only the single quasi-TEM mode), this exposes every
    // propagating mode so the UI can list them and plot each one's field. Natural wall
    // BCs and no differential drive, since the eigenmodes are a property of the
    // geometry, not the excitation. A mirror-symmetric line is solved on the half
    // domain once per symmetry-plane parity.
    // Status: 'propagating', 'continuum' on open side walls for a mode not bound to the
    // line (see _classifyLateral), 'spurious' for the radiation modes of an open box
    // (eps_eff < 1 with the energy in the open region).
    // Returns { modes:[{idx, g2Re, g2Im, eps_eff, overlap, status, parity, eps_change}],
    // nconv, N, nTris }, parity 'even' | 'odd' on a half domain (the potential's,
    // 'even' = magnetic wall), else null. eps_change is the change of eps_eff over the
    // last refinement pass, null when the passes did not list the same modes.
    // Per-mode eigenvectors are cached for getModeField().
    solveModes(f, nev = 4) {
        if (!this.mesh) throw new Error('TriBackend: buildMesh() must be awaited before solving (mesh not built).');
        this._syncMaterials(f);
        const mesh = this.mesh;
        const k2 = (2 * Math.PI * f / c0) ** 2;
        // The propagating modes of the cross-section, the nev with the highest eps_eff
        // when there are more (see _modesSlices). Reused from the last refinement pass
        // when that ran on this mesh and these materials.
        let sl;
        try { sl = this._modesSlices(mesh, f, nev, this._modesKnownFm(), this._modesFirstEps(k2)); }
        catch (e) { return { modes: [], nconv: 0, error: String(e && e.message || e) }; }
        return this._modesFinish(f, nev, sl, true);
    }

    // Freedom maps of the static solves by drive name, and the eps_eff the mode search
    // starts at: the fundamental's.
    _modesKnownFm() {
        const known = {};
        for (const m of this.modeNames) known[m] = this._static[m].fm;
        return known;
    }
    _modesFirstEps(k2) {
        return this._isWG ? maxEpsRe(this.mesh.epsMap) - this._wg.kc * this._wg.kc / k2
            : this._static[this.modeNames[0]].eps_eff_static;
    }

    // Classified list of the modes in sl (see _modesSlices) at f, with the overlaps,
    // the lateral classification and the warnings: the result of solveModes. The list
    // is held for getModeField(). fresh: the modes come from a solve on this mesh (the
    // quasi-TEM hunt and the last-pass change apply), not from a sweep.
    _modesFinish(f, nev, sl, fresh) {
        const s = this.solver, mesh = this.mesh, k2 = sl.k2;
        const abc = sl.abc, solves = sl.solves;
        const Nmax = Math.max(0, ...solves.map(P => P.N));
        // Overlap of a mode's transverse part with a static drive.
        const seedOverlap = (sd, vRe, fm) => {
            let dot = 0, nS = 0, nV = 0;
            for (let k = 0; k < fm.nFreeTransverse; k++) { dot += sd[k] * vRe[k]; nS += sd[k] ** 2; nV += vRe[k] ** 2; }
            return nS > 0 && nV > 0 ? Math.abs(dot) / Math.sqrt(nS * nV) : 0;
        };
        const list = [];
        for (const P of solves) {
            // Static-field drives of the conductor excitations this solve holds (one
            // single-ended, the even and the odd of a pair, per parity on a half
            // domain): a quasi-TEM mode matches one of them. A waveguide has no
            // conductor drive, the analytic fundamental takes the seed's place.
            P.sts = P.names.map(m => this._static[m]);
            P.seeds = this._isWG
                ? (P.parity !== 'odd' ? [this._wg.seed] : [])
                : P.sts.map(st => staticToEdgeDofs(st.phiEps, mesh, P.fm));
            for (const m of P.modes) {
                const ovls = P.seeds.map(sd => seedOverlap(sd, m.vRe, P.fm));
                list.push({ ...m, overlap: Math.max(0, ...ovls), ovls });
            }
        }
        list.sort((a, b) => a.g2Re - b.g2Re);
        list.length = Math.min(list.length, nev);
        list.forEach((m, i) => { m.idx = i; });
        // Quasi-TEM hunt: when none of the modes near the static shift overlaps a
        // conductor drive, its quasi-TEM has dispersed out of the requested set (far
        // above the quasi-TEM regime it approaches max eps_r behind a dense cluster of
        // surface-wave modes). The shift-ladder pick finds it and it joins the list, so
        // the tab shows every mode the line is driven in. Each drive is hunted on its
        // own: the even and odd modes of a pair disperse out of the set separately.
        // A drive still without a mode has none: its field is spread over several
        // modes, none of them the line's (noDrive).
        const noDrive = [];
        for (const { parity, sts, fm, N, seeds } of solves) {
            if (this._isWG || !fresh) continue;
            const mine = solves.length > 1 ? list.filter(m => m.parity === parity) : list;
            sts.forEach((st, k) => {
                const driven = m => m.status === 'propagating' && m.ovls[k] >= 0.5;
                if (mine.some(driven)) return;
                const { fw } = this._eigenPick(st, f, st.phiEps, st.eps_eff_static);
                if (fw && fw.vRe && fw.vRe.length === N && fw.bestOvl >= 0.5
                    && !list.some(m => m.fm === fm && Math.abs(m.g2Re - fw.g2Re) <= 1e-3 * Math.abs(fw.g2Re))) {
                    const ovls = seeds.map(sd => seedOverlap(sd, fw.vRe, fm));
                    list.push({ idx: -1, g2Re: fw.g2Re, g2Im: fw.g2Im, eps_eff: fw.eps, overlap: Math.max(0, ...ovls), ovls,
                                status: 'propagating', parity, fm, vRe: fw.vRe, vIm: fw.vIm, hunted: true });
                } else {
                    const best = Math.max(0, ...mine.filter(m => m.status === 'propagating').map(m => m.ovls[k]));
                    noDrive.push({ name: s.is_differential ? (parity || this.modeNames[k]) : null, best });
                }
            });
        }
        if (!list.length) return { modes: [], nconv: 0 };
        list.sort((a, b) => a.g2Re - b.g2Re);
        const nconv = list.length;
        for (const m of list) m.eps_change = null;
        if (fresh) this._modesEpsChange(list);
        const lateral = this._isWG ? null : this._classifyLateral(list, abc, k2);
        this._modesState = { list, f, k2 };
        let thin = false;
        for (const m of list) {
            m.alpha_c = m.alpha_d = m.alpha_total = null;
            if (m.status === 'spurious') continue;
            const P = solves.find(q => q.parity === m.parity);
            const L = this._modesLoss(P, m, f, mesh.lossMap);
            if (L.alpha_c != null) m.alpha_c = NP_TO_DB * L.alpha_c;
            if (L.alpha_d != null) m.alpha_d = NP_TO_DB * L.alpha_d;
            if (L.alpha_c != null && L.alpha_d != null) m.alpha_total = m.alpha_c + m.alpha_d;
            thin ||= !!L.thin;
        }
        // Wall loss couples modes closer in beta than their attenuation: each then has
        // the loss of the mix the eigensolve returned, only the sum is that of the pair.
        const mixed = [];
        const betaOf = m => Math.sqrt(Math.max(0, -m.g2Re));
        list.forEach((a, i) => list.forEach((b, j) => {
            if (j <= i || a.parity !== b.parity || !(a.alpha_c > 0) || !(b.alpha_c > 0)) return;
            // Named by their curves in a sweep, as the list numbers them there.
            if (Math.abs(betaOf(a) - betaOf(b)) < 3 * Math.max(a.alpha_c, b.alpha_c) / NP_TO_DB) mixed.push(`${a.track ?? i} and ${b.track ?? j}`);
        }));
        // The listed modes are those of the cross-section as drawn. Grounds that no
        // conductor or PEC wall connects float against each other here, unlike in the
        // RLGC solve (see _eigenAbc), so parallel-plate modes between them are listed
        // as well and the quasi-TEM modes can hybridize with them.
        const warnings = [];
        if (!this._isWG && this._groundsFloat(this.symmetry ? { ...abc, left: 'pmc' } : abc)) {
            warnings.push({ type: 'floating-grounds', message:
                'The ground conductors are not connected in this cross-section, so modes with '
                + 'the grounds at different potentials (parallel-plate modes) are listed too and '
                + 'the quasi-TEM modes can hybridize with them at high frequency. The RLGC solve '
                + 'treats the grounds as connected. Enable enclosure side walls to connect them '
                + 'here as well (this adds box resonances at high frequency).' });
        }
        if (noDrive.length) {
            const which = noDrive.map(d => (d.name ? `${d.name} ` : '') + `(best overlap ${d.best.toFixed(2)})`).join(', ');
            warnings.push({ type: 'no-quasi-tem', message:
                `No single mode carries the quasi-TEM field of the line at this frequency: ${which}. `
                + 'Its field is spread over several modes. '
                + (warnings.length ? 'With unconnected grounds the line mode leaks into the parallel-plate modes between them.'
                    : 'The line mode has coupled to higher-order modes of the cross-section.') });
        }
        // With floating grounds the stack wave is the parallel-plate wave between them,
        // which the warning above covers: a wider domain settles nothing.
        const floating = warnings.some(w => w.type === 'floating-grounds');
        if (lateral && !floating) warnings.push(...lateral.warnings);
        if (mixed.length) {
            warnings.push({ type: 'modes-loss-degenerate', message:
                `Modes ${mixed.join(', ')} are degenerate within their conductor loss, which couples them: the `
                + 'conductor attenuation listed for each is that of the mix the eigensolver returned. Their sum is '
                + 'that of the pair.' });
        }
        if (thin) {
            warnings.push({ type: 'modes-loss-thin', message:
                'The conductor attenuation of the modes is a surface-impedance estimate, which needs the skin '
                + 'depth to be small against the conductor thickness. It is not at this frequency: use the '
                + 'RLGC solve for the loss of the line modes.' });
        }
        if (solves.some(P => !P.complete)) {
            warnings.push({ type: 'modes-incomplete', message:
                'The search for propagating modes did not settle the whole eps_eff range: a mode '
                + 'may be missing from the list. Raise the mode count or the mesh density.' });
        }
        return {
            modes: list.map(({ vRe, vIm, fm, ovls, lossShare, ...m }) => m),   // strip eigenvectors from the summary
            nconv, N: Nmax, nTris: mesh.nTris, symmetry: !!this.symmetry, warnings,
            refine: fresh ? this._modesRefineSummary() : null,
            surface_wave_eps: lateral ? lateral.limit : null,
            lateral_unsettled: !!(lateral && lateral.unsettled && !floating),
        };
    }

    // Attenuation of a listed mode at f in Np/m, { alpha_c, alpha_d, thin }, a part null
    // where it could not be evaluated. P: the eigensolve the mode belongs to.
    // alpha_d: the eigensolve carries a floored dielectric loss (lossyEpsMap), so
    // Im(gamma^2) is moved to the loss of lossMap, and to none, with the share each
    // material class has in it (eigenLossShare). The difference of the two attenuations
    // is the dielectric part, without what the radiating walls take.
    // alpha_c: surface-impedance loss of the mode's H field on the conductor faces and
    // the grounded walls, with the roughness and plating of each face. thin: a
    // conductor is not thick against the skin depth, where this estimate fails.
    _modesLoss(P, m, f, lossMap, projH = null) {
        const s = this.solver, mesh = this.mesh, cr = this.condRect;
        const omega = 2 * Math.PI * f;
        const out = { alpha_c: null, alpha_d: null, thin: false };
        if (m.lossShare && P.clsTri) {
            let tIm = m.g2Im, zIm = m.g2Im;
            for (let c = 0; c < m.lossShare.length; c++) {
                const l = lossMap[P.clsTri[c]];
                const used = -P.classEps[c].im;
                // Im(eps) from -used to the loss of lossMap, and to none.
                tIm += m.lossShare[c] * (used - (l.re + (l.sigma || 0) / (omega * eps0)));
                zIm += m.lossShare[c] * used;
            }
            const att = im => { const g = csqrt(m.g2Re, im); return g.im < 0 ? -g.re : g.re; };
            out.alpha_d = att(tIm) - att(zIm);
        }
        try {
            const L = P.loss || (P.loss = { mask: buildLossEdges(mesh, P.fm, cr), proj: {}, groups: {} });
            if (!L.mask.some(v => v)) { out.alpha_c = 0; return out; }
            const omu = omega * MU0;
            projH ||= this._modesProjectH(P, [m], f)[0];
            const Pz = Math.abs(computePoyntingFromProjectedH(mesh, P.fm, m.vRe, m.vIm, projH.htRe, projH.htIm, omu, projH.hDofs));
            if (!(Pz > 1e-300)) return out;
            const sigmaRef = s.sigma_cond ?? 5.8e7;
            let groups;
            if (this._isWG) groups = [{ Zs: this._wgWallZs(f), mask: L.mask }];
            else {
                groups = buildSurfaceGroups(s, mesh, P.fm, cr, L.mask, f, L.groups).groups;
                if (!groups.length) {
                    const { sigma, rq } = effectiveSurface(s);
                    groups = [{ Zs: calculate_Zrough(f, sigma, rq), mask: L.mask }];
                }
            }
            // The wall ring of a waveguide has no sharp corner for the corner model.
            const rects = this._isWG ? [] : cr.rects;
            let minDim = Infinity;
            for (const c of rects) minDim = Math.min(minDim, c.shape ? condThinDim(c) : Math.min(c.xmax - c.xmin, c.ymax - c.ymin));
            let alpha = 0;
            for (const g of groups) {
                const sigmaG = g.sigma || sigmaRef;
                const delta = Math.sqrt(2 / (omu * sigmaG));
                // Z0 = 1: R_ac / 2 is the smooth-metal attenuation of the group.
                const loss = solveConductorLoss(rects, f, sigmaG, mesh, P.fm, m.vRe, m.vIm,
                    m.g2Re, m.g2Im, Pz, 1, mesh.epsMap, g.mask, projH, this.ctx.wasmSolver);
                alpha += loss.R_ac / 2 * g.Zs.re * sigmaG * delta;
                if (delta > 0.15 * minDim) out.thin = true;
            }
            if (Number.isFinite(alpha)) out.alpha_c = alpha;
        } catch { /* alpha_c stays null */ }
        return out;
    }

    // H of modes of the eigensolve P at f (projectH), in one solve.
    _modesProjectH(P, modes, f) {
        const L = P.loss || (P.loss = { mask: buildLossEdges(this.mesh, P.fm, this.condRect), proj: {}, groups: {} });
        return projectHMulti(this.mesh, P.fm, modes.map(m => {
            const g = csqrt(m.g2Re, m.g2Im);
            return { vRe: m.vRe, vIm: m.vIm, gamma: g.im < 0 ? { re: -g.re, im: -g.im } : g };
        }), f, this.ctx.wasmSolver, L.proj);
    }

    // Propagating modes of the cross-section on `mesh` at f, per eigensolve: one on the
    // full domain, one per symmetry-plane parity on a half domain (magnetic wall 'even',
    // the potential's parity as in resampleStatic, electric wall 'odd': every mode of a
    // mirror-symmetric line has one of the two).
    // Radiating first-order ABC on the open walls (=== true, the Robin term in
    // assembleTriFEM): it absorbs outgoing waves, so a bound mode comes out once instead
    // of as the near-degenerate duplicates of a closed box. 'gnd' walls stay PEC.
    // The eigensolve is lossy (lossyEpsMap), which damps the spurious vector-FEM modes
    // out of the propagating range.
    // known: freedom maps by drive name where the caller holds them (the static solves'
    // maps have the free DOFs of the 'pmc' map). eFirst: eps_eff of the first shift, the
    // fundamental's. cap: modes kept per eigensolve, highest eps_eff first.
    // A mode with eps_eff < 1 and most of its energy in the dielectric connected to a
    // radiating wall is 'spurious': the open region has no bound mode below the light
    // line, those are the radiation continuum of the truncated domain. Below the light
    // line elsewhere (an all-PEC box, the inside of a coax shield) it is a waveguide
    // mode above its cutoff.
    // quick (the refinement passes): a gap with no eigenvalue near it is given up
    // after a small Krylov subspace, which leaves that solve incomplete. The full solve
    // of the same mesh redoes the incomplete ones only.
    // Returns { abc, k2, solves: [{ parity, names, fm, N, modes, complete }] }, held for
    // the same mesh, materials, f and cap. Throws when a pencil is over the memory guard.
    _modesSlices(mesh, f, cap, known, eFirst, quick = false) {
        const c = this._modesCache;
        // The material maps are compared by value: a re-tag of the same materials
        // builds new arrays.
        const sameMap = (a, b) => a === b || (!!a && !!b && a.length === b.length
            && a.every((e, t) => e.re === b[t].re && e.im === b[t].im));
        const hit = c && c.mesh === mesh && c.f === f && c.cap === cap
            && sameMap(c.epsMap, mesh.epsMap) && sameMap(c.lossMap, mesh.lossMap);
        if (hit && (quick || !c.quick)) return c.out;
        const cr = this.condRect;
        const k2 = (2 * Math.PI * f / c0) ** 2;
        const { abc, setups } = this._modesSetups(mesh, known);
        const eps = lossyEpsMap(mesh), eHi = 1.01 * maxEpsRe(mesh.epsMap);
        const spurious = this._modesSpuriousTest(mesh, abc);
        const run = ({ parity, names, abcP, fm }) => {
            const dec = assembleTriFEMDecomposed(mesh, fm, eps, abcP, cr, null);
            const fem = femFromDecomposition(dec, k2);
            const N = fem.N;
            // Absolute ceiling (mirrors the FDM "Problem too large" guard): a clean error
            // instead of an eigensolver heap abort.
            if (eigenSolveBytes(N, fem) > MAX_SOLVE_BYTES)
                throw new Error(`Problem too large for the full-wave solver (~${(eigenSolveBytes(N, fem) / 1e9).toFixed(1)} GB). Reduce Max Nodes or the domain/frequency.`);
            const sl = sliceModes(this.ctx, fem, k2, 1e-4, eHi, eFirst * (1 + 1e-3), cap, quick ? 80 : 320);
            const modes = sl.modes.map(m => ({ g2Re: m.g2Re, g2Im: m.g2Im, eps_eff: m.e,
                status: spurious(m.e, fm, m.vRe, m.vIm) ? 'spurious' : 'propagating', parity, fm, vRe: m.vRe, vIm: m.vIm,
                lossShare: eigenLossShare(dec, k2, dec.classes, m.g2Re, m.vRe, m.vIm) }));
            return { parity, names, fm, N, modes, complete: sl.complete, classEps: dec.classes, clsTri: classTriangles(dec) };
        };
        // A quick result is kept where it settled the whole range.
        const solves = setups.map((su, i) => (hit && c.out.solves[i].complete) ? c.out.solves[i] : run(su));
        const out = { abc, k2, solves };
        this._modesCache = { mesh, epsMap: mesh.epsMap, lossMap: mesh.lossMap, f, cap, quick, out };
        return out;
    }

    // Eigensolves of the Modes pencil on `mesh`: the wall conditions (abc) and, per solve,
    // its parity, the drive names it holds, its wall conditions and its freedom map.
    _modesSetups(mesh, known) {
        const s = this.solver, cr = this.condRect;
        const w = cr.wallPEC || {};
        const abc = {};
        if (!w.left && !this.symmetry) abc.left = true;
        if (!w.right) abc.right = true;
        if (!w.top) abc.top = true;
        if (!w.bottom) abc.bottom = true;
        const setups = (this.symmetry ? ['even', 'odd'] : [null]).map(parity => {
            // Drives of this solve: the even/odd statics of a pair, the single-ended
            // static for 'even' only (an odd mode of a single line is never quasi-TEM).
            const names = parity === null ? this.modeNames.slice()
                : s.is_differential ? [parity]
                : parity === 'even' ? [this.modeNames[0]] : [];
            const abcP = { ...abc };
            if (parity === 'even') abcP.left = 'pmc';
            const fm = (names.length && known[names[0]])
                || buildTriFreedomMap(mesh, cr, modeConfig(names[0] || 'odd', s.is_differential, this.symmetry, cr.wallPEC).abc);
            return { parity, names, abcP, fm };
        });
        return { abc, setups };
    }

    // (eps_eff, fm, vRe, vIm) => whether the mode is radiation of the truncated domain:
    // below the light line with most of its energy in the open region.
    _modesSpuriousTest(mesh, abc) {
        const isEnclosed = !(abc.left || abc.right || abc.top || abc.bottom);
        let openMask = null;
        return (e, fm, vRe, vIm) => {
            if (!(e < 1) || isEnclosed) return false;
            openMask ??= openRegionMask(mesh, abc);
            return maskedEnergyFraction(mesh, fm, vRe, vIm, openMask) > 0.5;
        };
    }

    // ---- Mode sweep -----------------------------------------------------------
    // Propagating modes over freqs (ascending) on this mesh, which buildMesh sized and
    // refined for the highest of them. Each eigensolve of the Modes pencil is swept on
    // a reduced basis (sweepPencil): full solves at a few anchor frequencies only.
    // The causal material model enters as the class permittivities at each frequency.
    // On a domain with an open wall only the modes with eps_eff >= 1 are swept.
    // Returns { freqs, tracks: [{ parity, status, eps: [eps_eff | null per freq] }],
    // anchors: [f], basis, N, nTris, symmetry, warnings }. A track is one mode followed
    // along the sweep, its status that of the mode at the highest frequency it reaches.
    // The tracks are in the order the modes appear along the sweep, highest eps_eff first
    // among those of one frequency.
    // The sweep is held for inspectSweep().
    // onStep: progress, { parity, anchors, basis, settled, points } while a pencil is
    // swept (see sweepPencil), { parity, loss, points } while the attenuation of its
    // modes is evaluated (loss: points done).
    // shouldStop: polled along the sweep, with a turn of the event loop a few times a
    // second so that a stop message can arrive. A stopped sweep returns
    // { freqs, tracks: [], anchors: [], stopped: true } and holds nothing.
    async sweepModes(freqs, nev = 6, onStep = null, shouldStop = null) {
        if (!this.mesh) throw new Error('TriBackend: buildMesh() must be awaited before solving (mesh not built).');
        this._sweep = null;
        const stoppedResult = { freqs, tracks: [], anchors: [], stopped: true };
        let lastTurn = performance.now();
        const poll = shouldStop ? async () => {
            if (performance.now() - lastTurn >= 100) {
                await new Promise(r => setTimeout(r, 0));
                lastTurn = performance.now();
            }
            return shouldStop();
        } : null;
        const mesh = this.mesh, cr = this.condRect, nf = freqs.length;
        const causal = !!this.solver.use_causal_materials;
        const fTop = freqs[nf - 1];
        this._syncMaterials(fTop);
        const { abc, setups } = this._modesSetups(mesh, this._modesKnownFm());
        const warnings = [];
        let classMiss = false;
        const pencils = [];
        // Below the light line an open domain holds its own radiation modes, a dense
        // set that changes with every frequency and is no property of the line: the
        // sweep of an open domain starts at eps_eff = 1.
        const eLo = (abc.left || abc.right || abc.top || abc.bottom) ? 1 : 1e-4;
        try {
            for (const su of setups) {
                const dec = assembleTriFEMDecomposed(mesh, su.fm, lossyEpsMap(mesh), su.abcP, cr, null);
                const probe = femFromDecomposition(dec, (2 * Math.PI * fTop / c0) ** 2);
                if (eigenSolveBytes(dec.N, probe) > MAX_SOLVE_BYTES)
                    throw new Error(`Problem too large for the full-wave solver (~${(eigenSolveBytes(dec.N, probe) / 1e9).toFixed(1)} GB). Reduce Max Nodes or the domain/frequency.`);
                // Two materials the causal model separates may share a class of the
                // decomposition (equal at the highest frequency): the sweep then keeps
                // the values of that frequency.
                const classEpsAt = f => {
                    if (!causal || f === fTop) return dec.classes;
                    const ce = decompositionClassEps(dec, lossyEpsMap(this._materialMapsAt(f, true)));
                    if (!ce) classMiss = true;
                    return ce || dec.classes;
                };
                // Between the ends an anchor only sharpens modes the basis half holds:
                // a gap with no eigenvalue near it is not worth a long solve there.
                const anchor = (fem, k2, eHi, end) => sliceModes(this.ctx, fem, k2, eLo, eHi,
                    this._modesFirstEps(k2) * (1 + 1e-3), nev, end ? 320 : 80).modes;
                // The reduced pair is close to the mode: a shift beside its eigenvalue and
                // its vector as the start converge in a small subspace.
                const near = (fem, k2, c, seed) => {
                    const r = this.ctx.helpers.solveGeneralized(dec.N, fem.csrA, fem.csrB,
                        [c.g2Re * (1 + 1e-3), c.g2Im], 2, Math.min(20, dec.N - 1), seed);
                    const out = [];
                    for (let k = 0; r && k < r.nconv; k++)
                        out.push({ vRe: r.evecsRe.slice(k * dec.N, (k + 1) * dec.N), vIm: r.evecsIm.slice(k * dec.N, (k + 1) * dec.N) });
                    return out;
                };
                const sw = await sweepPencil(this.ctx, dec, freqs, { classEpsAt, anchor, near, nFT: su.fm.nFreeTransverse, cap: nev, eLo,
                    onStep: onStep ? st => onStep({ ...st, parity: su.parity }) : null, shouldStop: poll });
                if (sw.stopped) return stoppedResult;
                pencils.push({ ...su, N: dec.N, sw, dec, classEpsAt, clsTri: classTriangles(dec) });
            }
        } catch (e) { return { freqs, tracks: [], anchors: [], error: String(e && e.message || e) }; }
        this._sweep = { freqs, nev, abc, pencils };
        // The mode cap holds over the parities together, as in the list of a single
        // frequency: the nev modes with the highest eps_eff stay at each point.
        if (pencils.length > 1) {
            for (let i = 0; i < nf; i++) {
                const all = pencils.flatMap(P => P.sw.points[i].map(m => m.e)).sort((x, y) => y - x);
                if (all.length <= nev) continue;
                const eMin = all[nev - 1];
                let room = nev;
                for (const P of pencils) {
                    P.sw.points[i] = P.sw.points[i].filter(m => m.e >= eMin && room-- > 0);
                }
            }
        }
        // Tracks of all pencils, and their statuses from the classified list at the
        // highest frequency each reaches.
        let tracks = [];
        for (const P of pencils) {
            P.trackBase = tracks.length;
            for (let t = 0; t < P.sw.nTracks; t++) tracks.push({ parity: P.parity, status: 'propagating', eps: new Array(nf).fill(null),
                alpha_c: new Array(nf).fill(null), alpha_d: new Array(nf).fill(null), last: -1 });
            let lastStep = 0;
            for (let i = 0; i < nf; i++) {
                const pt = P.sw.points[i];
                if (poll && await poll()) { this._sweep = null; return stoppedResult; }
                if (onStep && (i === nf - 1 || Date.now() - lastStep >= 250)) {
                    lastStep = Date.now();
                    onStep({ parity: P.parity, loss: i + 1, points: nf });
                }
                if (!pt.length) continue;
                const f = freqs[i], k2 = (2 * Math.PI * f / c0) ** 2;
                const classEps = P.classEps = P.classEpsAt(f);
                const lossMap = causal && f !== fTop ? this._materialMapsAt(f, true).lossMap : mesh.lossMap;
                const full = pt.map(m => this._sweepMode(P, m, k2, classEps));
                let proj = null;
                try { proj = this._modesProjectH(P, full, f); } catch { proj = null; }
                pt.forEach((m, k) => {
                    const tr = tracks[P.trackBase + m.track];
                    tr.eps[i] = m.e; tr.last = i;
                    const L = this._modesLoss(P, full[k], f, lossMap, proj && proj[k]);
                    if (L.alpha_c != null) tr.alpha_c[i] = NP_TO_DB * L.alpha_c;
                    if (L.alpha_d != null) tr.alpha_d[i] = NP_TO_DB * L.alpha_d;
                });
            }
        }
        // Curves the cap left without a point are dropped: trackMap takes the index of
        // a pencil's track (trackBase + track) to that of its curve.
        const allTracks = tracks;
        const trackMap = this._sweep.trackMap = new Array(allTracks.length).fill(-1);
        const first = t => t.eps.findIndex(e => e != null);
        const order = allTracks.map((t, k) => k).filter(k => allTracks[k].last >= 0)
            .sort((a, b) => first(allTracks[a]) - first(allTracks[b])
                || allTracks[b].eps[first(allTracks[b])] - allTracks[a].eps[first(allTracks[a])] || a - b);
        order.forEach((k, n) => { trackMap[k] = n; });
        tracks = order.map(k => allTracks[k]);
        for (const i of [...new Set(tracks.map(t => t.last))].filter(i => i >= 0)) {
            const r = this.inspectSweep(i);
            for (const m of r.modes || []) {
                if (m.track != null && tracks[m.track].last === i) tracks[m.track].status = m.status;
            }
            if (i === nf - 1) {
                warnings.push(...(r.warnings || []));
                // The mesh was refined at the highest frequency: the change of each
                // curve over the last pass there is listed with it at every frequency.
                // The passes hold the continuum modes as propagating ones.
                const top = (r.modes || []).map(m => ({ ...m, status: m.status === 'continuum' ? 'propagating' : m.status }));
                this._modesEpsChange(top);
                this._sweep.change = new Map(top.filter(m => m.eps_change != null).map(m => [m.track, m.eps_change]));
            }
        }
        if (pencils.some(P => P.sw.unresolved)) {
            warnings.push({ type: 'sweep-unresolved', message:
                'The mode sweep ran out of anchor solves before every mode settled: part of a curve may be missing. '
                + 'Sweep a narrower band.' });
        }
        // A curve that starts above its cutoff: with d(beta^2)/d(k^2) <= max eps_r the
        // mode is inside the window at the point before, or the curve starts flat where
        // a mode near its cutoff rises steeply. The sweep did not resolve it there
        // (towards low frequency the mode solve loses accuracy, and a mode that
        // radiates strongly into an open wall is not settled by the search).
        let lost = -1;
        for (const P of pencils) {
            const mine = allTracks.slice(P.trackBase, P.trackBase + P.sw.nTracks);
            for (const t of mine) {
                const a = t.eps.findIndex(e => e != null);
                if (a < 1 || tracks.filter(q => q.eps[a - 1] != null).length >= nev) continue;
                const eHi = Math.max(1, ...P.classEpsAt(freqs[a]).map(e => e.re));
                const bound = eHi - (eHi - t.eps[a]) * (freqs[a] / freqs[a - 1]) ** 2;
                const next = t.eps[a + 1];
                const flat = next == null ? -Infinity
                    : t.eps[a] - Math.abs(next - t.eps[a]) * (freqs[a] - freqs[a - 1]) / (freqs[a + 1] - freqs[a]);
                if (Math.max(bound, flat) > eLo + 0.02 * eHi) lost = Math.max(lost, a - 1);
            }
        }
        if (lost >= 0) {
            const f = freqs[lost];
            warnings.push({ type: 'sweep-curve-start', message:
                `A mode could not be followed down to ${f >= 1e9 ? (f / 1e9).toPrecision(3) + ' GHz' : (f / 1e6).toPrecision(3) + ' MHz'}`
                + ' although it should propagate there: its curve starts above that frequency. The mode solve loses '
                + 'accuracy towards low frequency, and modes that radiate strongly into an open boundary are not always found.' });
        }
        if (classMiss) {
            warnings.push({ type: 'sweep-causal', message:
                'The causal material model could not be followed along the sweep (two materials share their '
                + 'values at the highest frequency): the permittivities of that frequency are used throughout.' });
        }
        const anchors = [...new Set(pencils.flatMap(P => P.sw.anchors))].sort((a, b) => a - b).map(i => freqs[i]);
        return { freqs, tracks: tracks.map(({ last, ...t }) => t), anchors,
            basis: Math.max(0, ...pencils.map(P => P.sw.basis)), N: Math.max(0, ...pencils.map(P => P.N)),
            nTris: mesh.nTris, symmetry: !!this.symmetry, warnings, refine: this._modesRefineSummary() };
    }

    // Mode m of a swept pencil P at k^2 on the full mesh, as _modesLoss takes it.
    _sweepMode(P, m, k2, classEps) {
        const { vRe, vIm } = P.sw.expand(m);
        return { g2Re: m.g2Re, g2Im: m.g2Im, vRe, vIm,
            lossShare: eigenLossShare(P.dec, k2, classEps, m.g2Re, vRe, vIm) };
    }

    // The modes of the last sweep at freqs[i], as solveModes returns them (each with
    // the index `track` of its curve), held for getModeField(). Their eps_change is
    // that of the curve at the highest frequency of the sweep, where the mesh was refined.
    inspectSweep(i) {
        const sw = this._sweep;
        if (!sw || !(i >= 0 && i < sw.freqs.length)) return { modes: [], nconv: 0, error: 'No mode sweep to inspect.' };
        const f = sw.freqs[i], mesh = this.mesh;
        this._syncMaterials(f);
        const spurious = this._modesSpuriousTest(mesh, sw.abc);
        const k2 = (2 * Math.PI * f / c0) ** 2;
        const solves = sw.pencils.map(P => {
            const classEps = P.classEpsAt(f);
            // The loss caches of the pencil are shared by every point.
            const loss = P.loss || (P.loss = { mask: buildLossEdges(mesh, P.fm, this.condRect), proj: {}, groups: {} });
            return { parity: P.parity, names: P.names, fm: P.fm, N: P.N, complete: true, classEps, clsTri: P.clsTri, loss,
                modes: P.sw.points[i].map(m => {
                    const sm = this._sweepMode(P, m, k2, classEps);
                    return { ...sm, eps_eff: m.e, track: sw.trackMap ? sw.trackMap[P.trackBase + m.track] : P.trackBase + m.track,
                        status: spurious(m.e, P.fm, sm.vRe, sm.vIm) ? 'spurious' : 'propagating', parity: P.parity, fm: P.fm };
                }) };
        });
        const out = this._modesFinish(f, sw.nev, { abc: sw.abc, k2, solves }, false);
        if (sw.change) for (const m of out.modes) m.eps_change = sw.change.get(m.track) ?? null;
        return { ...out, freq: f };
    }

    // Modes-solve part of a refinement pass: the propagating modes at the Modes frequency
    // on this pass's mesh. Returns their eps_eff for the convergence gate and the
    // H-field recovery indicator of each, normalized and joined by the largest per
    // triangle, for the marking, or null when the solve failed.
    _modesRefinePass(mesh, known, eFirst) {
        const f = this.opts.modesFreq;
        let sl;
        try { sl = this._modesSlices(mesh, f, this.opts.modesNev ?? 6, known, eFirst, true); }
        catch { return null; }
        const eps = [], pass = [];
        let metric = null;
        for (const P of sl.solves) {
            for (const m of P.modes) {
                if (m.status !== 'propagating') continue;
                eps.push(m.eps_eff);
                pass.push({ parity: P.parity, e: m.eps_eff });
                let zz = null;
                try {
                    zz = computeHtZZMetric(mesh, m.fm, m.vRe, m.vIm, m.g2Re, m.g2Im, f,
                        this.condRect.rects, null, this.ctx.wasmSolver);
                } catch { zz = null; }
                if (!zz) continue;
                let mZ = 0;
                for (let i = 0; i < zz.length; i++) if (zz[i] > mZ) mZ = zz[i];
                if (!(mZ > 0)) continue;
                metric ??= new Float64Array(zz.length);
                for (let i = 0; i < zz.length; i++) { const v = zz[i] / mZ; if (v > metric[i]) metric[i] = v; }
            }
        }
        this._modesPassHist.push({ mesh, modes: pass });
        if (this._modesPassHist.length > 2) this._modesPassHist.shift();
        return { eps, metric };
    }

    // eps_change of the listed modes: the change of eps_eff over the last refinement
    // pass, for the modes of a parity that the last two passes and the list hold in
    // the same number, matched by rank (the passes run on the nominal materials, the
    // list may be at the causal ones).
    _modesEpsChange(list) {
        for (const m of list) m.eps_change = null;
        const h = this._modesPassHist || [];
        if (h.length < 2 || h[1].mesh !== this.mesh) return;
        const byEps = (a, b) => b.e - a.e;
        for (const parity of new Set(h[1].modes.map(m => m.parity))) {
            const cur = h[1].modes.filter(m => m.parity === parity).sort(byEps);
            const prev = h[0].modes.filter(m => m.parity === parity).sort(byEps);
            const mine = list.filter(m => m.parity === parity && !m.hunted && m.status === 'propagating')
                .sort((a, b) => b.eps_eff - a.eps_eff);
            if (cur.length !== prev.length || cur.length !== mine.length) continue;
            mine.forEach((m, k) => { m.eps_change = Math.abs(cur[k].e - prev[k].e); });
        }
    }

    // How the mesh refinement of a Modes solve ended: { stop, passes, change, tol }.
    // stop: 'converged' | 'iterations' | 'budget' | 'memory' | 'user', change: the gate
    // quantity of the last pass (largest relative change of eps_eff over the modes,
    // null when the passes did not hold the same modes), tol: the gate tolerance.
    _modesRefineSummary() {
        const rs = this.refineStats || {};
        return { stop: rs.stop ?? null, passes: rs.passes ?? 0, change: rs.change ?? null, tol: rs.tol ?? null };
    }

    // Strips of cross-section in front of the open side walls: from the last edge of a
    // conductor or dielectric (x0) to the wall (x1). The cross-section does not change
    // with x inside a strip, so every field component of a mode is a sum of
    // exp(+-kappa x) terms there, kappa^2 = k0^2 (eps_eff - eps_w) for each wave of the
    // layer stack with effective permittivity eps_w (surface wave, parallel-plate wave).
    _lateralStrips(abc) {
        const s = this.solver, d = this.domain, W = d.x_max - d.x_min, tol = 1e-9 * W;
        const lo = this.symmetry ? 0 : d.x_min;
        let xr = lo, xl = d.x_max;
        for (const b of [...s.conductors, ...(s.dielectrics || [])]) {
            for (const e of [b.x_min, b.x_max]) {
                if (!(e > lo + tol && e < d.x_max - tol)) continue;
                xr = Math.max(xr, e); xl = Math.min(xl, e);
            }
        }
        const strips = [];
        if (abc.right === true && d.x_max - xr > 0.05 * W) strips.push({ x0: xr, x1: d.x_max });
        if (abc.left === true && xl - d.x_min > 0.05 * W) strips.push({ x0: xl, x1: d.x_min });
        return strips;
    }

    // Lateral rate of a mode in a strip, 1/m: positive when the field decays toward the
    // wall (rate kappa), negative when it oscillates (rate -kx). The field at equally
    // spaced stations obeys u[i-1] + u[i+1] = 2 c u[i], c = cosh(kappa h) or cos(kx h),
    // for every component and height, and c is the least-squares fit of that over the
    // strip. Null where the mode has no field.
    _lateralRate(m, strip) {
        const d = this.domain, NS = 9, NY = 60;
        const D = Math.abs(strip.x1 - strip.x0), xa = Math.min(strip.x0, strip.x1);
        // The tenth of the strip next to the structure is left out (near field).
        const h = 0.9 * D / NS, xs0 = strip.x1 > strip.x0 ? xa + 0.1 * D : xa;
        const x = new Float64Array(NS), y = new Float64Array(NY);
        for (let i = 0; i < NS; i++) x[i] = xs0 + h * (i + 0.5);
        for (let j = 0; j < NY; j++) y[j] = d.y_min + (d.y_max - d.y_min) * (j + 0.5) / NY;
        const g = resampleModeField(this.mesh, m.fm, m.vRe, m.vIm, d, { grid: { x, y } });
        let num = 0, den = 0;
        for (const [R, I] of [[g.Ex, g.ExIm], [g.Ey, g.EyIm]]) {
            for (let j = 0; j < NY; j++) {
                for (let i = 1; i < NS - 1; i++) {
                    num += R[j][i] * (R[j][i - 1] + R[j][i + 1]) + I[j][i] * (I[j][i - 1] + I[j][i + 1]);
                    den += 2 * (R[j][i] * R[j][i] + I[j][i] * I[j][i]);
                }
            }
        }
        if (!(den > 0)) return null;
        const c = num / den;
        return c >= 1 ? Math.acosh(c) / h : -Math.acos(Math.max(c, -1)) / h;
    }

    // Which listed modes are bound to the line, on a domain with open side walls.
    // A bound mode decays toward the wall. One that oscillates there is a wave of the
    // layer stack (surface wave, parallel-plate wave) travelling at an angle, cut into
    // discrete modes by the domain width: its eps_eff is not a property of the line.
    // Sets on each propagating mode
    //   lateral: 'bound' | 'truncated' | 'continuum'
    //   decay_length: 1/kappa of a decaying mode, m
    // and the status 'continuum' on an oscillating mode no conductor drive excites. A
    // driven one stays 'propagating': a quasi-TEM mode that leaks into the stack (GCPW
    // without vias) is still the mode of the line.
    // 'truncated': a decaying mode whose tail reaches the wall (kappa D < TAIL_MIN).
    // Returns { warnings, limit, unsettled }: limit is the effective permittivity of
    // the stack wave on this mesh, unsettled says a wider domain would change the list.
    _classifyLateral(list, abc, k2) {
        const strips = this._lateralStrips(abc);
        if (!strips.length) return null;
        // Tail energy at the wall below e^-2.4 of that at the structure.
        const TAIL_MIN = 1.2;
        // An oscillating mode with less phase than this across the strip can be a bound
        // mode squeezed by the wall. The first true continuum mode has about pi.
        const PHASE_MIN = 2;
        const k0 = Math.sqrt(k2), mm = v => (v * 1e3).toPrecision(2);
        const oscillating = [], truncated = [];
        let limit = null;
        for (const m of list) {
            if (m.status !== 'propagating') continue;
            let q = null, D = 0;
            for (const st of strips) {
                const r = this._lateralRate(m, st);
                if (r !== null && (q === null || r < q)) { q = r; D = Math.abs(st.x1 - st.x0); }
            }
            if (q === null) continue;
            // Effective permittivity of the stack wave this lateral rate implies. Below 1
            // the decay is the static near field, faster than any wave tail.
            const epsW = m.eps_eff - Math.sign(q) * (q / k0) ** 2;
            const wave = epsW >= 1;
            if (q < 0) {
                m.lateral = 'continuum';
                if (m.overlap < 0.5) m.status = 'continuum';
                if (-q * D < PHASE_MIN) oscillating.push({ m, epsW });
            } else {
                m.decay_length = 1 / q;
                m.lateral = wave && q * D < TAIL_MIN ? 'truncated' : 'bound';
                if (m.lateral === 'truncated') truncated.push({ m, D });
            }
            // The stack wave with the largest eps_w is the limit a bound mode lies above.
            // A fast rate is that of several waves mixed and says little about any one.
            if (wave && Math.abs(q) * D < 4 && !(epsW <= limit)) limit = epsW;
        }
        // Below a slower stack wave (TE1 under TM0) a mode leaks into the faster one and
        // is not bound however wide the domain.
        const squeezed = oscillating.filter(o => o.epsW >= 0.9 * limit).map(o => o.m);
        const warnings = [];
        if (truncated.length) {
            warnings.push({ type: 'weakly-bound', message:
                truncated.map(({ m, D }) => `The mode at eps_eff ${m.eps_eff.toFixed(3)} is weakly bound: `
                    + `its field decays over ${mm(m.decay_length)} mm outside the line and the open side wall is `
                    + `${mm(D)} mm away.`).join(' ')
                + ' The wall cuts the tail, so the eps_eff is not settled. Enable the enclosure without side '
                + 'walls and give it a larger width.' });
        }
        if (squeezed.length) {
            warnings.push({ type: 'near-surface-wave-limit', message:
                `The mode${squeezed.length > 1 ? 's' : ''} at eps_eff ${squeezed.map(m => m.eps_eff.toFixed(3)).join(', ')} `
                + `${squeezed.length > 1 ? 'lie' : 'lies'} just below the wave of the layer stack`
                + (limit !== null ? ` (eps_eff ${limit.toFixed(3)})` : '')
                + ' and may be a weakly bound mode that this domain is too narrow to hold. Enable the '
                + 'enclosure without side walls and give it a larger width to tell.' });
        }
        return { warnings, limit, unsettled: truncated.length + squeezed.length > 0 };
    }

    // Resample the transverse E-field of the sortedIdx-th mode from the last solveModes()
    // onto a grid for plotting. Returns { x, y, E, Ex, Ey } (see resampleModeField) plus
    // `mesh` (modeFieldMeshBlock), or null.
    //
    // The grid is a fine UNIFORM grid whose sample points are CELL CENTERS spanning exactly
    // the domain. We deliberately do NOT reuse the FDM mesher's graded grid here: its bulk
    // cells are coarse (~0.5 mm wide at the side walls), and Plotly's heatmap centers each
    // cell on its coordinate — so a wall cell whose centre sits on the domain edge renders
    // half its width (~0.28 mm) PAST the geometry, drawing field over the gridlines beyond
    // the structure. Cell-centred samples (x_min+dx/2, x_max-dx/2) make the heatmap fill
    // the domain exactly, with no spill beyond the walls.
    getModeField(sortedIdx) {
        const ms = this._modesState;
        if (!ms || !ms.list[sortedIdx]) return null;
        const m = ms.list[sortedIdx];
        const d = this.domain;
        const res = this.opts.resolution || 320;
        const ax = d.x_max - d.x_min, ay = d.y_max - d.y_min;
        const aspect = ax / (ay || 1);
        const nx = aspect >= 1 ? res : Math.max(80, Math.round(res * aspect));
        const ny = aspect >= 1 ? Math.max(80, Math.round(res / aspect)) : res;
        const dx = ax / nx, dy = ay / ny;
        const x = new Float64Array(nx), y = new Float64Array(ny);
        for (let i = 0; i < nx; i++) x[i] = d.x_min + dx * (i + 0.5);
        for (let j = 0; j < ny; j++) y[j] = d.y_min + dy * (j + 0.5);
        // A half-domain mode is mirrored onto x < 0 with its parity.
        const grid = resampleModeField(this.mesh, m.fm, m.vRe, m.vIm, this.domain,
            { resolution: this.opts.resolution, grid: { x, y }, parity: m.parity });
        // |E| on the triangles, which the plot draws instead of the grid: sharp at
        // curved conductor and dielectric faces, where the grid staircases.
        grid.mesh = modeFieldMeshBlock(this.mesh, m.fm, m.vRe, m.vIm, !!m.parity);
        return grid;
    }

}

