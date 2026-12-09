// Frequency sweep of the Modes pencil on a reduced basis.
//
// The pencil is affine in k^2 and the per-class permittivities,
//   A(k) = A0 + k^2 sum_c eps_c A1_c + j k0 sum_c sqrt(eps_c) Ar_c,  B(k) = B0 + k^2 sum_c eps_c B1_c
// (assembleTriFEMDecomposed), so each real piece is projected once on a basis Q of
// mode vectors solved at a few anchor frequencies, and a sweep point is the dense
// eigenproblem of the projected pencil. The transverse and longitudinal parts of an
// anchor vector, real and imaginary, enter the basis as separate vectors: the two
// parts scale differently with frequency.
//
// A reduced eigenpair is a mode of the full pencil when its full-size residual is
// small. Anchors are added where a pair is neither that nor far off (a pair the basis
// only half holds), first on a coarse subset of the sweep, then over all of it.
import { femFromDecomposition } from './tri_fem.js';

const c0 = 299792458;

// y = M x, or M^T x, for a real CSR matrix with values v on the given pattern.
function spmv(rowPtr, colIdx, v, x, y) {
    for (let i = 0; i < y.length; i++) {
        let s = 0;
        for (let p = rowPtr[i]; p < rowPtr[i + 1]; p++) s += v[p] * x[colIdx[p]];
        y[i] = s;
    }
}
function spmvT(rowPtr, colIdx, v, x, y) {
    y.fill(0);
    for (let i = 0; i < x.length; i++) {
        const xi = x[i];
        if (xi === 0) continue;
        for (let p = rowPtr[i]; p < rowPtr[i + 1]; p++) y[colIdx[p]] += v[p] * xi;
    }
}
// Complex CSR times complex vector.
function cspmv(csr, xr, xi, yr, yi) {
    const { rowPtr, colIdx, valRe, valIm } = csr;
    for (let i = 0; i < yr.length; i++) {
        let sr = 0, si = 0;
        for (let p = rowPtr[i]; p < rowPtr[i + 1]; p++) {
            const c = colIdx[p], ar = valRe[p], ai = valIm[p];
            sr += ar * xr[c] - ai * xi[c];
            si += ar * xi[c] + ai * xr[c];
        }
        yr[i] = sr; yi[i] = si;
    }
}
const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };

// The decomposed pencil projected on an orthonormal real basis that grows by appending.
class ReducedPencil {
    constructor(dec) {
        this.dec = dec;
        this.N = dec.N;
        this.Q = [];
        const nc = dec.classes.length;
        // Pieces: { M: 'A' | 'B', v, kind: '0' | '1' | 'r', cls }.
        this.pieces = [{ M: dec.A, v: dec.A.v0Re, kind: '0', isA: true }];
        for (let c = 0; c < nc; c++) this.pieces.push({ M: dec.A, v: dec.A.v1[c], kind: '1', cls: c, isA: true });
        if (dec.A.robin) {
            const { pos, val, cls } = dec.A.robin, byCls = new Map();
            for (let i = 0; i < pos.length; i++) {
                if (!byCls.has(cls[i])) byCls.set(cls[i], new Float64Array(dec.A.colIdx.length));
                byCls.get(cls[i])[pos[i]] += val[i];
            }
            for (const [c, v] of byCls) this.pieces.push({ M: dec.A, v, kind: 'r', cls: c, isA: true });
        }
        this.pieces.push({ M: dec.B, v: dec.B.v0Re, kind: '0', isA: false });
        for (let c = 0; c < nc; c++) this.pieces.push({ M: dec.B, v: dec.B.v1[c], kind: '1', cls: c, isA: false });
        for (const p of this.pieces) p.R = [];   // R[i][j] = q_i^T M q_j
        // A symmetric piece (all of them on the plain pencil) needs no transpose product.
        const x = new Float64Array(this.N), y = new Float64Array(this.N), w = new Float64Array(this.N);
        for (let i = 0; i < this.N; i++) { x[i] = Math.sin(12.9898 * (i + 1)) ; y[i] = Math.cos(78.233 * (i + 1)); }
        for (const p of this.pieces) {
            spmv(p.M.rowPtr, p.M.colIdx, p.v, y, w);
            const a = dot(x, w);
            spmv(p.M.rowPtr, p.M.colIdx, p.v, x, w);
            const b = dot(y, w);
            p.sym = Math.abs(a - b) <= 1e-10 * (Math.abs(a) + Math.abs(b));
        }
        // Rows on which each piece times the basis is kept (S[k][j] = (M q_j)[rows[k]]),
        // for the residual estimate of a reduced pair without its full-size vector.
        const stride = Math.max(1, Math.floor(this.N / 1024));
        this.rows = [];
        for (let i = stride >> 1; i < this.N; i += stride) this.rows.push(i);
        for (const p of this.pieces) p.S = this.rows.map(() => []);
        this._w = new Float64Array(this.N);
        this._wT = new Float64Array(this.N);
    }

    get n() { return this.Q.length; }

    // Append v where it is not already in the span. Returns whether it was.
    add(v) {
        const q = Float64Array.from(v), N = this.N;
        const n0 = Math.sqrt(dot(q, q));
        if (!(n0 > 0)) return false;
        for (let pass = 0; pass < 2; pass++) {
            for (const b of this.Q) {
                const c = dot(b, q);
                for (let i = 0; i < N; i++) q[i] -= c * b[i];
            }
        }
        const n1 = Math.sqrt(dot(q, q));
        // Kept down to a small remainder: the residual of a mode weighs the part of
        // its vector the basis lacks far above its norm.
        if (!(n1 > 1e-7 * n0)) return false;
        for (let i = 0; i < N; i++) q[i] /= n1;
        const n = this.Q.length, w = this._w, wT = this._wT;
        for (const p of this.pieces) {
            spmv(p.M.rowPtr, p.M.colIdx, p.v, q, w);
            if (!p.sym) spmvT(p.M.rowPtr, p.M.colIdx, p.v, q, wT);
            const row = new Array(n + 1);
            for (let j = 0; j < n; j++) {
                const c = dot(this.Q[j], w);
                p.R[j].push(c);
                row[j] = p.sym ? c : dot(wT, this.Q[j]);
            }
            row[n] = dot(q, w);
            p.R.push(row);
            for (let k = 0; k < this.rows.length; k++) p.S[k].push(w[this.rows[k]]);
        }
        this.Q.push(q);
        return true;
    }

    // Coefficient [re, im] of a piece at k^2 and the class permittivities.
    coef(p, k2, classEps) {
        if (p.kind === '0') return [1, 0];
        if (p.kind === '1') return [k2 * classEps[p.cls].re, k2 * classEps[p.cls].im];
        const er = p.cls >= 0 ? classEps[p.cls].re : 1;
        return [0, Math.sqrt(k2) * (er > 0 ? Math.sqrt(er) : 1)];
    }

    // Sampled rows of A Q and B Q at k^2, complex, |rows| * n row-major: the pencil of
    // estimate().
    sampled(k2, classEps) {
        const n = this.n, m = this.rows.length;
        const out = { aRe: new Float64Array(m * n), aIm: new Float64Array(m * n), bRe: new Float64Array(m * n), bIm: new Float64Array(m * n) };
        for (const p of this.pieces) {
            const [cr, ci] = this.coef(p, k2, classEps);
            const re = p.isA ? out.aRe : out.bRe, im = p.isA ? out.aIm : out.bIm;
            for (let k = 0; k < m; k++) {
                const row = p.S[k], o = k * n;
                if (cr !== 0) for (let j = 0; j < n; j++) re[o + j] += cr * row[j];
                if (ci !== 0) for (let j = 0; j < n; j++) im[o + j] += ci * row[j];
            }
        }
        return out;
    }

    // Residual of the reduced pair (lambda, y) on the sampled rows, relative as the
    // full one is: an estimate that tells a pair far from any mode at little cost.
    estimate(sm, g2Re, g2Im, yRe, yIm) {
        const n = this.n, m = this.rows.length;
        let rr = 0, na = 0, nb = 0;
        for (let k = 0; k < m; k++) {
            const o = k * n;
            let ar = 0, ai = 0, br = 0, bi = 0;
            for (let j = 0; j < n; j++) {
                const yr = yRe[j], yi = yIm[j];
                ar += sm.aRe[o + j] * yr - sm.aIm[o + j] * yi; ai += sm.aRe[o + j] * yi + sm.aIm[o + j] * yr;
                br += sm.bRe[o + j] * yr - sm.bIm[o + j] * yi; bi += sm.bRe[o + j] * yi + sm.bIm[o + j] * yr;
            }
            const dr = ar - (g2Re * br - g2Im * bi), di = ai - (g2Re * bi + g2Im * br);
            rr += dr * dr + di * di; na += ar * ar + ai * ai; nb += br * br + bi * bi;
        }
        return Math.sqrt(rr) / (Math.sqrt(na) + Math.hypot(g2Re, g2Im) * Math.sqrt(nb) || 1);
    }

    // Projected A and B at k^2 and the class permittivities, n*n row-major.
    at(k2, classEps) {
        const n = this.n;
        const aRe = new Float64Array(n * n), aIm = new Float64Array(n * n);
        const bRe = new Float64Array(n * n), bIm = new Float64Array(n * n);
        for (const p of this.pieces) {
            const [cr, ci] = this.coef(p, k2, classEps);
            const re = p.isA ? aRe : bRe, im = p.isA ? aIm : bIm;
            for (let i = 0; i < n; i++) {
                const row = p.R[i], o = i * n;
                if (cr !== 0) for (let j = 0; j < n; j++) re[o + j] += cr * row[j];
                if (ci !== 0) for (let j = 0; j < n; j++) im[o + j] += ci * row[j];
            }
        }
        return { aRe, aIm, bRe, bIm };
    }

    // Full-size vector of reduced coordinates y (which may be shorter than the basis).
    expand(yRe, yIm) {
        const N = this.N, vRe = new Float64Array(N), vIm = new Float64Array(N);
        for (let j = 0; j < yRe.length; j++) {
            const q = this.Q[j], a = yRe[j], b = yIm[j];
            if (a !== 0) for (let i = 0; i < N; i++) vRe[i] += a * q[i];
            if (b !== 0) for (let i = 0; i < N; i++) vIm[i] += b * q[i];
        }
        return { vRe, vIm };
    }
}

// Sweep one pencil over freqs (ascending).
//   classEpsAt(f)          class permittivities of the decomposition at f
//   anchor(fem, k2, eHi, end) propagating modes of the full pencil, [{ vRe, vIm }];
//                          end: at the first or last frequency, where the set of
//                          modes the sweep follows is fixed
//   near(fem, k2, c, seed) the full-pencil modes nearest the reduced pair c ({ g2Re, g2Im }),
//                          seed its real vector
//   nFT                    number of transverse unknowns (the split of a mode vector)
//   cap                    modes kept per frequency, highest eps_eff first
//   eLo                    lower end of the eps_eff window swept
//   onStep                 progress, { anchors, basis, settled, points }: anchor solves
//                          and basis size so far, points of the sweep with no pair open
//   shouldStop             async, polled between the solves and the points: true ends
//                          the sweep, which then returns { stopped: true }
// Returns { points, anchors, unresolved, expand }: points[i] the modes at freqs[i],
// { e, g2Re, g2Im, yRe, yIm, res, track }, highest eps_eff first. track numbers a mode
// followed along the sweep. unresolved: a half-held pair was left when the anchors ran out.
export async function sweepPencil(ctx, dec, freqs, { classEpsAt, anchor, near, nFT, cap, eLo = 1e-4, tol = 3e-4, maxAnchors = 40, onStep = null, shouldStop = null }) {
    const N = dec.N, nf = freqs.length;
    const rp = new ReducedPencil(dec);
    const HALF = 0.3;   // residual above which a reduced pair is no mode of the full pencil
    const JUNK = 0.6;   // the same on the sampled rows, with a margin for the sampling
    const anchors = new Map();   // point -> 1 targeted, 2 full
    const MAX_PROBES = 60;
    let stopped = false;
    const stop = async () => stopped || (stopped = !!(shouldStop && await shouldStop()));
    const STOPPED = { stopped: true };
    const setup = i => {
        const f = freqs[i], k2 = (2 * Math.PI * f / c0) ** 2, classEps = classEpsAt(f);
        const eHi = 1.01 * Math.max(1, ...classEps.map(e => e.re));
        return { f, k2, classEps, eHi };
    };
    const addModes = modes => {
        const part = new Float64Array(N);
        for (const m of modes) {
            for (const src of [m.vRe, m.vIm]) {
                part.fill(0); for (let k = 0; k < nFT; k++) part[k] = src[k];
                rp.add(part);
                part.fill(0); for (let k = nFT; k < N; k++) part[k] = src[k];
                rp.add(part);
            }
        }
    };
    // Full anchor: every propagating mode at freqs[i]. A mode the basis already holds
    // is not added: its vector from the eigensolve is no better than the reduced one,
    // and at low frequency worse (the pencil is ill-conditioned there, k^2 against the
    // curl-curl terms, and the solved vector carries rounding error far above the
    // tolerance, which would enter the basis).
    const anchored = new Map();   // point -> eigenvalues the full solve returned
    const same = (a, b, k2) => Math.hypot(a.g2Re - b.g2Re, a.g2Im - b.g2Im) < 3e-4 * k2 * Math.max(1, Math.abs(a.g2Re) / k2);
    const addAnchor = i => {
        const { k2, classEps, eHi } = setup(i);
        const modes = anchor(femFromDecomposition(dec, k2, classEps), k2, eHi, i === 0 || i === nf - 1);
        const held = evalPoint(i).filter(passes);
        anchors.set(i, 2);
        anchored.set(i, modes.map(m => ({ g2Re: m.g2Re, g2Im: m.g2Im })));
        addModes(modes.filter(m => !held.some(c => same(c, m, k2))));
        report(true);
    };
    // Targeted anchor: the full-pencil modes at the half-held pairs of freqs[i] only.
    const sharpen = (i, ev) => {
        const { k2, classEps } = setup(i);
        anchors.set(i, 1);
        const fem = femFromDecomposition(dec, k2, classEps);
        for (const c of ev) {
            if (!halfHolds(c)) continue;
            addModes(near(fem, k2, c, rp.expand(c.yRe, c.yIm).vRe));
        }
        report(true);
    };
    // A reduced pair is a mode of the full pencil when its residual is within the
    // tolerance and a few times its rounding error. Where that error is no longer
    // small the residual decides nothing and the pair is left out.
    const FLOOR = 4, FLOOR_MAX = 0.1;
    const passes = c => c.res <= tol || (FLOOR * c.floor <= FLOOR_MAX && c.res <= tol + FLOOR * c.floor);
    const halfHolds = c => {
        if (passes(c) || !(c.res < HALF)) return false;
        return FLOOR * c.floor <= FLOOR_MAX;
    };
    // Orthonormal vectors spanning the reduced coordinates of pairs, zero-padded to n.
    // Each keeps the index of the pair it came from.
    const orthonormal = (pairs, n) => {
        const out = [];
        pairs.forEach((c, src) => {
            const re = new Float64Array(n), im = new Float64Array(n);
            re.set(c.yRe); im.set(c.yIm);
            let n0 = 0;
            for (let j = 0; j < n; j++) n0 += re[j] * re[j] + im[j] * im[j];
            for (let pass = 0; pass < 2; pass++) for (const u of out) {
                let pr = 0, pi = 0;
                for (let j = 0; j < n; j++) { pr += u.re[j] * re[j] + u.im[j] * im[j]; pi += u.re[j] * im[j] - u.im[j] * re[j]; }
                for (let j = 0; j < n; j++) { re[j] -= pr * u.re[j] - pi * u.im[j]; im[j] -= pr * u.im[j] + pi * u.re[j]; }
            }
            let n1 = 0;
            for (let j = 0; j < n; j++) n1 += re[j] * re[j] + im[j] * im[j];
            if (!(n1 > 1e-12 * n0)) return;
            const sc = 1 / Math.sqrt(n1);
            for (let j = 0; j < n; j++) { re[j] *= sc; im[j] *= sc; }
            out.push({ re, im, src });
        });
        return out;
    };
    // Whether y lies in the span, up to a remainder of the size the tolerance leaves:
    // the index of the pair it is closest to, or -1.
    const SPAN_REST = 1e-6;
    const inSpan = (span, yRe, yIm) => {
        let ny = 0, np = 0, best = -1, bestP = 0;
        for (let j = 0; j < yRe.length; j++) ny += yRe[j] * yRe[j] + yIm[j] * yIm[j];
        for (const u of span) {
            let pr = 0, pi = 0;
            for (let j = 0; j < yRe.length; j++) { pr += u.re[j] * yRe[j] + u.im[j] * yIm[j]; pi += u.re[j] * yIm[j] - u.im[j] * yRe[j]; }
            const p2 = pr * pr + pi * pi;
            np += p2;
            if (p2 > bestP) { bestP = p2; best = u.src; }
        }
        return ny - np <= SPAN_REST * ny ? best : -1;
    };
    const ax = new Float64Array(N), ay = new Float64Array(N), bx = new Float64Array(N), by = new Float64Array(N);
    // Reduced eigenpairs in the propagating window at one frequency, with residuals.
    // known: the modes this point held on a smaller basis.
    const evalPoint = (i, known = null) => {
        const n = rp.n;
        if (!n) return [];
        const { k2, classEps, eHi } = setup(i);
        const r = rp.at(k2, classEps);
        // Shift in the middle of the window, off the real axis the eigenvalues lie near.
        const eig = ctx.helpers.denseGeneralizedEigen(n, r.aRe, r.aIm, r.bRe, r.bIm, [-0.5 * k2 * eHi, 0.05 * k2 * eHi]);
        let fem = null, sm = null;
        const out = [];
        // Highest eps_eff first: the sweep keeps cap modes per point, and the pairs
        // below the cap-th mode need no residual.
        const order = [];
        for (let k = 0; k < eig.count; k++) {
            const e = -eig.evalsRe[k] / k2;
            if (e > eLo && e <= eHi) order.push(k);
        }
        order.sort((a, b) => eig.evalsRe[a] - eig.evalsRe[b]);
        const span = known && known.length ? orthonormal(known, n) : null;
        let modes = 0;
        for (const k of order) {
            if (modes >= cap) break;
            const g2Re = eig.evalsRe[k], g2Im = eig.evalsIm[k], e = -g2Re / k2;
            const yRe = eig.vecRe.slice(k * n, (k + 1) * n), yIm = eig.vecIm.slice(k * n, (k + 1) * n);
            // A pair within the span of the modes this point already held is one of
            // them on the grown basis.
            if (span) {
                const j = inSpan(span, yRe, yIm);
                if (j >= 0) { out.push({ e, g2Re, g2Im, yRe, yIm, res: known[j].res, floor: known[j].floor }); modes++; continue; }
            }
            // Most reduced pairs in the window are no modes at all: those are told
            // on the sampled rows, the rest get the full residual.
            sm ??= rp.sampled(k2, classEps);
            if (rp.estimate(sm, g2Re, g2Im, yRe, yIm) > JUNK) continue;
            const { vRe, vIm } = rp.expand(yRe, yIm);
            fem ??= femFromDecomposition(dec, k2, classEps);
            cspmv(fem.csrA, vRe, vIm, ax, ay);
            cspmv(fem.csrB, vRe, vIm, bx, by);
            let rr = 0, na = 0, nb = 0;
            for (let t = 0; t < N; t++) {
                const dr = ax[t] - (g2Re * bx[t] - g2Im * by[t]), di = ay[t] - (g2Re * by[t] + g2Im * bx[t]);
                rr += dr * dr + di * di;
                na += ax[t] * ax[t] + ay[t] * ay[t];
                nb += bx[t] * bx[t] + by[t] * by[t];
            }
            const den = Math.sqrt(na) + Math.hypot(g2Re, g2Im) * Math.sqrt(nb) || 1;
            const res = Math.sqrt(rr) / den;
            // Rounding error of the residual itself: A v is the small difference of
            // the curl-curl and the k^2 terms, and falls as f^2 against them.
            let floor = 0;
            if (res > tol && res < HALF) {
                const { rowPtr, colIdx, valRe, valIm } = fem.csrA;
                let s2 = 0;
                for (let t = 0; t < N; t++) {
                    let a = 0;
                    for (let q = rowPtr[t]; q < rowPtr[t + 1]; q++) a += (Math.abs(valRe[q]) + Math.abs(valIm[q])) * (Math.abs(vRe[colIdx[q]]) + Math.abs(vIm[colIdx[q]]));
                    s2 += a * a;
                }
                floor = 1.1e-16 * Math.sqrt(s2) / den;
            }
            out.push({ e, g2Re, g2Im, yRe, yIm, res, floor });
            if (passes(out[out.length - 1])) modes++;
        }
        return out;
    };
    // Worst half-held pair of a point. At a full anchor the modes are in the basis and
    // whatever else the reduced pencil returns is not a mode.
    const halfHeld = (i, ev) => anchors.get(i) === 2 ? 0
        : Math.max(0, ...ev.filter(halfHolds).map(c => c.res));
    const evs = new Array(nf).fill(null);
    const evN = new Array(nf).fill(0);   // basis size evs[i] was evaluated on
    const knownAt = new Array(nf).fill(null);
    // Progress, a few times a second at most unless forced.
    let lastReport = 0;
    const report = force => {
        if (!onStep || (!force && Date.now() - lastReport < 250)) return;
        lastReport = Date.now();
        let settled = 0;
        for (let i = 0; i < nf; i++) if (evs[i] && halfHeld(i, evs[i]) === 0) settled++;
        onStep({ anchors: anchors.size, basis: rp.n, settled, points: nf });
    };
    // Add anchors until no point of the set holds a half-held pair. The accepted pairs
    // of a point stay valid in a grown basis: only the open points are evaluated again.
    const settle = async set => {
        let todo = set.filter(i => !evs[i]);
        for (;;) {
            for (const i of todo) {
                if (await stop()) return false;
                evs[i] = evalPoint(i, knownAt[i] || (evs[i] && evs[i].filter(passes))); evN[i] = rp.n; knownAt[i] = null;
                report(false);
            }
            let worst = 0, at = -1;
            const open = [];
            for (const i of set) {
                const h = halfHeld(i, evs[i]);
                if (h > 0) open.push(i);
                if (h > worst) { worst = h; at = i; }
            }
            if (at < 0) return true;
            if (anchors.size >= maxAnchors || await stop()) return false;
            // A targeted anchor first, a full one where that left the pair half held.
            if (anchors.get(at) === 1) addAnchor(at); else sharpen(at, evs[at]);
            todo = open;
        }
    };
    addAnchor(nf - 1);
    if (await stop()) return STOPPED;
    if (nf > 1) addAnchor(0);
    // Coarse subset first: its anchors settle most of the sweep.
    const nTrain = Math.min(nf, 16);
    const train = [...new Set(Array.from({ length: nTrain }, (_, k) => Math.round(k * (nf - 1) / Math.max(1, nTrain - 1))))];
    await settle(train);
    const all = Array.from({ length: nf }, (_, i) => i);
    let unresolved = !(await settle(all));
    if (stopped) return STOPPED;
    // Follow each mode along the sweep by the overlap of its reduced coordinates (the
    // basis is orthonormal and only grows, so shorter coordinates are zero-padded).
    const overlap = (a, b) => {
        const n = Math.min(a.yRe.length, b.yRe.length);
        let re = 0, im = 0, na = 0, nb = 0;
        for (let j = 0; j < n; j++) {
            re += a.yRe[j] * b.yRe[j] + a.yIm[j] * b.yIm[j];
            im += a.yRe[j] * b.yIm[j] - a.yIm[j] * b.yRe[j];
        }
        for (let j = 0; j < a.yRe.length; j++) na += a.yRe[j] ** 2 + a.yIm[j] ** 2;
        for (let j = 0; j < b.yRe.length; j++) nb += b.yRe[j] ** 2 + b.yIm[j] ** 2;
        return Math.hypot(re, im) / Math.sqrt(na * nb || 1);
    };
    // At a full anchor the modes are those the eigensolve returned, whatever residual
    // its rounding error leaves them with.
    const isMode = (c, i) => passes(c) || (c.res < HALF && anchors.get(i) === 2
        && anchored.get(i).some(a => same(a, c, (2 * Math.PI * freqs[i] / c0) ** 2)));
    // A mode at one point with none like it at the next is looked for there, with a
    // solve beside its eigenvalue from its vector: the basis may hold so little of it
    // there that its pair is far off, which asks for no anchor. A curve ends this way
    // only at its cutoff or at the mode cap, and each end costs one such solve.
    const tried = new Set();
    let probes = 0;
    const follow = async () => {
        let grown = false;
        for (let i = 0; i < nf; i++) {
            const here = evs[i].filter(c => isMode(c, i));
            if (!here.length) continue;
            const k2i = setup(i).k2;
            for (const j of [i - 1, i + 1]) {
                if (j < 0 || j >= nf || anchors.get(j) === 2) continue;
                const there = evs[j].filter(c => isMode(c, j));
                if (there.length >= cap) continue;
                for (const m of here) {
                    const key = `${i}>${j}:${Math.round(m.e * 1e4)}`;
                    if (probes >= MAX_PROBES || tried.has(key) || there.some(q => overlap(m, q) > 0.5)) continue;
                    if (await stop()) return false;
                    tried.add(key);
                    probes++;
                    const { k2, classEps } = setup(j), n0 = rp.n;
                    addModes(near(femFromDecomposition(dec, k2, classEps), k2,
                        { g2Re: m.g2Re * k2 / k2i, g2Im: m.g2Im * k2 / k2i }, rp.expand(m.yRe, m.yIm).vRe));
                    if (rp.n > n0) grown = true;
                }
            }
        }
        if (grown) report(true);
        return grown;
    };
    // A mode the basis barely holds shows as a pair far off, which is no reason for an
    // anchor, and is a mode once the basis has grown. Points last evaluated on a smaller
    // basis are evaluated again until none is left.
    for (;;) {
        while (!unresolved) {
            const stale = all.filter(i => evN[i] < rp.n && anchors.get(i) !== 2);
            if (!stale.length) break;
            for (const i of stale) { knownAt[i] = evs[i].filter(passes); evs[i] = null; }
            unresolved = !(await settle(all));
            if (stopped) return STOPPED;
        }
        if (unresolved || !(await follow())) break;
    }
    if (stopped) return STOPPED;
    const held = evs.map((ev, i) => ev.filter(c => isMode(c, i)));
    // Towards low frequency the eigensolves lose accuracy (see addAnchor) and neither
    // the basis nor an anchor brings the residual of a mode down to the tolerance,
    // while its eigenvalue stays right. A half-held pair that continues a mode of the
    // point beside it, same vector and eps_eff, is that mode.
    const carry = (i, j) => {
        for (const c of evs[j]) {
            if (held[j].includes(c) || !(c.res < HALF) || held[j].some(q => overlap(q, c) > 0.5)) continue;
            if (held[i].some(m => overlap(m, c) > 0.9 && Math.abs(m.e - c.e) < 0.02 * Math.max(1, m.e))) held[j].push(c);
        }
    };
    for (let i = nf - 2; i >= 0; i--) carry(i + 1, i);
    for (let i = 1; i < nf; i++) carry(i - 1, i);
    const points = held.map(h => h.sort((a, b) => b.e - a.e).slice(0, cap));
    let nTracks = 0, prev = [];
    for (const pt of points) {
        const pairs = [];
        pt.forEach((m, a) => prev.forEach((q, b) => { const o = overlap(m, q); if (o > 0.5) pairs.push([o, a, b]); }));
        pairs.sort((x, y) => y[0] - x[0]);
        const usedA = new Set(), usedB = new Set();
        for (const [, a, b] of pairs) {
            if (usedA.has(a) || usedB.has(b)) continue;
            usedA.add(a); usedB.add(b);
            pt[a].track = prev[b].track;
        }
        for (const m of pt) if (m.track === undefined) m.track = nTracks++;
        if (pt.length) prev = pt;
    }
    return { points, nTracks, anchors: [...anchors.keys()].sort((a, b) => a - b), unresolved, basis: rp.n,
        expand: m => rp.expand(m.yRe, m.yIm) };
}
