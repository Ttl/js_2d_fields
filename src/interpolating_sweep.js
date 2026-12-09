import { Complex } from './complex.js';
import { buildPhysicalRLGC } from './sparameters.js';
import { lineAttenuation, applyZ0Definition, Z0_DEFINITIONS, Z0_DEFAULT } from './line_params.js';

// Per-line loss data carried next to R, L, G, C (see addSample).
const AUX_KEYS = ['aR', 'aL', 'aRm0', 'aRm1', 'aRm2', 'aLm0', 'aLm1', 'aLm2', 'aGm0', 'aGm1', 'aGm2'];
// Impedance factors of the full-wave definitions, splined next to them.
const Z_KEYS = Object.keys(Z0_DEFINITIONS).map(d => `z_${d}`);

/**
 * Natural cubic spline interpolation.
 * Given data points (x_i, y_i), builds a C2-continuous piecewise cubic.
 */
class CubicSpline {
    /**
     * @param {number[]} x - Sorted x values (strictly increasing)
     * @param {number[]} y - Corresponding y values
     */
    constructor(x, y) {
        const n = x.length;
        if (n < 2) throw new Error('CubicSpline requires at least 2 points');

        this.x = x;
        this.y = y;
        this.n = n;

        if (n === 2) {
            // Linear interpolation
            this.a = [y[0]];
            this.b = [(y[1] - y[0]) / (x[1] - x[0])];
            this.c = [0];
            this.d = [0];
            return;
        }

        // Compute coefficients using the tridiagonal algorithm
        const h = new Float64Array(n - 1);
        for (let i = 0; i < n - 1; i++) {
            h[i] = x[i + 1] - x[i];
        }

        // Set up tridiagonal system for second derivatives (natural spline: S''(x0) = S''(xn) = 0)
        const alpha = new Float64Array(n);
        for (let i = 1; i < n - 1; i++) {
            alpha[i] = (3 / h[i]) * (y[i + 1] - y[i]) - (3 / h[i - 1]) * (y[i] - y[i - 1]);
        }

        // Solve tridiagonal system
        const l = new Float64Array(n);
        const mu = new Float64Array(n);
        const z = new Float64Array(n);

        l[0] = 1;
        for (let i = 1; i < n - 1; i++) {
            l[i] = 2 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
            mu[i] = h[i] / l[i];
            z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
        }
        l[n - 1] = 1;

        // Back substitution
        this.c = new Float64Array(n);
        this.b = new Float64Array(n - 1);
        this.d = new Float64Array(n - 1);
        this.a = new Float64Array(n - 1);

        for (let j = n - 2; j >= 0; j--) {
            this.c[j] = z[j] - mu[j] * this.c[j + 1];
            this.b[j] = (y[j + 1] - y[j]) / h[j] - h[j] * (this.c[j + 1] + 2 * this.c[j]) / 3;
            this.d[j] = (this.c[j + 1] - this.c[j]) / (3 * h[j]);
            this.a[j] = y[j];
        }
    }

    /**
     * Evaluate the spline at a given x value.
     * Clamps to the boundary values outside the data range.
     * @param {number} xv - x value to evaluate at
     * @returns {number}
     */
    evaluate(xv) {
        const { x, n } = this;

        // Clamp to range
        if (xv <= x[0]) return this.y[0];
        if (xv >= x[n - 1]) return this.y[n - 1];

        // Binary search for interval
        let lo = 0, hi = n - 2;
        while (lo < hi) {
            const mid = (lo + hi) >> 1;
            if (x[mid + 1] < xv) lo = mid + 1;
            else hi = mid;
        }

        const dx = xv - x[lo];
        return this.a[lo] + this.b[lo] * dx + this.c[lo] * dx * dx + this.d[lo] * dx * dx * dx;
    }
}

/**
 * Cubic spline fit to log(y): evaluates to exp(spline(x)).
 * For near-power-law quantities (y ≈ a*f^k), log(y) is near-linear in the
 * sweep's log(f) axis, so a handful of samples nails the curve.
 * Requires y > 0 for all samples.
 */
class LogSpline {
    constructor(x, y) {
        this.spline = new CubicSpline(x, y.map(Math.log));
    }

    evaluate(xv) {
        return Math.exp(this.spline.evaluate(xv));
    }
}

/**
 * Interpolating frequency sweep.
 *
 * Adaptively samples exact RLGC at a small number of frequencies,
 * builds cubic spline interpolation over log-frequency, then evaluates
 * interpolated RLGC at all output frequencies.
 */
class InterpolatingSweep {
    /**
     * @param {object} solver - MicrostripSolver instance
     * @param {object} cachedResults - Results from initial solve (for computeAtFrequency)
     * @param {object} options
     * @param {number} [options.tolerance=0.001] - Max relative error tolerance
     * @param {number} [options.maxPoints=200] - Safety cap on number of sample points
     * @param {number} [options.maxIterations=8] - Max refinement iterations
     * @param {number} [options.initialPoints] - Initial number of sample points.
     *   Default scales with the sweep's decade span (see run()); pass a number
     *   to force a fixed count.
     */
    constructor(solver, cachedResults, options = {}) {
        this.solver = solver;
        this.cachedResults = cachedResults;
        this.tolerance = options.tolerance ?? 0.001;
        this.maxPoints = options.maxPoints ?? 200;
        this.maxIterations = options.maxIterations ?? 8;
        this.initialPoints = options.initialPoints ?? null;

        // Map from log10(freq) -> { modes: [{ mode, R, L, G, C }] }
        this.samplePoints = new Map();
        // Map from log10(freq) -> physMatrix of an asymmetric pair at that sample
        this.physSamples = new Map();
        this.splines = null; // Built after adaptive refinement
    }

    /**
     * Compute exact RLGC at a frequency and store it.
     * @param {number} freq - Frequency in Hz
     * @returns {object} - The result from computeAtFrequency
     */
    async _computeExact(freq, tKey = null) {
        const result = await this.solver.computeAtFrequency(freq, this.cachedResults);
        // The samples are splined in the static impedance definition, where L_external
        // does not move with frequency, next to the factors of the other definitions.
        // buildResults applies the solver's definition. The result is handed back in
        // the definition it came in.
        const zDefs = result && result.modes ? result.modes.map(m => m.z0_definition) : [];
        applyZ0Definition(result, 'static');
        try { return this._addSample(freq, tKey, result); }
        finally {
            if (zDefs.some(d => d && d !== 'static')) applyZ0Definition(result, zDefs.find(d => d && d !== 'static'));
        }
    }

    _addSample(freq, tKey, result) {
        // L_external = 1/(c^2 C0) is set by the vacuum field alone, so it is the same at
        // every sample. Keep the first sample's per-mode value for buildResults.
        if (!this._lExt && result && result.modes) {
            this._lExt = new Map(result.modes.map(m => [m.mode, m.L_external]));
        }
        // Collect per-point solver warnings (e.g. the full-wave backend's eigensolve
        // failure / mode-ambiguity warnings) so the app can surface them after the
        // sweep — they would otherwise be silently discarded with the result object.
        if (result && result.warnings) {
            if (!this.warnings) this.warnings = [];
            this.warnings.push(...result.warnings);
        }
        // Samples are keyed by the log-frequency the caller asked for: log10(10^t)
        // is not always t to the last bit, and the refinement loop looks its
        // midpoints up by key.
        const t = tKey ?? Math.log10(freq);
        // Asymmetric pair: keep the physical 2×2 {C, L, Tv} of every sample so
        // buildResults() can carry it into every interpolated entry — the MTL 4-port
        // S-parameter path keys on it, and interpolated results would otherwise silently
        // fall back to the symmetric odd/even combination. The matrices follow the
        // frequency with causal materials and conductive dielectrics, so they are splined.
        if (result && result.physMatrix) this.physSamples.set(t, result.physMatrix);
        const modeData = result.modes.map(m => ({
            mode: m.mode,
            R: m.RLGC.R,
            L: m.RLGC.L,
            G: m.RLGC.G,
            C: m.RLGC.C,
            // Per-line loss data of a pair (R11 - R22 and L11 - L22, or the matrices Rm
            // and Lim), relative to the mode's own R and L so it splines as a smooth ratio.
            // NaN where the sample has none (a symmetric line, or a failed per-line
            // evaluation), which the splines skip.
            aR: m.RLGC.dR !== undefined ? m.RLGC.dR / m.RLGC.R : NaN,
            aL: m.RLGC.dL !== undefined ? m.RLGC.dL / m.RLGC.L : NaN,
            ...Object.fromEntries([0, 1, 2].flatMap(k => [
                [`aRm${k}`, m.RLGC.Rm ? m.RLGC.Rm[k] / m.RLGC.R : NaN],
                [`aLm${k}`, m.RLGC.Lim ? m.RLGC.Lim[k] / m.RLGC.L : NaN],
                [`aGm${k}`, (m.RLGC.Gm && m.RLGC.G > 0) ? m.RLGC.Gm[k] / m.RLGC.G : NaN]])),
            ...Object.fromEntries(Object.keys(Z0_DEFINITIONS).map(d => [`z_${d}`, m.z0_factors ? m.z0_factors[d] ?? NaN : NaN]))
        }));
        this.samplePoints.set(t, modeData);
        return result;
    }

    /**
     * Build cubic splines from current sample points.
     * Creates one spline per (mode, RLGC component) combination.
     */
    _buildSplines() {
        // Sort sample points by log-frequency
        const entries = [...this.samplePoints.entries()].sort((a, b) => a[0] - b[0]);
        const ts = entries.map(e => e[0]);
        const numModes = entries[0][1].length;

        this.splines = [];
        for (let mi = 0; mi < numModes; mi++) {
            const modeSplines = {};
            for (const key of ['R', 'L', 'G', 'C']) {
                const values = entries.map(e => e[1][mi][key]);
                // R and G are near power laws of frequency (R ~ sqrt(f) in the skin
                // regime, G ~ ω·C·tanδ ~ f), so spline them in log space where
                // they are near-linear. In linear space their exponential
                // curvature drives essentially all adaptive refinement.
                const useLog = (key === 'R' || key === 'G') && values.every(v => v > 0);
                modeSplines[key] = useLog
                    ? new LogSpline(ts, values)
                    : new CubicSpline(ts, values);
            }
            // Each over the samples that have it: a sample whose per-line evaluation
            // failed is left out rather than read as 0.
            for (const key of [...AUX_KEYS, ...Z_KEYS]) {
                const have = entries.map((e, i) => [ts[i], e[1][mi][key]]).filter(p => Number.isFinite(p[1]));
                if (!have.length || have.every(p => p[1] === 0)) modeSplines[key] = null;
                else if (have.length === 1) modeSplines[key] = { evaluate: () => have[0][1] };
                else modeSplines[key] = new CubicSpline(have.map(p => p[0]), have.map(p => p[1]));
            }
            modeSplines.mode = entries[0][1][mi].mode;
            this.splines.push(modeSplines);
        }
        this._buildPhysSplines();
    }

    /**
     * Splines of the asymmetric-pair physMatrix entries ([C], [L] and the modal
     * eigenvectors Tv) over the samples that have one.
     */
    _buildPhysSplines() {
        const entries = [...this.physSamples.entries()].sort((a, b) => a[0] - b[0]);
        this.physSplines = null;
        if (!entries.length) return;
        const ts = entries.map(e => e[0]);
        const fit = (get) => {
            const v = entries.map(e => get(e[1]));
            return (v.length > 1 && v.some(x => x !== v[0])) ? new CubicSpline(ts, v) : { evaluate: () => v[0] };
        };
        const mat = (key) => entries.every(e => e[1][key])
            ? [[0, 0], [0, 1], [1, 0], [1, 1]].map(([i, j]) => fit(p => p[key][i][j])) : null;
        // Eigenvectors at unit norm, each sign-aligned to the previous sample's.
        let Tv = null;
        if (entries.every(e => e[1].Tv)) {
            const vecs = entries.map(e => e[1].Tv.map(v => {
                const n = Math.hypot(v[0], v[1]) || 1;
                return [v[0] / n, v[1] / n];
            }));
            for (let k = 1; k < vecs.length; k++) {
                for (let m = 0; m < 2; m++) {
                    const a = vecs[k - 1][m], b = vecs[k][m];
                    if (a[0] * b[0] + a[1] * b[1] < 0) vecs[k][m] = [-b[0], -b[1]];
                }
            }
            Tv = [0, 1].map(m => [0, 1].map(c => {
                const v = vecs.map(x => x[m][c]);
                return v.length > 1 ? new CubicSpline(ts, v) : { evaluate: () => v[0] };
            }));
        }
        this.physSplines = { C: mat('C'), L: mat('L'), Tv, base: entries[0][1] };
    }

    /**
     * physMatrix of an asymmetric pair at log-frequency t, or null for a symmetric one.
     */
    _physAt(t) {
        const ps = this.physSplines;
        if (!ps) return null;
        const m2 = (sp) => [[sp[0].evaluate(t), sp[1].evaluate(t)], [sp[2].evaluate(t), sp[3].evaluate(t)]];
        const out = { ...ps.base };
        if (ps.C) out.C = m2(ps.C);
        if (ps.L) out.L = m2(ps.L);
        if (ps.Tv) out.Tv = ps.Tv.map(v => v.map(sp => sp.evaluate(t)));
        return out;
    }

    /**
     * Evaluate interpolated RLGC at a log-frequency.
     * @param {number} t - log10(freq)
     * @returns {Array} - [{mode, R, L, G, C}]
     */
    _evaluateSplines(t) {
        return this.splines.map(ms => ({
            mode: ms.mode,
            R: ms.R.evaluate(t),
            L: ms.L.evaluate(t),
            G: ms.G.evaluate(t),
            C: ms.C.evaluate(t),
            ...Object.fromEntries([...AUX_KEYS, ...Z_KEYS].map(k => [k, ms[k] ? ms[k].evaluate(t) : 0]))
        }));
    }

    /**
     * Compute max relative error between exact and interpolated RLGC.
     * @param {Array} exact - [{mode, R, L, G, C}]
     * @param {Array} interpolated - [{mode, R, L, G, C}]
     * @returns {number} - Maximum relative error across all components and modes
     */
    _computeError(exact, interpolated) {
        let maxErr = 0;
        for (let mi = 0; mi < exact.length; mi++) {
            for (const key of ['R', 'L', 'G', 'C']) {
                const ex = exact[mi][key];
                const interp = interpolated[mi][key];
                // Floor prevents division by near-zero
                const floor = key === 'G' ? 1e-6 : 1e-12;
                const denom = Math.max(Math.abs(ex), floor);
                const err = Math.abs(ex - interp) / denom;
                if (err > maxErr) maxErr = err;
            }
        }
        return maxErr;
    }

    /**
     * Run the adaptive interpolating sweep.
     * @param {number} fMin - Minimum frequency in Hz (must be > 0)
     * @param {number} fMax - Maximum frequency in Hz
     * @param {object} [callbacks]
     * @param {function} [callbacks.onProgress] - Called with progress info:
     *   {phase:'initial'|'refine', iteration, totalSamples, maxError, tolerance,
     *    maxIterations, pointsComputed, initialPoints, midpointsDone, midpointsTotal, final}.
     *   maxError is Infinity during the initial phase; during refinement it is the
     *   running max until final:true, when it is the iteration's finalized error.
     * @param {function} [callbacks.shouldStop] - Returns true to abort
     * @param {number} [callbacks.sweepFmax] - Skin-band sizing frequency when above fMax
     *   (a sweep extending an earlier one keeps its skin mesh)
     * @returns {number} - Number of exact solves performed
     */
    async run(fMin, fMax, callbacks = {}) {
        const { onProgress, shouldStop } = callbacks;
        // Sweep-max hint for the triangular backend (see solve_sweep): sizes the
        // MQS skin band for the whole sweep so every sample reuses one skin mesh.
        this.solver._sweepFmax = Math.max(fMax, callbacks.sweepFmax || 0);
        const tMin = Math.log10(fMin);
        const tMax = Math.log10(fMax);

        // Step 1: Initial geometrically spaced points. The default count scales
        // with the sweep's decade span: with the log-space R/G splines the fit
        // converges at ~2.5 samples/decade for smooth quasi-TEM RLGC curves-
        // The first refinement iteration still verifies every interval
        // midpoint, an under-sampled feature fails its midpoint check and gets
        // refined, so the error control is unchanged. Capped at 
        // 12 so wide (4+ decade) sweeps don't get more expensive.
        const defaultInit = Math.min(12, Math.max(6, 1 + Math.ceil(2.5 * (tMax - tMin))));
        const nInit = Math.min(this.initialPoints ?? defaultInit, this.maxPoints);
        const initialTs = [];
        for (let i = 0; i < nInit; i++) {
            initialTs.push(tMin + (tMax - tMin) * i / (nInit - 1));
        }

        // Compute exact RLGC at initial points. Each of these is a full exact
        // solve (potentially slow for the full-wave backend), so report progress
        // after every one — otherwise the bar sits still through the whole
        // initial phase.
        for (let i = 0; i < initialTs.length; i++) {
            if (shouldStop && shouldStop()) return this.samplePoints.size;
            const freq = Math.pow(10, initialTs[i]);
            await this._computeExact(freq, initialTs[i]);
            if (onProgress) {
                onProgress({
                    phase: 'initial',
                    iteration: 0,
                    pointsComputed: i + 1,
                    initialPoints: initialTs.length,
                    totalSamples: this.samplePoints.size,
                    maxError: Infinity,
                    tolerance: this.tolerance,
                    maxIterations: this.maxIterations,
                });
            }
            await new Promise(resolve => setTimeout(resolve, 0)); // Yield to UI
        }

        // Step 2: Adaptive refinement with selective midpoint computation
        // Track which intervals need testing. Initially all intervals are untested.
        // After each iteration, only subdivisions of failed intervals are retested.
        let intervalsToTest = null; // null means "test all"

        for (let iter = 0; iter < this.maxIterations; iter++) {
            if (shouldStop && shouldStop()) break;

            // Build splines from current points
            this._buildSplines();

            // Get sorted sample log-frequencies
            const sortedTs = [...this.samplePoints.keys()].sort((a, b) => a - b);

            // Determine which midpoints to compute
            const midpointsToCompute = [];
            if (intervalsToTest === null) {
                // First iteration: test all intervals
                for (let i = 0; i < sortedTs.length - 1; i++) {
                    midpointsToCompute.push((sortedTs[i] + sortedTs[i + 1]) / 2);
                }
            } else {
                // Subsequent iterations: only test sub-intervals of previously failed intervals
                for (const [tLo, tHi] of intervalsToTest) {
                    // Find the sample points within [tLo, tHi] and compute midpoints
                    // of the sub-intervals created by the previous insertion
                    const subPoints = sortedTs.filter(t => t >= tLo - 1e-15 && t <= tHi + 1e-15);
                    for (let i = 0; i < subPoints.length - 1; i++) {
                        const tMid = (subPoints[i] + subPoints[i + 1]) / 2;
                        if (!this.samplePoints.has(tMid)) {
                            midpointsToCompute.push(tMid);
                        }
                    }
                }
            }

            if (midpointsToCompute.length === 0) break;

            // Compute exact RLGC at needed midpoints and check against current spline
            let maxError = 0;
            const failedIntervals = [];
            const nMidpoints = midpointsToCompute.length;

            for (let mp = 0; mp < midpointsToCompute.length; mp++) {
                const tMid = midpointsToCompute[mp];
                if (shouldStop && shouldStop()) return this.samplePoints.size;
                // Enforce the safety cap DURING the loop, not just between iterations:
                // an iteration starting below the cap can otherwise queue hundreds of
                // midpoints and blow past maxPoints (e.g. 293 solves for a 200 cap).
                if (this.samplePoints.size >= this.maxPoints) break;

                // Evaluate interpolated value BEFORE computing exact (using current spline)
                const interpolated = this._evaluateSplines(tMid);

                // Compute exact
                const freq = Math.pow(10, tMid);
                await this._computeExact(freq, tMid);
                await new Promise(resolve => setTimeout(resolve, 0)); // Yield to UI

                const exact = this.samplePoints.get(tMid);
                const err = this._computeError(exact, interpolated);
                if (err > maxError) maxError = err;

                // Per-midpoint progress: keeps the bar and sample count moving during
                // a long iteration. maxError here is the running max so far this
                // iteration (not yet finalized), hence final: false.
                if (onProgress) {
                    onProgress({
                        phase: 'refine',
                        iteration: iter + 1,
                        totalSamples: this.samplePoints.size,
                        maxError,
                        tolerance: this.tolerance,
                        maxIterations: this.maxIterations,
                        midpointsDone: mp + 1,
                        midpointsTotal: nMidpoints,
                        final: false,
                    });
                }

                if (err > this.tolerance) {
                    // Find the interval boundaries around this midpoint
                    const sortedNow = [...this.samplePoints.keys()].sort((a, b) => a - b);
                    // Binary search for tMid in the sorted array
                    let idx = -1;
                    for (let j = 0; j < sortedNow.length; j++) {
                        if (Math.abs(sortedNow[j] - tMid) < 1e-15) { idx = j; break; }
                    }
                    if (idx > 0 && idx < sortedNow.length - 1) {
                        failedIntervals.push([sortedNow[idx - 1], sortedNow[idx + 1]]);
                    }
                }
            }

            if (onProgress) {
                // Finalized error for this iteration (max over all its midpoints).
                onProgress({
                    phase: 'refine',
                    iteration: iter + 1,
                    totalSamples: this.samplePoints.size,
                    maxError,
                    tolerance: this.tolerance,
                    maxIterations: this.maxIterations,
                    midpointsDone: nMidpoints,
                    midpointsTotal: nMidpoints,
                    final: true,
                });
            }

            // Check convergence
            if (failedIntervals.length === 0) break;

            // Safety cap
            if (this.samplePoints.size >= this.maxPoints) break;

            intervalsToTest = failedIntervals;
        }

        // Build final splines
        this._buildSplines();
        return this.samplePoints.size;
    }

    /**
     * Evaluate interpolated RLGC at an array of frequencies and build
     * results in the same format as the discrete sweep.
     *
     * @param {number[]} frequencies - Output frequencies in Hz
     * @returns {Array<{freq: number, result: object}>} - Same format as frequencySweepResults
     */
    buildResults(frequencies) {
        if (!this.splines) {
            throw new Error('Must call run() before buildResults()');
        }

        const results = [];
        const solver = this.solver;

        for (const freq of frequencies) {
            const t = Math.log10(freq);
            const interpolatedModes = this._evaluateSplines(t);

            // Build a full result object matching computeAtFrequency output
            const modeResults = interpolatedModes.map(im => {
                const { R, L, G, C } = im;
                const omega = 2 * Math.PI * freq;
                const zDefs = Object.keys(Z0_DEFINITIONS).filter(d => im[`z_${d}`] > 0);
                const zf = zDefs.length ? Object.fromEntries(zDefs.map(d => [d, im[`z_${d}`]])) : null;

                // Compute derived quantities from RLGC (same formulas as field_solver.js rlgc())
                // Note: freq=0 is excluded by the useInterpolation guard (fMin > 0)
                // Static Z0 = 1/(c sqrt(C C0)) = sqrt(L_external / C): the discrete solve's
                // convention, which differs from Re(Zc) by tens of percent below the skin
                // regime and by the internal-inductance share above it.
                const L_external = (this._lExt && this._lExt.get(im.mode)) ?? L;
                const L_internal = Math.max(0, L - L_external);
                const Z0 = Math.sqrt(L_external / C);
                const Z_num = new Complex(R, omega * L);
                const Z_den = new Complex(G, omega * C);
                const Zc = Z_num.div(Z_den).sqrt();

                // gamma = sqrt((R+jwL)(G+jwC)), eps_eff = (beta/k0)^2
                const gamma = Z_num.mul(Z_den).sqrt();
                const beta = gamma.im;
                const k0 = omega / 299792458.0;
                const eps_eff = (beta / k0) * (beta / k0);

                // The exact attenuation Re(gamma), split between conductor and dielectric
                // as the solves do (lineAttenuation), in dB/m.
                const att = lineAttenuation(R, L, G, C, omega, L_external);
                const alpha_c = 8.686 * att.alpha_c, alpha_d = 8.686 * att.alpha_d;
                const alpha_total = alpha_c + alpha_d;

                return {
                    mode: im.mode,
                    Z0,
                    eps_eff,
                    C, C0: C, // C0 not meaningful for interpolated; use C as placeholder
                    RLGC: { R, L, G, C,
                        ...((im.aR || im.aL) ? { dR: im.aR * R, dL: im.aL * L } : {}),
                        ...(im.aGm0 ? { Gm: [0, 1, 2].map(k => im[`aGm${k}`] * G) } : {}),
                        ...(im.aRm0 ? { Rm: [0, 1, 2].map(k => im[`aRm${k}`] * R), Lim: [0, 1, 2].map(k => im[`aLm${k}`] * L) } : {}) },
                    Zc,
                    alpha_c, alpha_d, alpha_total,
                    L_internal,
                    L_external,
                    ...(zf ? { z0_factors: zf, z0_definition: 'static' } : {})
                };
            });

            const result = { modes: modeResults };

            if (solver.is_differential) {
                const odd = modeResults.find(m => m.mode === 'odd');
                const even = modeResults.find(m => m.mode === 'even');
                if (odd && even) {
                    result.Z_diff = 2 * odd.Z0;
                    result.Z_common = even.Z0 / 2;
                    // Mirror FieldSolver2D._build_results: the physical 2×2 RLGC (from the
                    // interpolated per-mode scalars) and, for an asymmetric pair, the
                    // physMatrix that routes exports/plots onto the MTL 4-port path.
                    const phys = this._physAt(t);
                    result.RLGC_matrix = buildPhysicalRLGC(odd.RLGC, even.RLGC, phys);
                    if (phys) result.physMatrix = phys;
                }
            }
            applyZ0Definition(result, solver.z0_definition || Z0_DEFAULT);

            results.push({ freq, result });
        }

        return results;
    }
}

/**
 * Interpolating sweep of a solver that brings its own frequency model.
 *
 * The RLGC of some media cannot be splined (a waveguide's C crosses zero at cutoff and
 * nothing is defined below it), but all of it follows in closed form from a few smooth
 * quantities. solver.sweepModel() returns
 *   range(fMin, fMax)   -> [lo, hi], the frequencies to sample between, or null when no
 *                          output point needs a sample
 *   sample(result)      -> { key: value }, the smooth quantities of an exact solve
 *   evaluate(f, values) -> the result at f from interpolated quantities (synchronous,
 *                          values null when nothing was sampled)
 *   axis(f)             -> optional spline abscissa, increasing in f, in which the
 *                          quantities are closest to straight lines (default log10 f)
 * Sampling, refinement and the error test are those of InterpolatingSweep, on the
 * model's quantities.
 */
class ModelSweep extends InterpolatingSweep {
    constructor(solver, cachedResults, options = {}) {
        super(solver, cachedResults, options);
        this.model = solver.sweepModel();
        this.sampleWarnings = [];
        this.tRange = null;
    }

    _addSample(freq, tKey, result) {
        if (result && result.warnings) this.sampleWarnings.push(...result.warnings);
        this.samplePoints.set(tKey ?? Math.log10(freq), this.model.sample(result));
        return result;
    }

    _buildSplines() {
        const entries = [...this.samplePoints.entries()].sort((a, b) => a[0] - b[0]);
        const ts = entries.map(e => e[0]);
        const xs = ts.map(t => this._axis(t));
        this.splines = {};
        for (const key of Object.keys(entries[0][1])) {
            const v = entries.map(e => e[1][key]);
            this.splines[key] = ts.length > 1 ? new CubicSpline(xs, v) : { evaluate: () => v[0] };
        }
        this.tRange = [ts[0], ts[ts.length - 1]];
    }

    // Spline abscissa of the sample at log-frequency t.
    _axis(t) {
        return this.model.axis ? this.model.axis(Math.pow(10, t)) : t;
    }

    // Outside the sampled range the end value is held.
    _evaluateSplines(t) {
        const x = this._axis(Math.min(this.tRange[1], Math.max(this.tRange[0], t)));
        return Object.fromEntries(Object.entries(this.splines).map(([k, sp]) => [k, sp.evaluate(x)]));
    }

    _computeError(exact, interpolated) {
        let maxErr = 0;
        for (const key of Object.keys(exact)) {
            const err = Math.abs(exact[key] - interpolated[key]) / Math.max(Math.abs(exact[key]), 1e-300);
            if (err > maxErr) maxErr = err;
        }
        return maxErr;
    }

    async run(fMin, fMax, callbacks = {}) {
        const r = this.model.range(fMin, fMax);
        if (!r) return 0;
        if (r[1] > r[0]) return super.run(r[0], r[1], callbacks);
        await this._computeExact(r[1]);
        this._buildSplines();
        return this.samplePoints.size;
    }

    buildResults(frequencies) {
        const warnings = [...this.sampleWarnings];
        const results = frequencies.map(freq => {
            const values = this.splines ? this._evaluateSplines(Math.log10(freq)) : null;
            this.solver.freq = freq;
            const result = this.model.evaluate(freq, values);
            if (result && result.warnings) warnings.push(...result.warnings);
            return { freq, result };
        });
        this.warnings = warnings.length ? warnings : null;
        return results;
    }
}

// The interpolating sweep for a solver: its own frequency model when it has one.
function createInterpolatingSweep(solver, cachedResults, options = {}) {
    return typeof solver.sweepModel === 'function'
        ? new ModelSweep(solver, cachedResults, options)
        : new InterpolatingSweep(solver, cachedResults, options);
}

export { CubicSpline, InterpolatingSweep, ModelSweep, createInterpolatingSweep };
