// How a frequency sweep and a time-domain line model are made from a converged mesh
// solve. Shared by the app's solve worker and the package entry point, which differ
// only in what they do with progress and partial results.
import { InterpolatingSweep, createInterpolatingSweep } from '../interpolating_sweep.js';
import { channelLowFreq, logGrid } from '../eye/channel_grid.js';

// Whether a frequency list is swept by interpolation between exact solves.
export function interpolates(solver, frequencies, wanted) {
    const nz = frequencies.filter(f => f > 0);
    return !!wanted && solver.allow_interp_sweep !== false && nz.length > 1 && Math.max(...nz) > Math.min(...nz);
}

/**
 * Sweep rows { freq, result } of `frequencies` on the mesh of `cached`.
 * Interpolating: the DC row (when 0 is in the list) is solved on its own, the rest come
 * from an interpolant refined to `tolerance`. Discrete: every frequency is solved,
 * except those in `have` (rows the caller already holds, the mesh solve's own).
 * Callbacks: onDc(result), onInterp(info, sweep) per interpolation step, onPoint(row,
 * index) per discrete solve, shouldStop() polled between solves.
 * Returns { rows (sorted), sweep, dc, range, solves, warnings, stopped, interpolated }.
 * A stopped interpolating sweep returns only the rows it had before the sweep, and no
 * range.
 */
export async function runFrequencySweep(solver, cached, frequencies, { interpolate = true, tolerance = 0.005, have = [],
    shouldStop = null, onDc = null, onInterp = null, onPoint = null, onStart = null } = {}) {
    const stopped = () => !!(shouldStop && shouldStop());
    const nz = frequencies.filter(f => f > 0);
    const fMax = Math.max(...nz), fMin = nz.length ? Math.min(...nz) : 0;
    const interpolated = interpolates(solver, frequencies, interpolate);
    let rows = have.slice(), solves = 0;
    const warnings = [];
    if (interpolated) {
        let dc = null;
        if (frequencies.includes(0)) {
            // Its notes (the ground-spreading one, which only the lowest frequencies
            // get) reach the caller like a discrete sweep's.
            const r = await solver.computeAtFrequency(0, cached);
            dc = { freq: 0, result: r };
            solves++;
            if (r && r.warnings) warnings.push(...r.warnings);
            if (onDc) onDc(r);
        }
        const sweep = createInterpolatingSweep(solver, cached, { tolerance });
        if (onStart) onStart({ interpolated, sweep, dc });
        const n = await sweep.run(fMin, fMax, { onProgress: onInterp ? (info) => onInterp(info, sweep, dc) : undefined, shouldStop });
        if (sweep.warnings) warnings.push(...sweep.warnings);
        if (stopped()) {
            if (dc) rows.push(dc);
            rows.sort((a, b) => a.freq - b.freq);
            return { rows, sweep, dc, range: null, solves: solves + n, warnings, stopped: true, interpolated };
        }
        const built = sweep.buildResults(nz);
        rows = dc ? [dc, ...built] : built;
        rows.sort((a, b) => a.freq - b.freq);
        return { rows, sweep, dc, range: [fMin, fMax], solves: solves + n, warnings, stopped: false, interpolated };
    }
    if (onStart) onStart({ interpolated, sweep: null, dc: null });
    const held = new Set(have.map(r => r.freq));
    let wasStopped = false;
    for (let i = 0; i < frequencies.length; i++) {
        const freq = frequencies[i];
        if (held.has(freq)) continue;
        // A turn of the event loop, so a pending stop request is delivered: nothing in
        // a solve yields on its own.
        await new Promise(r => setTimeout(r, 0));
        if (stopped()) { wasStopped = true; break; }
        const result = await solver.computeAtFrequency(freq, cached);
        solves++;
        if (result && result.warnings) warnings.push(...result.warnings);
        const row = { freq, result };
        rows.push(row);
        if (onPoint) onPoint(row, i, rows);
    }
    rows.sort((a, b) => a.freq - b.freq);
    return { rows, sweep: null, dc: rows.find(r => r.freq === 0) || null, range: null, solves, warnings,
        stopped: wasStopped || stopped(), interpolated };
}

// Points per decade of the line model table.
export const CHANNEL_TABLE_PER_DECADE = 40;

/**
 * The line model of the time-domain simulation on the mesh of `cached`: sweep rows
 * from DC to fNeed, the band from the lowest frequency the line length calls for
 * interpolated to `tolerance` and tabulated on a log grid.
 * Returns { rows, fLow, solves, warnings, stopped }.
 */
export async function runChannelSweep(solver, cached, { fNeed, length, tolerance = 0.005, shouldStop = null, onProgress = null }) {
    const warnings = [];
    const dc = await solver.computeAtFrequency(0, cached);
    if (dc && dc.warnings) warnings.push(...dc.warnings);
    const fLow = channelLowFreq(fNeed, length);
    const sweep = new InterpolatingSweep(solver, cached, { tolerance });
    const n = await sweep.run(fLow, fNeed, { onProgress: onProgress || undefined, shouldStop });
    if (shouldStop && shouldStop()) return { rows: null, fLow, solves: n + 1, warnings, stopped: true };
    if (sweep.warnings) warnings.push(...sweep.warnings);
    const rows = [{ freq: 0, result: dc }, ...sweep.buildResults(logGrid(fLow, fNeed, CHANNEL_TABLE_PER_DECADE))];
    return { rows, fLow, solves: n + 1, warnings, stopped: false };
}
