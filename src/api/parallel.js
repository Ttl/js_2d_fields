// mapParallel: a function over a list of items on worker threads (Node).
//
// A solve blocks its thread, so many independent solves (a parameter grid, random
// geometries) run in parallel only on separate threads. Each worker imports the module
// that holds the function and its own WASM solvers. Items go out one at a time, the
// next to whichever worker finishes first. A worker that dies mid-item (WASM abort, out
// of memory) is replaced and the item gets an error result.
//
// This file is also the worker script.

// The evaluator of a worker: fn(item, index, context) from the given module.
async function workerMain(wt) {
    const { module, exportName, context } = wt.workerData;
    let fn;
    try {
        const mod = await import(module);
        fn = mod[exportName];
        if (typeof fn !== 'function') throw new TypeError(`${module} has no function export "${exportName}".`);
    } catch (e) {
        wt.parentPort.postMessage({ fatal: (e && e.stack) || String(e) });
        return;
    }
    wt.parentPort.on('message', async ({ index, item }) => {
        try {
            wt.parentPort.postMessage({ index, value: await fn(item, index, context) });
        } catch (e) {
            wt.parentPort.postMessage({ index, error: { name: e && e.name, message: (e && e.message) || String(e), stack: e && e.stack,
                messages: e && e.messages } });
        }
    });
    wt.parentPort.postMessage({ ready: true });
}

/**
 * Runs `module`'s function over `items` on worker threads.
 *   module       file URL or absolute path of an ES module (new URL('./eval.mjs', import.meta.url))
 *   exportName   the function in it, called as fn(item, index, context) ('default')
 *   context      a value every call receives (structured-cloneable)
 *   jobs         worker threads (cpus - 2, at most one per 2 GB of memory)
 *   onResult     called with (result, index) as each item finishes, in completion order
 * Returns one entry per item, in item order: { value } or { error } with the error's
 * name, message, stack and, for an InvalidGeometryError, messages. Items and values
 * cross threads by structured clone: plain data and typed arrays, no functions.
 */
export async function mapParallel(items, module, { exportName = 'default', context = null, jobs = null, onResult = null } = {}) {
    const { Worker } = await import('node:worker_threads');
    const os = await import('node:os');
    const { pathToFileURL } = await import('node:url');
    const href = module instanceof URL ? module.href : /^[a-z]+:\/\//i.test(module) ? module : pathToFileURL(module).href;
    const auto = Math.max(1, Math.min(os.cpus().length - 2, Math.floor(os.totalmem() / 2 ** 31)));
    const n = Math.max(1, Math.min(jobs || auto, items.length));
    const results = new Array(items.length);
    if (!items.length) return results;

    return new Promise((resolve, reject) => {
        let next = 0, live = 0, failed = false;
        const record = (index, r) => { results[index] = r; if (onResult) onResult(r, index); };
        const fail = (err) => { if (!failed) { failed = true; reject(err); } };
        const spawn = () => {
            const w = new Worker(new URL(import.meta.url), { workerData: { mapParallel: true, module: href, exportName, context } });
            let current = null, ready = false;
            live++;
            const feed = () => {
                if (!failed && next < items.length) { current = next++; w.postMessage({ index: current, item: items[current] }); }
                else { current = null; w.terminate(); }
            };
            w.on('message', (m) => {
                if (m.fatal) { fail(new Error(`mapParallel worker could not start:\n${m.fatal}`)); w.terminate(); return; }
                if (m.ready) { ready = true; feed(); return; }
                current = null;
                record(m.index, m.error ? { error: m.error } : { value: m.value });
                feed();
            });
            w.on('error', (e) => {
                if (current === null) return;
                const index = current;
                current = null;
                record(index, { error: { name: 'WorkerError', message: `worker died: ${(e && e.message) || e}` } });
            });
            w.on('exit', (code) => {
                live--;
                if (failed) return;
                // A worker that never came up would fail again: stop instead of respawning.
                if (!ready) { fail(new Error(`mapParallel worker failed to start (exit ${code}).`)); return; }
                if (current !== null) record(current, { error: { name: 'WorkerError', message: `worker exited with code ${code}` } });
                if (next < items.length) spawn();
                else if (live === 0) resolve(results);
            });
        };
        for (let k = 0; k < n; k++) spawn();
    });
}

// Worker side.
if (typeof process !== 'undefined' && process.versions && process.versions.node) {
    const wt = await import('node:worker_threads');
    if (!wt.isMainThread && wt.workerData && wt.workerData.mapParallel) workerMain(wt);
}
