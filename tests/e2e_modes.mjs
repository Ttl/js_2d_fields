// Browser end-to-end for the Modes tab: load the app, open the Modes tab, solve the
// eigenmodes, confirm the mode list + field plot render, and clicking a mode replots —
// all with no console errors.
import { launch, URL, printErrors, finish } from './e2e_helpers.mjs';

const { browser, page, errors } = await launch();

await page.goto(URL, { waitUntil: 'networkidle' });
console.log('page loaded');

// Open the Modes tab
await page.click('.tab-button[data-tab="modes"]');
const tabVisible = await page.$eval('#tab-modes', el => el.classList.contains('active'));
console.log('modes tab active:', tabVisible);

await page.evaluate(() => {
    // Start equal to Stop: a single-frequency solve.
    document.getElementById('modes-sweep-start').value = '20 GHz';
    document.getElementById('modes-sweep-stop').value = '20 GHz';
    document.getElementById('modes-nev').value = '5';
});

await page.click('#btn-solve-modes');
console.log('clicked Solve Modes — waiting for the mode list...');

let ok = false;
try {
    await page.waitForFunction(() => document.querySelectorAll('#modes-list tr[data-idx]').length > 0,
        { timeout: 120000 });
    ok = true;
} catch { ok = false; }

await page.waitForTimeout(2000);

const nRows = await page.$$eval('#modes-list tr[data-idx]', els => els.length);
const status = await page.$eval('#modes-status', el => el.textContent).catch(() => '');
const hasPlot = await page.$$eval('#modes-plot.js-plotly-plot, #modes-plot .plotly', els => els.length);
const nSelected = await page.$$eval('#modes-list tr.selected', els => els.length);
console.log('mode rows:', nRows);
console.log('status:', status);
console.log('plotly plot in modes-plot:', hasPlot);
console.log('auto-selected rows:', nSelected);

// Click the last row and confirm the selection moves (replot path runs).
let clickOk = false;
if (nRows > 1) {
    await page.click('#modes-list tr[data-idx="' + (nRows - 1) + '"]');
    await page.waitForTimeout(1000);
    clickOk = await page.$eval('#modes-list tr[data-idx="' + (nRows - 1) + '"]',
        el => el.classList.contains('selected'));
}
console.log('clicking a mode selects it:', clickOk);

// A row clicked right before a new modes solve: its field fetch still runs against the
// old solve and must not end up in the new solve's cache. The new solve is of a wider
// trace, so a stale field shows as a mesh different from the other rows'.
let cacheOk = nRows < 3;
if (nRows >= 3) {
    await page.evaluate(() => {
        document.getElementById('inp_w').value = '0.6 mm';
        document.querySelector('#modes-list tr[data-idx="1"]').click();
        document.getElementById('btn-solve-modes').click();
    });
    await page.waitForFunction(() => !document.getElementById('btn-solve-modes').disabled
        && document.querySelectorAll('#modes-list tr[data-idx]').length >= 3, null, { timeout: 120000 });
    const meshOf = async idx => {
        await page.click(`#modes-list tr[data-idx="${idx}"]`);
        await page.waitForTimeout(1000);
        return page.evaluate(() => {
            const m = document.getElementById('modes-plot')._modesMesh;
            return m ? m.blocks[0].tris.length / 6 : -1;
        });
    };
    const n1 = await meshOf(1), n2 = await meshOf(2);
    cacheOk = n1 > 0 && n1 === n2;
    console.log(`row clicked before a new solve shows the new solve's field: ${cacheOk} (${n1} vs ${n2} triangles)`);
}

// Sweep: the dispersion plot appears, and a click on it lists another frequency
// without a new solve.
let sweepOk = false, csvOk = false;
await page.evaluate(() => {
    document.getElementById('modes-sweep-start').value = '5 GHz';
    document.getElementById('modes-sweep-stop').value = '60 GHz';
    document.getElementById('modes-sweep-points').value = '23';
    document.getElementById('modes-freq').value = '60 GHz';
    document.getElementById('btn-solve-modes').click();
});
try {
    await page.waitForFunction(() => document.getElementById('btn-solve-modes').textContent === 'Solve Modes'
        && (document.getElementById('modes-sweep-plot').data || []).length > 0, null, { timeout: 180000 });
    await page.waitForTimeout(1500);
    const before = await page.evaluate(() => ({
        curves: document.getElementById('modes-sweep-plot').data.length,
        rows: document.querySelectorAll('#modes-list tr[data-idx]').length,
        eps: document.querySelector('#modes-list tr.selected td:nth-child(3)')?.textContent,
    }));
    // The plot switches to the attenuation of the modes, which the list shows too.
    const att = await page.evaluate(() => {
        const sel = document.getElementById('modes-sweep-quantity');
        const plot = q => { sel.value = q; sel.dispatchEvent(new Event('change')); return document.getElementById('modes-sweep-plot').data.some(t => t.y.some(v => v > 0)); };
        const out = { total: plot('alpha_total'), cond: plot('alpha_c'), diel: plot('alpha_d'),
            cells: [5, 6].map(n => document.querySelector(`#modes-list tr.selected td:nth-child(${n})`)?.textContent) };
        plot('eps');
        return out;
    });
    console.log('attenuation:', JSON.stringify(att));
    // Freeze keeps the curves as faint copies under the active ones, Unfreeze drops them.
    const frz = await page.evaluate(() => {
        const btn = document.getElementById('modes-freeze-btn');
        const plot = document.getElementById('modes-sweep-plot');
        btn.click();
        const on = { n: plot.data.length, faint: plot.data.filter(t => t.hoverinfo === 'skip').length, text: btn.textContent,
            sameColor: plot.data[0].line.color === plot.data[plot.data.length / 2].line.color };
        btn.click();
        return { on, off: plot.data.length, text: btn.textContent };
    });
    console.log('freeze:', JSON.stringify(frz));
    const freezeOk = frz.on.n === 2 * before.curves && frz.on.faint === before.curves && frz.on.sameColor
        && frz.on.text === 'Unfreeze' && frz.off === before.curves && frz.text === 'Freeze';
    // A click on a row of the list (a real click: the sweep plot above must not cover
    // the list) shows that mode and makes its curve stand out.
    const last = before.rows - 1;
    await page.click(`#modes-list tr[data-idx="${last}"]`, { timeout: 5000 });
    await page.waitForTimeout(1500);
    const rowClick = await page.evaluate((k) => {
        const plot = document.getElementById('modes-sweep-plot');
        const wide = plot.data.filter(t => t.line.width > 2).length;
        return { selected: document.querySelector('#modes-list tr.selected')?.dataset.idx === String(k), wide,
            title: document.getElementById('modes-plot').layout?.title?.text || '',
            inside: plot.querySelector('.svg-container').getBoundingClientRect().bottom <= plot.getBoundingClientRect().bottom + 1 };
    }, last);
    console.log('row click:', JSON.stringify(rowClick));
    // Export CSV: one row per sweep frequency, three columns per curve.
    // The file is a Blob handed to a download link: keep the Blob and read it here.
    const csv = await page.evaluate(async () => {
        let blob = null;
        const create = URL.createObjectURL;
        URL.createObjectURL = b => { blob = b; return create.call(URL, b); };
        try { document.getElementById('btn-export-modes').click(); } finally { URL.createObjectURL = create; }
        return { lines: blob ? (await blob.text()).trim().split('\n').map(l => l.split(',')) : [] };
    });
    csvOk = csv.lines.length === 24 && csv.lines[0][0] === 'Freq_Hz'
        && csv.lines[0].length === 1 + 3 * before.curves && /^mode0.*_eps_eff$/.test(csv.lines[0][1])
        && Number(csv.lines[1][0]) === 5e9 && Number(csv.lines[23][0]) === 60e9
        && csv.lines.slice(1).every(l => l.length === csv.lines[0].length) && csv.lines.slice(1).some(l => Number(l[1]) > 1 && Number(l[2]) > 0);
    console.log('sweep csv:', csv.lines[0].join(','), '|', csv.lines[23].join(','), csvOk);
    const rowOk = rowClick.selected && rowClick.wide === 1 && rowClick.inside && rowClick.title.startsWith(`Mode ${last} `);
    await page.evaluate(() => {
        const el = document.getElementById('modes-freq');
        el.value = '10 GHz';
        el.dispatchEvent(new Event('change', { bubbles: true }));
    });
    await page.waitForFunction(() => /^10 GHz/.test(document.getElementById('modes-status').textContent.split(' at ')[1] || ''), null, { timeout: 20000 });
    await page.waitForTimeout(1500);
    const after = await page.evaluate(() => ({
        rows: document.querySelectorAll('#modes-list tr[data-idx]').length,
        eps: document.querySelector('#modes-list tr.selected td:nth-child(3)')?.textContent,
        mesh: !!document.getElementById('modes-plot')._modesMesh,
    }));
    console.log('sweep:', JSON.stringify(before), '-> 10 GHz', JSON.stringify(after));
    sweepOk = rowOk && csvOk && freezeOk && before.curves >= 1 && before.rows >= 1 && after.rows >= 1 && after.mesh && before.eps !== after.eps
        && att.total && att.cond && att.diel && att.cells.every(c => parseFloat(c) > 0);
} catch (e) { console.log('sweep failed:', e.message); }
console.log('mode sweep plots and lists a clicked frequency:', sweepOk);

// Show at reads the frequency of the listed point: an entry between two points snaps
// to the nearest, one that is no frequency goes back to the listed one.
const snap = await page.evaluate(() => {
    const el = document.getElementById('modes-freq');
    const enter = v => { el.value = v; el.dispatchEvent(new Event('change', { bubbles: true })); return el.value; };
    return [enter('10.9 GHz'), enter('abc')];
});
const snapOk = snap.every(v => v === '10 GHz');
console.log('show at snaps to the listed point:', snapOk, JSON.stringify(snap));

// Stop: the button reads Stop during a solve and ends a sweep under way, which then
// leaves no result.
let stopOk = false;
await page.evaluate(() => {
    document.getElementById('modes-sweep-start').value = '1 GHz';
    document.getElementById('modes-sweep-stop').value = '250 GHz';
    document.getElementById('modes-sweep-points').value = '201';
    document.getElementById('modes-nev').value = '12';
    document.getElementById('btn-solve-modes').click();
});
try {
    await page.waitForFunction(() => document.getElementById('btn-solve-modes').textContent === 'Stop'
        && /^Sweeping.*full solves, \d+\/201 points settled/.test(document.getElementById('modes-status').textContent), null, { timeout: 180000 });
    const during = await page.evaluate(() => document.getElementById('modes-status').textContent);
    await page.click('#btn-solve-modes');
    await page.waitForFunction(() => document.getElementById('modes-status').textContent === 'Stopped.', null, { timeout: 30000 });
    const st = await page.evaluate(() => ({
        button: document.getElementById('btn-solve-modes').textContent,
        enabled: !document.getElementById('btn-solve-modes').disabled,
        rows: document.querySelectorAll('#modes-list tr[data-idx]').length,
        plot: document.getElementById('modes-sweep-plot').style.display,
    }));
    console.log('stop:', during, '->', JSON.stringify(st));
    stopOk = st.button === 'Solve Modes' && st.enabled && st.rows === 0 && st.plot === 'none';
} catch (e) { console.log('stop failed:', e.message); }
console.log('a running sweep stops:', stopOk);

printErrors(errors);
await finish(browser, ok && nRows > 0 && hasPlot >= 1 && nSelected === 1 && (nRows <= 1 || clickOk) && cacheOk && sweepOk && snapOk && stopOk && errors.length === 0);
