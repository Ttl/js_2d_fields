// Browser end-to-end: the rectangular waveguide media type through the real UI.
//
// This type touches more UI wiring than any other addition — the Solver dropdown lock, the
// S-parameter reference swap, the plating-face hiding, the
// missing "Potential" view — and none of it is reachable from the node tests. It also
// exercises the two behaviours that only show up in a sweep across cutoff: NaN gaps in the
// Results traces, and below-cutoff points dropped from the S-parameters.
//
// Needs the dev server on localhost:8731 (see tests/run.mjs e2e tier).
import { launch, URL } from './e2e_helpers.mjs';
import { check, done } from './helpers.js';

// The copy-link round-trip below reads the URL the button builds from window.__copiedURL.
const { browser, page, errors } = await launch({ clipboard: '__copiedURL' });

await page.goto(URL, { waitUntil: 'networkidle' });
await page.selectOption('#tl_type', 'rect_waveguide');
await page.waitForTimeout(200);

// ---- the type switch reconfigures the sidebar ----
const ui = await page.evaluate(() => ({
    backend: document.getElementById('mesh_backend').value,
    rectDisabled: document.querySelector('#mesh_backend option[value="rectilinear"]').disabled,
    wgVisible: document.getElementById('wg-params').style.display,
    msVisible: document.getElementById('microstrip-params').style.display,
    interpChecked: document.getElementById('chk_interp_sweep').checked,
    interpDisabled: document.getElementById('chk_interp_sweep').disabled,
    tolGroup: document.getElementById('interp-tolerance-group').style.display,
    zRefBox: document.getElementById('sparam-z-ref-label').style.display,
    zRefModal: document.getElementById('sparam-z-ref-modal').style.display,
    platingFaces: document.querySelector('#plating-params .control-group:has(#chk_plating_top)').style.display,
    sweepOpts: [...document.getElementById('sweep-x-selector').options].map(o => o.value),
}));
check('solver locks to full-wave', ui.backend === 'fullwave_mqs' && ui.rectDisabled === true);
check('waveguide params replace the microstrip block',
    ui.wgVisible === 'block' && ui.msVisible === 'none');
check('interpolating sweep stays available',
    ui.interpChecked === true && ui.interpDisabled === false && ui.tolGroup !== 'none');
check('S-parameter reference shows the modal label, not the box',
    ui.zRefBox === 'none' && ui.zRefModal !== 'none');
check('per-face plating selection is hidden (one continuous wall)', ui.platingFaces === 'none');
check('sweep parameters are the waveguide set + roughness',
    ui.sweepOpts.join(',') === 'rq,wg_a,wg_b,wg_r,wg_er,wg_tand,wg_sigma', ui.sweepOpts.join(','));

// ---- solve a sweep that straddles the 6.557 GHz WR-90 cutoff ----
await page.evaluate(() => {
    document.getElementById('freq-start').value = '5 GHz';
    document.getElementById('freq-stop').value = '13 GHz';
    document.getElementById('freq-points').value = '17';
});
await page.click('#btn_solve');
try {
    await page.waitForFunction(
        () => document.getElementById('btn_solve').textContent.trim() === 'Solve',
        { timeout: 180000 });
} catch {
    check('solve completed', false, 'timed out');
}
await page.waitForTimeout(1500);

const out = await page.evaluate(() => document.getElementById('console_out').textContent);
check('the sweep is interpolated from a few exact solves',
    /Interpolating sweep: \d+ exact solves for 17 output points/.test(out), out.match(/Interpolating sweep:.*/)?.[0]);
check('logs the fundamental-mode-only limitation and the single-mode band',
    /fundamental mode only \(cutoff 6\.55\d GHz, single-mode up to 13\.11\d GHz\)/.test(out));
check('warns about the below-cutoff points', /below the 6\.55\d GHz cutoff/.test(out));
check('summary quotes the first PROPAGATING point, not NaN',
    /Frequency: 7 - /.test(out) && /Zc: \d+\.\d+/.test(out) && /from 7 GHz: the sweep starts below cutoff/.test(out) &&
    !/Zc: NaN/.test(out), out.match(/Zc:.*/)?.[0]);

// ---- Results: the trace breaks at cutoff ----
await page.click('[data-tab="results"]');
await page.waitForTimeout(800);
const res = await page.evaluate(() => {
    const d = document.getElementById('results-plot').data;
    const y = d[0].y;
    return { points: y.length, nan: y.filter(v => v == null || Number.isNaN(v)).length,
             last: y[y.length - 1] };
});
// 5.0, 5.5, 6.0, 6.5 GHz are below the 6.557 GHz cutoff; 7.0 GHz up is propagating.
check('Results has all 17 points with the 4 below-cutoff ones blank',
    res.points === 17 && res.nan === 4, `${res.nan}/${res.points} blank`);
check('impedance falls toward 2(b/a)*eta0 well above cutoff',
    res.last > 330 && res.last < 450, res.last && res.last.toFixed(1));

// ---- S-parameters: self-referenced, below-cutoff rows dropped ----
await page.click('[data-tab="sparams"]');
await page.waitForTimeout(800);
const sp = await page.evaluate(() => {
    const d = document.getElementById('sparam-plot').data;
    return { points: d[0].y.length, s11max: Math.max(...d[0].y), s21max: Math.max(...d[1].y) };
});
check('S-parameters drop the below-cutoff points', sp.points === 13, `${sp.points} points`);
// Referenced to its own (complex) modal impedance a uniform guide is matched by
// definition, so this must be the -300 dB log-of-zero floor at EVERY point — not merely
// small. A real-only reference would leave ~-80 dB of spurious reflection here.
check('S11 is zero at every point (self-referenced)', sp.s11max === -300,
    `max ${sp.s11max.toFixed(1)} dB`);
check('S21 is a small insertion loss', sp.s21max < 0 && sp.s21max > -1, `max ${sp.s21max.toFixed(4)} dB`);

// ---- Geometry view has no Potential or |J| button (no static potential, no MQS) ----
await page.click('[data-tab="geometry"]');
await page.waitForTimeout(800);
const geo = await page.evaluate(() => {
    const l = document.getElementById('sim_canvas').layout;
    const shapes = l.shapes || [];
    return {
        buttons: l.updatemenus ? l.updatemenus[0].buttons.map(b => b.label) : null,
        x: l.xaxis.range, y: l.yaxis.range,
        rings: shapes.filter(s => s.type === 'path' && s.fillrule === 'evenodd').length,
    };
});
// The wall current |K| comes from the mode field, there is no MQS solve for a |J|.
check('geometry view offers Geometry, |E| Field and |K| Current',
    JSON.stringify(geo.buttons) === '["Geometry","|E| Field","|K| Current"]', JSON.stringify(geo.buttons));
// The walls are not in solver.conductors (they live in the boundary conditions), so they
// are drawn from the cosmetic enclosure_walls descriptor as a ring. Without it the view is
// a bare rectangle of dielectric with nothing marking the metal.
check('the enclosing walls are drawn', geo.rings === 1, `${geo.rings} ring shape(s)`);
// WR-90 spans x = ±11.43 mm and y = 0..10.16 mm, so a centred view is symmetric about
// x = 0 and about y = 5.08, and reaches past the walls on every side.
check('the guide is centred in the view',
    Math.abs(geo.x[0] + geo.x[1]) < 0.05 &&
    Math.abs((geo.y[0] + geo.y[1]) / 2 - 5.08) < 1.5,
    `x ${geo.x.map(v => v.toFixed(2))}, y ${geo.y.map(v => v.toFixed(2))}`);
check('the view frames the whole cross-section including the walls',
    geo.x[1] > 11.43 && geo.y[1] > 10.16 && geo.y[0] < 0);

// ---- copy-link round trip ----
// The wg_ prefix has to be in TYPE_ONLY_KEYS and EXCLUDED_BY_TYPE for this to survive, and
// tl_type is restored before mesh_backend, so the backend lock has to re-run afterwards.
{
    // The Copy link button lives in the Results tab's bottom controls.
    await page.click('[data-tab="results"]');
    await page.waitForTimeout(300);
    // One field per evaluate, with a beat between. Each 'input' triggers a geometry
    // rebuild and redraw, and firing four of them inside ONE synchronous evaluate wedges
    // the page — verified to happen for microstrip too, so it is a property of driving the
    // app synchronously from a test, not of this media type. A real user cannot produce
    // that, and this loop matches what they can.
    for (const [id, v] of [['inp_wg_a', '19.05 mm'],   // WR-75-ish, non-default
                           ['inp_wg_b', '9.525 mm'],
                           ['inp_wg_r', '1.5 mm'],
                           ['inp_wg_er', '2.2'],
                           ['inp_rq', '0.8 um']]) {
        await page.evaluate(([id, v]) => {
            const el = document.getElementById(id);
            el.value = v;
            el.dispatchEvent(new Event('input', { bubbles: true }));
        }, [id, v]);
        await page.waitForTimeout(150);
    }
    await page.click('#copy-link-btn');
    await page.waitForTimeout(300);
    const url = await page.evaluate(() => window.__copiedURL || '');
    check('copy link produced a params URL', /\?params=/.test(url), url.slice(0, 60));
    if (!/\?params=/.test(url)) { await browser.close(); process.exit(1); }

    await page.goto(url, { waitUntil: 'networkidle' });
    await page.waitForTimeout(500);
    const restored = await page.evaluate(() => ({
        type: document.getElementById('tl_type').value,
        backend: document.getElementById('mesh_backend').value,
        a: document.getElementById('inp_wg_a').value,
        b: document.getElementById('inp_wg_b').value,
        r: document.getElementById('inp_wg_r').value,
        er: document.getElementById('inp_wg_er').value,
        rq: document.getElementById('inp_rq').value,
        interpDisabled: document.getElementById('chk_interp_sweep').disabled,
    }));
    check('link restores the waveguide type and stays full-wave',
        restored.type === 'rect_waveguide' && restored.backend === 'fullwave_mqs'
        && restored.interpDisabled === false);
    check('link restores every wg_ parameter',
        parseFloat(restored.a) === 19.05 && parseFloat(restored.b) === 9.525
        && parseFloat(restored.r) === 1.5 && parseFloat(restored.er) === 2.2, JSON.stringify(restored));
    check('link restores the shared surface roughness', parseFloat(restored.rq) === 0.8, restored.rq);

    // With a corner radius the wall is a ring conductor around a rounded interior, drawn
    // once (not also as the sharp-cornered wall ring).
    await page.click('[data-tab="geometry"]');
    await page.waitForTimeout(800);
    const rounded = await page.evaluate(() => {
        const shapes = document.getElementById('sim_canvas').layout.shapes || [];
        const rings = shapes.filter(s => s.type === 'path' && s.fillrule === 'evenodd');
        return { rings: rings.length, vertices: rings[0] ? rings[0].path.split('L').length : 0 };
    });
    check('a corner radius draws one wall ring with a rounded interior',
        rounded.rings === 1 && rounded.vertices > 20, JSON.stringify(rounded));
}

// ---- ridges (Advanced Options) ----
// The page holds the restored 19.05 x 9.525 mm guide with a 1.5 mm corner radius.
{
    const ridgeUi = () => page.evaluate(() => ({
        block: document.getElementById('wg-ridge-block').style.display,
        params: document.getElementById('wg-ridge-params').style.display,
        sweepOpts: [...document.getElementById('sweep-x-selector').options].map(o => o.value),
    }));
    const off = await ridgeUi();
    check('ridge option shows for the waveguide with its parameters folded',
        off.block === 'block' && off.params === 'none' && !off.sweepOpts.some(k => k.startsWith('wg_ridge')), JSON.stringify(off));
    const set = async (id, v) => {
        await page.evaluate(([id, v]) => {
            const el = document.getElementById(id);
            if (el.type === 'checkbox') { el.checked = v; el.dispatchEvent(new Event('change', { bubbles: true })); }
            else { el.value = v; el.dispatchEvent(new Event('input', { bubbles: true })); }
        }, [id, v]);
        await page.waitForTimeout(150);
    };
    await set('chk_wg_ridge', true);
    await set('chk_wg_ridge_bottom', false);
    await set('inp_wg_ridge_w', '4 mm');
    await set('inp_wg_ridge_gap', '2.5 mm');
    await set('inp_wg_ridge_r_tip', '0.4 mm');
    await set('inp_wg_ridge_r_base', '0.6 mm');
    const on = await ridgeUi();
    check('ticking it opens the ridge parameters and adds them to the sweep list',
        on.params === 'block' && ['wg_ridge_w', 'wg_ridge_gap', 'wg_ridge_r_tip', 'wg_ridge_r_base'].every(k => on.sweepOpts.includes(k)),
        JSON.stringify(on));

    await page.click('[data-tab="geometry"]');
    await page.waitForTimeout(800);
    const drawn = await page.evaluate(() => {
        const shapes = document.getElementById('sim_canvas').layout.shapes || [];
        const rings = shapes.filter(s => s.type === 'path' && s.fillrule === 'evenodd');
        // Interior outline vertices over the flat end of the ridge (4 mm wide, 0.4 mm
        // tip radius: the flat runs between x = -1.6 and 1.6 mm).
        const pts = rings[0] ? rings[0].path.split('Z')[1].match(/-?[\d.]+(?:e-?\d+)?/g).map(Number) : [];
        const tip = [];
        for (let i = 0; i + 1 < pts.length; i += 2) if (Math.abs(pts[i]) < 1.61) tip.push(pts[i + 1]);
        return { rings: rings.length, n: tip.length, lo: Math.min(...tip), hi: Math.max(...tip) };
    });
    check('the top ridge is drawn: its flat end is 2.5 mm above the bottom wall',
        drawn.rings === 1 && drawn.n === 2 && Math.abs(drawn.lo - 2.5) < 1e-6 && Math.abs(drawn.hi - 2.5) < 1e-6, JSON.stringify(drawn));

    await page.evaluate(() => {
        document.getElementById('freq-start').value = '6 GHz';
        document.getElementById('freq-stop').value = '10 GHz';
        document.getElementById('freq-points').value = '5';
    });
    await page.click('#btn_solve');
    try {
        await page.waitForFunction(
            () => document.getElementById('btn_solve').textContent.trim() === 'Solve',
            { timeout: 180000 });
    } catch {
        check('ridged solve completed', false, 'timed out');
    }
    await page.waitForTimeout(1500);
    const log = await page.evaluate(() => document.getElementById('console_out').textContent);
    const cut = log.match(/Cutoff: (\d+\.\d+) GHz, single-mode up to (\d+\.\d+) GHz/);
    // Plain guide with this fill: 5.30 GHz, single-mode to 10.6 GHz.
    check('the results list the solved cutoffs, below and above the plain guide',
        !!cut && +cut[1] > 2 && +cut[1] < 4.5 && +cut[2] > 8 && +cut[2] / +cut[1] > 2.3, cut ? cut[0] : log.slice(-400));
    check('the estimate before the solve is marked as one', /cutoff about \d+\.\d+ GHz/.test(log));

    await page.click('[data-tab="results"]');
    await page.waitForTimeout(300);
    await page.click('#copy-link-btn');
    await page.waitForTimeout(300);
    const url = await page.evaluate(() => window.__copiedURL || '');
    await page.goto(url, { waitUntil: 'networkidle' });
    await page.waitForTimeout(500);
    const back = await page.evaluate(() => ({
        ridge: document.getElementById('chk_wg_ridge').checked,
        top: document.getElementById('chk_wg_ridge_top').checked,
        bottom: document.getElementById('chk_wg_ridge_bottom').checked,
        w: document.getElementById('inp_wg_ridge_w').value,
        gap: document.getElementById('inp_wg_ridge_gap').value,
        rt: document.getElementById('inp_wg_ridge_r_tip').value,
        rb: document.getElementById('inp_wg_ridge_r_base').value,
        params: document.getElementById('wg-ridge-params').style.display,
    }));
    check('link restores the ridge settings',
        back.ridge && back.top && !back.bottom && parseFloat(back.w) === 4 && parseFloat(back.gap) === 2.5
        && parseFloat(back.rt) === 0.4 && parseFloat(back.rb) === 0.6 && back.params === 'block', JSON.stringify(back));

    // Another line type hides the option.
    await page.selectOption('#tl_type', 'microstrip');
    await page.waitForTimeout(200);
    check('the ridge option is hidden for other line types',
        await page.evaluate(() => document.getElementById('wg-ridge-block').style.display) === 'none');
}

check('no console errors', errors.length === 0, errors.join(' | '));
await browser.close();
done();
