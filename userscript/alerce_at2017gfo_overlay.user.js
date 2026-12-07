// ==UserScript==
// @name         ALeRCE AT2017gfo kilonova overlay
// @namespace    https://alerce.online/
// @version      1.0
// @description  Overlay a fitted AT2017gfo (GW170817) g/r template on ALeRCE ZTF light curves, with a vetting queue
// @match        https://alerce.online/*
// @match        https://www.alerce.online/*
// @grant        none
// @run-at       document-idle
// ==/UserScript==

(function () {
  'use strict';

  // ---------------------------------------------------------------------------
  // AT2017gfo template: APPROXIMATE g/r AB magnitudes vs days since merger,
  // read off the Villar et al. (2017) compilation; converted to absolute with
  // mu = 33.05 (40.7 Mpc) and Milky Way extinction A_g = 0.38, A_r = 0.26.
  // Replace with properly binned published photometry for quantitative work.
  // ---------------------------------------------------------------------------
  const T = [0.5, 0.7, 1.0, 1.5, 2.0, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 10.5];
  const APP = {
    g: [17.35, 17.45, 17.70, 18.20, 18.80, 19.40, 20.40, 21.10, 21.70, 22.20, 22.60, 22.95, 23.50],
    r: [17.30, 17.30, 17.45, 17.80, 18.20, 18.55, 19.20, 19.70, 20.20, 20.60, 21.00, 21.40, 22.00],
  };
  const MU_GFO = 33.05, EXT = { g: 0.38, r: 0.26 };
  const TMPL = {};
  for (const b of ['g', 'r']) TMPL[b] = { t: T, M: APP[b].map((m) => m - MU_GFO - EXT[b]) };

  const SYS_ERR = 0.10;     // mag, added in quadrature
  const FIT_WINDOW = 10;    // days after anchor used in the fit
  const LATE_CUT = 15;      // detections beyond anchor + this are suspicious for a KN
  const COLORS = { g: '#56E03A', r: '#D42F4B' };   // ALeRCE's own band colours
  const LS_QUEUE = 'knOverlayQueue', LS_VERDICTS = 'knOverlayVerdicts';

  // ---------------------------------------------------------------------------
  // Template model and fit
  // ---------------------------------------------------------------------------
  function interpExtrap(x, xp, fp) {
    const n = xp.length;
    if (x <= xp[0]) return fp[0] + (x - xp[0]) * (fp[1] - fp[0]) / (xp[1] - xp[0]);
    if (x >= xp[n - 1]) return fp[n - 1] + (x - xp[n - 1]) * (fp[n - 1] - fp[n - 2]) / (xp[n - 1] - xp[n - 2]);
    let i = 1;
    while (xp[i] < x) i++;
    return fp[i - 1] + (x - xp[i - 1]) * (fp[i] - fp[i - 1]) / (xp[i] - xp[i - 1]);
  }
  const model = (band, phase) => interpExtrap(phase, TMPL[band].t, TMPL[band].M);

  function fitWindow(dets, anchor) {
    return dets.filter((d) => d.mjd >= anchor - 1e-6 && d.mjd <= anchor + FIT_WINDOW);
  }

  function stats(dets, nondets, anchor, t0, mu) {
    const win = fitWindow(dets, anchor);
    let chi2 = 0;
    for (const d of win) {
      const r = d.mag - (model(d.band, d.mjd - t0) + mu);
      chi2 += r * r / (d.err * d.err + SYS_ERR * SYS_ERR);
    }
    const dof = Math.max(win.length - 2, 1);
    const nOutside = dets.filter((d) => d.mjd < t0 || d.mjd > anchor + LATE_CUT).length;
    const nViol = nondets.filter((n) => {
      const ph = n.mjd - t0;
      return ph > 0 && ph <= T[T.length - 1] && model(n.band, ph) + mu < n.lim - 0.3;
    }).length;
    return {
      status: win.length >= 2 ? 'ok' : 'too few points in window',
      anchor, t0, mu, chi2, chi2red: chi2 / dof, nFit: win.length,
      nOutside, nViol, Dmpc: Math.pow(10, (mu + 5) / 5) / 1e6,
    };
  }

  function autoFit(dets, nondets, anchor) {
    const win = fitWindow(dets, anchor);
    if (win.length < 2) {
      const t0 = anchor - 1, mu = win.length ? win[0].mag - model(win[0].band, 1) : 36;
      return stats(dets, nondets, anchor, t0, mu);
    }
    let best = null;
    for (let dt = 0.5; dt <= 7.0001; dt += 0.05) {
      const t0 = anchor - dt;
      let sw = 0, swr = 0;
      const rs = [], ws = [];
      for (const d of win) {
        const r = d.mag - model(d.band, d.mjd - t0);
        const w = 1 / (d.err * d.err + SYS_ERR * SYS_ERR);
        rs.push(r); ws.push(w); sw += w; swr += w * r;
      }
      const mu = swr / sw;
      let chi2 = 0;
      rs.forEach((r, i) => { chi2 += ws[i] * (r - mu) ** 2; });
      if (!best || chi2 < best.chi2) best = { chi2, t0, mu };
    }
    return stats(dets, nondets, anchor, best.t0, best.mu);
  }

  // Export the maths for offline testing (no effect in the browser).
  if (typeof module !== 'undefined' && module.exports) {
    module.exports = { autoFit, stats, model, TMPL };
    return;
  }

  // ---------------------------------------------------------------------------
  // Reading from / drawing on ALeRCE's ECharts plot
  // ---------------------------------------------------------------------------
  function getChart() {
    const el = document.getElementById('lc-main');
    if (!el || !window.echarts || !window.echarts.getInstanceByDom) return null;
    return window.echarts.getInstanceByDom(el) || null;
  }

  function readData(chart, isDiff = true) {
    const dets = [], nondets = [];
    for (const s of chart.getOption().series || []) {
      const name = s.name || '';
      const pts = (s.data || []).map((p) => (Array.isArray(p) ? p : p && p.value)).filter(Boolean);
      if (s.type === 'scatter' && (name === 'g' || name === 'r')) {
        for (const v of pts) {
          if (isDiff && (v[4] === -1 || v[4] === 'f')) continue;   // negative subtractions (difference view only)
          dets.push({ mjd: +v[0], mag: +v[1], err: +v[3] || 0.1, band: name });
        }
      } else if (s.type === 'scatter' && (name === 'g non-detections' || name === 'r non-detections')) {
        for (const v of pts) nondets.push({ mjd: +v[0], lim: +v[1], band: name[0] });
      }
    }
    dets.sort((a, b) => a.mjd - b.mjd);
    return { dets, nondets };
  }

  const hasOverlay = (chart) => (chart.getOption().series || []).some((s) => s.id === 'kn_g');

  function draw(chart, fit, magMax) {
    const series = ['g', 'r'].map((b) => {
      const data = [];
      for (let ph = 0.5; ph <= T[T.length - 1] + 1e-9; ph += 0.05) {
        const m = model(b, ph) + fit.mu;
        if (m <= magMax) data.push([fit.t0 + ph, m]);
      }
      const s = {
        id: 'kn_' + b, name: 'AT2017gfo ' + b, type: 'line', data,
        showSymbol: false, silent: true, z: 1, tooltip: { show: false },
        lineStyle: { type: 'dashed', width: 2, color: COLORS[b] },
        itemStyle: { color: COLORS[b] },
      };
      if (b === 'g') {
        s.markLine = {
          symbol: 'none', silent: true,
          label: { formatter: 'KN t0', color: '#888' },
          lineStyle: { type: 'dotted', color: '#888' },
          data: [{ xAxis: fit.t0 }],
        };
      }
      return s;
    });
    chart.setOption({ series });
  }

  function clearOverlay(chart) {
    if (!hasOverlay(chart)) return;
    chart.setOption({ series: [{ id: 'kn_g', data: [], markLine: { data: [] } }, { id: 'kn_r', data: [] }] });
  }

  // ---------------------------------------------------------------------------
  // Vetting queue (filled from a multi-oid search URL) and verdicts
  // ---------------------------------------------------------------------------
  const load = (k, d) => { try { return JSON.parse(localStorage.getItem(k)) ?? d; } catch (e) { return d; } };
  const save = (k, v) => localStorage.setItem(k, JSON.stringify(v));

  function captureQueue() {
    const oids = new URLSearchParams(location.search).getAll('oid').filter((o) => /^ZTF\w+$/.test(o));
    if (oids.length > 1) {
      const prev = load(LS_QUEUE, []);
      if (JSON.stringify(prev) !== JSON.stringify(oids)) save(LS_QUEUE, oids);
      return oids;
    }
    return null;
  }

  function goto(oid) { if (oid) location.href = '/object/' + oid; }

  function exportVerdicts() {
    const v = load(LS_VERDICTS, {});
    const rows = [['oid', 'verdict', 'dt_days', 'mu', 'D_eff_Mpc', 'chi2_red', 'n_fit', 'n_outside', 'n_nondet_conflicts']];
    for (const [oid, r] of Object.entries(v)) {
      rows.push([oid, r.verdict, r.dt?.toFixed(2), r.mu?.toFixed(2), r.Dmpc?.toFixed(0),
        r.chi2red?.toFixed(2), r.nFit, r.nOutside, r.nViol]);
    }
    const blob = new Blob([rows.map((r) => r.join(',')).join('\n')], { type: 'text/csv' });
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = 'kn_overlay_verdicts.csv';
    a.click();
  }

  // ---------------------------------------------------------------------------
  // Control panel
  // ---------------------------------------------------------------------------
  let panel = null;
  const st = { oid: null, visible: true, anchor: null, fit: null, manual: false, sig: '', data: null, chart: null };

  function el(tag, attrs = {}, ...kids) {
    const e = document.createElement(tag);
    for (const [k, v] of Object.entries(attrs)) {
      if (k === 'style') e.style.cssText = v;
      else if (k.startsWith('on')) e.addEventListener(k.slice(2), v);
      else e.setAttribute(k, v);
    }
    for (const k of kids) e.append(k);
    return e;
  }

  function buildPanel() {
    const btn = 'margin:2px;padding:2px 7px;border:1px solid #888;border-radius:4px;background:transparent;color:inherit;cursor:pointer;font-size:12px;';
    const slider = (id, min, max, step) => el('input', { id, type: 'range', min, max, step, style: 'width:150px;vertical-align:middle;', oninput: onSlider });
    panel = el('div', {
      id: 'kn-panel',
      style: 'position:fixed;right:12px;bottom:12px;z-index:99999;width:300px;padding:10px 12px;border-radius:8px;' +
        'font:12px/1.4 system-ui,sans-serif;box-shadow:0 2px 12px rgba(0,0,0,.35);' +
        'background:var(--kn-bg);color:var(--kn-fg);',
    },
      el('div', { style: 'display:flex;justify-content:space-between;align-items:center;margin-bottom:4px;' },
        el('b', {}, 'AT2017gfo overlay'),
        el('span', {},
          el('button', { style: btn, title: 'Show / hide overlay (k)', onclick: toggle, id: 'kn-toggle' }, 'Hide'),
          el('button', { style: btn, title: 'Collapse', onclick: () => panel.classList.toggle('kn-min') }, '–'))),
      el('div', { class: 'kn-body' },
        el('div', { id: 'kn-status', style: 'margin:4px 0 6px;white-space:pre-line;' }, 'Waiting for light curve…'),
        el('div', {}, 'Merger ', el('span', { id: 'kn-dt-val' }, ''), ' before anchor'),
        slider('kn-dt', 0.2, 10, 0.05),
        el('div', {}, 'Offset μ = ', el('span', { id: 'kn-mu-val' }, '')),
        slider('kn-mu', 28, 42, 0.05),
        el('div', { style: 'margin-top:4px;' },
          el('button', { style: btn, onclick: refit, title: 'Re-fit from the current anchor' }, 'Auto-fit'),
          el('button', { style: btn, onclick: resetAnchor, title: 'Anchor back at first detection' }, 'Anchor: 1st det'),
          el('button', { style: btn, onclick: zoomKN }, 'Zoom KN'),
          el('button', { style: btn, onclick: zoomAll }, 'Zoom all')),
        el('div', { style: 'opacity:.7;margin-top:2px;' }, 'Shift-click a detection to re-anchor the fit there.'),
        el('div', { id: 'kn-queue', style: 'margin-top:6px;border-top:1px solid #8885;padding-top:6px;' })));

    const css = el('style', {}, `
      #kn-panel{--kn-bg:#fff;--kn-fg:#111}
      @media (prefers-color-scheme: dark){#kn-panel{--kn-bg:#1e1e1e;--kn-fg:#eee}}
      .theme--dark #kn-panel{--kn-bg:#1e1e1e;--kn-fg:#eee}
      #kn-panel.kn-min .kn-body{display:none}`);
    document.head.append(css);
    document.body.append(panel);

    document.addEventListener('keydown', (e) => {
      if (/input|textarea|select/i.test(e.target.tagName) && e.target.type !== 'range') return;
      if (e.key === 'k') toggle();
      if (e.key === '[') step(-1);
      if (e.key === ']') step(1);
    });
  }

  function renderQueue() {
    const box = document.getElementById('kn-queue');
    const q = load(LS_QUEUE, []);
    const i = q.indexOf(st.oid);
    const verdicts = load(LS_VERDICTS, {});
    const v = verdicts[st.oid]?.verdict;
    box.innerHTML = '';
    const btn = 'margin:2px;padding:2px 7px;border:1px solid #888;border-radius:4px;background:transparent;color:inherit;cursor:pointer;font-size:12px;';
    const mk = (label, fn, title, extra = '') => el('button', { style: btn + extra, onclick: fn, title }, label);
    if (q.length) {
      box.append(
        el('div', {}, i >= 0 ? `Queue ${i + 1} / ${q.length}` : `Not in queue (${q.length} queued)`,
          v ? `  ·  marked: ${v}` : ''),
        mk('◀ Prev', () => step(-1), '[ key'),
        mk('Next ▶', () => step(1), '] key'),
        mk('Keep', () => mark('keep'), 'Mark as candidate and go to next', 'border-color:#2a2;'),
        mk('Reject', () => mark('reject'), 'Mark as rejected and go to next', 'border-color:#c33;'),
        mk('CSV', exportVerdicts, 'Download all verdicts'));
    } else {
      box.append(el('div', { style: 'opacity:.7' }, 'Open a multi-oid ALeRCE search URL to build a vetting queue.'),
        mk('Keep', () => mark('keep'), 'Mark as candidate'), mk('Reject', () => mark('reject'), 'Mark as rejected'),
        mk('CSV', exportVerdicts, 'Download all verdicts'));
    }
  }

  function step(d) {
    const q = load(LS_QUEUE, []);
    const i = q.indexOf(st.oid);
    if (!q.length) return;
    goto(q[i < 0 ? 0 : Math.min(Math.max(i + d, 0), q.length - 1)]);
  }

  function mark(verdict) {
    const v = load(LS_VERDICTS, {});
    const f = st.fit || {};
    v[st.oid] = { verdict, dt: f.anchor - f.t0, mu: f.mu, Dmpc: f.Dmpc, chi2red: f.chi2red, nFit: f.nFit, nOutside: f.nOutside, nViol: f.nViol };
    save(LS_VERDICTS, v);
    const q = load(LS_QUEUE, []);
    if (q.includes(st.oid) && q.indexOf(st.oid) < q.length - 1) step(1);
    else renderQueue();
  }

  function updateReadout() {
    const f = st.fit;
    const s = document.getElementById('kn-status');
    if (!f) return;
    const dt = f.anchor - f.t0;
    document.getElementById('kn-dt').value = dt;
    document.getElementById('kn-mu').value = f.mu;
    document.getElementById('kn-dt-val').textContent = dt.toFixed(2) + ' d';
    document.getElementById('kn-mu-val').textContent = f.mu.toFixed(2) + `  (D_eff ≈ ${f.Dmpc.toFixed(0)} Mpc)`;
    s.textContent =
      `${st.manual ? 'Manual' : 'Best fit'}: χ²/dof = ${f.chi2red.toFixed(2)} (${f.nFit} pts in ${FIT_WINDOW} d)\n` +
      `Detections outside KN window: ${f.nOutside}\n` +
      `Non-detections that contradict template: ${f.nViol}` +
      (f.status !== 'ok' ? `\n⚠ ${f.status}` : '');
  }

  function magMax() {
    const { dets, nondets } = st.data;
    const all = dets.map((d) => d.mag).concat(nondets.map((n) => n.lim));
    return Math.min(Math.max(...all, 20) + 0.3, 23.5);
  }

  function redraw() {
    if (st.chart && st.fit && st.visible) draw(st.chart, st.fit, magMax());
    updateReadout();
  }

  function refit() {
    if (!st.data || !st.data.dets.length) return;
    if (st.anchor == null) st.anchor = st.data.dets[0].mjd;
    st.manual = false;
    st.fit = autoFit(st.data.dets, st.data.nondets, st.anchor);
    redraw();
  }

  function resetAnchor() { st.anchor = null; refit(); }

  function onSlider() {
    if (!st.data || st.anchor == null) return;
    const dt = +document.getElementById('kn-dt').value;
    const mu = +document.getElementById('kn-mu').value;
    st.manual = true;
    st.fit = stats(st.data.dets, st.data.nondets, st.anchor, st.anchor - dt, mu);
    redraw();
  }

  function toggle() {
    st.visible = !st.visible;
    document.getElementById('kn-toggle').textContent = st.visible ? 'Hide' : 'Show';
    if (st.chart) { if (st.visible) redraw(); else clearOverlay(st.chart); }
  }

  function zoomKN() {
    if (st.chart && st.fit) st.chart.setOption({ xAxis: { min: Math.floor(st.fit.t0 - 5), max: Math.ceil(st.anchor + 20) } });
  }
  function zoomAll() { if (st.chart) st.chart.setOption({ xAxis: { min: null, max: null } }); }

  const hooked = new WeakSet();

  // ---------------------------------------------------------------------------
  // Main loop: ALeRCE is a single-page app and re-renders the plot (with
  // notMerge) whenever the view changes, so we poll and re-apply.
  // ---------------------------------------------------------------------------
  function tick() {
    captureQueue();
    const m = location.pathname.match(/\/object\/(ZTF\w+)/);
    if (!m) { if (panel) panel.style.display = 'none'; return; }
    if (!panel) buildPanel();
    panel.style.display = '';

    if (m[1] !== st.oid) {
      Object.assign(st, { oid: m[1], anchor: null, fit: null, manual: false, sig: '', data: null, chart: null });
      document.getElementById('kn-status').textContent = 'Waiting for light curve…';
      renderQueue();
    }

    const chart = getChart();
    if (!chart) return;
    st.chart = chart;
    if (!hooked.has(chart)) {
      hooked.add(chart);
      chart.on('click', (p) => {
        const ev = p.event && p.event.event;
        if (ev && ev.shiftKey && Array.isArray(p.value)) { st.anchor = +p.value[0]; refit(); }
      });
    }

    const diff = document.getElementById('radio-difference');
    const folded = document.getElementById('radio-folded');
    const flux = document.getElementById('lc-check-flux');
    const ok = !(folded && folded.checked) && !(flux && flux.checked);
    if (!ok) {
      clearOverlay(chart);
      document.getElementById('kn-status').textContent =
        'Overlay works on the Difference or Apparent Magnitude views (not Folded, flux toggle off).';
      return;
    }

    const isDiff = !diff || diff.checked;
    const data = readData(chart, isDiff);
    if (!data.dets.length) return;
    const sig = (isDiff ? 'D' : 'A') + ':' + data.dets.length + ':' + data.nondets.length + ':' + data.dets[0].mjd;
    if (sig !== st.sig) {
      st.sig = sig;
      st.data = data;
      if (!st.manual || !st.fit) refit();
      return;
    }
    if (st.visible && st.fit && !hasOverlay(chart)) redraw();
  }

  setInterval(tick, 700);
  tick();
})();
