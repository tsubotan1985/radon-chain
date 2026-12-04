/* RadonChain — 壊変系列ビューア front-end */
'use strict';

const $ = (s, r = document) => r.querySelector(s);
const $$ = (s, r = document) => Array.from(r.querySelectorAll(s));

const SUP = { '-': '⁻', '0': '⁰', '1': '¹', '2': '²', '3': '³', '4': '⁴', '5': '⁵', '6': '⁶', '7': '⁷', '8': '⁸', '9': '⁹' };
const sup = (n) => String(n).split('').map((c) => SUP[c] || c).join('');

const TIME_UNITS = [
  { key: 'unit.year', short: 'y', s: 31557600 },
  { key: 'unit.day', short: 'd', s: 86400 },
  { key: 'unit.hour', short: 'h', s: 3600 },
  { key: 'unit.minute', short: 'min', s: 60 },
  { key: 'unit.second', short: 's', s: 1 },
];

const PALETTE = {
  alpha: ['#ff6b6b', '#e35d7a', '#ff9f7a', '#c9506b'],
  beta: ['#5aa2ff', '#3d7ee0', '#8ed0ff', '#8f9dff'],
  mixed: ['#ffab5e', '#ffc98f'],
  stable: ['#7c8ea3'],
};
const DASHES = ['solid', 'dash', 'dot', 'dashdot'];

/* ------------------------------------------------------------------ 配色テーマ */
// 画面（CSS 変数）と Plotly／SVG の配色を一致させるための意味キー。
// CSS 側は html[data-theme="light"] で変数を差し替え、JS 側は T() で参照する。
const THEME = {
  dark: {
    plotBg: 'rgba(9,13,19,.55)', axisFont: '#8d9db1', axisTitle: '#5d6d81', tick: '#72849b',
    grid: 'rgba(255,255,255,.045)', tickLine: 'rgba(255,255,255,.09)',
    hoverBg: 'rgba(13,20,29,.96)', hoverBorder: '#2a3b4e', hoverText: '#dbe6f2',
    annBg: 'rgba(10,16,23,.82)', annText: '#c9d6e4', markerRing: 'rgba(7,10,15,.9)',
    gammaMarker: 'rgba(74,222,128,.85)', spike: 'rgba(61,219,196,.6)',
    nodeFill: 'rgba(15,22,32,.96)', nodeFillStable: 'rgba(20,28,38,.85)',
    nodeText: '#e9eff7', nodeSub: '#7f90a6', nodeStableStroke: '#4a5a6d',
    ladderBar: 'rgba(61,219,196,.28)', ladderText: '#c9d6e4',
  },
  light: {
    plotBg: 'rgba(255,255,255,.78)', axisFont: '#42505f', axisTitle: '#54637a', tick: '#5f6f83',
    grid: 'rgba(23,38,58,.10)', tickLine: 'rgba(23,38,58,.20)',
    hoverBg: 'rgba(255,255,255,.98)', hoverBorder: '#c2cedd', hoverText: '#16202c',
    annBg: 'rgba(255,255,255,.94)', annText: '#26313d', markerRing: 'rgba(255,255,255,.95)',
    gammaMarker: 'rgba(31,143,77,.85)', spike: 'rgba(15,156,136,.55)',
    nodeFill: 'rgba(255,255,255,.97)', nodeFillStable: 'rgba(243,246,250,.95)',
    nodeText: '#16202c', nodeSub: '#5b6b7d', nodeStableStroke: '#8d9db1',
    ladderBar: 'rgba(15,156,136,.30)', ladderText: '#2f3d4d',
  },
};
function currentTheme() {
  return document.documentElement.dataset.theme === 'dark' ? 'dark' : 'light';
}
function T() { return THEME[currentTheme()]; }

const RAD_META = {
  alpha: { label: 'α', color: '#ff6b6b', range: [4, 9], unitNote: 'MeV' },
  beta: { label: 'β', color: '#5aa2ff', range: [0, 3.5], unitNote: 'MeV' },
  gamma: { label: 'γ', color: '#4ade80', range: [0, 2.8], unitNote: 'MeV' },
};

const DETECTORS = {
  alpha: [
    { v: 'si', labelKey: 'det.si' },
    { v: 'hpge', labelKey: 'det.hpge.alpha' },
    { v: 'custom', labelKey: 'det.custom' },
  ],
  beta: [{ v: 'none', labelKey: 'det.none' }],
  gamma: [
    { v: 'hpge', labelKey: 'det.hpge.gamma' },
    { v: 'nai', labelKey: 'det.nai' },
    { v: 'custom', labelKey: 'det.custom' },
  ],
};

const state = {
  page: 'timeline',
  chain: 'rn222',
  mode: 'equilibrium',
  A0: 10000,
  supply: { type: 'none', rate_bq: 100, tau_s: 3600 },
  tmin: 0.1,
  tmax: 86400,
  gridPoints: 280,
  xlog: true,
  ylog: true,
  totals: true,
  hidden: new Set(),
  hoverT: null,
  rad: 'gamma',
  det: { alpha: 'si', beta: 'none', gamma: 'hpge' },
  tailing: {
    distance: { on: false, distance_mm: 10, radius_mm: 12.5 }, // 上限 10 mm
    filter: { on: false, layer_thickness_um: 40, lambda_um: 10, density_gcc: 0.24 }, // HE-40T 40 µm, 5 µm 粒子
    mylar: { on: false, thickness_um: 0.9 },
  },
  custom: { alpha: { fwhm_kev: 20, e_ref_kev: 5500 }, gamma: { fwhm_kev: 1.5, e_ref_kev: 1332 } },
  specT: 3600,
  rntn: null,
  rntnBody: null,
  data: null,
  decay: null,
  spec: null,
  schemeChain: 'rn222',
};

/* ------------------------------------------------------------------ format */
function fmtNum(v, sig = 3) {
  if (v === null || v === undefined || !isFinite(v)) return '—';
  if (v === 0) return '0';
  const a = Math.abs(v);
  if (a >= 1e5 || a < 1e-2) {
    const m = v.toExponential(1).split('e');
    return `${m[0]}×10${sup(parseInt(m[1], 10))}`;
  }
  return fmtLocale(v, { maximumSignificantDigits: sig });
}

function fmtActivity(v) {
  if (v === null || v === undefined || !isFinite(v)) return '—';
  if (v === 0) return '0 Bq';
  const a = Math.abs(v);
  if (a >= 1e9) return `${(v / 1e9).toPrecision(3)} GBq`;
  if (a >= 1e6) return `${(v / 1e6).toPrecision(3)} MBq`;
  if (a >= 1e3) return `${(v / 1e3).toPrecision(3)} kBq`;
  if (a >= 0.01) return `${parseFloat(v.toPrecision(4))} Bq`;
  return `${fmtNum(v)} Bq`;
}

function fmtRate(v) {
  if (!isFinite(v) || v === 0) return '0 /s';
  const a = Math.abs(v);
  if (a >= 1e6) return `${(v / 1e6).toPrecision(3)} M/s`;
  if (a >= 1e3) return `${(v / 1e3).toPrecision(3)} k/s`;
  return `${parseFloat(v.toPrecision(4))} /s`;
}

function fmtTime(t) {
  if (t === null || t === undefined || !isFinite(t)) return '—';
  const a = Math.abs(t);
  const u = TIME_UNITS.find((x) => a >= x.s) || TIME_UNITS[TIME_UNITS.length - 1];
  const v = t / u.s;
  const d = Math.abs(v) >= 100 ? 0 : Math.abs(v) >= 10 ? 1 : 2;
  return `${v.toFixed(d)} ${I18N.t(u.key)}`;
}

function axisUnitFor(tmin, tmax) {
  if (tmax <= 120) return TIME_UNITS[4];
  if (tmax <= 7200) return TIME_UNITS[3];
  if (tmax <= 259200) return TIME_UNITS[2];
  if (tmax <= 2 * 31557600) return TIME_UNITS[1];
  return TIME_UNITS[0];
}

function fmtHalfLife(s) {
  if (s === null || s === undefined) return t('halflife.stable');
  if (s < 1e-3) return `${(s * 1e6).toPrecision(3)} µs`;
  if (s < 1) return `${(s * 1e3).toPrecision(3)} ms`;
  if (s < 90) return `${s.toPrecision(3)} s`;
  if (s < 5400) return `${(s / 60).toPrecision(3)} ${t('unit.minute')}`;
  if (s < 172800) return `${(s / 3600).toPrecision(3)} ${t('unit.hour')}`;
  if (s < 3.2e7) return `${(s / 86400).toPrecision(3)} ${t('unit.day')}`;
  return `${(s / 31557600).toPrecision(3)} ${t('unit.year')}`;
}

/** Chain label for the active locale (API returns label=ja, label_en=en). */
function chainLabel(obj) {
  if (!obj) return '';
  return I18N.locale === 'en' && obj.label_en ? obj.label_en : (obj.label || '');
}

/** Detector display name for the active locale. */
function detectorLabel(type, radiation) {
  const rad = radiation || state.rad;
  const keys = {
    si: 'det.si', nai: 'det.nai', none: 'det.none', custom: 'det.custom',
    hpge: rad === 'alpha' ? 'det.hpge.alpha' : 'det.hpge.gamma',
  };
  return t(keys[type] || 'det.custom');
}

function fmtTick(v) {
  const a = Math.abs(v);
  if (a >= 10000 || (a < 1e-2 && a > 0)) {
    const m = v.toExponential(0).split('e');
    return `${m[0]}e${parseInt(m[1], 10)}`;
  }
  if (a >= 1) return String(parseFloat(v.toPrecision(4)));
  return String(parseFloat(v.toPrecision(2)));
}

function massOf(sym) { return parseInt(String(sym).split('-')[1], 10); }

function branchSplit(sym, mode, daughters) {
  if (mode === 'alpha') return [1, 0];
  if (mode === 'beta') return [0, 1];
  if (mode !== 'mixed') return [0, 0];
  let a = 0, b = 0;
  const m = massOf(sym);
  for (const d of daughters) {
    if (massOf(d.nuclide) === m - 4) a += d.branch; else b += d.branch;
  }
  const t = a + b || 1;
  return [a / t, b / t];
}

/* ------------------------------------------------------------------ helpers */
function debounce(fn, ms) {
  let h = null;
  return (...args) => { clearTimeout(h); h = setTimeout(() => fn(...args), ms); };
}

function colorMap(chainKey) {
  const members = state.data.chains[chainKey].members;
  const counters = { alpha: 0, beta: 0, mixed: 0, stable: 0 };
  const map = {};
  for (const m of members) {
    const mode = state.data.nuclides[m].decay_mode;
    const arr = PALETTE[mode] || PALETTE.stable;
    const i = counters[mode]++;
    map[m] = { color: arr[i % arr.length], dash: DASHES[i % DASHES.length] };
  }
  return map;
}

function chainNuclides(key) {
  const c = state.data.chains[key];
  return c.members.filter((m) => state.data.nuclides[m].half_life_s !== null);
}

function parseTimeInput(str) {
  if (!str) return null;
  const m = String(str).trim().replace(/，/g, ',').match(/^([0-9.]+)\s*(µs|us|ms|s|sec|m|min|h|hr|d|day|y|yr)?$/i);
  if (!m) return null;
  const v = parseFloat(m[1]);
  if (!isFinite(v) || v <= 0) return null;
  const u = (m[2] || 's').toLowerCase();
  const f = { s: 1, sec: 1, m: 60, min: 60, h: 3600, hr: 3600, d: 86400, day: 86400, y: 31557600, yr: 31557600, ms: 1e-3, 'µs': 1e-6, us: 1e-6 }[u] ?? 1;
  return v * f;
}

/* ------------------------------------------------------------------ API */
let decaySeq = 0;

async function loadDecay() {
  const seq = ++decaySeq;
  const body = {
    chain: state.chain, mode: state.mode, A0: state.A0, supply: state.supply,
    t_min_s: Math.max(state.tmin, 0.001), t_max_s: Math.max(state.tmax, state.tmin * 1.0001),
    n_points: state.gridPoints,
  };
  let res;
  try {
    res = await fetch('/api/decay', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
  } catch (e) {
    setStatus(t('status.apiDown'));
    return;
  }
  if (seq !== decaySeq) return;
  if (!res.ok) { setStatus(t('status.calcError', { status: res.status })); return; }
  state.decay = await res.json();
  if (seq !== decaySeq) return;
  renderTimeline();
}

function setStatus(msg) {
  const el = $('#chart-sub');
  if (el) el.textContent = msg;
}

/* ------------------------------------------------------------------ timeline */
function timeTicks(tminS, tmaxS, logScale) {
  if (!logScale) {
    const STEPS = [1, 2, 5, 10, 15, 30, 60, 120, 300, 600, 900, 1800, 3600, 7200, 10800,
      21600, 43200, 86400, 172800, 604800, 1209600, 2592000, 7776000, 31557600, 63072000,
      157788000, 315576000, 1577880000];
    const span = tmaxS - tminS;
    const step = STEPS.find((s) => span / s <= 7) || Math.pow(10, Math.ceil(Math.log10(span / 6)));
    const out = [];
    for (let v = Math.ceil(tminS / step) * step; v <= tmaxS * 1.0001; v += step) out.push({ v, t: fmtTimeTick(v) });
    return out.length ? out : null;
  }
  // 人が読める時刻の候補（秒 / 分 / 時 / 日 / 年）から選ぶ
  const NICE = [
    0.1, 0.2, 0.5, 1, 2, 5, 10, 15, 30,
    60, 120, 300, 600, 900, 1800,
    3600, 7200, 10800, 21600, 43200,
    86400, 172800, 604800, 1209600, 2592000,
    31557600, 63072000, 157788000, 315576000, 1577880000,
  ];
  const inRange = NICE.filter((v) => v >= tminS * 0.999 && v <= tmaxS * 1.0001);
  if (inRange.length < 2) return null;
  let chosen = inRange;
  if (chosen.length > 8) {
    const n = chosen.length;
    chosen = Array.from({ length: 8 }, (_, i) => chosen[Math.round((i * (n - 1)) / 7)]);
    chosen = Array.from(new Set(chosen));
  }
  return chosen.map((v) => ({ v, t: fmtTimeTick(v) }));
}

function fmtTimeTick(v) {
  if (v < 1) return `${parseFloat(v.toPrecision(2))}s`;
  if (v < 60) return `${parseFloat(v.toPrecision(3))}s`;
  if (v < 3600) return `${parseFloat((v / 60).toPrecision(3))}min`;
  if (v < 86400) return `${parseFloat((v / 3600).toPrecision(3))}h`;
  if (v < 31557600) return `${parseFloat((v / 86400).toPrecision(3))}d`;
  return `${parseFloat((v / 31557600).toPrecision(3))}y`;
}

function valueAt(sym, t) {
  const d = state.decay;
  if (!d) return null;
  const ts = d.times, ys = d.activities[sym];
  if (!ts || !ys) return null;
  let lo = 0, hi = ts.length - 1;
  while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (ts[mid] > t) hi = mid; else lo = mid; }
  const i = Math.abs(ts[lo] - t) <= Math.abs(ts[hi] - t) ? lo : hi;
  // 対数補間（両端が正のとき）
  if (ts[lo] > 0 && ts[hi] > 0 && ys[lo] > 0 && ys[hi] > 0 && hi !== lo) {
    const w = (Math.log(t) - Math.log(ts[lo])) / (Math.log(ts[hi]) - Math.log(ts[lo]));
    if (w >= 0 && w <= 1) return Math.exp(Math.log(ys[lo]) * (1 - w) + Math.log(ys[hi]) * w);
  }
  return ys[i];
}

/* ------------------------------------------------------------------ レイアウト追従 */
// Plotly は SVG の寸法を再計算しないまま親要素だけ伸縮することがある。
// （例: αテーリングの「ろ紙」を ON にするとパラメータ入力が増えてカードが伸び、
//   SVG が古い高さのまま取り残されて枠と曲線がずれる）
// 描画直後と ResizeObserver の両方で明示的に resize する。
function fitPlot(id) {
  const gd = document.getElementById(id);
  if (!gd || !gd._fullLayout) return;
  const w = gd.clientWidth, h = gd.clientHeight;
  const fw = gd._fullLayout.width, fh = gd._fullLayout.height;
  if (Math.abs(w - fw) > 1 || Math.abs(h - fh) > 1) Plotly.Plots.resize(gd);
}
function watchPlots() {
  if (window.__plotRO) return;
  window.__plotRO = new ResizeObserver((entries) => {
    for (const e of entries) {
      const gd = e.target.querySelector('.js-plotly-plot') || e.target;
      if (gd && gd._fullLayout) requestAnimationFrame(() => Plotly.Plots.resize(gd));
    }
  });
  for (const id of ['plot-timeline', 'plot-spectrum']) {
    const el = document.getElementById(id);
    if (el) window.__plotRO.observe(el);
  }
}

/* ------------------------------------------------------------------ 配色の切替 */
function applyTheme(theme, { rerender = true } = {}) {
  document.documentElement.dataset.theme = theme;
  try { localStorage.setItem('rc-theme', theme); } catch (e) { /* プライベートモード等 */ }
  const ico = $('#theme-ico'), lbl = $('#theme-label');
  if (ico) ico.textContent = theme === 'dark' ? '☾' : '☀';
  if (lbl) lbl.textContent = theme === 'dark' ? t('theme.dark') : t('theme.light');
  if (rerender) {
    renderTimeline();
    if (state.spec) renderSpectrum();
    renderScheme();
  }
}

function renderTimeline() {
  const d = state.decay;
  if (!d || !state.data) return;
  const xs = d.times;
  const cmap = colorMap(state.chain);
  const traces = [];

  if (state.totals) {
    const tot = [
      { key: 'alpha', name: t('timeline.total.alpha'), color: '#ff5d5d', dash: 'dot' },
      { key: 'beta', name: t('timeline.total.beta'), color: '#4f94ff', dash: 'dot' },
      { key: 'gamma', name: t('timeline.total.gamma'), color: '#3fd47f', dash: 'dash' },
    ];
    for (const t of tot) {
      traces.push({
        x: xs, y: d.totals[t.key].map((v) => (v > 0 ? v : null)),
        type: 'scatter', mode: 'lines', name: t.name,
        line: { color: t.color, width: 2, dash: t.dash },
        opacity: 0.9, hoverinfo: 'skip',
      });
    }
  }

  let maxYield = 0;
  for (const sym of Object.keys(d.activities)) {
    maxYield = Math.max(maxYield, (state.data.nuclides[sym].gamma_lines || []).reduce((s, g) => s + g[1], 0));
  }

  for (const n of d.nuclides) {
    const sym = n.symbol;
    if (state.hidden.has(sym)) continue;
    const st = cmap[sym];
    traces.push({
      x: xs, y: d.activities[sym].map((v) => (v > 0 ? v : null)),
      type: 'scatter', mode: 'lines', name: sym,
      line: { color: st.color, width: 1.9, dash: st.dash, shape: 'linear' },
      hovertemplate: `${sym} %{y:.4~g} Bq<extra></extra>`,
    });
    // γ 放出核種には緑の点（大きさ ∝ 放出強度）
    if (n.gamma_yield > 0 && maxYield > 0) {
      const step = Math.max(1, Math.round(xs.length / 13));
      const px = [], py = [];
      for (let i = 0; i < xs.length; i += step) {
        const v = d.activities[sym][i];
        if (v > 0) { px.push(xs[i]); py.push(v); }
      }
      const size = 3.2 + 7.5 * Math.sqrt(n.gamma_yield / maxYield);
      traces.push({
        x: px, y: py, type: 'scatter', mode: 'markers', name: `${sym} γ`,
        marker: { color: 'rgba(74,222,128,.85)', size, line: { color: 'rgba(7,10,15,.9)', width: 0.8 } },
        hovertemplate: `${sym} γ ${n.gamma_yield.toFixed(3)} ${t('hover.gammaPerDecay')}<br>%{y:.3~g} Bq<extra></extra>`,
        showlegend: false,
      });
    }
  }

  const ticks = timeTicks(d.times[0], d.times[d.times.length - 1], state.xlog);
  const yTitle = state.totals
    ? t('axis.activity')
    : t('axis.activityOnly');

  // 桁が 20 以上に開くと読めなくなるので、最大値の 1e-9 未満は描かない
  let ymax = 0;
  for (const tr of traces) for (const v of tr.y) if (v > ymax) ymax = v;
  const floor = ymax > 0 ? ymax * 1e-9 : 1;
  for (const tr of traces) tr.y = tr.y.map((v) => (v > floor ? v : null));
  const yRange = state.ylog && ymax > 0
    ? [Math.log10(floor), Math.log10(ymax) + 0.08]
    : undefined;

  const c = T();
  const layout = {
    paper_bgcolor: 'rgba(0,0,0,0)',
    plot_bgcolor: c.plotBg,
    margin: { l: 74, r: 18, t: 14, b: 64 },
    font: { family: '-apple-system, "Hiragino Sans", "Noto Sans JP", sans-serif', size: 11, color: c.axisFont },
    hovermode: 'x unified',
    hoverlabel: { bgcolor: c.hoverBg, bordercolor: c.hoverBorder, font: { size: 11, color: c.hoverText, family: 'ui-monospace, monospace' } },
    showlegend: false,
    xaxis: {
      type: state.xlog ? 'log' : 'linear',
      title: { text: t('axis.time'), font: { size: 11, color: c.axisTitle }, standoff: 10 },
      gridcolor: c.grid, zeroline: false,
      tickfont: { size: 10, color: c.tick }, ticks: 'outside', tickcolor: c.tickLine, ticklen: 4,
      showspikes: true, spikecolor: c.spike, spikethickness: 1, spikedash: 'dot', spikemode: 'across',
      tickvals: ticks ? ticks.map((t) => t.v) : undefined,
      ticktext: ticks ? ticks.map((t) => t.t) : undefined,
      rangemode: 'normal',
    },
    yaxis: {
      type: state.ylog ? 'log' : 'linear',
      title: { text: yTitle, font: { size: 11, color: c.axisTitle }, standoff: 12 },
      gridcolor: c.grid, zeroline: false,
      tickfont: { size: 10, color: c.tick }, ticks: 'outside', tickcolor: c.tickLine, ticklen: 4,
      exponentformat: 'power', showexponent: 'all',
      range: yRange,
    },
  };

  Plotly.react('plot-timeline', traces, layout, {
    responsive: true, displaylogo: false, displayModeBar: false, scrollZoom: false,
  }).then(() => { fitPlot('plot-timeline'); watchPlots(); });

  const modeTxt = t(state.mode === 'equilibrium' ? 'chart.sub.mode.equilibrium' : 'chart.sub.mode.pure');
  const supplyTxt = state.supply.type === 'none'
    ? ''
    : ' · ' + t('chart.sub.supply', {
      kind: t(`chart.sub.supply.${state.supply.type}`),
      rate: fmtActivity(state.supply.rate_bq),
    });
  $('#chart-sub').textContent = `${chainLabel(d)} · ${modeTxt} A₀=${fmtActivity(state.A0)}${supplyTxt}`
    + ` · ${t('chart.sub.points', { n: d.times.length })}`;

  renderLegend(cmap);
}

function renderLegend(cmap) {
  const box = $('#legend-timeline');
  const d = state.decay;
  if (!d) return;
  box.innerHTML = '';
  for (const n of d.nuclides) {
    const sym = n.symbol;
    const chip = document.createElement('button');
    chip.className = 'chip' + (state.hidden.has(sym) ? ' off' : '');
    chip.dataset.sym = sym;
    chip.title = `${sym} · T½ = ${fmtHalfLife(n.half_life_s)} · ${t(`decayMode.${n.decay_mode}`)}`;
    const v = valueAt(sym, state.hoverT || d.times[d.times.length - 1]);
    chip.innerHTML = `<span class="swatch" style="background:${cmap[sym].color}"></span>`
      + `<span class="nm">${sym}</span><span class="vl">${fmtActivity(v)}</span>`;
    chip.addEventListener('click', () => {
      if (state.hidden.has(sym)) state.hidden.delete(sym); else state.hidden.add(sym);
      renderTimeline();
    });
    box.appendChild(chip);
  }
  if (state.totals) {
    const sep = document.createElement('div');
    sep.className = 'sep';
    box.appendChild(sep);
    for (const [name, color] of [[t('timeline.total.alpha'), '#ff5d5d'], [t('timeline.total.beta'), '#4f94ff'], [t('timeline.total.gammaShort'), '#3fd47f']]) {
      const s = document.createElement('span');
      s.className = 'chip';
      s.style.cursor = 'default';
      s.innerHTML = `<span class="swatch" style="background:${color}"></span><span class="nm">${name}</span>`;
      box.appendChild(s);
    }
  }
}

function updateCursor(tv) {
  state.hoverT = tv;
  $('#cursor-time').textContent = tv === null
    ? t('chart.cursorNone')
    : t('chart.cursor', { t: fmtTime(tv) });
  if (!state.decay) return;
  const d = state.decay;
  const cmap = colorMap(state.chain);
  const chips = $$('#legend-timeline .chip[data-sym]');
  for (const chip of chips) {
    const sym = chip.dataset.sym;
    const vl = chip.querySelector('.vl');
    if (!vl) continue;
    const tt = tv === null ? d.times[d.times.length - 1] : tv;
    vl.textContent = fmtActivity(valueAt(sym, tt));
    const sw = chip.querySelector('.swatch');
    if (sw) sw.style.background = cmap[sym].color;
  }
}

/* ------------------------------------------------------------------ spectrum */
function sliderToTime(pos) {
  const lo = Math.log10(Math.max(state.tmin, 0.001));
  const hi = Math.log10(Math.max(state.tmax, state.tmin * 1.0001));
  return Math.pow(10, lo + (pos / 1000) * (hi - lo));
}

function timeToSlider(t) {
  const lo = Math.log10(Math.max(state.tmin, 0.001));
  const hi = Math.log10(Math.max(state.tmax, state.tmin * 1.0001));
  const clamped = Math.min(Math.max(t, Math.pow(10, lo)), Math.pow(10, hi));
  return Math.round(((Math.log10(clamped) - lo) / (hi - lo)) * 1000);
}

function detectorPayload() {
  const rad = state.rad;
  const type = state.det[rad] || (rad === 'gamma' ? 'hpge' : rad === 'alpha' ? 'si' : 'none');
  if (type === 'custom') {
    const c = state.custom[rad] || { fwhm_kev: 5, e_ref_kev: 1000 };
    return { type: 'custom', fwhm_kev: Number(c.fwhm_kev) || 5, e_ref_kev: Number(c.e_ref_kev) || 1000 };
  }
  return { type };
}

let specSeq = 0;

async function loadSpectrum() {
  const seq = ++specSeq;
  const body = {
    chain: state.chain, mode: state.mode, A0: state.A0, supply: state.supply,
    t_s: state.specT, radiation: state.rad, detector: detectorPayload(),
    tailing: {
      distance: { enabled: state.tailing.distance.on, distance_mm: Math.min(Number(state.tailing.distance.distance_mm) || 10, 10), radius_mm: Number(state.tailing.distance.radius_mm) || 12.5 },
      filter: { enabled: state.tailing.filter.on, layer_thickness_um: Number(state.tailing.filter.layer_thickness_um) || 40, lambda_um: Number(state.tailing.filter.lambda_um) || 10, density_gcc: Number(state.tailing.filter.density_gcc) || 0.24 },
      mylar: { enabled: state.tailing.mylar.on, thickness_um: Number(state.tailing.mylar.thickness_um) || 0.9 },
    },
  };
  $('#spec-status').innerHTML = t('spec.status.calculating');
  let res;
  try {
    res = await fetch('/api/spectrum', { method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body) });
  } catch (e) {
    $('#spec-status').textContent = t('status.apiDown');
    return;
  }
  if (seq !== specSeq) return;
  if (!res.ok) { $('#spec-status').textContent = t('status.calcError', { status: res.status }); return; }
  state.spec = await res.json();
  if (seq !== specSeq) return;
  renderSpectrum();
  localStorage.setItem('radonchain.specT', String(state.specT));
}

function renderSpectrum() {
  const s = state.spec;
  if (!s) return;
  const meta = RAD_META[s.radiation];
  const emev = s.energy.map((e) => e / 1000);
  const isBeta = s.radiation === 'beta';

  const trace = {
    x: emev, y: s.counts_per_kev.map((c) => (c > 0 ? c : null)),
    type: 'scatter', mode: 'lines', name: meta.label,
    line: { color: meta.color, width: 1.6, shape: isBeta ? 'spline' : 'linear' },
    fill: 'tozeroy',
    hovertemplate: `%{x:.3f} MeV　%{y:.4~g} /s/keV<extra></extra>`,
  };
  const rgb = { '#ff6b6b': '255,107,107', '#5aa2ff': '90,162,255', '#4ade80': '74,222,128' }[meta.color];
  trace.fillcolor = `rgba(${rgb},0.12)`;

  // ピーク帰属用の不可視マーカー（hover で核種がわかる）
  const pk = s.peaks.filter((p) => (p.centroid_kev ?? p.energy_kev) >= meta.range[0] * 1000 && (p.centroid_kev ?? p.energy_kev) <= meta.range[1] * 1000).slice(0, 24);
  const markerTrace = {
    x: pk.map((p) => (p.centroid_kev ?? p.energy_kev) / 1000),
    y: pk.map((p) => {
      const i = nearestIndex(s.energy, p.energy_kev);
      return Math.max(s.counts_per_kev[i], 1e-6);
    }),
    type: 'scatter', mode: 'markers',
    marker: { size: 9, color: currentTheme() === 'light' ? 'rgba(0,0,0,0.01)' : 'rgba(255,255,255,0.012)', line: { width: 0 } },
    customdata: pk.map((p) => [p.nuclide, p.energy_kev, p.intensity * 100, p.activity_bq]),
    hovertemplate: `<b>%{customdata[0]}</b> %{customdata[1]:.1f} keV<br>${t('th.intensity')} %{customdata[2]:.3~g}% ${t('th.activity')} %{customdata[3]:.4~g} Bq<extra></extra>`,
    showlegend: false,
  };

  const annotations = [];
  const placed = [];
  // 面積の大きい順に配置して間引き、描画順だけ最後に x 昇順へ直す。
  // （先にエネルギー順へ並べると、近接する微小ピークが大ピークの注記枠を奪ってしまう）
  const top = pk.slice().sort((a, b) => b.area_cps - a.area_cps).slice(0, 9);
  for (const p of top) {
    // 注記は「名目エネルギーの近傍で実際に最も高い点」に置く。
    // テーリング ON では重心が低エネルギー側の裾に寄るため、重心に置くと
    // 山頂から外れて別のピークを指しているように見える。
    const i0 = nearestIndex(s.energy, p.energy_kev - 50);
    const i1 = nearestIndex(s.energy, p.energy_kev + 50);
    let iApex = i0;
    for (let i = i0; i <= i1; i++) if (s.counts_per_kev[i] > s.counts_per_kev[iApex]) iApex = i;
    const peakY = s.counts_per_kev[iApex];
    if (!(peakY > 0)) continue;
    const xv = s.energy[iApex] / 1000;
    if (placed.some((x0) => Math.abs(x0 - xv) < (meta.range[1] - meta.range[0]) * 0.045)) continue;
    placed.push(xv);
    annotations.push({
      x: xv, y: peakY, text: `${p.nuclide} ${Math.round(p.energy_kev)}`, showarrow: false,
      yshift: 17, font: { size: 10, color: T().annText, family: 'ui-monospace, monospace' },
      bgcolor: T().annBg, borderpad: 2.5,
    });
  }

  annotations.sort((a, b) => a.x - b.x);

  const ymax = Math.max(...s.counts_per_kev.filter((v) => isFinite(v)));
  const c = T();
  const layout = {
    paper_bgcolor: 'rgba(0,0,0,0)',
    plot_bgcolor: c.plotBg,
    margin: { l: 76, r: 18, t: 34, b: 62 },
    font: { family: '-apple-system, "Hiragino Sans", "Noto Sans JP", sans-serif', size: 11, color: c.axisFont },
    hovermode: 'closest',
    hoverlabel: { bgcolor: c.hoverBg, bordercolor: c.hoverBorder, font: { size: 11, color: c.hoverText, family: 'ui-monospace, monospace' } },
    showlegend: false,
    annotations,
    xaxis: {
      title: { text: t('axis.energy'), font: { size: 11, color: c.axisTitle }, standoff: 10 },
      range: meta.range, gridcolor: c.grid, zeroline: false,
      tickfont: { size: 10, color: c.tick }, dtick: s.radiation === 'alpha' ? 0.5 : 0.2,
      ticks: 'outside', tickcolor: c.tickLine, ticklen: 4,
      showspikes: true, spikecolor: c.spike, spikethickness: 1, spikedash: 'dot',
    },
    yaxis: {
      title: { text: t('axis.counts'), font: { size: 11, color: c.axisTitle }, standoff: 10 },
      gridcolor: c.grid, zeroline: false,
      tickfont: { size: 10, color: c.tick }, rangemode: 'tozero',
      range: [0, ymax > 0 ? ymax * 1.18 : 1], exponentformat: 'power',
    },
  };

  Plotly.react('plot-spectrum', [trace, markerTrace], layout, {
    responsive: true, displaylogo: false, displayModeBar: false,
  }).then(() => { fitPlot('plot-spectrum'); watchPlots(); });

  const detName = detectorLabel(s.detector.type, s.radiation);
  $('#spec-title').textContent = t(`spec.title.${s.radiation}`);
  $('#spec-sub').textContent = t('spec.sub', {
    label: chainLabel(s), t: fmtTime(s.t_s), det: detName,
  });
  $('#spec-det-badge').textContent = s.radiation === 'beta'
    ? t('spec.badge.betaApprox')
    : t('spec.badge.detector', {
      det: detName, fwhm: s.detector.fwhm_kev.toPrecision(3), eref: s.detector.e_ref_kev,
    });

  const total = s.counts_per_kev.reduce((a, b) => a + b, 0) * (s.energy.length > 1 ? (s.energy[1] - s.energy[0]) : 0);
  $('#spec-status').innerHTML = t('spec.status.summary', { rate: fmtRate(total), n: s.peaks.length });

  const tail = s.tailing || {};
  const tOn = [
    tail.distance?.enabled ? t('tailing.term.distance', { d: tail.distance.distance_mm, r: tail.distance.radius_mm }) : null,
    tail.filter?.enabled ? t('tailing.term.filter', {
      layer: tail.filter.layer_thickness_um, lambda: tail.filter.lambda_um, rho: tail.filter.density_gcc,
    }) : null,
    tail.mylar?.enabled ? t('tailing.term.mylar', { t: tail.mylar.thickness_um }) : null,
  ].filter(Boolean);
  const notes = {
    alpha: t('note.alpha')
      + (tOn.length ? ' ' + t('note.tailing', { terms: tOn.join(' / ') }) : ''),
    beta: t('note.beta'),
    gamma: t('note.gamma'),
  };
  $('#spec-note').innerHTML = notes[s.radiation];

  renderPeaks(s, meta);
}

function nearestIndex(arr, v) {
  let lo = 0, hi = arr.length - 1;
  while (hi - lo > 1) { const mid = (lo + hi) >> 1; if (arr[mid] > v) hi = mid; else lo = mid; }
  return Math.abs(arr[lo] - v) <= Math.abs(arr[hi] - v) ? lo : hi;
}

function renderPeaks(s, meta) {
  const body = $('#peak-body');
  body.innerHTML = '';
  const rows = s.peaks
    .filter((p) => p.energy_kev >= meta.range[0] * 1000 && p.energy_kev <= meta.range[1] * 1000)
    .slice(0, 20);
  if (!rows.length) {
    body.innerHTML = `<tr><td colspan="5" style="color:var(--dim)">${t('peaks.none')}</td></tr>`;
  }
  for (const p of rows) {
    const tr = document.createElement('tr');
    const color = PALETTE[state.data.nuclides[p.nuclide].decay_mode][0];
    // 線のエネルギーは名目値。テーリング ON では重心が低エネルギー側へ寄るので
    // 併記して「値がずれて見える」混乱を避ける。
    const ec = p.centroid_kev ?? p.energy_kev;
    const shifted = Math.abs(ec - p.energy_kev) > 1.0;
    const e = s.radiation === 'beta' ? `≤ ${p.energy_kev.toFixed(0)}` : p.energy_kev.toFixed(0);
    const sub = shifted ? `<span style="color:var(--dim);font-size:10px">${t('peaks.centroid', { v: ec.toFixed(0) })}</span>` : '';
    tr.innerHTML = `<td class="num">${e} <span style="color:var(--dim);font-size:10px">keV</span>${sub}</td>`
      + `<td><span class="tag"><i style="background:${color}"></i>${p.nuclide}</span></td>`
      + `<td class="num">${(p.intensity * 100).toPrecision(3)} %</td>`
      + `<td class="num">${fmtRate(p.area_cps)}</td>`
      + `<td class="num" style="color:var(--muted)">${fmtActivity(p.activity_bq)}</td>`;
    body.appendChild(tr);
  }
  $('#peak-sub').textContent = s.radiation === 'beta'
    ? t('peaks.sub.beta')
    : t('peaks.sub.time', { t: fmtTime(s.t_s) });
}

/* ------------------------------------------------------------------ scheme */
function svgEl(tag, attrs = {}) {
  const el = document.createElementNS('http://www.w3.org/2000/svg', tag);
  for (const k in attrs) el.setAttribute(k, attrs[k]);
  return el;
}

function renderScheme() {
  const key = state.schemeChain;
  const chain = state.data.chains[key];
  const nucs = state.data.nuclides;
  const members = chain.members;
  const wrap = $('#scheme-wrap');
  wrap.innerHTML = '';

  // 行・列の決定（major 分岐を主列、minor 分岐を副列に置く）
  const row = {}, col = {}, colSet = {};
  for (const m of members) row[m] = 0;
  col[members[0]] = 0;
  colSet[members[0]] = true;
  for (const sym of members) {
    const ds = nucs[sym].daughters || [];
    if (!ds.length) continue;
    const sorted = ds.length === 1 ? ds : ds.slice().sort((a, b) => b.branch - a.branch);
    sorted.forEach((dd, k) => {
      const d = dd.nuclide;
      row[d] = Math.max(row[d] ?? 0, row[sym] + 1);
      const want = (col[sym] ?? 0) + (ds.length > 1 && k > 0 ? 1 : 0);
      if (!colSet[d]) { col[d] = want; colSet[d] = true; }
      else col[d] = Math.min(col[d], want);
    });
  }
  for (const m of members) col[m] = col[m] ?? 0;

  const NODE_W = 178, NODE_H = 60, ROW_GAP = 84, TOP = 26;
  const COLS = [40, 420, 800];
  const maxRow = Math.max(...members.map((m) => row[m]));
  const maxCol = Math.max(...members.map((m) => col[m]));
  const W = COLS[maxCol] + NODE_W + 40;
  const H = TOP + (maxRow + 1) * ROW_GAP + 30;

  const svg = svgEl('svg', { class: 'scheme', viewBox: `0 0 ${W} ${H}`, width: W, height: H, xmlns: 'http://www.w3.org/2000/svg' });
  const defs = svgEl('defs');
  for (const [id, color] of [['ah', '#ff6b6b'], ['bh', '#5aa2ff']]) {
    const marker = svgEl('marker', { id, viewBox: '0 0 10 10', refX: '9', refY: '5', markerWidth: '6', markerHeight: '6', orient: 'auto-start-reverse' });
    marker.appendChild(svgEl('path', { d: 'M 0 0 L 10 5 L 0 10 z', fill: color }));
    defs.appendChild(marker);
  }
  svg.appendChild(defs);

  const pos = (sym) => ({
    x: COLS[col[sym]] + NODE_W / 2,
    y: TOP + row[sym] * ROW_GAP + NODE_H / 2,
  });

  // 矢印
  for (const sym of members) {
    const nuc = nucs[sym];
    const ds = nuc.daughters || [];
    if (!ds.length) continue;
    const p = pos(sym);
    const m = massOf(sym);
    for (const dd of ds) {
      const c = pos(dd.nuclide);
      const isAlpha = massOf(dd.nuclide) === m - 4;
      const color = isAlpha ? '#ff6b6b' : '#5aa2ff';
      const x1 = p.x, y1 = p.y + NODE_H / 2;
      const x2 = c.x, y2 = c.y - NODE_H / 2 - 2;
      const d = Math.abs(x1 - x2) < 1
        ? `M ${x1} ${y1} L ${x2} ${y2}`
        : `M ${x1} ${y1} C ${x1} ${(y1 + y2) / 2} ${x2} ${(y1 + y2) / 2} ${x2} ${y2}`;
      svg.appendChild(svgEl('path', {
        d, fill: 'none', stroke: color, 'stroke-width': 1.6, 'stroke-opacity': 0.85,
        'marker-end': `url(#${isAlpha ? 'ah' : 'bh'})`,
      }));

      // ラベル
      let txt;
      if (isAlpha) {
        const line = (nuc.alpha_lines || [])[0];
        txt = line ? `α ${(line[0] / 1000).toFixed(2)} MeV` : 'α';
      } else {
        txt = nuc.beta_max_kev ? `β⁻ ${(nuc.beta_max_kev / 1000).toFixed(2)} MeV` : 'β⁻';
      }
      if (ds.length > 1) txt += `　${(dd.branch * 100).toFixed(2)}%`;
      const lx = Math.abs(x1 - x2) < 1 ? x1 + 9 : (x1 + x2) / 2 + (x2 > x1 ? 6 : -6);
      const ly = (y1 + y2) / 2 + 3;
      const label = svgEl('text', {
        x: lx, y: ly, class: 'arrow-label', fill: color, 'fill-opacity': 0.82,
        'text-anchor': Math.abs(x1 - x2) < 1 ? 'start' : 'middle',
      });
      label.textContent = txt;
      svg.appendChild(label);
    }
  }

  // ノード
  for (const sym of members) {
    const nuc = nucs[sym];
    const p = pos(sym);
    const mode = nuc.decay_mode;
    const stroke = mode === 'alpha' ? '#ff6b6b' : mode === 'beta' ? '#5aa2ff' : mode === 'mixed' ? '#ffab5e' : T().nodeStableStroke;
    const g = svgEl('g', { class: 'node' });
    g.appendChild(svgEl('rect', {
      x: p.x - NODE_W / 2, y: p.y - NODE_H / 2, width: NODE_W, height: NODE_H, rx: 12,
      fill: mode === 'stable' ? T().nodeFillStable : T().nodeFill,
      stroke, 'stroke-width': 1.5, 'stroke-opacity': mode === 'stable' ? 0.55 : 0.9,
      'stroke-dasharray': mode === 'stable' ? '4 3' : 'none',
    }));
    // 左のアクセント
    g.appendChild(svgEl('rect', {
      x: p.x - NODE_W / 2 + 0.75, y: p.y - NODE_H / 2 + 12, width: 2.5, height: NODE_H - 24,
      rx: 1.5, fill: stroke, 'fill-opacity': 0.9,
    }));
    const t1 = svgEl('text', { x: p.x - NODE_W / 2 + 16, y: p.y - 4, class: 'node-title', fill: T().nodeText });
    t1.textContent = sym;
    g.appendChild(t1);
    const t2 = svgEl('text', { x: p.x - NODE_W / 2 + 16, y: p.y + 15, class: 'node-hl', fill: T().nodeSub });
    t2.textContent = `T½ ${fmtHalfLife(nuc.half_life_s)}`;
    g.appendChild(t2);

    // γ マーカー
    const gy = (nuc.gamma_lines || []).reduce((a, b) => a + b[1], 0);
    if (gy > 0) {
      g.appendChild(svgEl('circle', { cx: p.x + NODE_W / 2 - 15, cy: p.y - NODE_H / 2 + 14, r: 3.2, fill: 'var(--gamma)', 'fill-opacity': 0.85 }));
      const t3 = svgEl('text', { x: p.x + NODE_W / 2 - 23, y: p.y - NODE_H / 2 + 18, class: 'node-hl', fill: 'var(--gamma)', 'text-anchor': 'end' });
      t3.textContent = `γ ${gy.toPrecision(3)}`;
      g.appendChild(t3);
    }
    const tip = svgEl('title');
    tip.textContent = `${sym}\n${t('scheme.tip.halflife', { v: fmtHalfLife(nuc.half_life_s) })}`
      + `\n${t('scheme.tip.mode', { v: t(`decayMode.${mode}`) })}`
      + ((nuc.alpha_lines || []).length ? `\n${t('scheme.tip.alpha', { v: nuc.alpha_lines.map((a) => `${a[0]} keV (${(a[1] * 100).toFixed(2)}%)`).join(', ') })}` : '')
      + (nuc.beta_max_kev ? `\n${t('scheme.tip.betaEnd', { v: nuc.beta_max_kev })}` : '')
      + ((nuc.gamma_lines || []).length ? `\n${t('scheme.tip.gamma', { v: nuc.gamma_lines.map((a) => `${a[0]} keV`).join(', ') })}` : '');
    g.appendChild(tip);
    svg.appendChild(g);
  }

  wrap.appendChild(svg);

  // 右側の内訳テーブル
  const rows = members.map((sym) => {
    const n = nucs[sym];
    const [fa, fb] = branchSplit(sym, n.decay_mode, n.daughters || []);
    const aLine = (n.alpha_lines || [])[0];
    const gy = (n.gamma_lines || []).reduce((a, b) => a + b[1], 0);
    const modeTag = n.decay_mode === 'stable'
      ? `<span style="color:var(--dim)">${t('scheme.stableTag')}</span>`
      : n.decay_mode === 'mixed'
        ? `<span style="color:var(--mix)">α ${(fa * 100).toFixed(2)}% / β⁻ ${(fb * 100).toFixed(2)}%</span>`
        : n.decay_mode === 'alpha' ? '<span style="color:var(--alpha)">α</span>' : '<span style="color:var(--beta)">β⁻</span>';
    const main = aLine
      ? `α ${aLine[0]} keV${(n.alpha_lines || []).length > 1 ? ' ' + t('scheme.others') : ''}`
      : (n.beta_max_kev ? `β⁻ ≤ ${Math.round(n.beta_max_kev)} keV` : '—');
    return `<tr><td class="sym">${sym}</td><td class="num">${fmtHalfLife(n.half_life_s)}</td>`
      + `<td>${modeTag}</td><td class="num" style="color:var(--text-2)">${main}</td>`
      + `<td class="num">${gy ? gy.toPrecision(3) : '—'}</td></tr>`;
  }).join('');
  const body = $('#scheme-side-body');
  if (body) body.innerHTML = rows;
  const sub = $('#scheme-side-sub');
  if (sub) sub.textContent = t('scheme.side.sub', {
    label: chainLabel(chain), n: members.length, steps: Math.max(0, members.length - 1),
  });
  renderHalfLifeLadder(chain);
}

function renderHalfLifeLadder(chain) {
  const box = $('#half-life-chart');
  if (!box) return;
  const nucs = state.data.nuclides;
  const members = chain.members;
  const vals = members.map((m) => nucs[m].half_life_s).filter((v) => v != null && v > 0);
  const loL = Math.floor(Math.log10(Math.min(...vals))) - 0.2;
  const hiL = Math.ceil(Math.log10(Math.max(...vals))) + 0.45;
  const W = 540, LEFT = 96, RIGHT = 56, ROW = 24, TOP = 28;
  const H = TOP + members.length * ROW + 4;
  const xs = (v) => LEFT + ((Math.log10(v) - loL) / (hiL - loL)) * (W - LEFT - RIGHT);
  const svg = svgEl('svg', { viewBox: `0 0 ${W} ${H}`, width: '100%', height: H, xmlns: 'http://www.w3.org/2000/svg' });

  // 桁数が多いと目盛り文字が連結するので、幅に応じて間引く（最小 44 px 間隔）
  const decades = Math.floor(hiL) - Math.ceil(loL) + 1;
  const step = Math.max(1, Math.ceil((44 * decades) / (W - LEFT - RIGHT)));
  for (let e = Math.ceil(loL); e <= Math.floor(hiL); e++) {
    const major = (e - Math.ceil(loL)) % step === 0;
    const gx = xs(Math.pow(10, e));
    svg.appendChild(svgEl('line', {
      x1: gx, x2: gx, y1: major ? TOP - 7 : TOP - 3, y2: H - 4,
      stroke: T().grid, 'stroke-width': 1, 'stroke-opacity': major ? 1 : 0.5,
    }));
    if (!major) continue;
    const tick = svgEl('text', {
      x: gx, y: 13, fill: T().nodeText, 'font-size': 9, 'text-anchor': 'middle',
      'font-family': 'ui-monospace, monospace',
    });
    tick.textContent = fmtTimeTick(Math.pow(10, e));
    svg.appendChild(tick);
  }

  members.forEach((sym, i) => {
    const n = nucs[sym];
    const y = TOP + i * ROW;
    const mode = n.decay_mode;
    const color = mode === 'alpha' ? '#ff6b6b' : mode === 'beta' ? '#5aa2ff' : mode === 'mixed' ? '#ffab5e' : T().nodeStableStroke;
    const lbl = svgEl('text', {
      x: LEFT - 8, y: y + 12, fill: T().nodeText, 'font-size': 10, 'text-anchor': 'end',
      'font-family': 'ui-monospace, monospace',
    });
    lbl.textContent = sym;
    svg.appendChild(lbl);

    if (n.half_life_s == null) {
      const stableTxt = svgEl('text', { x: LEFT + 2, y: y + 12, fill: T().axisTitle, 'font-size': 9.5 });
      stableTxt.textContent = t('ladder.stable');
      svg.appendChild(stableTxt);
      return;
    }
    const x2 = xs(n.half_life_s);
    svg.appendChild(svgEl('rect', {
      x: LEFT, y: y + 4, width: Math.max(1.5, x2 - LEFT), height: 10, rx: 3,
      fill: color, 'fill-opacity': 0.5, stroke: color, 'stroke-opacity': 0.55, 'stroke-width': 0.8,
    }));
    const near = x2 > W - 74;
    const hlTxt = svgEl('text', {
      x: near ? x2 - 6 : x2 + 6, y: y + 12.5, fill: T().ladderText, 'font-size': 9,
      'text-anchor': near ? 'end' : 'start', 'font-family': 'ui-monospace, monospace',
    });
    hlTxt.textContent = fmtHalfLife(n.half_life_s);
    svg.appendChild(hlTxt);
  });

  box.innerHTML = '';
  box.appendChild(svg);
}


/* ------------------------------------------------------------------ pages */
function setPage(name) {
  state.page = name;
  $$('.tab').forEach((t) => t.classList.toggle('active', t.dataset.page === name));
  $$('.page').forEach((p) => p.classList.toggle('active', p.id === `page-${name}`));
  if (name === 'timeline') {
    requestAnimationFrame(() => { if (window.Plotly) Plotly.Plots.resize('plot-timeline'); });
  } else if (name === 'spectrum') {
    syncSpecControls();
    loadSpectrum();
    requestAnimationFrame(() => { if (window.Plotly) Plotly.Plots.resize('plot-spectrum'); });
  } else if (name === 'scheme') {
    renderScheme();
  } else if (name === 'rntn') {
    if (state.rntn) requestAnimationFrame(() => { if (window.Plotly) Plotly.Plots.resize('plot-rntn'); });
  }
  history.replaceState(null, '', `#${name}`);
}

function syncSpecControls() {
  const t = Math.min(Math.max(state.specT, Math.pow(10, Math.log10(Math.max(state.tmin, 0.001)))), Math.max(state.tmax, state.tmin * 1.0001));
  state.specT = t;
  $('#t-slider').value = String(timeToSlider(t));
  $('#t-input').value = fmtInputTime(t);
  $('#spec-time-label').textContent = fmtTime(t);
}

function fmtInputTime(t) {
  if (t >= 31557600) return `${(t / 31557600).toPrecision(3)}y`;
  if (t >= 86400) return `${(t / 86400).toPrecision(3)}d`;
  if (t >= 3600) return `${(t / 3600).toPrecision(3)}h`;
  if (t >= 60) return `${(t / 60).toPrecision(3)}m`;
  return `${parseFloat(t.toPrecision(4))}s`;
}

/* ------------------------------------------------------------------ wiring */
function applyRange(key) {
  const map = {
    '3h': [0.1, 3 * 3600], '24h': [0.1, 86400], '30d': [0.1, 30 * 86400],
    '1y': [0.1, 31557600], '10y': [0.1, 10 * 31557600],
  };
  $$('#range-chips button').forEach((b) => b.classList.toggle('on', b.dataset.range === key));
  if (!map[key]) return;
  state.tmin = map[key][0];
  state.tmax = map[key][1];
  $('#tmin').value = String(state.tmin);
  $('#tmax').value = String(state.tmax);
  clampSpecT();
  loadDecay();
}

function clampSpecT() {
  const lo = 0.1, hi = Math.max(state.tmax, 1);
  if (!(state.specT >= lo && state.specT <= hi)) state.specT = Math.min(hi, Math.max(lo, hi / 8));
  syncSpecControls();
}

function markCustomRange() {
  $$('#range-chips button').forEach((b) => b.classList.toggle('on', b.dataset.range === 'custom'));
}

function updateDetectorOptions() {
  const sel = $('#detector');
  const opts = DETECTORS[state.rad];
  sel.innerHTML = '';
  for (const o of opts) {
    const el = document.createElement('option');
    el.value = o.v; el.textContent = t(o.labelKey);
    sel.appendChild(el);
  }
  const cur = state.det[state.rad] || opts[0].v;
  sel.value = cur;
  $('#det-custom').classList.toggle('hidden', cur !== 'custom');
  if (cur === 'custom') {
    const c = state.custom[state.rad];
    $('#det-fwhm').value = String(c.fwhm_kev);
    $('#det-eref').value = String(c.e_ref_kev);
  }
  sel.disabled = opts.length <= 1;
  $('#detector').style.opacity = opts.length <= 1 ? 0.55 : 1;
  $('#tailing-group').classList.toggle('hidden', state.rad !== 'alpha');
}

function syncCustomDetInputs() {
  const c = state.custom[state.rad] || { fwhm_kev: 5, e_ref_kev: 1000 };
  $('#det-fwhm').value = String(c.fwhm_kev);
  $('#det-eref').value = String(c.e_ref_kev);
}

/* ------------------------------------------------------------------ language */
function switchLocale(code) {
  I18N.setLocale(code).then(() => {
    // Static markup is translated by applyStatic(); rerender what is derived from it.
    applyTheme(currentTheme(), { rerender: true });
    updateModeHint();
    updateSupplyHint();
    updateDetectorOptions();
    renderTailParams();
    updateCursor(state.hoverT);
    if (state.rntn) renderRntn();
  }).catch((err) => console.error('i18n:', err));
}

function init() {
  // タブ
  $$('.tab').forEach((tab) => tab.addEventListener('click', () => setPage(tab.dataset.page)));

  // 系列
  $$('#chain-seg button').forEach((b) => b.addEventListener('click', () => {
    state.chain = b.dataset.chain;
    $$('#chain-seg button').forEach((x) => x.classList.toggle('on', x === b));
    state.hidden.clear();
    clampSpecT();
    loadDecay();
  }));

  // 初期条件
  $$('#mode-seg button').forEach((b) => b.addEventListener('click', () => {
    state.mode = b.dataset.mode;
    $$('#mode-seg button').forEach((x) => x.classList.toggle('on', x === b));
    updateModeHint();
    loadDecay();
  }));

  $('#a0').addEventListener('input', debounce((e) => {
    const v = parseFloat(e.target.value);
    if (isFinite(v) && v >= 0) { state.A0 = v; loadDecay(); }
  }, 220));

  // 供給
  $('#supply-type').addEventListener('change', (e) => {
    state.supply.type = e.target.value;
    $('#supply-extra').classList.toggle('hidden', state.supply.type === 'none');
    $('#supply-tau-row').style.display = state.supply.type === 'decay_feed' ? 'flex' : 'none';
    updateSupplyHint();
    loadDecay();
  });
  $('#supply-rate').addEventListener('input', debounce((e) => {
    const v = parseFloat(e.target.value);
    if (isFinite(v) && v >= 0) { state.supply.rate_bq = v; loadDecay(); }
  }, 220));
  $('#supply-tau').addEventListener('input', debounce((e) => {
    const v = parseFloat(e.target.value);
    if (isFinite(v) && v > 0) { state.supply.tau_s = v; loadDecay(); }
  }, 220));

  // 時間範囲
  $$('#range-chips button').forEach((b) => b.addEventListener('click', () => {
    if (b.dataset.range === 'custom') {
      $$('#range-chips button').forEach((x) => x.classList.toggle('on', x === b));
      $('#tmax').focus();
      return;
    }
    applyRange(b.dataset.range);
  }));
  for (const id of ['#tmin', '#tmax']) {
    $(id).addEventListener('input', debounce(() => {
      const a = parseFloat($('#tmin').value), b = parseFloat($('#tmax').value);
      if (!isFinite(a) || !isFinite(b) || a <= 0 || b <= a) return;
      state.tmin = a; state.tmax = b;
      markCustomRange();
      clampSpecT();
      loadDecay();
    }, 260));
  }

  // 表示トグル
  const toggles = [
    ['#tg-xlog', 'xlog'], ['#tg-ylog', 'ylog'], ['#tg-totals', 'totals'],
  ];
  for (const [sel, key] of toggles) {
    $(sel).addEventListener('click', () => {
      state[key] = !state[key];
      $(sel).classList.toggle('on', state[key]);
      renderTimeline();
    });
  }

  // hover → カーソル（Plotly の軸変換を使うので log/linear 両対応）
  const plot = $('#plot-timeline');
  plot.addEventListener('pointermove', (ev) => {
    const d = state.decay;
    const fl = plot._fullLayout;
    if (!d || !fl || !fl.xaxis) return;
    const ax = fl.xaxis;
    const bb = plot.getBoundingClientRect();
    const px = ev.clientX - bb.left - ax._offset;
    if (px < 0 || px > ax._length) return;
    const r = ax.range;
    const frac = px / ax._length;
    const xval = ax.type === 'log'
      ? Math.pow(10, r[0] + frac * (r[1] - r[0]))
      : r[0] + frac * (r[1] - r[0]);
    if (!isFinite(xval) || xval <= 0) return;
    updateCursor(xval);
  });
  plot.addEventListener('pointerleave', () => updateCursor(null));

  $('#goto-spectrum').addEventListener('click', () => {
    const t = state.hoverT ?? Math.max(state.tmax / 8, 0.1);
    state.specT = Math.min(Math.max(t, 0.1), state.tmax);
    setPage('spectrum');
  });

  // スペクトル操作
  $('#t-slider').addEventListener('input', (e) => {
    state.specT = sliderToTime(Number(e.target.value));
    $('#t-input').value = fmtInputTime(state.specT);
    $('#spec-time-label').textContent = fmtTime(state.specT);
    loadSpectrum();
  });
  const applyTInput = () => {
    const t = parseTimeInput($('#t-input').value);
    if (t === null) { $('#t-input').value = fmtInputTime(state.specT); return; }
    state.specT = Math.min(Math.max(t, 0.1), Math.max(state.tmax, 1));
    syncSpecControls();
    loadSpectrum();
  };
  $('#t-input').addEventListener('change', applyTInput);
  $('#t-input').addEventListener('keydown', (e) => { if (e.key === 'Enter') applyTInput(); });

  $$('#rad-seg button').forEach((b) => b.addEventListener('click', () => {
    state.rad = b.dataset.rad;
    $$('#rad-seg button').forEach((x) => x.classList.toggle('on', x === b));
    updateDetectorOptions();
    loadSpectrum();
  }));
  $('#detector').addEventListener('change', (e) => {
    state.det[state.rad] = e.target.value;
    $('#det-custom').classList.toggle('hidden', e.target.value !== 'custom');
    if (e.target.value === 'custom') syncCustomDetInputs();
    loadSpectrum();
  });
  for (const id of ['#det-fwhm', '#det-eref']) {
    $(id).addEventListener('input', debounce(() => {
      const f = parseFloat($('#det-fwhm').value), r = parseFloat($('#det-eref').value);
      if (!(f > 0) || !(r > 0)) return;
      state.custom[state.rad] = { fwhm_kev: f, e_ref_kev: r };
      loadSpectrum();
    }, 260));
  }

  // 壊変図式
  $$('#scheme-seg button').forEach((b) => b.addEventListener('click', () => {
    state.schemeChain = b.dataset.chain;
    $$('#scheme-seg button').forEach((x) => x.classList.toggle('on', x === b));
    renderScheme();
  }));

  $('#theme-toggle').addEventListener('click', () => {
    applyTheme(currentTheme() === 'dark' ? 'light' : 'dark');
  });

  // 表示言語
  $$('#lang-seg button').forEach((b) => b.addEventListener('click', () => switchLocale(b.dataset.lang)));

  // Rn/Tn 比
  $('#rntn-file').addEventListener('change', async (e) => {
    const file = e.target.files && e.target.files[0];
    if (!file) return;
    const text = await file.text();
    const { rows, firstT } = parseRntnText(text, $('#rntn-tunit').value);
    if (rows.length < 4) { setRntnStatus(t('rntn.status.badData')); e.target.value = ''; return; }
    if (firstT > 0 && !(parseFloat($('#rntn-delay').value) > 0)) {
      $('#rntn-delay').value = String(Math.round(firstT * 10) / 10);
    }
    setRntnData(rows);
    e.target.value = '';
  });
  $('#rntn-sample').addEventListener('click', async () => {
    try {
      const res = await fetch('/api/rntn/sample');
      if (!res.ok) throw new Error(`HTTP ${res.status}`);
      const data = await res.json();
      setRntnData(data.points, data);
    } catch (e) {
      setRntnStatus(t('status.apiDown'));
    }
  });
  $('#rntn-run').addEventListener('click', runRntn);
  $('#rntn-export').addEventListener('click', exportRntn);
  for (const id of ['#rntn-tg-fitbg', '#rntn-tg-eq']) {
    $(id).addEventListener('click', () => $(id).classList.toggle('on'));
  }
  applyTheme(currentTheme(), { rerender: false });

  $('#export-timeline').addEventListener('click', () => exportFigure('timeline'));
  $('#export-spectrum').addEventListener('click', () => exportFigure('spectrum'));

  updateModeHint();
  updateSupplyHint();
  updateDetectorOptions();
  initTailingUI();

  // 起動
  const hash = (location.hash || '').replace('#', '');
  const params = new URLSearchParams(location.search);
  const qp = params.get('t');
  if (qp && parseTimeInput(qp)) state.specT = parseTimeInput(qp);
  else {
    const ls = localStorage.getItem('radonchain.specT');
    if (ls && isFinite(parseFloat(ls))) state.specT = parseFloat(ls);
  }
  loadDecay();
  if (hash === 'spectrum' || hash === 'scheme') setPage(hash);
}

function updateModeHint() {
  $('#mode-hint').innerHTML = t(state.mode === 'equilibrium' ? 'hint.equilibrium' : 'hint.pure');
}

function updateSupplyHint() {
  const el = $('#supply-hint');
  el.textContent = t(`hint.supply.${state.supply.type}`);
}

/* ------------------------------------------------------------------ エクスポート */
async function exportFigure(kind) {
  const data = kind === 'timeline' ? state.decay : state.spec;
  if (!data) return;
  const fmt = $(`#exp-fmt-${kind}`).value;
  const btn = $(`#export-${kind}`);
  const label = btn.textContent;
  btn.textContent = t('btn.export.generating'); btn.disabled = true;
  try {
    const res = await fetch('/api/export/figure', {
      method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ kind, format: fmt, data }),
    });
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const blob = await res.blob();
    const d = new Date();
    const ts = `${d.getFullYear()}${String(d.getMonth()+1).padStart(2,'0')}${String(d.getDate()).padStart(2,'0')}-${String(d.getHours()).padStart(2,'0')}${String(d.getMinutes()).padStart(2,'0')}`;
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `radonchain-${kind}-${state.chain}-${ts}.${fmt}`;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 5000);
    btn.textContent = label;
  } catch (e) {
    btn.textContent = t('btn.export.failed');
    setTimeout(() => { btn.textContent = label; }, 1500);
  } finally {
    btn.disabled = false;
  }
}

/* ------------------------------------------------------------------ αテーリング UI */
const TAIL_FIELDS = {
  distance: [
    { key: 'distance_mm', labelKey: 'tail.distance_mm', step: 0.5, min: 0.5, max: 10 },
    { key: 'radius_mm', labelKey: 'tail.radius_mm', step: 0.5, min: 0.5 },
  ],
  filter: [
    { key: 'layer_thickness_um', labelKey: 'tail.layer_thickness_um', step: 5, min: 1 },
    { key: 'lambda_um', labelKey: 'tail.lambda_um', step: 1, min: 0.5 },
    { key: 'density_gcc', labelKey: 'tail.density_gcc', step: 0.01, min: 0.01 },
  ],
  mylar: [
    { key: 'thickness_um', labelKey: 'tail.thickness_um', step: 0.1, min: 0.1 },
  ],
};

function renderTailParams() {
  const box = $('#tail-params');
  box.innerHTML = '';
  for (const [name, fields] of Object.entries(TAIL_FIELDS)) {
    const cur = state.tailing[name];
    if (!cur.on) continue;
    for (const f of fields) {
      const label = document.createElement('label');
      label.className = 'mini';
      label.textContent = t(f.labelKey);
      const input = document.createElement('input');
      input.type = 'number';
      input.min = String(f.min);
      if (f.max) input.max = String(f.max);
      input.step = String(f.step);
      input.value = String(cur[f.key]);
      input.addEventListener('input', debounce(() => {
        let v = parseFloat(input.value);
        if (!isFinite(v) || v < f.min) return;
        if (f.max) v = Math.min(v, f.max);
        cur[f.key] = v; loadSpectrum();
      }, 300));
      label.appendChild(input);
      box.appendChild(label);
    }
  }
  box.classList.toggle('hidden', !box.children.length);
}

function initTailingUI() {
  const group = $('#tailing-group');
  $$('#tail-chips button').forEach((b) => {
    b.classList.toggle('on', state.tailing[b.dataset.tail].on);
    b.addEventListener('click', () => {
      const key = b.dataset.tail;
      state.tailing[key].on = !state.tailing[key].on;
      b.classList.toggle('on', state.tailing[key].on);
      renderTailParams();
      loadSpectrum();
    });
  });
  renderTailParams();
}

/* ------------------------------------------------------------------ Rn/Tn ratio */
const RN_UNIT_MIN = { min: 1, s: 1 / 60, h: 60 };

/** Parse "elapsed, cpm[, interval]" rows. The first row is the start of counting. */
function parseRntnText(text, unit) {
  const f = RN_UNIT_MIN[unit] ?? 1;
  const num = (v) => parseFloat(String(v).replace(',', '.'));
  const rows = [];
  for (const line of String(text || '').split(/\r?\n/)) {
    const s = line.trim();
    if (!s || s.startsWith('#')) continue;
    const tok = s.split(/[,\t;]+|\s+/).filter((x) => x !== '');
    if (tok.length < 2) continue;
    const a = num(tok[0]);
    const b = num(tok[1]);
    if (!isFinite(a) || !isFinite(b)) continue;
    const c = tok.length > 2 ? num(tok[2]) : NaN;
    rows.push({ t_min: a * f, cpm: b, interval_min: isFinite(c) && c > 0 ? c * f : undefined });
  }
  rows.sort((p, q) => p.t_min - q.t_min);
  const firstT = rows.length ? rows[0].t_min : 0;
  if (firstT !== 0) {
    for (const r of rows) r.t_min = Math.max(0, Math.round((r.t_min - firstT) * 1e6) / 1e6);
  }
  return { rows, firstT };
}

function setRntnStatus(msg) {
  const el = $('#rntn-sub');
  if (el) el.textContent = msg;
}

function setRntnData(rows, meta = null) {
  if (!rows || rows.length < 4) { setRntnStatus(t('rntn.status.badData')); return; }
  $('#rntn-paste').value = rows
    .map((r) => `${(+r.t_min).toFixed(2)},${r.cpm}${r.interval_min ? ',' + r.interval_min : ''}`)
    .join('\n');
  $('#rntn-tunit').value = 'min';
  if (meta) {
    if (meta.sampling_min != null) $('#rntn-sampling').value = String(meta.sampling_min);
    if (meta.delay_min != null) $('#rntn-delay').value = String(meta.delay_min);
    if (meta.background_cpm != null) $('#rntn-bg').value = String(meta.background_cpm);
  }
  state.rntn = null;
  state.rntnBody = null;
  $('#rntn-export').disabled = true;
  $('#rntn-badge').textContent = '—';
  setRntnStatus(t('rntn.status.loaded', { n: rows.length }));
}

function rntnBody() {
  const parsed = parseRntnText($('#rntn-paste').value, $('#rntn-tunit').value);
  const rows = parsed.rows;
  if (rows.length < 4) return null;
  const num = (sel, dflt) => {
    const v = parseFloat($(sel).value);
    return isFinite(v) ? v : dflt;
  };
  const fitBg = $('#rntn-tg-fitbg').classList.contains('on');
  const flowRaw = $('#rntn-flow').value.trim();
  const flow = flowRaw === '' ? null : parseFloat(flowRaw);
  return {
    points: rows,
    sampling_min: Math.max(num('#rntn-sampling', 60), 0),
    delay_min: Math.max(num('#rntn-delay', 10), 0),
    background_cpm: fitBg ? null : Math.max(num('#rntn-bg', 0), 0),
    fit_background: fitBg,
    flow_lpm: isFinite(flow) && flow > 0 ? flow : null,
    efficiency: Math.min(Math.max(num('#rntn-eff', 1), 1e-4), 1),
    equilibrium_at_end: $('#rntn-tg-eq').classList.contains('on'),
  };
}

async function runRntn() {
  const body = rntnBody();
  if (!body) { setRntnStatus(t('rntn.status.badData')); return; }
  setRntnStatus(t('rntn.status.calculating'));
  try {
    const res = await fetch('/api/rntn/analyze', {
      method: 'POST', headers: { 'Content-Type': 'application/json' }, body: JSON.stringify(body),
    });
    if (!res.ok) { setRntnStatus(t('rntn.status.error', { status: res.status })); return; }
    state.rntn = await res.json();
    state.rntnBody = body;
    renderRntn();
  } catch (e) {
    setRntnStatus(t('status.apiDown'));
  }
}

function rntnWarnings(list) {
  const fmt = (code, w) => {
    if (code === 'not_detected') return t(`rntn.warn.${code}`, { which: String(w.value || '').toUpperCase() });
    if (code === 'low_count_rate') return t(`rntn.warn.${code}`, { v: Number(w.value).toFixed(1) });
    if (code === 'short_span') return t(`rntn.warn.${code}`, { v: Number(w.value).toFixed(0) });
    if (code === 'high_correlation') return t(`rntn.warn.${code}`, { v: Number(Math.abs(w.value)).toFixed(3) });
    if (code === 'background_large') return t(`rntn.warn.${code}`, { v: Number(w.value).toFixed(1) });
    return t(`rntn.warn.${code}`);
  };
  if (!list.length) return '';
  return `<ul class="rntn-warn">${list.map((w) => `<li>⚠ ${fmt(w.code, w)}</li>`).join('')}</ul>`;
}

function renderRntn() {
  const r = state.rntn;
  if (!r) return;
  const cur = r.curves;
  const f = r.fit;
  const c = T();

  const traces = [
    {
      x: cur.t_min, y: cur.measured, mode: 'markers', name: t('rntn.points'),
      marker: { size: 4.5, color: '#5aa2ff', line: { width: 0 } },
      hovertemplate: '%{x:.1f} min · %{y:.1f} cpm<extra></extra>',
    },
    {
      x: cur.t_min, y: cur.fitted, mode: 'lines', name: t('rntn.fit'),
      line: { color: '#3ddbc4', width: 2.2 }, hoverinfo: 'skip',
    },
    {
      x: cur.t_min, y: cur.rn, mode: 'lines', name: t('rntn.comp.rn'),
      line: { color: '#ff6b6b', width: 1.5, dash: 'dash' }, hoverinfo: 'skip',
    },
    {
      x: cur.t_min, y: cur.tn, mode: 'lines', name: t('rntn.comp.tn'),
      line: { color: '#ffab5e', width: 1.5, dash: 'dot' }, hoverinfo: 'skip',
    },
  ];
  if (f.background_cpm > 0) {
    traces.push({
      x: cur.t_min, y: cur.background, mode: 'lines', name: t('rntn.comp.bg'),
      line: { color: '#8d9db1', width: 1, dash: 'dashdot' }, hoverinfo: 'skip',
    });
  }

  const ymax = Math.max(...cur.measured, ...cur.fitted, 1);
  const positives = cur.measured.filter((v) => v > 0);
  const ymin = positives.length ? Math.min(...positives) : 1;
  const floor = Math.max(Math.min(ymin, f.background_cpm > 0 ? f.background_cpm : ymin) * 0.6, 0.2);
  const layout = {
    paper_bgcolor: 'rgba(0,0,0,0)',
    plot_bgcolor: c.plotBg,
    margin: { l: 92, r: 18, t: 10, b: 52 },
    font: { family: '-apple-system, "Hiragino Sans", "Noto Sans JP", sans-serif', size: 11, color: c.axisFont },
    hovermode: 'closest',
    hoverlabel: { bgcolor: c.hoverBg, bordercolor: c.hoverBorder, font: { size: 11, color: c.hoverText, family: 'ui-monospace, monospace' } },
    showlegend: true,
    legend: { orientation: 'h', x: 0, y: 1.14, font: { size: 10 }, bgcolor: 'rgba(0,0,0,0)' },
    xaxis: {
      title: { text: t('axis.minutes'), font: { size: 11, color: c.axisTitle }, standoff: 8 },
      gridcolor: c.grid, zeroline: false,
      // An explicit range: after a locale switch Plotly re-autoscaled a linear
      // axis of 120 points to [0, 6], so autoranging is not trusted here.
      range: [0, Math.max(Number(cur.t_min[cur.t_min.length - 1]) * 1.04, 1)],
      tickfont: { size: 10, color: c.tick }, ticks: 'outside', tickcolor: c.tickLine, ticklen: 4,
    },
    yaxis: {
      type: 'log',
      title: { text: t('axis.cpm'), font: { size: 11, color: c.axisTitle }, standoff: 8 },
      gridcolor: c.grid, zeroline: false,
      range: [Math.log10(floor), Math.log10(Math.max(ymax * 1.35, floor * 10))],
      exponentformat: 'power', showexponent: 'all',
      tickfont: { size: 10, color: c.tick }, ticks: 'outside', tickcolor: c.tickLine, ticklen: 4,
    },
  };
  Plotly.react('plot-rntn', traces, layout, {
    responsive: true, displaylogo: false, displayModeBar: false,
  }).then(() => { fitPlot('plot-rntn'); watchPlots(); });

  $('#rntn-badge').textContent = t('rntn.status.ok', {
    n: f.n_points,
    t0: Number(cur.t_min[0]).toFixed(0),
    t1: Number(cur.t_min[cur.t_min.length - 1]).toFixed(0),
  });
  setRntnStatus(t('rntn.chart.sub'));

  const ratio = f.ratio_tn_rn;
  const ci = f.ratio_ci;
  const stat = (k, v, u = '', cls = '') => `<div class="stat ${cls}"><div class="k">${k}</div><div class="v">${v}</div>${u ? `<div class="u">${u}</div>` : ''}</div>`;
  const cards = [];
  cards.push(stat(t('rntn.ratio'), isFinite(ratio) ? Number(ratio).toFixed(3) : '—',
    (ci ? `${t('rntn.ratio.ci')} ${Number(ci[0]).toFixed(3)}–${Number(ci[1]).toFixed(3)} · ${t('rntn.ratio.note')}` : t('rntn.ratio.note')), 'hero'));
  cards.push(stat(t('rntn.share'), isFinite(f.rn_share) ? `${(f.rn_share * 100).toFixed(1)} %` : '—'));
  cards.push(stat(t('rntn.d.rn'), fmtActivity(f.d_rn_bq)));
  cards.push(stat(t('rntn.d.tn'), fmtActivity(f.d_tn_bq)));
  cards.push(stat(t('rntn.alpha.start'), `${fmtActivity(r.alpha_at_start.rn_bq)} / ${fmtActivity(r.alpha_at_start.tn_bq)}`, t('rntn.alpha.start.sub')));
  if (r.concentrations) {
    cards.push(stat(t('rntn.conc'), `${fmtActivity(r.concentrations.rn_bq_m3)} / ${fmtActivity(r.concentrations.tn_bq_m3)}`, `Bq/m³ · ${t('rntn.conc.sub')}`));
  }
  cards.push(stat(t('rntn.r2'), Number(f.r_squared).toFixed(4), `${f.n_points} pt · ${f.background_fitted ? t('rntn.bg.fit') : `${t('rntn.comp.bg')} ${Number(f.background_cpm).toFixed(2)}`}`));

  $('#rntn-results').innerHTML = `<div class="stats">${cards.join('')}</div>${rntnWarnings(r.warnings)}`;
  $('#rntn-export').disabled = false;
}

async function exportRntn() {
  if (!state.rntn || !state.rntnBody) return;
  const btn = $('#rntn-export');
  const label = btn.textContent;
  btn.disabled = true;
  btn.textContent = t('rntn.export.busy');
  try {
    const res = await fetch('/api/rntn/export.xlsx', {
      method: 'POST', headers: { 'Content-Type': 'application/json' },
      body: JSON.stringify({ ...state.rntnBody, locale: I18N.locale }),
    });
    if (!res.ok) throw new Error(`HTTP ${res.status}`);
    const blob = await res.blob();
    const d = new Date();
    const ts = `${d.getFullYear()}${String(d.getMonth() + 1).padStart(2, '0')}${String(d.getDate()).padStart(2, '0')}-${String(d.getHours()).padStart(2, '0')}${String(d.getMinutes()).padStart(2, '0')}`;
    const a = document.createElement('a');
    a.href = URL.createObjectURL(blob);
    a.download = `radonchain-rntn-${ts}.xlsx`;
    document.body.appendChild(a); a.click(); a.remove();
    setTimeout(() => URL.revokeObjectURL(a.href), 5000);
  } catch (e) {
    setRntnStatus(t('rntn.status.error', { status: 0 }));
  } finally {
    btn.disabled = false;
    btn.textContent = t('rntn.export');
  }
}

/* ------------------------------------------------------------------ boot */
window.addEventListener('DOMContentLoaded', async () => {
  try {
    await I18N.init();
  } catch (e) {
    /* keep the English markup if a catalogue cannot be loaded */
    console.error('i18n:', e);
  }
  try {
    const res = await fetch('/api/chains');
    state.data = await res.json();
  } catch (e) {
    document.body.innerHTML = `<div style="padding:40px;font-family:sans-serif;color:#ff6b6b">${t('app.bootError')}</div>`;
    return;
  }
  init();
});

window.addEventListener('resize', debounce(() => {
  if (!window.Plotly) return;
  if (state.page === 'timeline') Plotly.Plots.resize('plot-timeline');
  if (state.page === 'spectrum') Plotly.Plots.resize('plot-spectrum');
}, 120));
