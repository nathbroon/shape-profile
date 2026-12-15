/* Main thread: interface, worker pool, scoring, viewer, R-group view.
   The alignment engine lives in js/shape.js and js/worker.js. */

const $ = (s) => document.querySelector(s);
const $$ = (s) => [...document.querySelectorAll(s)];

let RDKit = null;
let CONFIG = null;
let RUN = null;           // provenance of the last run, for export and audit
let PROFILE = [];
let PROP_KEYS = [];
let LIBRARIES = [];
let RESULTS = [];
let POSES = new Map();
let SVGCACHE = new Map();
let QUERY_MOLBLOCK = '';
let SEL = null;
let RG = null;
let running = false;
let cardLimit = 24;
let tableView = false;
let sortKey = 'score';
let sortDir = -1;
let libraryId = null;

const FEATURE_COLOUR = ['#6fcf88', '#e2695f', '#9b8cf0', '#45c8bf', '#f2a35c'];

/* Plot range per property: what the curve editor spans. */
const AXIS = {
  mw: [0, 700], clogp: [-3, 8], tpsa: [0, 200], hbd: [0, 8], hba: [0, 16],
  rotb: [0, 16], rings_ar: [0, 6], fsp3: [0, 1], heavy: [0, 50], qed: [0, 1],
};

/* --------------------------------------------------------------- settings */

const SETTINGS = [
  { id: 'nconfs', label: 'Conformers per molecule', min: 1, max: 20, step: 1, value: 5,
    help: 'More conformers, better poses, more time. Bundled libraries carry six each.' },
  { id: 'optparam', label: 'Optimiser: shape vs colour', min: 0, max: 1, step: 0.05, value: 0.6,
    help: '1 fits on shape alone, 0 on pharmacophore features alone.', dp: 2 },
  { id: 'effort', label: 'Search effort per conformer', min: 80, max: 600, step: 20, value: 220 },
  { id: 'wcolour', label: 'Colour weight in the 3D score', min: 0, max: 2, step: 0.1, value: 0.5,
    dp: 1, rescore: true },
  { id: 'w3d', label: '3D similarity weight', min: 0, max: 3, step: 0.1, value: 1, dp: 1,
    rescore: true },
  { id: 'wprop', label: 'Property profile weight', min: 0, max: 3, step: 0.1, value: 1, dp: 1,
    rescore: true },
];

function buildSettings() {
  const sliders = SETTINGS.map((s) => `
    <label class="hint" style="display:block;margin:10px 0 2px;color:var(--ink2)">
      ${s.label}: <b id="${s.id}v" style="font-family:var(--mono)">${s.value}</b></label>
    <input type="range" id="${s.id}" min="${s.min}" max="${s.max}" step="${s.step}"
      value="${s.value}" style="width:100%">
    ${s.help ? `<div class="hint">${s.help}</div>` : ''}`).join('');
  $('#advbody').innerHTML = `${sliders}
    <label class="hint" style="display:block;margin:12px 0 3px;color:var(--ink2)">
      Combining 3D and profile</label>
    <select id="combine">
      <option value="mean">weighted mean — trade-offs allowed</option>
      <option value="geometric">geometric mean — one failure sinks it</option>
    </select>
    <label class="hint" style="display:block;margin:10px 0 3px;color:var(--ink2)">
      Combining the properties</label>
    <select id="profmode">
      <option value="mean">weighted mean</option>
      <option value="geometric">weighted geometric mean</option>
    </select>
    <label class="hint" style="display:flex;gap:7px;align-items:center;margin-top:11px">
      <input type="checkbox" id="minimise" style="width:auto"> MMFF minimise conformers
      <span style="color:var(--dim)">(own compounds only)</span></label>`;

  SETTINGS.forEach((s) => {
    const el = document.getElementById(s.id);
    el.oninput = () => {
      const v = +el.value;
      document.getElementById(`${s.id}v`).textContent = s.dp ? v.toFixed(s.dp) : v;
      if (s.rescore && RESULTS.length) rescore();
      if (!s.rescore) estimate();
      saveState();
    };
  });
  ['combine', 'profmode'].forEach((id) => {
    document.getElementById(id).onchange = () => {
      if (RESULTS.length) rescore();
      saveState();
    };
  });
}
const setting = (id) => +document.getElementById(id).value;

/* ---------------------------------------------------------------- workers */

const POOL = [];
let poolReady = null;

const IS_PHONE = window.matchMedia('(max-width: 1100px)').matches;

function workerCount() {
  const n = navigator.hardwareConcurrency || 4;
  // every worker holds its own RDKit instance; a phone has no headroom for
  // more than one, a desktop can keep most of its cores busy
  if (IS_PHONE) return 1;
  return Math.max(1, Math.min(8, n - 1));
}

function spawnPool() {
  if (poolReady) return poolReady;
  for (let i = 0; i < workerCount(); i += 1) POOL.push(new Worker('js/worker.js'));
  poolReady = Promise.all(POOL.map((w, i) => new Promise((resolve, reject) => {
    const onMsg = (e) => {
      if (e.data.type === 'ready' && e.data.id === i) {
        w.removeEventListener('message', onMsg);
        resolve();
      }
    };
    w.addEventListener('message', onMsg);
    w.addEventListener('error', reject);
    w.postMessage({ cmd: 'init', id: i });
  })));
  return poolReady;
}

function askWorker(worker, msg, wantType) {
  return new Promise((resolve, reject) => {
    const onMsg = (e) => {
      if (e.data.type === wantType || e.data.type === 'error') {
        worker.removeEventListener('message', onMsg);
        if (e.data.type === 'error') reject(new Error(e.data.error));
        else resolve(e.data);
      }
    };
    worker.addEventListener('message', onMsg);
    worker.postMessage(msg);
  });
}

/* -------------------------------------------------------------- depiction */

function depictMol(mol, w, h) {
  if (!mol || typeof mol.get_svg_with_highlights !== 'function') return '';
  try {
    return mol.get_svg_with_highlights(JSON.stringify({
      width: w, height: h, backgroundColour: [0, 0, 0, 0],
      atomColourPalette: {
        0: [0.9, 0.93, 0.96], 6: [0.9, 0.93, 0.96], 7: [0.42, 0.65, 1], 8: [1, 0.44, 0.4],
        9: [0.5, 0.85, 0.55], 15: [1, 0.63, 0.3], 16: [0.95, 0.8, 0.3], 17: [0.45, 0.85, 0.5],
        35: [0.85, 0.55, 0.35], 53: [0.75, 0.5, 0.9], '-1': [0.9, 0.93, 0.96],
      },
    }));
  } catch (err) {
    return '';
  }
}

function depict(text, isQuery, w = 200, h = 130) {
  const key = `${isQuery ? 'q' : 'm'}|${w}x${h}|${text}`;
  if (SVGCACHE.has(key)) return SVGCACHE.get(key);
  let mol = null;
  let svg = '';
  try {
    mol = isQuery ? RDKit.get_qmol(text) : RDKit.get_mol(text);
    svg = depictMol(mol, w, h);
  } catch (err) {
    svg = '';
  } finally {
    if (mol) mol.delete();
  }
  if (SVGCACHE.size > 1200) SVGCACHE.clear();
  SVGCACHE.set(key, svg);
  return svg;
}

/* ------------------------------------------------------------- query card */

let queryTimer = null;

function refreshQueryCard() {
  const text = $('#query').value.replace(/\s+$/, '');
  const meta = $('#qmeta');
  if (!text.trim()) {
    $('#qsvg').innerHTML = '';
    meta.innerHTML = 'Paste SMILES, or a 3D molblock to use an experimental pose.';
    return;
  }
  const isBlock = text.includes('V2000') || text.includes('V3000');
  let mol = null;
  try {
    mol = isBlock
      ? RDKit.get_mol(text, JSON.stringify({ sanitize: true, removeHs: true }))
      : RDKit.get_mol(text.trim().split('\n')[0].split(/\s+/)[0]);
    if (!mol || !mol.is_valid()) throw new Error('bad');
    $('#qsvg').innerHTML = depictMol(mol, 148, 92);
    const d = Chem.mapDescriptors(JSON.parse(mol.get_descriptors()));
    const feats = countFeatures(mol);
    const chips = feats.map((n, i) => (n
      ? `<span class="feat"><span class="dot" style="background:${FEATURE_COLOUR[i]}"></span>
         ${n} ${Chem.FEATURE_NAMES[i]}</span>` : '')).join('');
    meta.innerHTML = `<b>${isBlock ? '3D molblock' : 'SMILES'}</b> · MW ${Math.round(d.mw)} ·
      cLogP ${d.clogp.toFixed(1)} · TPSA ${Math.round(d.tpsa)}<br>${chips}`;
  } catch (err) {
    $('#qsvg').innerHTML = '';
    meta.innerHTML = '<span style="color:var(--bad)">Not a structure I can read yet.</span>';
  } finally {
    if (mol) mol.delete();
  }
}

let FEATURE_QUERIES = null;
function countFeatures(mol) {
  if (!FEATURE_QUERIES) FEATURE_QUERIES = Chem.compileFeatures(RDKit);
  const counts = Chem.FEATURE_NAMES.map(() => 0);
  const feats = Chem.featureIndices(mol, FEATURE_QUERIES);
  feats.forEach((f) => { counts[f.type] += 1; });
  return counts;
}

/* ------------------------------------------------------------ curve editor */

function histogram(key, lo, hi, bins = 30) {
  const counts = new Array(bins).fill(0);
  let max = 0;
  RESULTS.forEach((r) => {
    const v = (r.props || {})[key];
    if (v === undefined || v === null) return;
    let b = Math.floor(((v - lo) / (hi - lo)) * bins);
    b = Math.max(0, Math.min(bins - 1, b));
    counts[b] += 1;
    if (counts[b] > max) max = counts[b];
  });
  return { counts, max };
}

function curveSvg(spec) {
  const [lo, hi] = AXIS[spec.key] || [0, 1];
  const W = 300; const H = 44; const pad = 7;
  const top = 7; const base = 36;
  const x = (v) => pad + ((Math.max(lo, Math.min(hi, v)) - lo) / (hi - lo)) * (W - 2 * pad);
  const pts = [];
  pts.push([pad, spec.lo_hard === null || spec.lo_hard === undefined ? top : base]);
  if (spec.lo_hard !== null && spec.lo_hard !== undefined) pts.push([x(spec.lo_hard), base]);
  if (spec.lo_ideal !== null && spec.lo_ideal !== undefined) pts.push([x(spec.lo_ideal), top]);
  if (spec.hi_ideal !== null && spec.hi_ideal !== undefined) pts.push([x(spec.hi_ideal), top]);
  if (spec.hi_hard !== null && spec.hi_hard !== undefined) pts.push([x(spec.hi_hard), base]);
  pts.push([W - pad, spec.hi_hard === null || spec.hi_hard === undefined ? top : base]);

  const line = pts.map((p, i) => `${i ? 'L' : 'M'}${p[0].toFixed(1)} ${p[1].toFixed(1)}`).join(' ');
  const area = `${line} L${W - pad} ${base} L${pad} ${base} Z`;

  let bars = '';
  if (RESULTS.length) {
    const h = histogram(spec.key, lo, hi);
    if (h.max) {
      const bw = (W - 2 * pad) / h.counts.length;
      bars = h.counts.map((c, i) => (c
        ? `<rect x="${(pad + i * bw).toFixed(1)}" y="${(base - (c / h.max) * 17).toFixed(1)}"
             width="${(bw - 0.7).toFixed(1)}" height="${((c / h.max) * 17).toFixed(1)}"
             fill="#2f3a49"/>` : '')).join('');
    }
  }

  const hr = IS_PHONE ? 6 : 4.2;
  const handle = (v, y, kind) => (v === null || v === undefined ? '' :
    `<circle cx="${x(v).toFixed(1)}" cy="${y}" r="${hr}" fill="var(--bg)"
       stroke="${kind === 'ideal' ? 'var(--accent)' : 'var(--dim)'}" stroke-width="1.8"/>`);

  return `<svg viewBox="0 0 ${W} ${H}" preserveAspectRatio="none" data-key="${spec.key}">
    <line x1="${pad}" y1="${base}" x2="${W - pad}" y2="${base}" stroke="var(--line)"/>
    ${bars}
    <path d="${area}" fill="rgba(69,200,191,.13)"/>
    <path d="${line}" fill="none" stroke="var(--accent)" stroke-width="1.7"
      stroke-linejoin="round"/>
    ${handle(spec.lo_hard, base, 'hard')}${handle(spec.lo_ideal, top, 'ideal')}
    ${handle(spec.hi_ideal, top, 'ideal')}${handle(spec.hi_hard, base, 'hard')}
    <text x="${pad}" y="43" fill="var(--dim)" font-size="7">${lo}</text>
    <text x="${W - pad}" y="43" fill="var(--dim)" font-size="7" text-anchor="end">${hi}</text>
  </svg>`;
}

const WEIGHTS = [['off', 0], ['½', 0.5], ['1', 1], ['2', 2]];

function curveMarkup(p, i) {
  const f = (v) => {
    if (v === null || v === undefined) return '∞';
    const n = +v;
    return Math.abs(n) >= 100 ? n.toFixed(0) : n.toFixed(Math.min(p.decimals, 2));
  };
  const w = +p.weight || 0;
  return `<div class="curve ${w <= 0 ? 'off' : ''}" data-i="${i}">
    <div class="crow">
      <span class="nm" title="${p.label}">${p.short}</span>
      <span class="val">${f(p.lo_hard)}·${f(p.lo_ideal)} – ${f(p.hi_ideal)}·${f(p.hi_hard)}</span>
      <span class="wsel">${WEIGHTS.map(([lab, val]) =>
        `<button data-i="${i}" data-w="${val}" class="${Math.abs(w - val) < 0.01 ? 'on' : ''}"
          title="weight ${val}">${lab}</button>`).join('')}</span>
    </div>
    ${curveSvg(p)}
  </div>`;
}

function renderCurves() {
  $('#curves').innerHTML = PROFILE.map((p, i) => curveMarkup(p, i)).join('');
}

function renderCurve(i) {
  const node = $(`#curves .curve[data-i="${i}"]`);
  if (!node) { renderCurves(); return; }
  const tmp = document.createElement('div');
  tmp.innerHTML = curveMarkup(PROFILE[i], i);
  node.replaceWith(tmp.firstElementChild);
}

function bindCurves() {
  const host = $('#curves');
  host.addEventListener('click', (e) => {
    const b = e.target.closest('.wsel button');
    if (!b) return;
    PROFILE[+b.dataset.i].weight = +b.dataset.w;
    renderCurves();
    saveState();
    if (RESULTS.length) rescore();
  });

  let drag = null;
  const FIELDS = ['lo_hard', 'lo_ideal', 'hi_ideal', 'hi_hard'];

  const valueFromRect = (r, clientX, lo, hi) => {
    const pad = (7 / 300) * r.width;
    const t = (clientX - r.left - pad) / (r.width - 2 * pad);
    return lo + Math.max(0, Math.min(1, t)) * (hi - lo);
  };

  host.addEventListener('pointerdown', (e) => {
    const svg = e.target.closest('svg');
    if (!svg) return;
    const i = +svg.closest('.curve').dataset.i;
    const spec = PROFILE[i];
    const [lo, hi] = AXIS[spec.key] || [0, 1];
    const v = valueFromRect(svg.getBoundingClientRect(), e.clientX, lo, hi);
    // grab the nearest defined handle, or revive a missing bound
    let bestField = null;
    let bestDist = Infinity;
    FIELDS.forEach((f) => {
      const cur = spec[f];
      const ref = cur === null || cur === undefined
        ? (f === 'lo_hard' ? lo : f === 'hi_hard' ? hi : null) : cur;
      if (ref === null) return;
      const d = Math.abs(ref - v);
      if (d < bestDist) { bestDist = d; bestField = f; }
    });
    if (bestField === null) return;
    drag = { i, field: bestField, lo, hi, rect: svg.getBoundingClientRect() };
    window.addEventListener('pointermove', move);
    window.addEventListener('pointerup', stop);
    window.addEventListener('pointercancel', stop);
    e.preventDefault();
    move(e);
  });

  const move = (e) => {
    if (!drag) return;
    const spec = PROFILE[drag.i];
    let v = valueFromRect(drag.rect, e.clientX, drag.lo, drag.hi);
    const dp = spec.decimals;
    v = +v.toFixed(dp);
    const g = (f) => (spec[f] === null || spec[f] === undefined ? null : spec[f]);
    if (drag.field === 'lo_hard') v = Math.min(v, g('lo_ideal') ?? g('hi_ideal') ?? drag.hi);
    if (drag.field === 'lo_ideal') {
      v = Math.max(v, g('lo_hard') ?? drag.lo);
      v = Math.min(v, g('hi_ideal') ?? drag.hi);
    }
    if (drag.field === 'hi_ideal') {
      v = Math.max(v, g('lo_ideal') ?? drag.lo);
      v = Math.min(v, g('hi_hard') ?? drag.hi);
    }
    if (drag.field === 'hi_hard') v = Math.max(v, g('hi_ideal') ?? g('lo_ideal') ?? drag.lo);
    // dragging a hard bound onto the axis end means "no penalty on this side"
    if (drag.field === 'lo_hard' && v <= drag.lo + (drag.hi - drag.lo) * 0.012) v = null;
    if (drag.field === 'hi_hard' && v >= drag.hi - (drag.hi - drag.lo) * 0.012) v = null;
    spec[drag.field] = v;
    renderCurve(drag.i);
    if (RESULTS.length) rescoreSoon();
  };

  function stop() {
    if (!drag) return;
    drag = null;
    window.removeEventListener('pointermove', move);
    window.removeEventListener('pointerup', stop);
    window.removeEventListener('pointercancel', stop);
    if (RESULTS.length) rescore();
  }
}

let rescoreQueued = false;
function rescoreSoon() {
  if (rescoreQueued) return;
  rescoreQueued = true;
  requestAnimationFrame(() => {
    rescoreQueued = false;
    rescore(true);
    renderHeadStat();
  });
}

/* ---------------------------------------------------------------- library */

function renderLibraries() {
  $('#liblist').innerHTML = LIBRARIES.map((l) => `
    <div class="lib ${l.id === libraryId ? 'on' : ''}" data-id="${l.id}">
      <div style="flex:1;min-width:0">
        <div class="n">${l.name} <span class="c">${l.count}</span></div>
        <div class="d">${l.description}</div>
        ${l.n_confs ? `<div class="d" style="color:var(--dim);opacity:.8">ships with
          ${l.n_confs} conformers each (${l.mean_confs} on average after pruning)</div>` : ''}
      </div>
    </div>`).join('');
  $('#liblist').onclick = (e) => {
    const el = e.target.closest('.lib');
    if (!el) return;
    libraryId = el.dataset.id;
    $('#libtext').value = '';
    renderLibraries();
    estimate();
    saveState();
  };
}

function parseLibrary(text) {
  const out = [];
  text.split('\n').forEach((raw, i) => {
    const line = raw.trim();
    if (!line || line.startsWith('#')) return;
    const parts = line.replace(/\t/g, ' ').split(/\s+/);
    let [smiles, name] = parts;
    if (parts.length > 1) {
      const first = RDKit.get_mol(parts[0]);
      const ok = first && first.is_valid();
      if (first) first.delete();
      if (!ok) { smiles = parts[1]; [name] = parts; }
    }
    out.push({ idx: i, name: name || `mol_${i + 1}`, smiles });
  });
  return out;
}

async function loadBundled(id) {
  const res = await fetch(`data/${id}.confs.json`);
  if (!res.ok) return parseLibrary(await (await fetch(`data/${id}.smi`)).text());
  const pack = await res.json();
  return pack.mols.map((m, i) => ({ idx: i, name: m.n, smiles: m.s, mb: m.mb, c: m.c || [] }));
}

function estimate() {
  const own = $('#libtext').value.trim();
  const lib = LIBRARIES.find((l) => l.id === libraryId);
  const n = own ? own.split('\n').filter((l) => l.trim()).length : (lib ? lib.count : 0);
  if (!n) { $('#estimate').textContent = ''; return; }
  const perMol = own ? 0.5 * setting('nconfs') / 3 : 0.012 * setting('nconfs');
  const secs = Math.max(0.3, (n * perMol) / workerCount());
  $('#estimate').textContent = `${n} compounds · about ${secs < 1 ? '<1' : Math.round(secs)}s`;
}

/* ---------------------------------------------------------------- scoring */

function rescore(light) {
  const wC = setting('wcolour');
  const w3 = setting('w3d');
  const wP = setting('wprop');
  const cmode = $('#combine').value;
  const pmode = $('#profmode').value;
  RESULTS.forEach((r) => {
    const ps = Chem.profileScore(r.props || {}, PROFILE, pmode);
    r.property_score = ps.score;
    r.desirability = ps.desirability;
    r.score_3d = (r.shape + wC * r.colour) / (1 + wC);
    if (w3 + wP <= 0) r.score = 0;
    else if (cmode === 'geometric') {
      r.score = Math.exp((w3 * Math.log(Math.max(r.score_3d, 1e-13))
        + wP * Math.log(Math.max(r.property_score, 1e-13))) / (w3 + wP));
    } else r.score = (w3 * r.score_3d + wP * r.property_score) / (w3 + wP);
  });
  RESULTS.forEach((a) => {
    a.pareto = !RESULTS.some((b) => b !== a
      && b.score_3d >= a.score_3d && b.property_score >= a.property_score
      && (b.score_3d > a.score_3d || b.property_score > a.property_score));
  });
  RESULTS.sort((a, b) => b.score - a.score);
  RESULTS.forEach((r, i) => { r.rank = i + 1; });
  render(light);
}

/* ---------------------------------------------------------------- render */

const fmt = (v, d = 3) => (v === null || v === undefined || Number.isNaN(v) ? '–' : (+v).toFixed(d));
const barColour = (v) => (v > 0.66 ? 'var(--good)' : v > 0.33 ? 'var(--warm)' : 'var(--bad)');

function render(light) {
  if (!light) renderCurves();
  if (!light) renderHits();
  drawScatter();
  renderHeadStat();
  if (SEL !== null) {
    const rec = RESULTS.find((r) => r.idx === SEL);
    if (rec) { renderViewerCard(rec); renderDetail(rec); }
  }
}

function renderHeadStat() {
  if (!RESULTS.length) { $('#headstat').innerHTML = ''; return; }
  const front = RESULTS.filter((r) => r.pareto).length;
  $('#headstat').innerHTML = `<span class="pill"><b>${RESULTS.length}</b> aligned</span>
    <span class="pill"><b>${front}</b> on the Pareto front</span>
    <span class="pill">best <b>${fmt(RESULTS[0].score)}</b></span>`;
}

function hitCard(r) {
  const svg = depict(r.smiles, false, 200, 104);
  const bar = (lab, v, colour) => `<div class="brow"><span class="lab">${lab}</span>
    <span class="bar"><i style="width:${(v * 100).toFixed(0)}%;background:${colour}"></i></span>
    <span class="n">${fmt(v, 2)}</span></div>`;
  return `<div class="hit ${SEL === r.idx ? 'sel' : ''}" data-idx="${r.idx}" title="${r.smiles}">
    <div class="top"><span class="rk">#${r.rank}
      ${r.pareto ? '<span class="badge">front</span>' : ''}</span>
      <span class="sc">${fmt(r.score)}</span></div>
    <div class="nm">${r.name}</div>
    ${svg}
    <div class="bars">
      ${bar('shape', r.shape, 'var(--accent)')}
      ${bar('colour', r.colour, 'var(--violet)')}
      ${bar('profile', r.property_score, barColour(r.property_score))}
    </div></div>`;
}

function renderHits() {
  if (!RESULTS.length) {
    $('#hitgrid').innerHTML = '';
    $('#showmore').hidden = true;
    return;
  }
  $('#hitsexplain').textContent = tableView
    ? 'Every hit, sortable. Click a row to load its pose.'
    : 'Ranked by the combined score. Click a card to load its aligned pose in the viewer.';
  if (tableView) {
    const rows = [...RESULTS].sort((a, b) => {
      const av = (sortKey in a) ? a[sortKey] : (a.props || {})[sortKey];
      const bv = (sortKey in b) ? b[sortKey] : (b.props || {})[sortKey];
      if (typeof av === 'string') return sortDir * String(av).localeCompare(String(bv));
      return sortDir * ((av ?? -1) - (bv ?? -1));
    });
    $('#hits').tBodies[0].innerHTML = rows.slice(0, 500).map((r) => `
      <tr data-idx="${r.idx}" class="${SEL === r.idx ? 'sel' : ''}">
        <td class="l num">${r.rank}</td>
        <td class="l">${r.pareto ? '◆ ' : ''}${r.name}</td>
        <td class="num">${fmt(r.shape)}</td><td class="num">${fmt(r.colour)}</td>
        <td class="num">${fmt(r.score_3d)}</td><td class="num">${fmt(r.property_score)}</td>
        <td class="num"><b>${fmt(r.score)}</b></td>
        <td class="num">${fmt((r.props || {}).mw, 0)}</td>
        <td class="num">${fmt((r.props || {}).clogp, 2)}</td>
        <td class="num">${fmt((r.props || {}).tpsa, 0)}</td></tr>`).join('');
    $('#showmore').hidden = true;
    return;
  }
  const shown = RESULTS.slice(0, cardLimit);
  $('#hitgrid').innerHTML = shown.map(hitCard).join('');
  $('#showmore').hidden = RESULTS.length <= cardLimit;
  $('#showmore').textContent = `show more (${RESULTS.length - cardLimit} left)`;
}

function renderViewerCard(r) {
  const metric = (k, v, colour) => `<div class="metric"><div class="k">${k}</div>
    <div class="v">${fmt(v)}</div>
    <div class="mbar"><i style="width:${(v * 100).toFixed(0)}%;background:${colour}"></i></div></div>`;
  $('#vcard').hidden = false;
  if (IS_PHONE) {
    // a phone has no room for the full breakdown; the hit cards carry it
    $('#vcard').innerHTML = `<div class="nm">#${r.rank} ${r.name}</div>
      <div class="metrics">
        ${metric('shape', r.shape, 'var(--accent)')}
        ${metric('profile', r.property_score, barColour(r.property_score))}
        ${metric('total', r.score, 'var(--good)')}
      </div>`;
    return;
  }
  $('#vcard').innerHTML = `<div class="nm">#${r.rank} ${r.name}</div>
    <div class="metrics">
      ${metric('shape', r.shape, 'var(--accent)')}
      ${metric('colour', r.colour, 'var(--violet)')}
      ${metric('3D', r.score_3d, 'var(--accent)')}
      ${metric('profile', r.property_score, barColour(r.property_score))}
      ${metric('combined', r.score, 'var(--good)')}
    </div>
    <div style="font-size:11px;color:var(--dim);text-align:right">best of ${r.n_confs}
      conformer${r.n_confs > 1 ? 's' : ''}${r.pareto ? '<br>Pareto front' : ''}</div>`;
}

function renderDetail(r) {
  const rows = PROFILE.map((s) => {
    const v = (r.props || {})[s.key];
    const d = (r.desirability || {})[s.key] ?? 0;
    const off = (+s.weight || 0) <= 0;
    return `<div style="opacity:${off ? 0.4 : 1}">
      <span class="n">${s.label}</span>
      <span class="v">${v === undefined ? '–' : (+v).toFixed(s.decimals)}</span>
      <span class="bar"><i style="width:${(d * 100).toFixed(0)}%;background:${barColour(d)}"></i></span>
      <span class="v">${d.toFixed(2)}</span></div>`;
  }).join('');
  $('#detail').innerHTML = `<h3>#${r.rank} ${r.name}</h3>
    ${depict(r.smiles, false, 250, 140)}
    <div class="dlist" style="margin-top:6px">${rows}</div>
    <div class="smarts" style="max-height:none">${r.smiles}</div>`;
}

/* --------------------------------------------------------------- scatter */

let scatterPoints = [];
let hoverPoint = null;

function drawScatter() {
  const c = $('#scatter');
  const box = c.getBoundingClientRect();
  if (!box.width) return;
  const dpr = window.devicePixelRatio || 1;
  const W = Math.round(box.width);
  const H = Math.round(box.height);
  if (c.width !== Math.round(W * dpr) || c.height !== Math.round(H * dpr)) {
    c.width = Math.round(W * dpr);
    c.height = Math.round(H * dpr);
  }
  const g = c.getContext('2d');
  g.setTransform(dpr, 0, 0, dpr, 0, 0);
  const m = { l: 54, r: 18, t: 16, b: 44 };
  g.clearRect(0, 0, W, H);
  g.font = '10px ui-monospace, monospace';

  for (let i = 0; i <= 10; i += 1) {
    const t = i / 10;
    const x = m.l + t * (W - m.l - m.r);
    const y = H - m.b - t * (H - m.t - m.b);
    g.strokeStyle = i % 5 === 0 ? '#36414f' : '#232c38';
    g.beginPath(); g.moveTo(m.l, y); g.lineTo(W - m.r, y); g.stroke();
    g.beginPath(); g.moveTo(x, m.t); g.lineTo(x, H - m.b); g.stroke();
    if (i % 2 === 0) {
      g.fillStyle = '#7d8b9e';
      g.fillText(t.toFixed(1), 26, y + 4);
      g.fillText(t.toFixed(1), x - 8, H - m.b + 16);
    }
  }
  g.fillStyle = '#aebacb';
  g.font = '11px -apple-system, system-ui, sans-serif';
  g.fillText('3D similarity →', W - m.r - 92, H - 10);
  g.save();
  g.translate(14, m.t + 118);
  g.rotate(-Math.PI / 2);
  g.fillText('property desirability →', 0, 0);
  g.restore();

  scatterPoints = RESULTS.map((r) => {
    const x = m.l + r.score_3d * (W - m.l - m.r);
    const y = H - m.b - r.property_score * (H - m.t - m.b);
    return { x, y, r };
  });
  // plain points first, then front, then selection
  scatterPoints.forEach(({ x, y, r }) => {
    if (r.pareto || SEL === r.idx) return;
    g.beginPath(); g.arc(x, y, 3.4, 0, 7);
    g.fillStyle = 'rgba(69,200,191,.45)'; g.fill();
  });
  scatterPoints.filter(({ r }) => r.pareto).forEach(({ x, y }) => {
    g.beginPath(); g.arc(x, y, 5, 0, 7);
    g.fillStyle = '#f2a35c'; g.fill();
  });
  const sel = scatterPoints.find(({ r }) => r.idx === SEL);
  if (sel) {
    g.beginPath(); g.arc(sel.x, sel.y, 6.5, 0, 7);
    g.fillStyle = '#fff'; g.fill();
    g.strokeStyle = '#45c8bf'; g.lineWidth = 2; g.stroke();
  }
  if (hoverPoint) {
    const { x, y, r } = hoverPoint;
    const text = `${r.name}  ${fmt(r.score)}`;
    g.font = '11px ui-monospace, monospace';
    const w = g.measureText(text).width + 16;
    const bx = Math.min(Math.max(x - w / 2, m.l), W - m.r - w);
    const by = y - 28 < m.t ? y + 12 : y - 28;
    g.fillStyle = '#0d1219ee';
    g.strokeStyle = '#3a4656';
    g.lineWidth = 1;
    g.beginPath();
    if (g.roundRect) g.roundRect(bx, by, w, 20, 6); else g.rect(bx, by, w, 20);
    g.fill(); g.stroke();
    g.fillStyle = '#e8edf4';
    g.fillText(text, bx + 8, by + 14);
  }
}

function scatterHit(e) {
  const c = $('#scatter');
  const b = c.getBoundingClientRect();
  const px = e.clientX - b.left;
  const py = e.clientY - b.top;
  let best = null;
  let bd = 1e9;
  scatterPoints.forEach((p) => {
    const d = (p.x - px) ** 2 + (p.y - py) ** 2;
    if (d < bd) { bd = d; best = p; }
  });
  return bd < 225 ? best : null;
}

/* -------------------------------------------------------------- selection */

let viewer = null; let qModel = null; let hModel = null; let surf = null;
const show = { query: true, surface: false, hs: false, spin: false };

function styleQuery() {
  if (!qModel) return;
  qModel.setStyle({}, show.query ? { stick: { radius: 0.13, color: '#9aa6b4' } } : {});
  if (!show.hs && show.query) qModel.setStyle({ elem: 'H' }, {});
}
function styleHit() {
  if (!hModel) return;
  hModel.setStyle({}, { stick: { radius: 0.17, colorscheme: 'cyanCarbon' },
                        sphere: { scale: 0.19, colorscheme: 'cyanCarbon' } });
  if (!show.hs) hModel.setStyle({ elem: 'H' }, {});
}
function drawSurface() {
  // addSurface returns a promise in 3Dmol 2.x, so holding its return value and
  // passing it back to removeSurface silently did nothing - clear them all
  try { viewer.removeAllSurfaces(); } catch (err) { /* older builds */ }
  surf = null;
  if (!show.surface || !qModel) { viewer.render(); return; }
  const res = viewer.addSurface($3Dmol.SurfaceType.MS,
    { opacity: 0.5, color: '#45c8bf' }, { model: qModel.getID() });
  if (res && typeof res.then === 'function') {
    res.then((id) => { surf = id; viewer.render(); }).catch(() => {});
  } else {
    surf = res;
    viewer.render();
  }
}
function loadQuery(mb) {
  viewer.removeAllModels(); qModel = null; hModel = null; surf = null;
  qModel = viewer.addModel(mb, 'mol');
  styleQuery(); drawSurface();
  $('#viewempty').hidden = true;
  frameView();
}

/* 3Dmol sizes itself from the container, which is not laid out when the page
   boots, so make it measure again before framing. */
function frameView() {
  viewer.resize();
  try { viewer.center({}, 0); } catch (err) { /* older builds */ }
  viewer.zoomTo({}, 0);
  viewer.zoom(0.82, 0);   // leave room for the score card along the bottom
  viewer.render();
}

function select(idx) {
  const rec = RESULTS.find((r) => r.idx === idx);
  if (!rec) return;
  SEL = idx;
  const mb = POSES.get(idx);
  if (mb) {
    const first = !hModel;
    if (hModel) viewer.removeModel(hModel);
    hModel = viewer.addModel(mb, 'mol');
    styleHit();
    if (first) frameView(); else viewer.render();
  }
  renderViewerCard(rec);
  renderDetail(rec);
  $$('.hit').forEach((el) => el.classList.toggle('sel', +el.dataset.idx === idx));
  $$('#hits tbody tr').forEach((el) => el.classList.toggle('sel', +el.dataset.idx === idx));
  drawScatter();
}

/* -------------------------------------------------------------------- run */

async function queryMolblock() {
  const text = $('#query').value.replace(/\s+$/, '');
  if (!text.trim()) throw new Error('No query structure.');
  if (text.includes('V2000') || text.includes('V3000')) {
    const parsed = Chem.parseMolblock(text);
    const flat = parsed.xyz.every((v, i) => i % 3 !== 2 || Math.abs(v) < 1e-6);
    if (!flat) return text;
    throw new Error('That molblock is flat — paste one with 3D coordinates, or give SMILES.');
  }
  const smiles = text.trim().split('\n')[0].split(/\s+/)[0];
  const probe = RDKit.get_mol(smiles);
  const valid = probe && probe.is_valid();
  if (probe) probe.delete();
  if (!valid) throw new Error('Could not read the query as SMILES or a molblock.');
  const res = await askWorker(POOL[0], { cmd: 'conformer', id: 'q', smiles, nConfs: 1 }, 'conformer');
  if (!res.molblock) throw new Error('Could not generate 3D coordinates for the query.');
  return res.molblock;
}

async function run() {
  if (running) return;
  running = true;
  $('#error').textContent = '';
  $('#run').disabled = true;
  $('#run').textContent = 'Running…';
  RESULTS = []; POSES = new Map(); SEL = null; RG = null; cardLimit = 24;
  $('#vcard').hidden = true;
  render();

  try {
    await spawnPool();
    const own = $('#libtext').value.trim();
    const items = own ? parseLibrary(own) : await loadBundled(libraryId);
    if (!items.length) throw new Error('No molecules in that library.');

    $('#status').textContent = own
      ? 'generating 3D coordinates in the browser…' : 'preparing the query…';
    QUERY_MOLBLOCK = await queryMolblock();
    loadQuery(QUERY_MOLBLOCK);
    await Promise.all(POOL.map((w) => askWorker(
      w, { cmd: 'reference', id: 'r', molblock: QUERY_MOLBLOCK }, 'reference',
    )));

    const settings = {
      nConfs: setting('nconfs'),
      minimise: $('#minimise').checked,
      optParam: setting('optparam'),
      maxEvals: setting('effort'),
      wColour: setting('wcolour'),
      seed: 42,
    };

    const startedIso = new Date().toISOString();
    captureRun(items, own ? 'user' : 'bundled', startedIso);
    const started = Date.now();
    let done = 0;
    let failed = 0;
    let lastPaint = 0;
    const chunks = POOL.map(() => []);
    items.forEach((it, i) => chunks[i % POOL.length].push(it));

    await Promise.all(POOL.map((w, wi) => new Promise((resolve) => {
      if (!chunks[wi].length) { resolve(); return; }
      const onMsg = (e) => {
        const msg = e.data;
        if (msg.type === 'result') {
          done += 1;
          if (msg.result.ok) {
            const { molblock, ...rec } = msg.result;
            POSES.set(rec.idx, molblock);
            RESULTS.push(rec);
          } else failed += 1;
          $('#trackfill').style.width = `${((done / items.length) * 100).toFixed(1)}%`;
          $('#status').textContent = `${done} / ${items.length}`
            + `${failed ? ` · ${failed} skipped` : ''}`;
          if (Date.now() - lastPaint > 600) { lastPaint = Date.now(); rescore(); }
        } else if (msg.type === 'done') {
          w.removeEventListener('message', onMsg);
          resolve();
        }
      };
      w.addEventListener('message', onMsg);
      w.postMessage({ cmd: 'run', id: wi, items: chunks[wi], settings });
    })));

    rescore();
    const secs = ((Date.now() - started) / 1000).toFixed(1);
    if (RUN) {
      RUN.run.finished_utc = new Date().toISOString();
      RUN.run.seconds = +secs;
      RUN.run.molecules_aligned = RESULTS.length;
      RUN.run.molecules_skipped = failed;
    }
    $('#status').textContent = `${done} aligned in ${secs}s${failed ? ` · ${failed} skipped` : ''}`;
    if (RESULTS.length) {
      select(RESULTS[0].idx);
      if (IS_PHONE) {
        document.querySelector('.viewerwrap').scrollIntoView({ behavior: 'smooth',
          block: 'start' });
      }
    }
  } catch (err) {
    $('#error').textContent = err.message || String(err);
    $('#status').textContent = 'stopped';
  } finally {
    running = false;
    $('#run').disabled = false;
    $('#run').textContent = 'Align & rank';
    $('#trackfill').style.width = '0';
  }
}

/* ---------------------------------------------------------------- exports */

function download(name, text, mime) {
  const blob = new Blob([text], { type: mime });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 2000);
}

function exportSDF() {
  if (!RESULTS.length) return;
  const parts = [];
  if (QUERY_MOLBLOCK) {
    const prov = RUN ? `>  <run_provenance>\n${JSON.stringify(RUN)}\n\n` : '';
    parts.push(`${QUERY_MOLBLOCK}\n>  <role>\nquery\n\n${prov}$$$$`);
  }
  RESULTS.forEach((r) => {
    const mb = POSES.get(r.idx);
    if (!mb) return;
    const tags = [
      ['rank', r.rank], ['shape_tanimoto', fmt(r.shape, 4)],
      ['colour_tanimoto', fmt(r.colour, 4)], ['score_3d', fmt(r.score_3d, 4)],
      ['property_score', fmt(r.property_score, 4)], ['combined_score', fmt(r.score, 4)],
      ['pareto_front', r.pareto ? 1 : 0], ['smiles', r.smiles],
    ].concat(Object.entries(r.props || {}).map(([k, v]) => [`prop_${k}`, v]));
    parts.push(`${mb}\n${tags.map(([k, v]) => `>  <${k}>\n${v}\n`).join('\n')}\n$$$$`);
  });
  download('shape_profile_hits.sdf', parts.join('\n'), 'chemical/x-mdl-sdfile');
}

function exportCSV() {
  if (!RESULTS.length) return;
  const head = ['rank', 'name', 'smiles', 'shape', 'colour', 'score_3d', 'property_score',
    'combined_score', 'pareto'].concat(PROP_KEYS);
  // a short provenance preamble, commented so it is easy to skip
  const lines = [];
  if (RUN) {
    lines.push(`# ${RUN.tool.name} v${RUN.tool.version} · RDKit ${RUN.engine.rdkit_wasm}`);
    lines.push(`# run ${RUN.run.started_utc} · ${RUN.run.molecules_aligned} aligned `
      + `· ${RUN.settings.conformers_used} conformers · library ${RUN.library.name}`);
    lines.push(`# query ${RUN.query.input}`);
    lines.push(`# weights 3D ${RUN.settings.weight_3d} profile `
      + `${RUN.settings.weight_profile} (${RUN.settings.combine}) · full provenance in the `
      + 'JSON run report');
  }
  lines.push(head.join(','));
  RESULTS.forEach((r) => {
    lines.push([r.rank, `"${r.name}"`, r.smiles, fmt(r.shape, 4), fmt(r.colour, 4),
      fmt(r.score_3d, 4), fmt(r.property_score, 4), fmt(r.score, 4), r.pareto ? 1 : 0]
      .concat(PROP_KEYS.map((k) => (r.props || {})[k] ?? '')).join(','));
  });
  download('shape_profile_hits.csv', lines.join('\n'), 'text/csv');
}

/* -------------------------------------------------------------- R-groups */

function rgroups() {
  if (!RESULTS.length) {
    $('#rgOut').innerHTML = '<div class="explain">Run a search first.</div>';
    return;
  }
  if (typeof RDKit.get_rgd !== 'function') {
    $('#rgOut').innerHTML = '<div class="err">This RDKit build has no R-group decomposition.</div>';
    return;
  }
  $('#rgOut').innerHTML = '<div class="explain">Finding the common core…</div>';
  setTimeout(() => {
    try { RG = decomposeHits(); renderRG(); } catch (err) {
      $('#rgOut').innerHTML = `<div class="err">${err.message || err}</div>`;
    }
  }, 30);
}

/* An MCS can end on a single atom of a ring. R-group decomposition then cuts
   that ring open and the substituent comes back with two attachment points,
   which reads as nonsense in an SAR table. Trim those terminal ring atoms off
   the core, keeping whole rings on the substituent side. */
function trimDanglingRingAtoms(smarts) {
  let out = smarts;
  for (let i = 0; i < 4; i += 1) {
    const before = out;
    out = out.replace(/[-=:~]&!@\[#\d+&R\](?=\)|$)/g, '')
      .replace(/^\[#\d+&R\][-=:~]&!@/, '')
      .replace(/\(\)/g, '');
    if (out === before) break;
    const test = RDKit.get_qmol(out);
    const ok = test && test.is_valid && test.is_valid();
    if (test) test.delete();
    if (!ok) { out = before; break; }
  }
  return out || smarts;
}

function decomposeHits() {
  const top = Math.max(2, +$('#rgTop').value || 25);
  const hits = RESULTS.slice(0, top);
  const mols = [];
  const keep = [];
  hits.forEach((r) => {
    const m = RDKit.get_mol(r.smiles);
    if (m && m.is_valid()) { mols.push(m); keep.push(r); } else if (m) m.delete();
  });
  if (mols.length < 2) throw new Error('Need at least two hits to decompose.');

  let smarts = $('#rgCore').value.trim();
  const auto = !smarts;
  if (auto) {
    const list = new RDKit.MolList();
    mols.forEach((m) => list.append(m));
    try {
      smarts = RDKit.get_mcs_as_smarts(list, JSON.stringify({
        RingMatchesRingOnly: true, CompleteRingsOnly: true, Timeout: 15, Threshold: 0.8,
      }));
    } catch (err) {
      smarts = RDKit.get_mcs_as_smarts(list);
    }
    if (typeof smarts === 'string' && smarts.startsWith('{')) {
      smarts = JSON.parse(smarts).smarts || '';
    }
    if (!smarts) throw new Error('No common substructure across these hits — try fewer hits, '
      + 'or type a core SMARTS.');
    smarts = trimDanglingRingAtoms(smarts);
  }

  const core = RDKit.get_qmol(smarts);
  if (!core) throw new Error('Could not parse that core SMARTS.');
  let rgd = null;
  try {
    rgd = RDKit.get_rgd(core, JSON.stringify({
      removeAllHydrogenRGroups: true, removeHydrogensPostMatch: true, onlyMatchAtRGroups: false,
    }));
  } catch (err) { rgd = null; }
  if (!rgd) rgd = RDKit.get_rgd(core);

  const used = [];
  mols.forEach((m, i) => {
    let added = -1;
    try { added = rgd.add(m); } catch (err) { added = -1; }
    if (added >= 0) used.push(keep[i]);
  });
  rgd.process();
  let rows = rgd.get_rgroups_as_rows();
  if (typeof rows === 'string') rows = JSON.parse(rows);
  if (!Array.isArray(rows)) rows = rows ? Object.values(rows) : [];
  if (!rows.length) throw new Error('The core matched nothing — try a different SMARTS.');

  const labels = [];
  rows.forEach((row) => Object.keys(row).forEach((k) => {
    if (k !== 'Core' && !labels.includes(k)) labels.push(k);
  }));
  labels.sort((a, b) => (a.length - b.length) || a.localeCompare(b));

  const groups = {};
  labels.forEach((l) => { groups[l] = new Map(); });
  let broken = false;
  rows.forEach((row, i) => {
    const rec = used[i];
    if (!rec) return;
    labels.forEach((lab) => {
      const frag = row[lab];
      let smi = '';
      if (typeof frag === 'string') smi = frag;
      else if (frag && typeof frag.get_smiles === 'function') {
        try { smi = frag.get_smiles(); } catch (err) { smi = ''; }
      }
      if (!smi) return;
      if ((smi.match(/\[\*:/g) || []).length > 1) broken = true;
      if (!groups[lab].has(smi)) groups[lab].set(smi, []);
      groups[lab].get(smi).push(rec);
    });
  });

  const coreSvg = depictMol(rows[0] && rows[0].Core, 260, 190) || depict(smarts, true, 260, 190);
  rows.forEach((row) => Object.values(row).forEach((v) => {
    if (v && typeof v.delete === 'function') { try { v.delete(); } catch (err) { /* gone */ } }
  }));

  const summary = {};
  labels.forEach((lab) => {
    const items = [];
    groups[lab].forEach((members, smi) => {
      const mean = (k) => members.reduce((s, m) => s + (m[k] || 0), 0) / members.length;
      const best = members.reduce((a, b) => (a.score > b.score ? a : b));
      const isH = /^\[H\]\[\*:\d+\]$/.test(smi);
      items.push({
        smiles: smi, n: members.length, isH, svg: isH ? '' : depict(smi, false, 150, 84),
        mean_3d: mean('score_3d'), mean_property: mean('property_score'),
        mean_score: mean('score'), best_idx: best.idx, best_rank: best.rank,
      });
    });
    items.sort((a, b) => b.mean_score - a.mean_score);
    summary[lab] = items;
  });

  const nInput = mols.length;
  mols.forEach((m) => m.delete());
  core.delete();
  return { smarts, coreSvg, labels, summary, nInput, nMatched: used.length, broken };
}

function renderRG() {
  const d = RG;
  const head = `<div class="corecard">
    <div>${d.coreSvg}</div>
    <div style="flex:1;min-width:240px">
      <div style="font-size:14px"><b>Common core</b> — matched ${d.nMatched} of ${d.nInput} hits,
        ${d.labels.length} R position${d.labels.length > 1 ? 's' : ''}</div>
      <div class="smarts">${d.smarts}</div>
      ${d.broken ? '<div class="warn">Some substituents have two attachment points: the core '
        + 'ends inside a ring. Type a core SMARTS to fix it.</div>' : ''}
      <div class="explain" style="margin:7px 0 0">Each card averages the scores of the hits
        carrying that substituent. Click one to load its best compound.</div>
    </div></div>`;
  const body = d.labels.map((lab) => {
    const items = d.summary[lab] || [];
    const cards = items.map((it) => `
      <div class="rgcard" data-idx="${it.best_idx}" title="${it.smiles}">
        ${it.isH ? '<div class="rgh">— H<br><span>unsubstituted</span></div>' : it.svg}
        <div class="rgstat"><span>n = ${it.n}</span><span>#${it.best_rank}</span></div>
        <div class="mbar" style="margin:4px 0"><i style="width:${(it.mean_score * 100).toFixed(0)}%;
          background:var(--accent)"></i></div>
        <div class="rgstat"><span>3D ${it.mean_3d.toFixed(2)}</span>
          <span>prof ${it.mean_property.toFixed(2)}</span></div>
        <div class="rgstat"><span>mean</span><b>${it.mean_score.toFixed(3)}</b></div>
      </div>`).join('');
    return `<div class="rgpos">${lab} · ${items.length} substituent${items.length > 1 ? 's' : ''}</div>
            <div class="rgwrap">${cards}</div>`;
  }).join('');
  $('#rgOut').innerHTML = head + body;
}

/* ------------------------------------------------- deployment configuration */

const CONFIG_DEFAULTS = {
  version: '0.0.0',
  branding: { title: 'Shape & Profile', subtitle: '', organisation: '', accent: '' },
  defaults: { preset: 'oral', conformers: 5, library: '' },
  libraries: { showBundled: true, allowPaste: true },
  support: { contact: '', docsUrl: '' },
  profiles: {},
};

async function loadConfig() {
  let loaded = {};
  try {
    const res = await fetch('config.json', { cache: 'no-cache' });
    if (res.ok) loaded = await res.json();
  } catch (err) { loaded = {}; }
  CONFIG = {
    ...CONFIG_DEFAULTS, ...loaded,
    branding: { ...CONFIG_DEFAULTS.branding, ...(loaded.branding || {}) },
    defaults: { ...CONFIG_DEFAULTS.defaults, ...(loaded.defaults || {}) },
    libraries: { ...CONFIG_DEFAULTS.libraries, ...(loaded.libraries || {}) },
    support: { ...CONFIG_DEFAULTS.support, ...(loaded.support || {}) },
    profiles: loaded.profiles || {},
  };

  // house profiles from the deployment sit alongside the built-in presets
  Object.entries(CONFIG.profiles).forEach(([name, spec]) => {
    if (name && spec && typeof spec === 'object') Chem.PRESETS[name] = spec;
  });

  const b = CONFIG.branding;
  if (b.title) {
    $('#brandName').textContent = b.title;
    document.title = `${b.title} — 3D similarity and property profile screening`;
  }
  if (b.subtitle) $('#brandTag').textContent = b.subtitle;
  $('#brandOrg').textContent = b.organisation || '';
  if (b.accent) document.documentElement.style.setProperty('--accent', b.accent);
  if (!CONFIG.libraries.allowPaste) $('#owndet').hidden = true;
}

function buildLine() {
  const bits = [`v${CONFIG.version}`, `RDKit ${RDKit.version()}`,
    `${PROP_KEYS.length} properties`];
  $('#buildline').textContent = `${bits.join(' · ')}\nnothing leaves this browser`;
}

/* Everything needed to reproduce a run, and to say what was and was not sent
   anywhere. Exported with the results. */
function captureRun(items, source, started) {
  const lib = LIBRARIES.find((l) => l.id === libraryId);
  RUN = {
    tool: { name: CONFIG.branding.title || 'Shape & Profile', version: CONFIG.version },
    engine: {
      rdkit_wasm: RDKit.version(),
      alignment: 'Gaussian shape + colour overlay, Nelder-Mead over 6 inertial starts',
      colour_alpha: 2.0,
      shape_radius_angstrom: 1.7,
      conformers_source: source === 'bundled' ? 'precomputed ETKDG/MMFF pack'
        : 'generated in-browser (OpenChemLib)',
    },
    run: {
      started_utc: started,
      finished_utc: null,
      seconds: null,
      workers: POOL.length,
      molecules_submitted: items.length,
      molecules_aligned: null,
      molecules_skipped: null,
    },
    query: {
      input: $('#query').value.trim().split('\n')[0].slice(0, 400),
      kind: QUERY_MOLBLOCK && $('#query').value.includes('V2000') ? 'molblock (as supplied)'
        : 'SMILES (conformer generated here)',
    },
    library: source === 'bundled'
      ? { id: libraryId, name: lib ? lib.name : libraryId, compounds: items.length,
          conformers_per_molecule: lib ? lib.n_confs : null, origin: 'bundled pack' }
      : { id: 'user-supplied', name: 'pasted or dropped by the user',
          compounds: items.length, origin: 'never transmitted' },
    settings: {
      conformers_used: setting('nconfs'),
      optimiser_shape_vs_colour: setting('optparam'),
      search_effort: setting('effort'),
      weight_colour_in_3d: setting('wcolour'),
      weight_3d: setting('w3d'),
      weight_profile: setting('wprop'),
      combine: $('#combine').value,
      profile_aggregate: $('#profmode').value,
      mmff_minimise: $('#minimise').checked,
    },
    profile: PROFILE.map((p) => ({
      property: p.key, label: p.label, weight: p.weight,
      min: p.lo_hard, ideal_from: p.lo_ideal, ideal_to: p.hi_ideal, max: p.hi_hard,
    })),
    data_handling: 'All computation ran in this browser. No structure, score or '
      + 'identifier was transmitted; the page is restricted to its own origin by '
      + 'Content-Security-Policy connect-src self.',
  };
  return RUN;
}

function runReport() {
  return {
    ...(RUN || {}),
    results: RESULTS.map((r) => ({
      rank: r.rank, name: r.name, smiles: r.smiles,
      shape: +fmt(r.shape, 4), colour: +fmt(r.colour, 4), score_3d: +fmt(r.score_3d, 4),
      property_score: +fmt(r.property_score, 4), combined: +fmt(r.score, 4),
      pareto_front: !!r.pareto, conformers: r.n_confs, properties: r.props,
    })),
  };
}

function showDialog(html) {
  $('#infoBody').innerHTML = html;
  const dlg = $('#infoDlg');
  if (typeof dlg.showModal === 'function') dlg.showModal();
  else dlg.setAttribute('open', '');
}

function showLocalInfo() {
  showDialog(`<h3>Where your structures go</h3>
    <p>Nowhere. Every step — conformers, alignment, descriptors, depictions,
    clustering of R-groups — runs inside this browser tab on your machine.</p>
    <h4>What the page loads</h4>
    <ul>
      <li>its own HTML, CSS and JavaScript</li>
      <li><code>vendor/RDKit_minimal.wasm</code> — RDKit ${RDKit.version()}, compiled to
        WebAssembly</li>
      <li><code>vendor/openchemlib-full.js</code> — only when you paste structures that
        need 3D coordinates</li>
      <li><code>data/*.confs.json</code> — the demo library you pick</li>
    </ul>
    <p>All of those come from this server and nothing else. The page carries a
    Content-Security-Policy with <code>connect-src 'self'</code>, so the browser itself
    refuses any connection to another host: a structure typed here cannot be sent
    out, even by mistake.</p>
    <h4>What is stored</h4>
    <p>One <code>localStorage</code> entry (<code>shape-profile:v1</code>) holding your
    profile, settings, pane sizes and the last query, so the tool opens where you left
    it. <em>Reset settings and profile</em> clears it. There is no telemetry, no
    analytics and no cookies.</p>
    <h4>Verifying it</h4>
    <p>Open DevTools → Network, run a search, and watch: no request leaves the
    origin. Or disconnect from the network after the page loads — everything still
    works.</p>`);
}

function showRunInfo() {
  if (!RUN) {
    showDialog('<h3>Run details</h3><p>Run a search first.</p>');
    return;
  }
  showDialog(`<h3>Run details</h3>
    <p>Everything needed to reproduce this run. The same block is written into the
    SDF and JSON exports.</p>
    <pre>${JSON.stringify(RUN, null, 2).replace(/</g, '&lt;')}</pre>
    <div style="margin-top:10px"><button class="ghost" id="dljson">download run
      report (JSON, with all scores)</button></div>`);
  const btn = $('#dljson');
  if (btn) {
    btn.onclick = () => download(
      `shape_profile_run_${(RUN.run.started_utc || '').slice(0, 19).replace(/[:T]/g, '')}.json`,
      JSON.stringify(runReport(), null, 2), 'application/json',
    );
  }
}

/* ------------------------------------------------------------- saved state */

const STORE_KEY = 'shape-profile:v1';
let saveTimer = null;

function saveState() {
  clearTimeout(saveTimer);
  saveTimer = setTimeout(() => {
    try {
      const settings = {};
      SETTINGS.forEach((s) => { settings[s.id] = setting(s.id); });
      localStorage.setItem(STORE_KEY, JSON.stringify({
        v: 1,
        profile: PROFILE,
        settings,
        combine: $('#combine').value,
        profmode: $('#profmode').value,
        minimise: $('#minimise').checked,
        library: libraryId,
        query: $('#query').value,
        tableView,
        railW: document.documentElement.style.getPropertyValue('--rail-w'),
        viewerH: document.documentElement.style.getPropertyValue('--viewer-h'),
      }));
    } catch (err) { /* private mode, quota - not worth bothering the user */ }
  }, 400);
}

function loadState() {
  let saved = null;
  try { saved = JSON.parse(localStorage.getItem(STORE_KEY) || 'null'); } catch (err) { saved = null; }
  if (!saved || saved.v !== 1) return false;
  try {
    if (Array.isArray(saved.profile) && saved.profile.length) {
      // keep only the properties this build knows about
      const byKey = new Map(saved.profile.map((p) => [p.key, p]));
      PROFILE = Chem.buildProfile(PROP_KEYS, 'oral').map((p) => ({ ...p, ...(byKey.get(p.key) || {}) }));
    }
    if (saved.settings) {
      Object.entries(saved.settings).forEach(([id, v]) => {
        const el = document.getElementById(id);
        if (!el) return;
        el.value = v;
        el.dispatchEvent(new Event('input'));
      });
    }
    if (saved.combine) $('#combine').value = saved.combine;
    if (saved.profmode) $('#profmode').value = saved.profmode;
    $('#minimise').checked = !!saved.minimise;
    if (saved.query) $('#query').value = saved.query;
    if (saved.library) libraryId = saved.library;
    if (saved.tableView) {
      tableView = true;
      $('#hitgrid').hidden = true;
      $('#hittable').hidden = false;
      $('#toggleview').textContent = 'card view';
    }
    if (saved.railW) document.documentElement.style.setProperty('--rail-w', saved.railW);
    if (saved.viewerH) document.documentElement.style.setProperty('--viewer-h', saved.viewerH);
    return true;
  } catch (err) {
    return false;
  }
}

function resetAll() {
  try { localStorage.removeItem(STORE_KEY); } catch (err) { /* ignore */ }
  document.documentElement.style.removeProperty('--rail-w');
  document.documentElement.style.removeProperty('--viewer-h');
  SETTINGS.forEach((s) => {
    const el = document.getElementById(s.id);
    el.value = s.value;
    el.dispatchEvent(new Event('input'));
  });
  $('#combine').value = 'mean';
  $('#profmode').value = 'mean';
  $('#minimise').checked = false;
  applyPreset('oral');
  if (viewer) frameView();
}

/* ------------------------------------------------------------- resizing */

function bindGutters() {
  const drag = (gutter, apply) => {
    let active = false;
    gutter.addEventListener('pointerdown', (e) => {
      active = true;
      gutter.classList.add('dragging');
      gutter.setPointerCapture(e.pointerId);
      e.preventDefault();
    });
    gutter.addEventListener('pointermove', (e) => {
      if (!active) return;
      apply(e);
    });
    const stop = () => {
      if (!active) return;
      active = false;
      gutter.classList.remove('dragging');
      viewer.resize();
      drawScatter();
      saveState();
    };
    gutter.addEventListener('pointerup', stop);
    gutter.addEventListener('pointercancel', stop);
  };

  drag($('#gutterV'), (e) => {
    const w = Math.max(280, Math.min(window.innerWidth - 420, e.clientX));
    document.documentElement.style.setProperty('--rail-w', `${Math.round(w)}px`);
  });
  drag($('#gutterH'), (e) => {
    const top = $('.work').getBoundingClientRect().top;
    const h = Math.max(160, Math.min(window.innerHeight - top - 180, e.clientY - top));
    document.documentElement.style.setProperty('--viewer-h', `${Math.round(h)}px`);
    viewer.resize();
  });

  $('#gutterV').ondblclick = () => {
    document.documentElement.style.removeProperty('--rail-w');
    viewer.resize(); drawScatter(); saveState();
  };
  $('#gutterH').ondblclick = () => {
    document.documentElement.style.removeProperty('--viewer-h');
    viewer.resize(); drawScatter(); saveState();
  };
}

/* ------------------------------------------------------------------- boot */

function applyPreset(name) {
  PROFILE = Chem.buildProfile(PROP_KEYS, name);
  renderCurves();
  $$('#presets .chip').forEach((c) => c.classList.toggle('on', c.textContent === name));
  saveState();
  if (RESULTS.length) rescore();
}

function wire() {
  // desktop: walk the ranked list with the arrow keys
  window.addEventListener('keydown', (e) => {
    if (!RESULTS.length || e.metaKey || e.ctrlKey || e.altKey) return;
    const tag = (e.target.tagName || '').toLowerCase();
    if (tag === 'input' || tag === 'textarea' || tag === 'select') return;
    const keys = { ArrowDown: 1, ArrowRight: 1, j: 1, ArrowUp: -1, ArrowLeft: -1, k: -1 };
    const step = keys[e.key];
    if (step) {
      const at = RESULTS.findIndex((r) => r.idx === SEL);
      const next = RESULTS[Math.max(0, Math.min(RESULTS.length - 1, (at < 0 ? 0 : at) + step))];
      if (next) {
        select(next.idx);
        if (next.rank > cardLimit) { cardLimit = next.rank + 12; renderHits(); select(next.idx); }
        const card = document.querySelector(`.hit[data-idx="${next.idx}"]`);
        if (card) card.scrollIntoView({ block: 'nearest' });
      }
      e.preventDefault();
    } else if (e.key === 'Enter' && !running) {
      run();
    }
  });

  // drop a SMILES file anywhere on the page
  ['dragover', 'drop'].forEach((type) => window.addEventListener(type, async (e) => {
    e.preventDefault();
    if (type !== 'drop') return;
    const file = e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files[0];
    if (!file) return;
    $('#libtext').value = await file.text();
    $('#owndet').open = true;
    estimate();
    $('#status').textContent = `loaded ${file.name}`;
  }));

  $$('[data-q]').forEach((b) => {
    b.onclick = () => { $('#query').value = b.dataset.q; refreshQueryCard(); };
  });
  $('#query').addEventListener('input', () => {
    clearTimeout(queryTimer);
    queryTimer = setTimeout(() => { refreshQueryCard(); saveState(); }, 350);
  });
  $('#libfile').onchange = async (e) => {
    const f = e.target.files[0];
    if (!f) return;
    $('#libtext').value = await f.text();
    $('#owndet').open = true;
    estimate();
  };
  $('#libtext').addEventListener('input', estimate);
  $('#clearown').onclick = () => { $('#libtext').value = ''; estimate(); };
  $('#run').onclick = run;
  $('#dlsdf').onclick = exportSDF;
  $('#dlcsv').onclick = exportCSV;
  $('#rgRun').onclick = rgroups;
  $('#resetall').onclick = resetAll;
  $('#localBtn').onclick = showLocalInfo;
  $('#runinfo').onclick = showRunInfo;
  $('#infoClose').onclick = () => $('#infoDlg').close();

  $('#presets').onclick = (e) => {
    if (e.target.matches('.chip')) applyPreset(e.target.textContent);
  };
  $('#hitgrid').onclick = (e) => {
    const card = e.target.closest('.hit');
    if (card) select(+card.dataset.idx);
  };
  $('#showmore').onclick = () => { cardLimit += 24; renderHits(); };
  $('#hits').tBodies[0].onclick = (e) => {
    const tr = e.target.closest('tr');
    if (tr) select(+tr.dataset.idx);
  };
  $$('#hits thead th').forEach((th) => {
    th.onclick = () => {
      const k = th.dataset.k;
      sortDir = (sortKey === k) ? -sortDir : (k === 'name' ? 1 : -1);
      sortKey = k;
      renderHits();
    };
  });
  $('#toggleview').onclick = () => {
    tableView = !tableView;
    $('#hitgrid').hidden = tableView;
    $('#hittable').hidden = !tableView;
    $('#toggleview').textContent = tableView ? 'card view' : 'table view';
    renderHits();
    saveState();
  };
  $$('.tab').forEach((t) => {
    t.onclick = () => {
      $$('.tab').forEach((x) => x.classList.toggle('on', x === t));
      $('#panelHits').hidden = t.dataset.v !== 'hits';
      $('#panelTrade').hidden = t.dataset.v !== 'trade';
      $('#panelRG').hidden = t.dataset.v !== 'rg';
      if (t.dataset.v === 'trade') drawScatter();
      if (t.dataset.v === 'rg' && !RG && RESULTS.length) rgroups();
    };
  });
  $('#rgOut').onclick = (e) => {
    const c = e.target.closest('.rgcard');
    if (!c) return;
    $$('.rgcard').forEach((x) => x.classList.remove('sel'));
    c.classList.add('sel');
    select(+c.dataset.idx);
  };
  const sc = $('#scatter');
  sc.onclick = (e) => { const p = scatterHit(e); if (p) select(p.r.idx); };
  sc.onmousemove = (e) => {
    const p = scatterHit(e);
    if (p !== hoverPoint) { hoverPoint = p; drawScatter(); }
    sc.style.cursor = p ? 'pointer' : 'default';
  };
  sc.onmouseleave = () => { if (hoverPoint) { hoverPoint = null; drawScatter(); } };

  $('#tgQuery').onclick = (e) => {
    show.query = !show.query; e.target.classList.toggle('on', show.query);
    styleQuery(); viewer.render();
  };
  $('#tgSurf').onclick = (e) => {
    show.surface = !show.surface; e.target.classList.toggle('on', show.surface);
    drawSurface(); viewer.render();
  };
  $('#tgHs').onclick = (e) => {
    show.hs = !show.hs; e.target.classList.toggle('on', show.hs);
    styleQuery(); styleHit(); viewer.render();
  };
  $('#tgSpin').onclick = (e) => {
    show.spin = !show.spin; e.target.classList.toggle('on', show.spin);
    viewer.spin(show.spin ? 'y' : false);
  };
  $('#tgReset').onclick = () => frameView();
}

async function boot() {
  viewer = $3Dmol.createViewer($('#viewer'), { backgroundColor: '#0a0d12' });
  RDKit = await initRDKitModule({ locateFile: () => 'vendor/RDKit_minimal.wasm' });

  await loadConfig();
  const probe = RDKit.get_mol('CC(=O)Nc1ccc(O)cc1');
  const props = Chem.mapDescriptors(JSON.parse(probe.get_descriptors()));
  probe.delete();
  PROP_KEYS = Object.keys(Chem.DEFAULT_PROFILE).filter((k) => k in props);

  $('#presets').innerHTML = Object.keys(Chem.PRESETS)
    .map((k) => `<button class="chip">${k}</button>`).join('');
  buildSettings();
  bindCurves();
  const wanted = CONFIG.defaults.preset;
  applyPreset(Chem.PRESETS[wanted] ? wanted : 'oral');
  if (CONFIG.defaults.conformers) {
    const el = $('#nconfs');
    el.value = CONFIG.defaults.conformers;
    el.dispatchEvent(new Event('input'));
  }

  try {
    LIBRARIES = await (await fetch('data/libraries.json')).json();
  } catch (err) { LIBRARIES = []; }
  if (!CONFIG.libraries.showBundled) {
    LIBRARIES = LIBRARIES.filter((l) => l.bundled === false);
  }
  libraryId = (CONFIG.defaults.library
    && LIBRARIES.some((l) => l.id === CONFIG.defaults.library))
    ? CONFIG.defaults.library
    : (LIBRARIES.length ? LIBRARIES[0].id : null);

  const restored = loadState();
  if (!LIBRARIES.some((l) => l.id === libraryId)) {
    libraryId = LIBRARIES.length ? LIBRARIES[0].id : null;
  }
  renderCurves();
  renderLibraries();
  if (restored) $('#status').textContent = 'settings restored';

  wire();
  bindGutters();
  buildLine();
  window.addEventListener('resize', () => {
    viewer.resize();
    if (RESULTS.length) drawScatter();
  });
  refreshQueryCard();
  estimate();
  $('#boot').remove();
  spawnPool();
}

boot().catch((err) => {
  const el = $('#bootmsg');
  if (el) el.innerHTML = `<span style="color:#e2695f">${err.message || err}</span>`;
});
