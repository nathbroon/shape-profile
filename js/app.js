/* Main thread: UI, worker pool, scoring, viewer, R-group view.
   No server - everything runs locally in the browser. */

const $ = (s) => document.querySelector(s);

let RDKit = null;
let PROFILE = [];
let PROP_KEYS = [];
let LIBRARIES = [];
let RESULTS = [];
let POSES = new Map();
let QUERY_MOLBLOCK = '';
let SEL = null;
let RG = null;
let sortKey = 'score';
let sortDir = -1;
let running = false;

/* ------------------------------------------------------------- workers */

const POOL = [];
let poolReady = null;

function workerCount() {
  const n = navigator.hardwareConcurrency || 2;
  const small = Math.min(window.innerWidth, window.innerHeight) < 820;
  return Math.max(1, Math.min(small ? 2 : 4, n - 1 || 1));
}

function spawnPool() {
  if (poolReady) return poolReady;
  const n = workerCount();
  for (let i = 0; i < n; i += 1) POOL.push(new Worker('js/worker.js'));
  poolReady = Promise.all(POOL.map((w, i) => new Promise((resolve, reject) => {
    const onMsg = (e) => {
      if (e.data.type === 'ready' && e.data.id === i) {
        w.removeEventListener('message', onMsg);
        resolve();
      }
    };
    w.addEventListener('message', onMsg);
    w.addEventListener('error', (err) => reject(err));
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

/* ------------------------------------------------------------- library */

function parseLibrary(text) {
  const out = [];
  text.split('\n').forEach((raw, i) => {
    const line = raw.trim();
    if (!line || line.startsWith('#')) return;
    const parts = line.replace(/\t/g, ' ').split(/\s+/);
    let [smiles, name] = parts;
    if (parts.length > 1) {
      // tolerate "name smiles" as well as "smiles name"
      const first = RDKit.get_mol(parts[0]);
      const ok = first && first.is_valid();
      if (first) first.delete();
      if (!ok) { smiles = parts[1]; name = parts[0]; }
    }
    out.push({ idx: i, name: name || `mol_${i + 1}`, smiles });
  });
  return out;
}

/** Bundled libraries ship with precomputed ETKDG/MMFF ensembles, so there is
 *  no conformer generation to do at run time. */
async function loadBundled(id) {
  const res = await fetch(`data/${id}.confs.json`);
  if (!res.ok) {
    // no conformer pack: fall back to generating them in the browser
    const text = await (await fetch(`data/${id}.smi`)).text();
    return parseLibrary(text);
  }
  const pack = await res.json();
  return pack.mols.map((m, i) => ({
    idx: i, name: m.n, smiles: m.s, mb: m.mb, c: m.c || [],
  }));
}

/* --------------------------------------------------------------- scoring */

function rescore() {
  const wC = +$('#wcolour').value;
  const w3 = +$('#w3d').value;
  const wP = +$('#wprop').value;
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
  render();
}

/* --------------------------------------------------------------- render */

const cell = (v, d = 3) => (v === null || v === undefined || Number.isNaN(v) ? '–' : (+v).toFixed(d));

function render() {
  const rows = [...RESULTS].sort((a, b) => {
    const av = (sortKey in a) ? a[sortKey] : (a.props || {})[sortKey];
    const bv = (sortKey in b) ? b[sortKey] : (b.props || {})[sortKey];
    if (typeof av === 'string') return sortDir * String(av).localeCompare(String(bv));
    return sortDir * ((av ?? -1) - (bv ?? -1));
  });
  rows.forEach((r, i) => { r.rank = i + 1; });
  $('#hits').tBodies[0].innerHTML = rows.slice(0, 400).map((r) => `
    <tr data-idx="${r.idx}" class="${SEL === r.idx ? 'sel' : ''}">
      <td class="l num">${r.rank}</td>
      <td class="l" title="${r.smiles}">${r.pareto ? '<span class="front">◆</span> ' : ''}${r.name}</td>
      <td class="num">${cell(r.shape)}</td><td class="num">${cell(r.colour)}</td>
      <td class="num">${cell(r.score_3d)}</td><td class="num">${cell(r.property_score)}</td>
      <td class="num"><b>${cell(r.score)}</b></td>
      <td class="num">${cell((r.props || {}).mw, 0)}</td>
      <td class="num">${cell((r.props || {}).clogp, 2)}</td>
      <td class="num">${cell((r.props || {}).tpsa, 0)}</td>
    </tr>`).join('');
  $('#hitcount').textContent = RESULTS.length
    ? `${RESULTS.length} aligned · best combined ${Math.max(...RESULTS.map((r) => r.score)).toFixed(3)}`
    : '';
  scatter();
  if (SEL !== null) detail(RESULTS.find((r) => r.idx === SEL));
}

function detail(r) {
  if (!r) { $('#detail').innerHTML = ''; return; }
  const rows = PROFILE.map((s) => {
    const v = (r.props || {})[s.key];
    const d = (r.desirability || {})[s.key] ?? 0;
    const off = (+s.weight || 0) <= 0;
    const colour = d > 0.66 ? 'var(--good)' : d > 0.33 ? 'var(--accent2)' : 'var(--bad)';
    return `<div style="opacity:${off ? 0.35 : 1}">
      <span class="n">${s.label}</span>
      <span class="v">${v === undefined ? '–' : (+v).toFixed(s.decimals)}</span>
      <span class="bar" style="flex:1"><i style="width:${(d * 100).toFixed(0)}%;background:${colour}"></i></span>
      <span class="v">${d.toFixed(2)}</span></div>`;
  }).join('');
  $('#detail').innerHTML = `<div class="muted" style="margin-bottom:4px"><b>${r.name}</b> —
    desirability breakdown</div><div class="dlist">${rows}</div>
    <div class="muted" style="margin-top:6px;font-family:var(--mono);font-size:11px;
      word-break:break-all">${r.smiles}</div>`;
}

function scatter() {
  const c = $('#scatter');
  const g = c.getContext('2d');
  const W = c.width; const H = c.height;
  const m = { l: 38, r: 10, t: 10, b: 28 };
  g.clearRect(0, 0, W, H);
  g.strokeStyle = '#28303b'; g.fillStyle = '#8a97a8'; g.font = '10px monospace';
  g.beginPath(); g.moveTo(m.l, m.t); g.lineTo(m.l, H - m.b); g.lineTo(W - m.r, H - m.b); g.stroke();
  for (let t = 0; t <= 1.0001; t += 0.25) {
    const x = m.l + t * (W - m.l - m.r);
    const y = H - m.b - t * (H - m.t - m.b);
    g.strokeStyle = '#1f262f';
    g.beginPath(); g.moveTo(m.l, y); g.lineTo(W - m.r, y); g.stroke();
    g.fillStyle = '#8a97a8';
    g.fillText(t.toFixed(2), 4, y + 3);
    g.fillText(t.toFixed(2), x - 10, H - m.b + 14);
  }
  g.fillText('3D similarity →', W - 96, H - 4);
  const pts = [];
  RESULTS.forEach((r) => {
    const x = m.l + r.score_3d * (W - m.l - m.r);
    const y = H - m.b - r.property_score * (H - m.t - m.b);
    pts.push([x, y, r]);
    const sel = SEL === r.idx;
    g.beginPath();
    g.arc(x, y, sel ? 5.5 : r.pareto ? 4 : 2.6, 0, 7);
    g.fillStyle = sel ? '#ffffff' : r.pareto ? '#f0a35e' : '#4cc9c088';
    g.fill();
  });
  c.onclick = (e) => {
    const b = c.getBoundingClientRect();
    const px = (e.clientX - b.left) * (c.width / b.width);
    const py = (e.clientY - b.top) * (c.height / b.height);
    let best = null; let bd = 1e9;
    pts.forEach(([x, y, r]) => {
      const d = (x - px) ** 2 + (y - py) ** 2;
      if (d < bd) { bd = d; best = r; }
    });
    if (best && bd < 500) select(best.idx);
  };
}

/* ---------------------------------------------------------------- viewer */

let viewer = null; let qModel = null; let hModel = null; let surf = null;
const show = { query: true, surface: false, hs: false, spin: false };

function styleQuery() {
  if (!qModel) return;
  qModel.setStyle({}, show.query ? { stick: { radius: 0.13, color: '#9aa6b4' } } : {});
  if (!show.hs && show.query) qModel.setStyle({ elem: 'H' }, {});
}
function styleHit() {
  if (!hModel) return;
  hModel.setStyle({}, { stick: { radius: 0.16, colorscheme: 'cyanCarbon' },
                        sphere: { scale: 0.18, colorscheme: 'cyanCarbon' } });
  if (!show.hs) hModel.setStyle({ elem: 'H' }, {});
}
function drawSurface() {
  if (surf) { viewer.removeSurface(surf); surf = null; }
  if (show.surface && qModel) {
    surf = viewer.addSurface($3Dmol.SurfaceType.MS,
      { opacity: 0.55, color: '#4cc9c0' }, { model: qModel.getID() });
  }
}
function loadQuery(mb) {
  viewer.removeAllModels(); qModel = null; hModel = null; surf = null;
  qModel = viewer.addModel(mb, 'mol');
  styleQuery(); drawSurface(); viewer.zoomTo(); viewer.render();
}
function select(idx) {
  SEL = idx;
  const rec = RESULTS.find((r) => r.idx === idx);
  if (!rec) return;
  document.querySelectorAll('#hits tbody tr').forEach((tr) => {
    tr.classList.toggle('sel', +tr.dataset.idx === idx);
  });
  const mb = POSES.get(idx);
  if (mb) {
    if (hModel) viewer.removeModel(hModel);
    hModel = viewer.addModel(mb, 'mol');
    styleHit(); viewer.render();
  }
  $('#viewinfo').textContent = `${rec.name}   shape ${rec.shape.toFixed(3)} · colour `
    + `${rec.colour.toFixed(3)} · profile ${rec.property_score.toFixed(3)} · combined `
    + `${rec.score.toFixed(3)} · best of ${rec.n_confs} conformer${rec.n_confs > 1 ? 's' : ''}`;
  detail(rec); scatter();
}

/* ------------------------------------------------------------------ run */

function looksLikeMolblock(text) {
  return text.includes('V2000') || text.includes('V3000');
}

async function queryMolblock() {
  // a molblock's first line is its name and may be blank, so only trailing
  // whitespace is safe to strip here
  const text = $('#query').value.replace(/\s+$/, '');
  if (!text.trim()) throw new Error('No query structure.');
  if (looksLikeMolblock(text)) {
    const parsed = Chem.parseMolblock(text);
    const flat = parsed.xyz.every((v, i) => i % 3 !== 2 || Math.abs(v) < 1e-6);
    if (!flat) return text;
    throw new Error('That molblock has no 3D coordinates — paste a 3D one or give SMILES.');
  }
  const smiles = text.trim().split('\n')[0].split(/\s+/)[0];
  const probe = RDKit.get_mol(smiles);
  const valid = probe && probe.is_valid();
  if (probe) probe.delete();
  if (!valid) throw new Error('Could not parse the query as SMILES or a molblock.');
  const res = await askWorker(POOL[0], { cmd: 'conformer', id: 'q', smiles, nConfs: 1 }, 'conformer');
  if (!res.molblock) throw new Error('Could not generate 3D coordinates for the query.');
  return res.molblock;
}

async function run() {
  if (running) return;
  $('#error').textContent = '';
  $('#run').disabled = true;
  running = true;
  RESULTS = []; POSES = new Map(); SEL = null; RG = null;
  $('#detail').innerHTML = ''; render();

  try {
    await spawnPool();
    const pasted = $('#libtext').value.trim();
    let items;
    let live = false;
    if (pasted) {
      items = parseLibrary(pasted);
      live = true;
    } else {
      items = await loadBundled($('#library').value);
    }
    if (!items.length) throw new Error('No molecules in the library.');
    if (live) {
      $('#status').textContent = `${items.length} molecules — generating 3D coordinates `
        + 'in the browser, which is the slow part';
    }

    QUERY_MOLBLOCK = await queryMolblock();
    loadQuery(QUERY_MOLBLOCK);
    const info = await Promise.all(POOL.map((w) => askWorker(
      w, { cmd: 'reference', id: 'r', molblock: QUERY_MOLBLOCK }, 'reference',
    )));
    const feats = info[0].info.features || {};
    const featTxt = Object.entries(feats).map(([k, v]) => `${v} ${k}`).join(', ');

    const settings = {
      nConfs: +$('#nconfs').value,
      minimise: $('#minimise').checked,
      optParam: +$('#optparam').value,
      maxEvals: +$('#effort').value,
      wColour: +$('#wcolour').value,
      seed: 42,
    };

    const started = Date.now();
    let done = 0;
    let failed = 0;
    let lastPaint = 0;
    $('#prog').hidden = false;
    $('#prog').max = items.length;
    $('#prog').value = 0;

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
          $('#prog').value = done;
          const secs = ((Date.now() - started) / 1000).toFixed(0);
          $('#status').textContent = `${done}/${items.length} molecules · ${secs}s`
            + (failed ? ` · ${failed} skipped` : '')
            + (featTxt ? ` · query features: ${featTxt}` : '');
          if (Date.now() - lastPaint > 700) { lastPaint = Date.now(); rescore(); }
        } else if (msg.type === 'done') {
          window.LAST_TIMING = msg.timing;
          w.removeEventListener('message', onMsg);
          resolve();
        }
      };
      w.addEventListener('message', onMsg);
      w.postMessage({ cmd: 'run', id: wi, items: chunks[wi], settings });
    })));

    rescore();
    const secs = ((Date.now() - started) / 1000).toFixed(1);
    $('#status').textContent = `${done}/${items.length} molecules · ${secs}s · done`
      + (failed ? ` · ${failed} skipped` : '');
    if (RESULTS.length) select(RESULTS.reduce((a, b) => (a.score > b.score ? a : b)).idx);
  } catch (err) {
    $('#error').textContent = err.message || String(err);
  } finally {
    running = false;
    $('#run').disabled = false;
  }
}

/* ------------------------------------------------------------- exports */

function download(name, text, mime) {
  const blob = new Blob([text], { type: mime });
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 2000);
}

function exportSDF() {
  const ranked = [...RESULTS].sort((a, b) => b.score - a.score);
  const parts = [];
  if (QUERY_MOLBLOCK) parts.push(`${QUERY_MOLBLOCK}\n>  <role>\nquery\n\n$$$$`);
  ranked.forEach((r) => {
    const mb = POSES.get(r.idx);
    if (!mb) return;
    const tags = [
      ['rank', r.rank], ['shape_tanimoto', r.shape.toFixed(4)],
      ['colour_tanimoto', r.colour.toFixed(4)], ['score_3d', r.score_3d.toFixed(4)],
      ['property_score', r.property_score.toFixed(4)],
      ['combined_score', r.score.toFixed(4)], ['pareto_front', r.pareto ? 1 : 0],
      ['smiles', r.smiles],
    ].concat(Object.entries(r.props || {}).map(([k, v]) => [`prop_${k}`, v]));
    parts.push(`${mb}\n${tags.map(([k, v]) => `>  <${k}>\n${v}\n`).join('\n')}\n$$$$`);
  });
  download('shape_profile_hits.sdf', parts.join('\n'), 'chemical/x-mdl-sdfile');
}

function exportCSV() {
  const ranked = [...RESULTS].sort((a, b) => b.score - a.score);
  const keys = PROP_KEYS;
  const head = ['rank', 'name', 'smiles', 'shape', 'colour', 'score_3d',
    'property_score', 'combined_score', 'pareto'].concat(keys);
  const lines = [head.join(',')];
  ranked.forEach((r) => {
    const row = [r.rank, `"${r.name}"`, r.smiles, r.shape.toFixed(4), r.colour.toFixed(4),
      r.score_3d.toFixed(4), r.property_score.toFixed(4), r.score.toFixed(4),
      r.pareto ? 1 : 0].concat(keys.map((k) => (r.props || {})[k] ?? ''));
    lines.push(row.join(','));
  });
  download('shape_profile_hits.csv', lines.join('\n'), 'text/csv');
}

/* ------------------------------------------------------------ R-groups */

function rgroups() {
  if (!RESULTS.length) {
    $('#rgOut').innerHTML = '<div class="muted">Nothing to decompose yet.</div>';
    return;
  }
  if (typeof RDKit.get_rgd !== 'function') {
    $('#rgOut').innerHTML = '<div class="err">This RDKit build has no R-group '
      + 'decomposition.</div>';
    return;
  }
  $('#rgOut').innerHTML = '<div class="muted">Finding the common core…</div>';
  setTimeout(() => {
    try { RG = decomposeHits(); renderRG(); } catch (err) {
      $('#rgOut').innerHTML = `<div class="err">${err.message || err}</div>`;
    }
  }, 30);
}

function decomposeHits() {
  const top = Math.max(2, +$('#rgTop').value || 25);
  const hits = [...RESULTS].sort((a, b) => b.score - a.score).slice(0, top);
  const mols = [];
  const keep = [];
  hits.forEach((r) => {
    const m = RDKit.get_mol(r.smiles);
    if (m && m.is_valid()) { mols.push(m); keep.push(r); } else if (m) m.delete();
  });
  if (mols.length < 2) throw new Error('Need at least two hits to decompose.');

  let smarts = $('#rgCore').value.trim();
  if (!smarts) {
    const list = new RDKit.MolList();
    mols.forEach((m) => list.append(m));
    const details = JSON.stringify({
      RingMatchesRingOnly: true, CompleteRingsOnly: true, Timeout: 15, Threshold: 0.8,
    });
    try { smarts = RDKit.get_mcs_as_smarts(list, details); } catch (err) {
      smarts = RDKit.get_mcs_as_smarts(list);
    }
    if (typeof smarts === 'string' && smarts.startsWith('{')) {
      smarts = (JSON.parse(smarts).smarts) || '';
    }
  }
  if (!smarts) throw new Error('No common substructure across these hits — try fewer hits, '
    + 'or give a core SMARTS.');
  if (!$('#rgCore').value.trim()) smarts = trimDanglingRingAtoms(smarts);

  const core = RDKit.get_qmol(smarts);
  if (!core) throw new Error('Could not parse that core SMARTS.');
  let rgd = null;
  try {
    rgd = RDKit.get_rgd(core, JSON.stringify({
      removeAllHydrogenRGroups: true, removeHydrogensPostMatch: true,
      onlyMatchAtRGroups: false,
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
      // the WASM build hands back molecule handles, not strings
      let smi = '';
      if (typeof frag === 'string') smi = frag;
      else if (frag && typeof frag.get_smiles === 'function') {
        try { smi = frag.get_smiles(); } catch (err) { smi = ''; }
      }
      if (!smi || smi === '[H][*:' ) return;
      if ((smi.match(/\[\*:/g) || []).length > 1) broken = true;
      if (!groups[lab].has(smi)) groups[lab].set(smi, []);
      groups[lab].get(smi).push(rec);
    });
  });
  const coreHandle = rows[0] && rows[0].Core;
  const coreSvg = depictMol(coreHandle, 260, 190) || depict(smarts, true, 260, 190);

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
        smiles: smi, n: members.length, isH, svg: isH ? '' : depict(smi),
        mean_3d: mean('score_3d'), mean_property: mean('property_score'),
        mean_score: mean('score'), best_idx: best.idx, best_rank: best.rank,
      });
    });
    items.sort((a, b) => b.mean_score - a.mean_score);
    summary[lab] = items;
  });

  const coreAtoms = (smarts.match(/#\d+/g) || []).length || null;
  mols.forEach((m) => m.delete());
  core.delete();
  return { smarts, coreSvg, coreAtoms, labels, summary,
           nInput: mols.length, nMatched: used.length, broken };
}

/* An MCS can end on a single atom of a ring. R-group decomposition then cuts
   that ring open and the substituent comes back with two attachment points,
   which reads as nonsense in an SAR table. Trim those terminal ring atoms off
   the core SMARTS, keeping whole rings on the substituent side. */
function trimDanglingRingAtoms(smarts) {
  let out = smarts;
  for (let i = 0; i < 4; i += 1) {
    const before = out;
    // a ring atom reached by a non-ring bond, at the end of the string or of
    // a branch, is a ring the MCS only clipped one atom of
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

function depictMol(mol, w = 132, h = 96) {
  if (!mol || typeof mol.get_svg_with_highlights !== 'function') return '';
  try {
    const details = JSON.stringify({
      width: w, height: h, backgroundColour: [0, 0, 0, 0],
      atomColourPalette: { 0: [0.88, 0.91, 0.94], 6: [0.88, 0.91, 0.94],
        7: [0.47, 0.67, 1], 8: [1, 0.45, 0.42], 9: [0.52, 0.85, 0.55],
        15: [1, 0.63, 0.3], 16: [0.95, 0.8, 0.3], 17: [0.45, 0.85, 0.5],
        35: [0.85, 0.55, 0.35], 53: [0.75, 0.5, 0.9], '-1': [0.88, 0.91, 0.94] },
    });
    return mol.get_svg_with_highlights(details);
  } catch (err) {
    return '';
  }
}

function depict(smilesOrSmarts, isQuery, w = 132, h = 96) {
  let mol = null;
  try {
    mol = isQuery ? RDKit.get_qmol(smilesOrSmarts) : RDKit.get_mol(smilesOrSmarts);
    return depictMol(mol, w, h);
  } catch (err) {
    return '';
  } finally {
    if (mol) mol.delete();
  }
}

function renderRG() {
  const d = RG;
  const head = `<div class="corecard">
    <div style="flex:0 0 260px">${d.coreSvg}</div>
    <div style="flex:1 1 260px">
      <div><b>Common core</b> — matched ${d.nMatched} of ${d.nInput} hits,
        ${d.labels.length} R position${d.labels.length > 1 ? 's' : ''}</div>
      <div class="muted" style="font-family:var(--mono);font-size:11px;word-break:break-all;
        margin-top:4px">${d.smarts}</div>
      ${d.broken ? '<div class="warn">Some substituents have two attachment points: the core '
        + 'ends inside a ring, so that ring was cut open. Give a core SMARTS to fix it.</div>' : ''}
      <div class="muted" style="margin-top:6px">Each card: mean combined score over the hits
        carrying that substituent. Click one to load its best compound.</div>
    </div></div>`;
  const body = d.labels.map((lab) => {
    const items = d.summary[lab] || [];
    const cards = items.map((it) => `
      <div class="rgcard" data-idx="${it.best_idx}" title="${it.smiles}">
        ${it.isH ? '<div class="rgh">— H<br><span>unsubstituted</span></div>' : it.svg}
        <div class="rgstat"><span>n=${it.n}</span><span>#${it.best_rank}</span></div>
        <div class="bar" style="margin:3px 0"><i style="width:${(it.mean_score * 100).toFixed(0)}%"></i></div>
        <div class="rgstat"><span>3D ${it.mean_3d.toFixed(2)}</span>
          <span>prof ${it.mean_property.toFixed(2)}</span></div>
        <div class="rgstat"><span>mean</span>
          <span style="color:var(--ink)">${it.mean_score.toFixed(3)}</span></div>
      </div>`).join('');
    return `<div class="rgpos">${lab} — ${items.length} substituent${items.length > 1 ? 's' : ''}</div>
            <div class="rgwrap">${cards}</div>`;
  }).join('');
  $('#rgOut').innerHTML = head + body;
  $('#rgOut').onclick = (e) => {
    const c = e.target.closest('.rgcard');
    if (!c) return;
    document.querySelectorAll('.rgcard').forEach((x) => x.classList.remove('sel'));
    c.classList.add('sel');
    select(+c.dataset.idx);
  };
}

/* -------------------------------------------------------- profile editor */

function profileRows() {
  const b = $('#profbody');
  b.innerHTML = PROFILE.map((p, i) => `<tr>
    <td class="l" title="${p.label}">${p.short}</td>
    ${['weight', 'lo_hard', 'lo_ideal', 'hi_ideal', 'hi_hard'].map((f) => `<td>
      <input data-i="${i}" data-f="${f}"
        value="${p[f] === null || p[f] === undefined ? '' : p[f]}"></td>`).join('')}
  </tr>`).join('');
  b.oninput = (e) => {
    const t = e.target;
    const v = t.value.trim();
    PROFILE[+t.dataset.i][t.dataset.f] = v === '' ? null : parseFloat(v);
    if (RESULTS.length) rescore();
  };
}

function applyPreset(name) {
  PROFILE = Chem.buildProfile(PROP_KEYS, name);
  profileRows();
  document.querySelectorAll('#presets .chip').forEach((c) => {
    c.classList.toggle('on', c.textContent === name);
  });
  if (RESULTS.length) rescore();
}

/* ------------------------------------------------------------------ boot */

async function boot() {
  viewer = $3Dmol.createViewer($('#viewer'), { backgroundColor: '#0b0d11' });
  RDKit = await initRDKitModule({ locateFile: () => 'vendor/RDKit_minimal.wasm' });

  // which descriptors this build gives us decides the profile rows
  const probe = RDKit.get_mol('CC(=O)Nc1ccc(O)cc1');
  const props = Chem.mapDescriptors(JSON.parse(probe.get_descriptors()));
  probe.delete();
  PROP_KEYS = Object.keys(Chem.DEFAULT_PROFILE).filter((k) => k in props);
  applyPresetList();
  applyPreset('oral');

  try {
    LIBRARIES = await (await fetch('data/libraries.json')).json();
  } catch (err) { LIBRARIES = []; }
  $('#library').innerHTML = LIBRARIES.map((l) =>
    `<option value="${l.id}">${l.name} (${l.count})</option>`).join('');
  const desc = () => {
    const l = LIBRARIES.find((x) => x.id === $('#library').value);
    $('#libdesc').textContent = l ? l.description : '';
  };
  $('#library').onchange = desc; desc();

  wire();
  $('#boot').remove();
  spawnPool();   // warm the workers while the user sets things up
}

function applyPresetList() {
  $('#presets').innerHTML = Object.keys(Chem.PRESETS)
    .map((k) => `<button class="chip">${k}</button>`).join('');
  $('#presets').onclick = (e) => {
    if (e.target.matches('.chip')) applyPreset(e.target.textContent);
  };
}

function wire() {
  document.querySelectorAll('[data-q]').forEach((b) => {
    b.onclick = () => { $('#query').value = b.dataset.q; };
  });
  $('#libfile').onchange = async (e) => {
    const f = e.target.files[0];
    if (f) $('#libtext').value = await f.text();
  };
  const live = {
    nconfs: ['#nconfsv', (v) => v],
    optparam: ['#optv', (v) => (+v).toFixed(2)],
    effort: ['#effv', (v) => v],
    wcolour: ['#wcv', (v) => (+v).toFixed(1)],
    w3d: ['#w3v', (v) => (+v).toFixed(1)],
    wprop: ['#wpv', (v) => (+v).toFixed(1)],
  };
  Object.entries(live).forEach(([id, [out, fmt]]) => {
    const el = document.getElementById(id);
    el.oninput = () => {
      $(out).textContent = fmt(el.value);
      if (RESULTS.length && !['nconfs', 'optparam', 'effort'].includes(id)) rescore();
    };
    $(out).textContent = fmt(el.value);
  });
  ['combine', 'profmode'].forEach((id) => {
    document.getElementById(id).onchange = () => { if (RESULTS.length) rescore(); };
  });
  $('#run').onclick = run;
  $('#rgRun').onclick = rgroups;
  $('#dlsdf').onclick = exportSDF;
  $('#dlcsv').onclick = exportCSV;
  $('#hits').tBodies[0].onclick = (e) => {
    const tr = e.target.closest('tr');
    if (tr) select(+tr.dataset.idx);
  };
  document.querySelectorAll('#hits thead th').forEach((th) => {
    th.onclick = () => {
      const k = th.dataset.k;
      sortDir = (sortKey === k) ? -sortDir : (k === 'name' ? 1 : -1);
      sortKey = k;
      render();
    };
  });
  $('#viewtabs').onclick = (e) => {
    const b = e.target.closest('.chip');
    if (!b) return;
    document.querySelectorAll('#viewtabs .chip').forEach((x) => x.classList.toggle('on', x === b));
    const rg = b.dataset.v === 'rg';
    $('#panelRG').hidden = !rg;
    $('#panelHits').hidden = rg;
    if (rg && !RG && RESULTS.length) rgroups();
  };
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
  $('#tgReset').onclick = () => { viewer.zoomTo(); viewer.render(); };
}

boot().catch((err) => {
  const el = $('#bootmsg');
  if (el) el.innerHTML = `<span style="color:#e2695f">${err.message || err}</span>`;
});
