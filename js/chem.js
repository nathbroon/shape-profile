/* Chemistry helpers shared by the page and the workers: pharmacophore
   feature typing, descriptor mapping, and the property desirability model.
   Loaded as a classic script (importScripts-friendly). */

/* ------------------------------------------------- pharmacophore colour */
/* Six feature types, as in shape-it: donor, acceptor, cation, anion,
   hydrophobe, aromatic ring. Ring features sit at the ring centroid, the
   rest on the matching atom. */
/* Matched against RDKit's own colour points, which ShapeInput exposes: its
   defaults are donor, acceptor, ring centroid, cation and anion — there is no
   hydrophobe feature, fluorine is not an acceptor, and the ring feature is
   placed on every ring, not only aromatic ones. On a 200-molecule NCI sample
   these reproduce RDKit's assignment for 234/234 donors, 613/619 acceptors,
   34/35 anions, 59/71 cations and 323/323 ring centroids.
   tools/colour_audit.py re-runs that comparison. */
const FEATURE_DEFS = [
  { type: 0, name: 'donor',
    smarts: '[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]', mode: 'atoms' },
  { type: 1, name: 'acceptor',
    smarts: '[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),'
          + '$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0]', mode: 'atoms' },
  { type: 2, name: 'cation',
    // [!#6] would also exclude explicit hydrogens, so heavy atoms only
    smarts: '[$([*+1,*+2,*+3;!$([O-,N-])]),'
          + '$([NX3;!H0;!$(N[!#6;!#1]);!$(N=*);!$(N-[C,S,P]=[O,N,S])]),$(NC(=N)N)]',
    mode: 'atoms' },
  { type: 3, name: 'anion',
    smarts: '[$([*-1,*-2;!$([O-][N+]=O);!$([O-][N+])]),$(C(=O)[OH1,O-]),'
          + '$(S(=O)(=O)[OH1,O-]),$(P(=O)([OH1,O-])[OH1,O-]),$(c1nnn[nH1,n-]1)]',
    mode: 'atoms' },
  { type: 4, name: 'ring', smarts: '[R]1[R][R]1', mode: 'centroid' },
  { type: 4, name: 'ring4', smarts: '[R]1[R][R][R]1', mode: 'centroid' },
  { type: 4, name: 'ring5', smarts: '[R]1[R][R][R][R]1', mode: 'centroid' },
  { type: 4, name: 'ring6', smarts: '[R]1[R][R][R][R][R]1', mode: 'centroid' },
  { type: 4, name: 'ring7', smarts: '[R]1[R][R][R][R][R][R]1', mode: 'centroid' },
  { type: 4, name: 'ring8', smarts: '[R]1[R][R][R][R][R][R][R]1', mode: 'centroid' },
];

const FEATURE_NAMES = ['donor', 'acceptor', 'cation', 'anion', 'ring'];

/** Compile the feature queries once per RDKit instance. */
function compileFeatures(RDKit) {
  return FEATURE_DEFS.map((def) => ({ ...def, qmol: RDKit.get_qmol(def.smarts) }))
    .filter((def) => def.qmol);
}

/** Feature atom indices - topology only, so this is done once per molecule
 *  and reused for every conformer. */
function featureIndices(mol, compiled) {
  const feats = [];
  const seen = new Set();
  compiled.forEach((def) => {
    let matches = [];
    try {
      const raw = mol.get_substruct_matches(def.qmol);
      const parsed = raw ? JSON.parse(raw) : [];
      if (Array.isArray(parsed)) matches = parsed;
      else if (parsed && Array.isArray(parsed.atoms)) matches = [parsed];
    } catch (err) {
      matches = [];
    }
    matches.forEach((m) => {
      const atoms = m.atoms || [];
      if (!atoms.length) return;
      if (def.mode === 'centroid') {
        const key = `${def.type}:${[...atoms].sort((a, b) => a - b).join(',')}`;
        if (seen.has(key)) return;
        seen.add(key);
        feats.push({ type: def.type, atoms: atoms.slice() });
      } else {
        atoms.forEach((a) => {
          const key = `${def.type}:${a}`;
          if (seen.has(key)) return;
          seen.add(key);
          feats.push({ type: def.type, atoms: [a] });
        });
      }
    });
  });
  return feats;
}

/** Place the features of one conformer, given its coordinates. */
function featurePositions(feats, coords) {
  const xyz = [];
  const types = [];
  feats.forEach((f) => {
    let cx = 0; let cy = 0; let cz = 0;
    f.atoms.forEach((a) => {
      cx += coords[3 * a]; cy += coords[3 * a + 1]; cz += coords[3 * a + 2];
    });
    const n = f.atoms.length;
    xyz.push(cx / n, cy / n, cz / n);
    types.push(f.type);
  });
  return { xyz, types };
}

function featurePoints(mol, compiled, coords) {
  return featurePositions(featureIndices(mol, compiled), coords);
}

/* ------------------------------------------------------------ molblocks */

/** Parse a V2000 molblock into coordinates, elements and a heavy-atom index. */
function parseMolblock(molblock) {
  const lines = molblock.split('\n');
  // normally line 4, but tolerate a molblock whose blank name line was eaten
  let countsAt = lines.findIndex((l) => /V[23]000\s*$/.test(l));
  if (countsAt < 0) countsAt = 3;
  const counts = lines[countsAt] || '';
  const nAtoms = parseInt(counts.slice(0, 3), 10);
  if (!Number.isFinite(nAtoms)) throw new Error('Could not read the molblock atom count.');
  const xyz = new Float64Array(nAtoms * 3);
  const elements = [];
  const heavy = [];
  const first = countsAt + 1;
  for (let i = 0; i < nAtoms; i += 1) {
    const line = lines[first + i];
    xyz[3 * i] = parseFloat(line.slice(0, 10));
    xyz[3 * i + 1] = parseFloat(line.slice(10, 20));
    xyz[3 * i + 2] = parseFloat(line.slice(20, 30));
    const el = line.slice(31, 34).trim();
    elements.push(el);
    if (el !== 'H' && el !== 'D') heavy.push(i);
  }
  return { xyz, elements, heavy, nAtoms, lines, first };
}

/** Write new coordinates back into a molblock. */
function writeMolblock(parsed, coords, name) {
  const lines = parsed.lines.slice();
  if (name !== undefined) lines[0] = name;
  const first = parsed.first === undefined ? 4 : parsed.first;
  for (let i = 0; i < parsed.nAtoms; i += 1) {
    const rest = lines[first + i].slice(31);
    const fmt = (v) => v.toFixed(4).padStart(10, ' ');
    lines[first + i] = `${fmt(coords[3 * i])}${fmt(coords[3 * i + 1])}`
      + `${fmt(coords[3 * i + 2])} ${rest}`;
  }
  return lines.join('\n');
}

function heavyCoords(parsed, coords) {
  const src = coords || parsed.xyz;
  const out = new Float64Array(parsed.heavy.length * 3);
  parsed.heavy.forEach((a, k) => {
    out[3 * k] = src[3 * a];
    out[3 * k + 1] = src[3 * a + 1];
    out[3 * k + 2] = src[3 * a + 2];
  });
  return out;
}

/* ----------------------------------------------------------- properties */

/* key -> candidate names in RDKit MinimalLib's descriptor JSON */
const DESCRIPTOR_KEYS = {
  mw: ['amw', 'exactmw', 'MolWt'],
  clogp: ['CrippenClogP', 'crippenClogP', 'MolLogP'],
  tpsa: ['tpsa', 'TPSA'],
  hbd: ['NumHBD', 'lipinskiHBD', 'NumHDonors'],
  hba: ['NumHBA', 'lipinskiHBA', 'NumHAcceptors'],
  rotb: ['NumRotatableBonds'],
  rings_ar: ['NumAromaticRings'],
  fsp3: ['FractionCSP3', 'fractionCSP3'],
  heavy: ['NumHeavyAtoms'],
  qed: ['qed', 'QED'],
};

function mapDescriptors(raw) {
  const out = {};
  Object.entries(DESCRIPTOR_KEYS).forEach(([key, names]) => {
    const hit = names.find((n) => raw[n] !== undefined && raw[n] !== null);
    if (hit !== undefined) out[key] = Number(raw[hit]);
  });
  return out;
}

const PROPERTY_LABELS = {
  mw: ['MW', 'Molecular weight', 1],
  clogp: ['cLogP', 'cLogP (Crippen)', 2],
  tpsa: ['TPSA', 'TPSA', 1],
  hbd: ['HBD', 'H-bond donors', 0],
  hba: ['HBA', 'H-bond acceptors', 0],
  rotb: ['RotB', 'Rotatable bonds', 0],
  rings_ar: ['ArRing', 'Aromatic rings', 0],
  fsp3: ['Fsp3', 'Fsp3', 2],
  heavy: ['Heavy', 'Heavy atoms', 0],
  qed: ['QED', 'QED', 3],
};

/* lo_hard, lo_ideal, hi_ideal, hi_hard, weight */
const DEFAULT_PROFILE = {
  mw: [150, 250, 420, 550, 1],
  clogp: [-1, 1, 3.5, 5.5, 1],
  tpsa: [10, 40, 95, 140, 1],
  hbd: [null, 0, 2, 5, 0.5],
  hba: [null, 0, 7, 10, 0.5],
  rotb: [null, 0, 6, 10, 0.5],
  rings_ar: [null, 1, 3, 5, 0.5],
  fsp3: [0.05, 0.25, 1, null, 0.5],
  heavy: [10, 16, 30, 40, 0],
  qed: [0.1, 0.55, 1, null, 1],
};

const PRESETS = {
  oral: {},
  'lead-like': { mw: [150, 200, 350, 420, 1], clogp: [-1, 0, 3, 4, 1],
                 rotb: [null, 0, 5, 8, 0.5], heavy: [10, 14, 26, 32, 1] },
  fragment: { mw: [80, 120, 250, 320, 1], clogp: [-1, 0, 2.5, 3.5, 1],
              hbd: [null, 0, 2, 3, 0.5], rotb: [null, 0, 3, 5, 0.5],
              heavy: [6, 10, 20, 25, 1], qed: [null, 0.3, 1, null, 0.5] },
  'CNS-ish': { mw: [150, 200, 360, 450, 1], clogp: [0.5, 1.5, 3.5, 5, 1],
               tpsa: [5, 20, 70, 90, 1], hbd: [null, 0, 1, 3, 1],
               rotb: [null, 0, 5, 8, 0.5] },
};

function buildProfile(keys, preset) {
  const over = PRESETS[preset] || {};
  return keys.map((key) => {
    const v = over[key] || DEFAULT_PROFILE[key] || [null, null, null, null, 0];
    const [short, label, decimals] = PROPERTY_LABELS[key] || [key, key, 2];
    return {
      key, short, label, decimals,
      lo_hard: v[0], lo_ideal: v[1], hi_ideal: v[2], hi_hard: v[3], weight: v[4],
    };
  });
}

function desirability(value, spec) {
  if (value === null || value === undefined || Number.isNaN(value)) return 0;
  const { lo_hard: lh, lo_ideal: li, hi_ideal: hi, hi_hard: hh } = spec;
  if (li !== null && li !== undefined && value < li) {
    if (lh === null || lh === undefined) return 1;
    if (value <= lh) return 0;
    return li - lh <= 0 ? 1 : (value - lh) / (li - lh);
  }
  if (hi !== null && hi !== undefined && value > hi) {
    if (hh === null || hh === undefined) return 1;
    if (value >= hh) return 0;
    return hh - hi <= 0 ? 1 : (hh - value) / (hh - hi);
  }
  return 1;
}

function profileScore(props, profile, mode) {
  let num = 0; let wsum = 0; let lsum = 0;
  const desir = {};
  profile.forEach((spec) => {
    const d = desirability(props[spec.key], spec);
    desir[spec.key] = d;
    const w = Number(spec.weight) || 0;
    if (w <= 0) return;
    wsum += w; num += w * d; lsum += w * Math.log(Math.max(d, 1e-13));
  });
  if (wsum <= 0) return { score: 1, desirability: desir };
  return {
    score: mode === 'geometric' ? Math.exp(lsum / wsum) : num / wsum,
    desirability: desir,
  };
}

globalThis.Chem = {
  FEATURE_DEFS, FEATURE_NAMES, compileFeatures, featurePoints,
  featureIndices, featurePositions,
  parseMolblock, writeMolblock, heavyCoords, mapDescriptors, DESCRIPTOR_KEYS,
  PROPERTY_LABELS, DEFAULT_PROFILE, PRESETS, buildProfile,
  desirability, profileScore,
};
