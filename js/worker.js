/* Worker: conformers (OpenChemLib), descriptors and pharmacophore typing
   (RDKit WASM), shape/colour overlay (shape.js). One of these per core. */

/* eslint-disable no-restricted-globals */
const BASE = self.location.href;
const url = (p) => new URL(p, BASE).href;

/* OpenChemLib is 3.5 MB and only needed to build 3D coordinates for
   structures the user pastes — the bundled libraries carry their own. Loading
   it on demand keeps boot fast and memory low, which matters on a phone. */
importScripts(
  url('../vendor/RDKit_minimal.js'),
  url('shape.js'),
  url('chem.js'),
);

let oclReady = false;
function ensureOCL() {
  if (oclReady) return;
  importScripts(url('../vendor/openchemlib-full.js'));
  oclReady = true;
}

const TIMING = { conf: 0, rdkit: 0, align: 0, pose: 0 };
const now = () => (self.performance ? performance.now() : Date.now());
let RDKit = null;
let compiledFeatures = null;
let reference = null;       // { ref, refFrame }
let ready = false;

async function boot() {
  // the "full" OpenChemLib build carries its own resources, so there is
  // nothing to register before conformers can be generated
  RDKit = await initRDKitModule({ locateFile: () => url('../vendor/RDKit_minimal.wasm') });
  compiledFeatures = Chem.compileFeatures(RDKit);
  ready = true;
}

const booted = boot();

/** 3D conformers for a SMILES, as molblocks. */
function conformerMolblocks(smiles, nConfs, seed, minimise) {
  ensureOCL();
  const mol = OCL.Molecule.fromSmiles(smiles);
  const generator = new OCL.ConformerGenerator(seed);
  // the default strategy spends several times longer for no real gain here
  try {
    generator.initializeConformers(mol, OCL.ConformerGenerator.STRATEGY_LIKELY_RANDOM, 60, false);
  } catch (err) {
    generator.initializeConformers(mol);
  }
  const blocks = [];
  for (let i = 0; i < nConfs; i += 1) {
    const conf = generator.getNextConformerAsMolecule();
    if (!conf) break;
    if (minimise) {
      try {
        const ff = new OCL.ForceFieldMMFF94(conf, 'MMFF94s+');
        ff.minimise();
      } catch (err) { /* table unavailable - keep the generated geometry */ }
    }
    blocks.push(conf.toMolfile());
  }
  return blocks;
}

function rdkitMolFromBlock(molblock) {
  return RDKit.get_mol(molblock, JSON.stringify({ sanitize: true, removeHs: false }));
}

/** Build the reference from a 3D molblock. */
function setReference(molblock) {
  const parsed = Chem.parseMolblock(molblock);
  const mol = rdkitMolFromBlock(molblock);
  const feats = Chem.featureIndices(mol, compiledFeatures);
  const { xyz, types } = Chem.featurePositions(feats, parsed.xyz);
  const heavy = Chem.heavyCoords(parsed);
  const ref = ShapeMath.prepareReference(heavy, xyz, types);
  let counts = {};
  types.forEach((t) => { counts[Chem.FEATURE_NAMES[t]] = (counts[Chem.FEATURE_NAMES[t]] || 0) + 1; });
  mol.delete();
  reference = { ref, nFeatures: types.length, counts };
  return { nAtoms: parsed.heavy.length, features: counts };
}

/** Full pipeline for one library molecule.
 *  item.mb / item.c  - precomputed ensemble (bundled libraries)
 *  item.smiles       - generate conformers here (pasted or uploaded sets) */
function alignOne(item, settings) {
  const out = { idx: item.idx, name: item.name, smiles: item.smiles, ok: false, error: '' };
  let parsed = null;
  let coordSets = [];

  const t0 = now();
  try {
    if (item.mb) {
      parsed = Chem.parseMolblock(item.mb);
      coordSets = [parsed.xyz];
      (item.c || []).slice(0, settings.nConfs - 1)
        .forEach((c) => coordSets.push(Float64Array.from(c)));
    } else {
      const blocks = conformerMolblocks(
        item.smiles, settings.nConfs, settings.seed || 42, settings.minimise,
      );
      if (!blocks.length) throw new Error('no conformer generated');
      parsed = Chem.parseMolblock(blocks[0]);
      coordSets = blocks.map((b) => Chem.parseMolblock(b).xyz);
    }
  } catch (err) {
    out.error = `conformers failed: ${err.message || err}`;
    return out;
  }
  TIMING.conf += now() - t0;

  let mol = null;
  try {
    const t1 = now();
    mol = rdkitMolFromBlock(Chem.writeMolblock(parsed, coordSets[0], item.name));
    if (!mol || !mol.is_valid()) throw new Error('RDKit could not read the conformer');
    out.props = Chem.mapDescriptors(JSON.parse(mol.get_descriptors()));
    const feats = Chem.featureIndices(mol, compiledFeatures);
    TIMING.rdkit += now() - t1;

    const t2 = now();
    let best = null;
    coordSets.forEach((coords) => {
      const heavy = Chem.heavyCoords(parsed, coords);
      const { xyz, types } = Chem.featurePositions(feats, coords);
      const res = ShapeMath.alignConformer(
        reference.ref, heavy, xyz, types, settings.optParam, settings.maxEvals || 220,
      );
      const combined = (res.shape + settings.wColour * res.colour) / (1 + settings.wColour);
      if (!best || combined > best.combined) best = { combined, res, coords };
    });
    TIMING.align += now() - t2;

    const posed = ShapeMath.poseCoordinates(
      best.coords, best.res.frame, best.res.rot, best.res.shift, reference.ref.frame,
    );
    out.ok = true;
    out.shape = best.res.shape;
    out.colour = best.res.colour;
    out.score_3d = best.combined;
    out.n_confs = coordSets.length;
    out.molblock = Chem.writeMolblock(parsed, posed, item.name);
  } catch (err) {
    out.error = err.message || String(err);
  } finally {
    if (mol) mol.delete();
  }
  return out;
}

self.onmessage = async (event) => {
  const msg = event.data;
  await booted;
  if (msg.cmd === 'init') {
    self.postMessage({ type: 'ready', id: msg.id });
    return;
  }
  if (msg.cmd === 'reference') {
    try {
      const info = setReference(msg.molblock);
      self.postMessage({ type: 'reference', id: msg.id, info });
    } catch (err) {
      self.postMessage({ type: 'error', id: msg.id, error: err.message || String(err) });
    }
    return;
  }
  if (msg.cmd === 'conformer') {
    // one-off: 3D coordinates for a query given as SMILES
    try {
      const blocks = conformerMolblocks(msg.smiles, msg.nConfs || 1, msg.seed || 42, true);
      self.postMessage({ type: 'conformer', id: msg.id, molblock: blocks[0] || '' });
    } catch (err) {
      self.postMessage({ type: 'error', id: msg.id, error: err.message || String(err) });
    }
    return;
  }
  if (msg.cmd === 'run') {
    TIMING.conf = 0; TIMING.rdkit = 0; TIMING.align = 0; TIMING.pose = 0;
    msg.items.forEach((item) => {
      const result = alignOne(item, msg.settings);
      self.postMessage({ type: 'result', result });
    });
    self.postMessage({ type: 'done', id: msg.id, timing: { ...TIMING } });
  }
};
