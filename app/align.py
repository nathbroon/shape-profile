"""3D shape/colour alignment of a library against a query molecule.

Alignment uses RDKit's Gaussian-volume overlay (``rdShapeAlign``, the
shape-it algorithm originally from Silicos-it), which returns two
Tanimoto-style overlaps:

* shape  - volume overlap of the heavy-atom Gaussians
* colour - overlap of pharmacophoric features (donor, acceptor, cation,
           anion, hydrophobe, aromatic ring)

Each library molecule gets a conformer ensemble; every conformer is
overlaid on the query and the best-scoring pose is kept.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Iterable, Iterator, Optional

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem, rdShapeAlign

from .properties import calc_properties, profile_score

RDLogger.DisableLog("rdApp.*")


# --------------------------------------------------------------------------
# molecule preparation
# --------------------------------------------------------------------------

def embed_conformers(
    mol: Chem.Mol,
    n_confs: int = 5,
    seed: int = 0xF00D,
    optimise: bool = True,
    prune_rms: float = 0.5,
) -> Optional[Chem.Mol]:
    """Add Hs, embed an ETKDGv3 ensemble, optionally MMFF-minimise."""
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.pruneRmsThresh = prune_rms
    params.useSmallRingTorsions = True
    cids = AllChem.EmbedMultipleConfs(mol, max(1, n_confs), params)
    if not len(cids):
        params.useRandomCoords = True
        cids = AllChem.EmbedMultipleConfs(mol, max(1, n_confs), params)
    if not len(cids):
        return None
    if optimise:
        try:
            AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
        except Exception:
            pass
    return mol


def _centre_conformer(mol: Chem.Mol, conf_id: int = -1) -> Chem.Mol:
    conf = mol.GetConformer(conf_id)
    pos = np.array(conf.GetPositions())
    pos -= pos.mean(axis=0)
    for i, xyz in enumerate(pos):
        conf.SetAtomPosition(i, xyz.tolist())
    return mol


def prepare_query(
    text: str,
    n_confs: int = 1,
    seed: int = 0xF00D,
) -> tuple[Chem.Mol, str]:
    """Build the reference molecule from a molblock (coordinates kept) or
    SMILES (lowest-energy conformer of a small ensemble).

    Returns (mol with a single centred conformer, source description).
    """
    text = (text or "").strip()
    if not text:
        raise ValueError("No query structure supplied.")

    mol = None
    source = ""
    if "\n" in text and ("V2000" in text or "V3000" in text or "$$$$" in text):
        mol = Chem.MolFromMolBlock(text, removeHs=False)
        if mol is not None and mol.GetNumConformers():
            if not mol.GetConformer().Is3D():
                mol = None
            else:
                source = "molblock (supplied coordinates)"
    if mol is None:
        smi_mol = Chem.MolFromSmiles(text.splitlines()[0].split()[0]) if text else None
        if smi_mol is None:
            smi_mol = Chem.MolFromMolBlock(text) if "\n" in text else None
        if smi_mol is None:
            raise ValueError("Could not parse the query as SMILES or a molblock.")
        mol = embed_conformers(smi_mol, n_confs=max(1, n_confs), seed=seed)
        if mol is None:
            raise ValueError("Could not generate 3D coordinates for the query.")
        if mol.GetNumConformers() > 1:
            energies = []
            try:
                res = AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=0)
                energies = [e for _, e in res]
            except Exception:
                energies = []
            best = int(np.argmin(energies)) if energies else 0
            keep = mol.GetConformer(best)
            new = Chem.Mol(mol)
            new.RemoveAllConformers()
            new.AddConformer(Chem.Conformer(keep), assignId=True)
            mol = new
        source = "SMILES (generated conformer)"

    mol = Chem.AddHs(mol, addCoords=True)
    _centre_conformer(mol)
    return mol, source


# --------------------------------------------------------------------------
# library parsing
# --------------------------------------------------------------------------

@dataclass
class LibEntry:
    idx: int
    name: str
    smiles: str


def parse_library(text: str) -> list[LibEntry]:
    """Accept SMILES (optionally 'smiles name' or 'name smiles' per line,
    tab or space separated) or an SDF."""
    text = text or ""
    entries: list[LibEntry] = []
    if "$$$$" in text or "V2000" in text:
        supplier = Chem.SDMolSupplier()
        supplier.SetData(text, sanitize=True, removeHs=True)
        for i, mol in enumerate(supplier):
            if mol is None:
                continue
            name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
            entries.append(
                LibEntry(i, name or f"mol_{i + 1}", Chem.MolToSmiles(mol))
            )
        return entries

    for i, raw in enumerate(text.splitlines()):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.replace("\t", " ").split()
        smi, name = parts[0], (parts[1] if len(parts) > 1 else "")
        if Chem.MolFromSmiles(smi) is None and len(parts) > 1:
            # tolerate 'name smiles' ordering
            if Chem.MolFromSmiles(parts[1]) is not None:
                smi, name = parts[1], parts[0]
        entries.append(LibEntry(i, name or f"mol_{i + 1}", smi))
    return entries


# --------------------------------------------------------------------------
# worker
# --------------------------------------------------------------------------

_W: dict = {}


def init_worker(ref_molblock: str, settings: dict) -> None:
    ref = Chem.MolFromMolBlock(ref_molblock, removeHs=False, sanitize=True)
    opts = rdShapeAlign.ShapeInputOptions()
    opts.useColors = bool(settings.get("use_colour", True))
    _W["ref"] = ref
    _W["shape"] = rdShapeAlign.PrepareConformer(ref, -1, opts)
    _W["settings"] = settings


def _combined_3d(shape: float, colour: float, w_shape: float, w_colour: float) -> float:
    tot = w_shape + w_colour
    if tot <= 0:
        return 0.0
    return (w_shape * shape + w_colour * colour) / tot


def align_one(entry_tuple: tuple[int, str, str]) -> dict:
    """Align one library molecule; returns a result record."""
    idx, name, smiles = entry_tuple
    s = _W["settings"]
    out = {"idx": idx, "name": name, "smiles": smiles, "ok": False, "error": ""}

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        out["error"] = "unparsable SMILES"
        return out

    props = calc_properties(mol)
    pscore, desir = profile_score(props, s["profile"], s.get("profile_mode", "mean"))
    out["props"] = {k: (None if v != v else round(v, 4)) for k, v in props.items()}
    out["desirability"] = {k: round(v, 4) for k, v in desir.items()}
    out["property_score"] = round(pscore, 4)

    # Cheap pre-filter: skip the 3D work on compounds the profile rejects.
    if s.get("prefilter", 0.0) > 0 and pscore < s["prefilter"]:
        out["error"] = "filtered on property profile"
        out["filtered"] = True
        return out

    conf_mol = embed_conformers(
        mol,
        n_confs=s.get("n_confs", 5),
        seed=s.get("seed", 0xF00D),
        optimise=s.get("minimise", True),
    )
    if conf_mol is None:
        out["error"] = "conformer generation failed"
        return out

    use_colour = bool(s.get("use_colour", True))
    opt_param = float(s.get("opt_param", 0.5))
    best = None
    for conf in conf_mol.GetConformers():
        try:
            shape, colour = rdShapeAlign.AlignMol(
                _W["shape"],
                conf_mol,
                conf.GetId(),
                use_colour,
                opt_param,
                int(s.get("max_preiters", 10)),
                int(s.get("max_postiters", 30)),
                True,  # applyRefShift: return poses in the query frame
            )
        except Exception as exc:  # pragma: no cover - defensive
            msg = str(exc)
            if "VdW radius" in msg:
                msg = "element not supported by the shape model (metal?)"
            out["error"] = f"alignment failed: {msg}"
            continue
        score = _combined_3d(shape, colour, s.get("w_shape", 1.0), s.get("w_colour", 0.5))
        if best is None or score > best[0]:
            best = (score, shape, colour, conf.GetId())

    if best is None:
        out["error"] = out["error"] or "no pose produced"
        return out

    score3d, shape, colour, conf_id = best
    pose = Chem.Mol(conf_mol)
    keep = Chem.Conformer(conf_mol.GetConformer(conf_id))
    pose.RemoveAllConformers()
    pose.AddConformer(keep, assignId=True)
    pose = Chem.RemoveHs(pose)
    pose.SetProp("_Name", name)

    out.update(
        ok=True,
        shape=round(float(shape), 4),
        colour=round(float(colour), 4),
        score_3d=round(float(score3d), 4),
        n_confs=conf_mol.GetNumConformers(),
        molblock=Chem.MolToMolBlock(pose),
    )
    return out


# --------------------------------------------------------------------------
# combination and ranking
# --------------------------------------------------------------------------

def combine_scores(rec: dict, settings: dict) -> dict:
    """Blend the 3D similarity and the property desirability into one score."""
    w3 = float(settings.get("w_3d", 1.0))
    wp = float(settings.get("w_property", 1.0))
    s3 = float(rec.get("score_3d") or 0.0)
    sp = float(rec.get("property_score") or 0.0)
    mode = settings.get("combine_mode", "mean")
    if w3 + wp <= 0:
        total = 0.0
    elif mode == "geometric":
        lg = (w3 * math.log(max(s3, 1e-9)) + wp * math.log(max(sp, 1e-9))) / (w3 + wp)
        total = math.exp(lg)
    else:
        total = (w3 * s3 + wp * sp) / (w3 + wp)
    rec["score"] = round(total, 4)
    return rec


def mark_pareto(records: list[dict]) -> None:
    """Flag the non-dominated front on (3D similarity, property score).

    A compound is on the front when nothing in the library beats it on one
    axis without losing on the other - the useful view when you do not want
    to commit to a weighting at all.
    """
    live = [r for r in records if r.get("ok")]
    if not live:
        return
    x = np.array([float(r.get("score_3d") or 0.0) for r in live])
    y = np.array([float(r.get("property_score") or 0.0) for r in live])
    ge = (x[None, :] >= x[:, None]) & (y[None, :] >= y[:, None])
    gt = (x[None, :] > x[:, None]) | (y[None, :] > y[:, None])
    dominated = (ge & gt).any(axis=1)
    for r, dom in zip(live, dominated):
        r["pareto"] = not bool(dom)


def rank(records: list[dict], settings: dict) -> list[dict]:
    live = [combine_scores(r, settings) for r in records if r.get("ok")]
    mark_pareto(live)
    live.sort(key=lambda r: r["score"], reverse=True)
    for i, r in enumerate(live, 1):
        r["rank"] = i
    return live


def iter_results(
    entries: Iterable[LibEntry],
    ref_molblock: str,
    settings: dict,
    processes: int = 2,
) -> Iterator[dict]:
    """Align every entry, yielding records as they complete."""
    tasks = [(e.idx, e.name, e.smiles) for e in entries]
    if processes <= 1:
        init_worker(ref_molblock, settings)
        for t in tasks:
            yield align_one(t)
        return

    import multiprocessing as mp

    ctx = mp.get_context("fork")
    with ctx.Pool(
        processes=processes,
        initializer=init_worker,
        initargs=(ref_molblock, settings),
    ) as pool:
        for rec in pool.imap_unordered(align_one, tasks, chunksize=1):
            yield rec
