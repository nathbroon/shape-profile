#!/usr/bin/env python3
"""Precompute conformer ensembles for the bundled libraries.

The browser can generate 3D coordinates with OpenChemLib, but it costs about
half a second per molecule, which makes a few hundred compounds painful. The
bundled libraries therefore ship with RDKit ETKDG + MMFF ensembles baked in:
better geometries than the in-browser generator, and nothing to compute at
run time.

Output per library: data/<id>.confs.json
    {"id", "n_confs", "mols": [{"n": name, "s": smiles,
                                "mb": <molblock of conformer 0>,
                                "c": [[x,y,z,...], ...]}]}
Coordinates are rounded to 2 decimals (0.01 A is far finer than the geometry
itself); conformer 0's coordinates live in the molblock, the rest are flat
arrays in the same atom order.
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def ensemble(smiles: str, n_confs: int, seed: int = 0xF00D):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.pruneRmsThresh = 0.5
    params.useSmallRingTorsions = True
    cids = AllChem.EmbedMultipleConfs(mol, n_confs, params)
    if not len(cids):
        params.useRandomCoords = True
        cids = AllChem.EmbedMultipleConfs(mol, n_confs, params)
    if not len(cids):
        return None
    try:
        AllChem.MMFFOptimizeMoleculeConfs(mol, maxIters=500)
    except Exception:
        pass
    return mol


def pack(mol: Chem.Mol) -> dict:
    conf_ids = [c.GetId() for c in mol.GetConformers()]
    block = Chem.MolToMolBlock(mol, confId=conf_ids[0])
    extra = []
    for cid in conf_ids[1:]:
        pos = mol.GetConformer(cid).GetPositions()
        extra.append([round(float(v), 2) for xyz in pos for v in xyz])
    return {"mb": block, "c": extra}


def _one(job):
    smiles, name, n_confs = job
    mol = ensemble(smiles, n_confs)
    if mol is None:
        return None
    entry = {"n": name or smiles, "s": smiles}
    entry.update(pack(mol))
    return entry


def build(path: Path, n_confs: int) -> None:
    jobs = []
    for line in path.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.replace("\t", " ").split()
        jobs.append((parts[0], parts[1] if len(parts) > 1 else "", n_confs))

    import multiprocessing as mp
    rows = []
    with mp.get_context("fork").Pool(max(1, (os.cpu_count() or 2))) as pool:
        for i, entry in enumerate(pool.imap(_one, jobs, chunksize=4), 1):
            if entry is not None:
                rows.append(entry)
            if i % 100 == 0:
                print(f"  {i}/{len(jobs)}…", file=sys.stderr)
    out = DATA / f"{path.stem}.confs.json"
    out.write_text(json.dumps({"id": path.stem, "n_confs": n_confs, "mols": rows},
                              separators=(",", ":")))
    size = out.stat().st_size / 1e6
    print(f"{out.name}: {len(rows)} molecules, {size:.1f} MB")


if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    for smi in sorted(DATA.glob("*.smi")):
        print(f"== {smi.stem}")
        build(smi, n)
