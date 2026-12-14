"""Scaffold / R-group view over a set of ranked hits.

Finds a common core (maximum common substructure, or a SMARTS the user
supplies), decomposes the hits against it, and summarises each substituent
by the scores of the compounds that carry it - SAR against the 3D
similarity and the property profile at the same time.
"""

from __future__ import annotations

from collections import defaultdict
from typing import Optional

from rdkit import Chem
from rdkit.Chem import rdFMCS, rdRGroupDecomposition
from rdkit.Chem.Draw import rdMolDraw2D

# Light-on-dark palette so depictions sit on the app's background.
_PALETTE = {
    -1: (0.88, 0.91, 0.94),
    0: (0.88, 0.91, 0.94),
    6: (0.88, 0.91, 0.94),
    7: (0.47, 0.67, 1.00),
    8: (1.00, 0.45, 0.42),
    9: (0.52, 0.85, 0.55),
    15: (1.00, 0.63, 0.30),
    16: (0.95, 0.80, 0.30),
    17: (0.45, 0.85, 0.50),
    35: (0.85, 0.55, 0.35),
    53: (0.75, 0.50, 0.90),
}


def to_svg(mol: Optional[Chem.Mol], width: int = 150, height: int = 110) -> str:
    if mol is None:
        return ""
    mol = Chem.Mol(mol)
    try:
        Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL
                         ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE)
    except Exception:
        pass
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.clearBackground = False
    opts.bondLineWidth = 1.4
    opts.minFontSize = 9
    opts.maxFontSize = 13
    opts.setAtomPalette(_PALETTE)
    try:
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
    except Exception:
        try:
            drawer.DrawMolecule(mol)
        except Exception:
            return ""
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def find_core(
    mols: list[Chem.Mol],
    timeout: int = 20,
    threshold: float = 0.8,
    min_atoms: int = 5,
) -> tuple[Optional[Chem.Mol], str]:
    """Maximum common substructure, loosening the comparison until something
    sensible comes out.

    `threshold` is the fraction of the hits the core has to be present in, so
    a few odd compounds do not drag the core down to nothing.
    """
    mols = [m for m in mols if m is not None]
    if len(mols) < 2:
        return None, ""

    attempts = [
        dict(completeRingsOnly=True, ringMatchesRingOnly=True,
             bondCompare=rdFMCS.BondCompare.CompareOrderExact),
        dict(completeRingsOnly=True, ringMatchesRingOnly=True,
             bondCompare=rdFMCS.BondCompare.CompareAny),
        dict(completeRingsOnly=False, ringMatchesRingOnly=True,
             bondCompare=rdFMCS.BondCompare.CompareAny),
        dict(completeRingsOnly=False, ringMatchesRingOnly=False,
             bondCompare=rdFMCS.BondCompare.CompareAny),
    ]
    best: tuple[int, str] = (0, "")
    for kwargs in attempts:
        try:
            res = rdFMCS.FindMCS(
                mols,
                timeout=timeout,
                threshold=threshold,
                atomCompare=rdFMCS.AtomCompare.CompareElements,
                **kwargs,
            )
        except Exception:
            continue
        if res.smartsString and res.numAtoms > best[0]:
            best = (res.numAtoms, res.smartsString)
        if best[0] >= min_atoms:
            break

    if best[0] < min_atoms:
        return None, ""
    return Chem.MolFromSmarts(best[1]), best[1]


def prune_partial_rings(core: Chem.Mol, mols: list[Chem.Mol],
                        max_rounds: int = 6) -> Chem.Mol:
    """Drop terminal core atoms that are ring atoms in the parent molecules
    but carry no ring bond inside the core.

    An MCS can legitimately end on one atom of a ring; R-group decomposition
    then cuts that ring open and the substituent comes back as a fragment
    with two attachment points, which reads as nonsense in an SAR table.
    Trimming those atoms keeps whole rings on the substituent side.
    """
    for _ in range(max_rounds):
        ref = next((m for m in mols if m.GetSubstructMatch(core)), None)
        if ref is None:
            return core
        match = ref.GetSubstructMatch(core)
        drop = []
        for atom in core.GetAtoms():
            if atom.GetDegree() > 1:
                continue
            parent = ref.GetAtomWithIdx(match[atom.GetIdx()])
            if not parent.IsInRing():
                continue
            in_core_ring_bond = any(
                ref.GetBondBetweenAtoms(
                    match[atom.GetIdx()], match[nbr.GetIdx()]
                ).IsInRing()
                for nbr in atom.GetNeighbors()
            )
            if not in_core_ring_bond:
                drop.append(atom.GetIdx())
        if not drop:
            return core
        em = Chem.RWMol(core)
        for idx in sorted(drop, reverse=True):
            em.RemoveAtom(idx)
        core = em.GetMol()
        if core.GetNumAtoms() < 3:
            return core
    return core


def decompose(
    records: list[dict],
    core_smarts: str = "",
    mcs_timeout: int = 20,
    threshold: float = 0.8,
) -> dict:
    """Decompose `records` (ranked hit dicts) against a common core.

    Returns the core depiction, a per-compound table and a per-substituent
    summary keyed by R position.
    """
    mols, keep = [], []
    for r in records:
        m = Chem.MolFromSmiles(r.get("smiles", ""))
        if m is not None:
            mols.append(m)
            keep.append(r)
    if len(mols) < 2:
        return {"error": "Need at least two hits to decompose."}

    if core_smarts.strip():
        core = Chem.MolFromSmarts(core_smarts.strip())
        if core is None:
            return {"error": "Could not parse that core SMARTS."}
        smarts = core_smarts.strip()
    else:
        core, smarts = find_core(mols, timeout=mcs_timeout, threshold=threshold)
        if core is not None:
            core = prune_partial_rings(core, mols)
            smarts = Chem.MolToSmarts(core)
        if core is None:
            return {"error": "No common substructure across these hits - try fewer hits, or give a core SMARTS."}

    params = rdRGroupDecomposition.RGroupDecompositionParameters()
    params.removeAllHydrogenRGroups = True
    params.onlyMatchAtRGroups = False
    params.removeHydrogensPostMatch = True
    try:
        rows, unmatched = rdRGroupDecomposition.RGroupDecompose(
            [core], mols, asSmiles=False, asRows=True, options=params
        )
    except Exception as exc:
        return {"error": f"Decomposition failed: {exc}"}

    matched_idx = [i for i in range(len(mols)) if i not in set(unmatched)]
    if not rows:
        return {"error": "The core matched nothing - try a different SMARTS."}

    labels: list[str] = []
    for row in rows:
        for k in row:
            if k != "Core" and k not in labels:
                labels.append(k)
    labels.sort(key=lambda s: (len(s), s))

    # per-compound table
    table = []
    groups: dict[str, dict[str, dict]] = {lab: {} for lab in labels}
    for row, idx in zip(rows, matched_idx):
        rec = keep[idx]
        entry = {
            "idx": rec.get("idx"),
            "name": rec.get("name"),
            "rank": rec.get("rank"),
            "shape": rec.get("shape"),
            "colour": rec.get("colour"),
            "score_3d": rec.get("score_3d"),
            "property_score": rec.get("property_score"),
            "score": rec.get("score"),
            "groups": {},
        }
        for lab in labels:
            frag = row.get(lab)
            smi = Chem.MolToSmiles(frag) if frag is not None else ""
            entry["groups"][lab] = smi
            if not smi:
                continue
            bucket = groups[lab].setdefault(
                smi, {"smiles": smi, "svg": to_svg(frag, 132, 96), "members": []}
            )
            bucket["members"].append(entry)
        table.append(entry)

    # per-substituent summary
    summary = {}
    for lab in labels:
        items = []
        for smi, g in groups[lab].items():
            m = g["members"]
            n = len(m)
            def mean(key):
                vals = [x[key] for x in m if x.get(key) is not None]
                return round(sum(vals) / len(vals), 4) if vals else None
            best = max(m, key=lambda x: x.get("score") or 0)
            items.append({
                "smiles": smi,
                "svg": g["svg"],
                "n": n,
                "mean_3d": mean("score_3d"),
                "mean_property": mean("property_score"),
                "mean_score": mean("score"),
                "best_score": best.get("score"),
                "best_name": best.get("name"),
                "best_idx": best.get("idx"),
                "best_rank": best.get("rank"),
            })
        items.sort(key=lambda d: (d["mean_score"] or 0), reverse=True)
        summary[lab] = items

    core_display = core
    rgd_core = rows[0].get("Core") if rows else None
    if rgd_core is not None:
        try:
            tmp = Chem.Mol(rgd_core)
            Chem.SanitizeMol(tmp)
            core_display = tmp
        except Exception:
            core_display = core
    core_atoms = core.GetNumAtoms()
    heavy = [mols[i].GetNumHeavyAtoms() for i in matched_idx] or [1]
    core_fraction = core_atoms / (sum(heavy) / len(heavy))
    warning = ""
    if core_fraction < 0.45:
        warning = (f"The common core is only {core_atoms} atoms, about "
                   f"{core_fraction:.0%} of an average hit - these compounds are "
                   "not really a congeneric series, so read the R-groups with care.")
    return {
        "core_smarts": smarts,
        "core_atoms": core_atoms,
        "core_fraction": round(core_fraction, 3),
        "warning": warning,
        "core_svg": to_svg(core_display, 260, 190),
        "labels": labels,
        "n_input": len(mols),
        "n_matched": len(table),
        "table": table,
        "summary": summary,
    }
