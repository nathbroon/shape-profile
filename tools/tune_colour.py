#!/usr/bin/env python3
"""Work out which pharmacophore definitions reproduce RDKit's colour score.

The browser engine scores colour overlap with its own SMARTS. This compares
candidate feature sets against RDKit's own `rdShapeAlign` colour Tanimoto on
*identical poses*: RDKit aligns the probe, then each candidate feature set is
scored with the same Gaussian maths the browser uses. Whichever tracks RDKit
best is the one worth shipping.

Usage: python tools/tune_colour.py [library_id] [n]
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from rdkit import Chem, RDConfig, RDLogger
from rdkit.Chem import ChemicalFeatures, rdShapeAlign

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parent.parent

P_GAUSS, R_COLOUR = 2.7, 1.0
ALPHA = 2.0          # what RDKit uses, read off ShapeInput.alpha_vector
K = ALPHA / 2
PRE = P_GAUSS * P_GAUSS * (math.pi / (2 * ALPHA)) ** 1.5

TYPES = ["donor", "acceptor", "cation", "anion", "hydrophobe", "aromatic"]

# what the browser ships today
CURRENT = {
    "donor": ["[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]"],
    "acceptor": ["[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),"
                 "$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,F]"],
    "cation": ["[$([*+1,*+2,*+3]),$([NX3;H2,H1;!$(N[!#6]);!$(N=*);!$(N-a)]),"
               "$([NX3](C)(C)C),$(NC(=N)N)]"],
    "anion": ["[$([*-1,*-2]),$(C(=O)[OH1,O-]),$(S(=O)(=O)[OH1,O-]),"
              "$(P(=O)([OH1,O-])[OH1,O-]),$(c1nnn[nH1,n-]1)]"],
    "hydrophobe": ["[$([CH3;!$(C[!#6;!#1])]),$([CH2;!$(C[!#6;!#1])][CH2;!$(C[!#6;!#1])]),"
                   "$(C(F)(F)F),Cl,Br,I,$([S;H0;v2](C)C)]"],
    "aromatic": ["a1aaaa1", "a1aaaaa1"],
}

# what ships now: matched against RDKit's own colour points
SHIPPED = {
    "donor": ["[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]"],
    "acceptor": ["[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),"
                 "$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0]"],
    "cation": ["[$([*+1,*+2,*+3;!$([O-,N-])]),"
               "$([NX3;!H0;!$(N[!#6;!#1]);!$(N=*);!$(N-[C,S,P]=[O,N,S])]),$(NC(=N)N)]"],
    "anion": ["[$([*-1,*-2;!$([O-][N+]=O);!$([O-][N+])]),$(C(=O)[OH1,O-]),"
              "$(S(=O)(=O)[OH1,O-]),$(P(=O)([OH1,O-])[OH1,O-]),$(c1nnn[nH1,n-]1)]"],
    "aromatic": [f"[R]1{'[R]' * (n - 1)}1" for n in range(3, 9)],
}

FAMILY_TO_TYPE = {
    "Donor": "donor", "Acceptor": "acceptor", "PosIonizable": "cation",
    "NegIonizable": "anion", "Hydrophobe": "hydrophobe",
    "LumpedHydrophobe": "hydrophobe", "Aromatic": "aromatic",
}


def smarts_features(mol: Chem.Mol, defs: dict) -> list[tuple[int, np.ndarray]]:
    conf = mol.GetConformer()
    pos = np.array(conf.GetPositions())
    out = []
    seen = set()
    for tname, patterns in defs.items():
        t = TYPES.index(tname)
        for smarts in patterns:
            q = Chem.MolFromSmarts(smarts)
            if q is None:
                continue
            multi = q.GetNumAtoms() > 1
            for match in mol.GetSubstructMatches(q, uniquify=True):
                key = (t, tuple(sorted(match)) if multi else match[0])
                if key in seen:
                    continue
                seen.add(key)
                out.append((t, pos[list(match)].mean(axis=0)))
    return out


def fdef_features(mol: Chem.Mol, factory) -> list[tuple[int, np.ndarray]]:
    out = []
    for f in factory.GetFeaturesForMol(mol):
        t = FAMILY_TO_TYPE.get(f.GetFamily())
        if t is None:
            continue
        p = f.GetPos()
        out.append((TYPES.index(t), np.array([p.x, p.y, p.z])))
    return out


def colour_tanimoto(a, b) -> float:
    def overlap(xs, ys):
        total = 0.0
        for ta, pa in xs:
            for tb, pb in ys:
                if ta != tb:
                    continue
                d2 = float(np.sum((pa - pb) ** 2))
                if K * d2 > 25:
                    continue
                total += PRE * math.exp(-K * d2)
        return total
    vab = overlap(a, b)
    vaa = overlap(a, a)
    vbb = overlap(b, b)
    denom = vaa + vbb - vab
    return vab / denom if denom > 0 else 0.0


def mol_from(entry, coords=None) -> Chem.Mol:
    mol = Chem.MolFromMolBlock(entry["mb"], removeHs=False, sanitize=True)
    if mol is None or coords is None:
        return mol
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, (coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]))
    return mol


def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a)), np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])


def main() -> int:
    library = sys.argv[1] if len(sys.argv) > 1 else "nci_diverse_300"
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 120
    pack = json.loads((ROOT / "data" / f"{library}.confs.json").read_text())
    entries = pack["mols"][:limit]

    factory = ChemicalFeatures.BuildFeatureFactory(
        str(Path(RDConfig.RDDataDir) / "BaseFeatures.fdef"))

    ref = mol_from(entries[0])
    opts = rdShapeAlign.ShapeInputOptions()
    shape = rdShapeAlign.PrepareConformer(ref, -1, opts)

    refs = {
        "old": smarts_features(ref, CURRENT),
        "shipped": smarts_features(ref, SHIPPED),
        "fdef": fdef_features(ref, factory),
    }
    rows = {k: [] for k in refs}
    rdkit_vals = []

    for entry in entries[1:]:
        probe = mol_from(entry)
        if probe is None:
            continue
        try:
            _, colour = rdShapeAlign.AlignMol(shape, probe, -1, True, 0.6, 10, 30, True)
        except Exception:
            continue
        rdkit_vals.append(colour)
        for name, rfeat in refs.items():
            pfeat = (fdef_features(probe, factory) if name == "fdef"
                     else smarts_features(probe, CURRENT if name == "old" else SHIPPED))
            rows[name].append(colour_tanimoto(rfeat, pfeat))

    rd = np.array(rdkit_vals)
    print(f"{len(rd)} pairs from {library}, RDKit colour mean {rd.mean():.3f}")
    for name, vals in rows.items():
        v = np.array(vals)
        print(f"  {name:8s} spearman {spearman(v, rd):.3f}  pearson "
              f"{np.corrcoef(v, rd)[0, 1]:.3f}  mean {v.mean():.3f}  "
              f"mean|diff| {np.abs(v - rd).mean():.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
