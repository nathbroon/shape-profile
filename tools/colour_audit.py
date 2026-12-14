#!/usr/bin/env python3
"""Audit the browser's pharmacophore SMARTS against RDKit's own colour points.

RDKit's ShapeInput exposes every point it scores: the volume atoms first, then
the colour features, each with a type code and an alpha. Mapping those points
back onto atoms gives the ground truth for what RDKit calls a donor, an
acceptor and so on — so the browser's SMARTS can be checked feature by
feature rather than guessed at.

Usage: python tools/colour_audit.py [library_id] [n]
"""

from __future__ import annotations

import json
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import rdShapeAlign

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parent.parent

# type codes read off ShapeInput.atom_type_vector (0 is a volume atom)
RDKIT_TYPE = {1: "donor", 2: "acceptor", 3: "aromatic", 4: "cation", 5: "anion", 6: "type6"}

# what the browser uses today, as single-atom or ring queries
MINE = {
    "donor": ["[$([N;!H0;v3,v4&+1]),$([O,S;H1;+0]),n&H1&+0]"],
    "acceptor": ["[$([O,S;H1;v2;!$(*-*=[O,N,P,S])]),$([O,S;H0;v2]),$([O,S;-]),"
                 "$([N;v3;!$(N-*=[O,N,P,S])]),n&H0&+0,F]"],
    "cation": ["[$([*+1,*+2,*+3]),$([NX3;H2,H1;!$(N[!#6]);!$(N=*);!$(N-a)]),"
               "$([NX3](C)(C)C),$(NC(=N)N)]"],
    "anion": ["[$([*-1,*-2]),$(C(=O)[OH1,O-]),$(S(=O)(=O)[OH1,O-]),"
              "$(P(=O)([OH1,O-])[OH1,O-]),$(c1nnn[nH1,n-]1)]"],
    "aromatic": ["a1aaaa1", "a1aaaaa1"],
    "hydrophobe": ["[$([CH3;!$(C[!#6;!#1])]),$([CH2;!$(C[!#6;!#1])][CH2;!$(C[!#6;!#1])]),"
                   "$(C(F)(F)F),Cl,Br,I,$([S;H0;v2](C)C)]"],
}


def rdkit_points(mol: Chem.Mol):
    """{type: set of frozenset(atom indices)} for RDKit's colour features."""
    si = rdShapeAlign.PrepareConformer(mol, -1, rdShapeAlign.ShapeInputOptions())
    coord = np.array(si.coord).reshape(-1, 3)
    types = list(si.atom_type_vector)
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    ref = coord[:len(heavy)]
    out = defaultdict(set)
    alphas = set()
    for i in range(len(heavy), len(coord)):
        p = coord[i]
        d = np.linalg.norm(ref - p, axis=1)
        alphas.add(round(float(si.alpha_vector[i]), 4))
        name = RDKIT_TYPE.get(types[i], f"type{types[i]}")
        if d.min() < 0.05:                      # sits on one atom
            out[name].add(frozenset([heavy[int(np.argmin(d))]]))
        else:                                   # a centroid: take the ring it averages
            members = [heavy[j] for j in np.where(d < 1.6)[0]]
            out[name].add(frozenset(members))
    return out, alphas


def my_points(mol: Chem.Mol):
    out = defaultdict(set)
    for name, patterns in MINE.items():
        for smarts in patterns:
            q = Chem.MolFromSmarts(smarts)
            if q is None:
                continue
            for match in mol.GetSubstructMatches(q, uniquify=True):
                out[name].add(frozenset(match))
    return out


def main() -> int:
    library = sys.argv[1] if len(sys.argv) > 1 else "nci_diverse_300"
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    pack = json.loads((ROOT / "data" / f"{library}.confs.json").read_text())

    stats = defaultdict(lambda: {"tp": 0, "fp": 0, "fn": 0})
    alphas = set()
    missed_examples = defaultdict(list)
    extra_examples = defaultdict(list)

    for entry in pack["mols"][:limit]:
        mol = Chem.MolFromMolBlock(entry["mb"], removeHs=False, sanitize=True)
        if mol is None:
            continue
        try:
            rd, al = rdkit_points(mol)
        except Exception:
            continue          # elements the shape model has no radius for

        alphas |= al
        mine = my_points(mol)
        for name in set(rd) | set(mine):
            a, b = rd.get(name, set()), mine.get(name, set())
            stats[name]["tp"] += len(a & b)
            stats[name]["fp"] += len(b - a)
            stats[name]["fn"] += len(a - b)
            for f in list(a - b)[:1]:
                if len(missed_examples[name]) < 4:
                    missed_examples[name].append(
                        (entry["s"], [mol.GetAtomWithIdx(i).GetSymbol() + str(i) for i in f]))
            for f in list(b - a)[:1]:
                if len(extra_examples[name]) < 4:
                    extra_examples[name].append(
                        (entry["s"], [mol.GetAtomWithIdx(i).GetSymbol() + str(i) for i in f]))

    print(f"{library}: colour alphas used by RDKit = {sorted(alphas)}")
    print(f"{'type':12s} {'RDKit':>6s} {'mine':>6s} {'agree':>6s} {'extra':>6s} {'missed':>7s}")
    for name in sorted(stats):
        s = stats[name]
        print(f"{name:12s} {s['tp']+s['fn']:6d} {s['tp']+s['fp']:6d} {s['tp']:6d} "
              f"{s['fp']:6d} {s['fn']:7d}")
    for name in sorted(stats):
        if missed_examples[name]:
            print(f"\nmissed {name}:")
            for smi, atoms in missed_examples[name]:
                print(f"   {atoms}  {smi[:70]}")
        if extra_examples[name]:
            print(f"extra {name}:")
            for smi, atoms in extra_examples[name]:
                print(f"   {atoms}  {smi[:70]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
