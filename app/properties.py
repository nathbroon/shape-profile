"""Physicochemical property calculation and desirability scoring.

The property profile is expressed as a set of trapezoidal desirability
functions, one per property, in the spirit of multi-parameter optimisation
(MPO) scoring: each property maps to a desirability in [0, 1], and the
property score is a weighted mean of those desirabilities.

    d = 0                        value <= lo_hard
    d = ramp up                  lo_hard < value < lo_ideal
    d = 1                        lo_ideal <= value <= hi_ideal
    d = ramp down                hi_ideal < value < hi_hard
    d = 0                        value >= hi_hard

Use None for lo_hard/hi_hard to make a bound one-sided (no penalty on
that side).
"""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict
from typing import Callable, Optional

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, QED, rdMolDescriptors


@dataclass
class PropertySpec:
    """One property plus the desirability function applied to it."""

    key: str
    label: str
    units: str
    decimals: int
    lo_hard: Optional[float]
    lo_ideal: Optional[float]
    hi_ideal: Optional[float]
    hi_hard: Optional[float]
    weight: float

    def to_dict(self) -> dict:
        return asdict(self)


def _fsp3(mol: Chem.Mol) -> float:
    return rdMolDescriptors.CalcFractionCSP3(mol)


#: name -> calculator. Kept separate from the spec so a user-supplied
#: profile (JSON) can never inject code.
CALCULATORS: dict[str, Callable[[Chem.Mol], float]] = {
    "mw": Descriptors.MolWt,
    "clogp": Crippen.MolLogP,
    "tpsa": rdMolDescriptors.CalcTPSA,
    "hbd": rdMolDescriptors.CalcNumHBD,
    "hba": rdMolDescriptors.CalcNumHBA,
    "rotb": rdMolDescriptors.CalcNumRotatableBonds,
    "rings_ar": rdMolDescriptors.CalcNumAromaticRings,
    "fsp3": _fsp3,
    "heavy": lambda m: float(m.GetNumHeavyAtoms()),
    "qed": QED.qed,
}


#: A middle-of-the-road oral small-molecule profile. Everything here is a
#: starting point the user is expected to edit for their own series.
DEFAULT_PROFILE: list[PropertySpec] = [
    PropertySpec("mw", "Molecular weight", "Da", 1, 150, 250, 420, 550, 1.0),
    PropertySpec("clogp", "cLogP (Crippen)", "", 2, -1.0, 1.0, 3.5, 5.5, 1.0),
    PropertySpec("tpsa", "TPSA", "A^2", 1, 10, 40, 95, 140, 1.0),
    PropertySpec("hbd", "H-bond donors", "", 0, None, 0, 2, 5, 0.5),
    PropertySpec("hba", "H-bond acceptors", "", 0, None, 0, 7, 10, 0.5),
    PropertySpec("rotb", "Rotatable bonds", "", 0, None, 0, 6, 10, 0.5),
    PropertySpec("rings_ar", "Aromatic rings", "", 0, None, 1, 3, 5, 0.5),
    PropertySpec("fsp3", "Fsp3", "", 2, 0.05, 0.25, 1.0, None, 0.5),
    PropertySpec("heavy", "Heavy atoms", "", 0, 10, 16, 30, 40, 0.0),
    PropertySpec("qed", "QED", "", 3, 0.1, 0.55, 1.0, None, 1.0),
]


def default_profile() -> list[dict]:
    return [p.to_dict() for p in DEFAULT_PROFILE]


def calc_properties(mol: Chem.Mol) -> dict[str, float]:
    out: dict[str, float] = {}
    for key, fn in CALCULATORS.items():
        try:
            out[key] = float(fn(mol))
        except Exception:
            out[key] = float("nan")
    return out


def desirability(value: float, spec: dict) -> float:
    """Trapezoidal desirability in [0, 1]. NaN values score 0."""
    if value != value:  # NaN
        return 0.0
    lo_hard, lo_ideal = spec.get("lo_hard"), spec.get("lo_ideal")
    hi_ideal, hi_hard = spec.get("hi_ideal"), spec.get("hi_hard")

    if lo_ideal is not None and value < lo_ideal:
        if lo_hard is None:
            return 1.0
        if value <= lo_hard:
            return 0.0
        span = lo_ideal - lo_hard
        return 1.0 if span <= 0 else (value - lo_hard) / span

    if hi_ideal is not None and value > hi_ideal:
        if hi_hard is None:
            return 1.0
        if value >= hi_hard:
            return 0.0
        span = hi_hard - hi_ideal
        return 1.0 if span <= 0 else (hi_hard - value) / span

    return 1.0


def profile_score(
    props: dict[str, float],
    profile: list[dict],
    mode: str = "mean",
) -> tuple[float, dict[str, float]]:
    """Weighted mean ('mean') or weighted geometric mean ('geometric') of
    the per-property desirabilities. Geometric mode is the harsher one: a
    single zero sinks the compound, which is usually what you want when a
    property is a genuine requirement rather than a preference.

    Returns (score, {key: desirability}).
    """
    desirabilities: dict[str, float] = {}
    num = 0.0
    wsum = 0.0
    log_sum = 0.0
    for spec in profile:
        key = spec.get("key")
        if key not in props:
            continue
        d = desirability(props[key], spec)
        desirabilities[key] = d
        w = float(spec.get("weight") or 0.0)
        if w <= 0:
            continue
        wsum += w
        num += w * d
        log_sum += w * (-30.0 if d <= 0 else math.log(d))

    if wsum <= 0:
        return 1.0, desirabilities  # no active properties: do not penalise
    if mode == "geometric":
        return math.exp(log_sum / wsum), desirabilities
    return num / wsum, desirabilities
