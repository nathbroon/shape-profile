#!/usr/bin/env python3
"""Compare the browser's Gaussian overlay with RDKit's rdShapeAlign.

Both engines get exactly the same query pose and the same conformer
ensembles (the precomputed pack), so any difference is the implementation,
not the chemistry. Prints Spearman and Pearson correlations for the shape
and colour Tanimotos and for the final ranking.

Usage: python tools/validate_vs_rdkit.py [library_id]
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
from playwright.sync_api import sync_playwright
from rdkit import Chem, RDLogger
from rdkit.Chem import rdShapeAlign

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parent.parent
URL = "http://127.0.0.1:8899/"


def molblock_with_coords(block: str, coords: list[float]) -> Chem.Mol:
    mol = Chem.MolFromMolBlock(block, removeHs=False, sanitize=True)
    if mol is None or not coords:
        return mol
    conf = mol.GetConformer()
    for i in range(mol.GetNumAtoms()):
        conf.SetAtomPosition(i, (coords[3 * i], coords[3 * i + 1], coords[3 * i + 2]))
    return mol


def rdkit_scores(query_block: str, pack: dict, opt_param: float, w_colour: float):
    """Best pose per molecule over the same conformers the browser used."""
    ref = Chem.MolFromMolBlock(query_block, removeHs=False, sanitize=True)
    opts = rdShapeAlign.ShapeInputOptions()
    shape = rdShapeAlign.PrepareConformer(ref, -1, opts)
    out = {}
    for entry in pack["mols"]:
        best = None
        for coords in [None] + list(entry.get("c") or []):
            probe = molblock_with_coords(entry["mb"], coords)
            if probe is None:
                continue
            try:
                s, c = rdShapeAlign.AlignMol(shape, probe, -1, True, opt_param, 10, 30, True)
            except Exception:
                continue
            combined = (s + w_colour * c) / (1 + w_colour)
            if best is None or combined > best[0]:
                best = (combined, s, c)
        if best:
            out[entry["n"]] = {"score_3d": best[0], "shape": best[1], "colour": best[2]}
    return out


def browser_scores(query_block: str, library_id: str, opt_param: float, w_colour: float,
                   effort: int = 0):
    with sync_playwright() as p:
        browser = p.chromium.launch(args=[
            "--no-sandbox", "--use-gl=swiftshader", "--enable-unsafe-swiftshader"])
        page = browser.new_page(viewport={"width": 1400, "height": 900})
        page.goto(URL, wait_until="domcontentloaded")
        page.wait_for_selector("#boot", state="detached", timeout=180000)
        page.fill("#query", query_block)
        page.eval_on_selector_all(".lib", f"e=>e.find(x=>x.dataset.id==='{library_id}').click()")
        page.eval_on_selector("#optparam", f"e => {{ e.value = {opt_param}; }}")
        page.eval_on_selector("#wcolour", f"e => {{ e.value = {w_colour}; }}")
        if effort:
            page.eval_on_selector("#effort", f"e => {{ e.value = {effort}; }}")
        page.click("#run")
        for _ in range(300):
            page.wait_for_timeout(1000)
            if "aligned in" in (page.inner_text("#status") or ""):
                break
            if page.inner_text("#error"):
                raise SystemExit("browser error: " + page.inner_text("#error"))
        data = page.evaluate(
            "RESULTS.map(r => ({name: r.name, shape: r.shape, colour: r.colour,"
            " score_3d: r.score_3d}))")
        browser.close()
    return {d["name"]: d for d in data}


def spearman(a, b):
    ra = np.argsort(np.argsort(a))
    rb = np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])


def main() -> int:
    library = sys.argv[1] if len(sys.argv) > 1 else "cdk2_fragments"
    opt_param = float(sys.argv[4]) if len(sys.argv) > 4 else 0.6
    w_colour = 0.5
    pack = json.loads((ROOT / "data" / f"{library}.confs.json").read_text())
    query_block = pack["mols"][0]["mb"]          # identical pose for both engines

    effort = int(sys.argv[3]) if len(sys.argv) > 3 else 0
    js = browser_scores(query_block, library, opt_param, w_colour, effort)
    rd = rdkit_scores(query_block, pack, opt_param, w_colour)
    names = [n for n in rd if n in js]
    print(f"{len(names)} molecules compared ({library})")

    for key in ("shape", "colour", "score_3d"):
        a = np.array([js[n][key] for n in names])
        b = np.array([rd[n][key] for n in names])
        print(f"{key:9s} spearman {spearman(a, b):.3f}  pearson {np.corrcoef(a, b)[0, 1]:.3f}"
              f"  mean js {a.mean():.3f} vs rdkit {b.mean():.3f}"
              f"  max|diff| {np.abs(a - b).max():.3f}")

    js_rank = sorted(names, key=lambda n: -js[n]["score_3d"])
    rd_rank = sorted(names, key=lambda n: -rd[n]["score_3d"])
    for k in (5, 10, 20):
        overlap = len(set(js_rank[:k]) & set(rd_rank[:k]))
        print(f"top-{k} overlap: {overlap}/{k}")
    print("js  top5:", js_rank[:5])
    print("rdk top5:", rd_rank[:5])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
