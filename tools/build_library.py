#!/usr/bin/env python3
"""Turn your own compounds into a library the app can search.

The browser can generate 3D coordinates itself, but at roughly half a second
a molecule that only suits tens of compounds. For a real collection, build the
conformers once here and the app searches them instantly.

This runs on your machine against your files: nothing is uploaded, and the
resulting pack is a plain JSON file you host next to the app.

    python tools/build_library.py compounds.sdf --id inhouse_set --name "In-house set"
    python tools/build_library.py actives.smi --confs 10 --id actives
    python tools/build_library.py plate.csv --smiles-col SMILES --name-col ID --id plate7

Accepts .sdf, .sdf.gz, .smi/.txt (SMILES, optional name) and .csv/.tsv.
Writes data/<id>.confs.json and adds the library to data/libraries.json.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from pathlib import Path

from rdkit import Chem, RDLogger

sys.path.insert(0, str(Path(__file__).resolve().parent))
from make_conformers import ensemble, pack  # noqa: E402

RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"


def read_input(path: Path, smiles_col: str, name_col: str) -> list[tuple[str, str]]:
    suffix = "".join(path.suffixes).lower()
    rows: list[tuple[str, str]] = []

    if suffix.endswith(".sdf") or suffix.endswith(".sdf.gz"):
        handle = gzip.open(path, "rb") if suffix.endswith(".gz") else open(path, "rb")
        with handle as fh:
            supplier = Chem.ForwardSDMolSupplier(fh, sanitize=True)
            for i, mol in enumerate(supplier):
                if mol is None:
                    continue
                name = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
                if not name and name_col and mol.HasProp(name_col):
                    name = mol.GetProp(name_col)
                rows.append((Chem.MolToSmiles(mol), name or f"mol_{i + 1}"))
        return rows

    if suffix.endswith(".csv") or suffix.endswith(".tsv"):
        delim = "\t" if suffix.endswith(".tsv") else ","
        with open(path, newline="") as fh:
            reader = csv.DictReader(fh, delimiter=delim)
            fields = reader.fieldnames or []
            scol = smiles_col or next(
                (f for f in fields if f.strip().lower() in ("smiles", "canonical_smiles")), None)
            ncol = name_col or next(
                (f for f in fields if f.strip().lower() in
                 ("name", "id", "compound", "compound_id", "molecule_name")), None)
            if scol is None:
                raise SystemExit(f"No SMILES column found in {path.name}; "
                                 f"use --smiles-col (columns: {', '.join(fields)})")
            for i, row in enumerate(reader):
                smi = (row.get(scol) or "").strip()
                if not smi:
                    continue
                rows.append((smi, (row.get(ncol) or "").strip() or f"mol_{i + 1}"))
        return rows

    for i, line in enumerate(path.read_text().splitlines()):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.replace("\t", " ").split()
        smi, name = parts[0], (parts[1] if len(parts) > 1 else "")
        if Chem.MolFromSmiles(smi) is None and len(parts) > 1 \
                and Chem.MolFromSmiles(parts[1]) is not None:
            smi, name = parts[1], parts[0]
        rows.append((smi, name or f"mol_{i + 1}"))
    return rows


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", type=Path, help=".sdf, .sdf.gz, .smi, .txt, .csv or .tsv")
    ap.add_argument("--id", help="library id (file name and key); defaults to the input stem")
    ap.add_argument("--name", help="label shown in the app")
    ap.add_argument("--description", default="", help="one line shown under the name")
    ap.add_argument("--confs", type=int, default=10, help="conformers per molecule (default 10)")
    ap.add_argument("--limit", type=int, default=0, help="stop after this many molecules")
    ap.add_argument("--no-minimise", action="store_true", help="skip MMFF minimisation")
    ap.add_argument("--processes", type=int, default=0, help="0 = all cores")
    args = ap.parse_args()

    if not args.input.exists():
        raise SystemExit(f"{args.input} not found")
    lib_id = (args.id or args.input.stem).replace(" ", "_")
    rows = read_input(args.input, "", "")
    if args.limit:
        rows = rows[: args.limit]
    if not rows:
        raise SystemExit("No molecules read from that file.")
    print(f"{len(rows)} molecules from {args.input.name}", file=sys.stderr)

    import multiprocessing as mp
    import os

    jobs = [(smi, name, args.confs) for smi, name in rows]

    nproc = args.processes or (os.cpu_count() or 2)
    built = []
    failed = 0
    with mp.get_context("fork").Pool(nproc) as pool:
        for i, entry in enumerate(pool.imap(_worker, jobs, chunksize=4), 1):
            if entry is None:
                failed += 1
            else:
                built.append(entry)
            if i % 100 == 0:
                print(f"  {i}/{len(jobs)}…", file=sys.stderr)

    if not built:
        raise SystemExit("Nothing could be embedded — check the input structures.")

    DATA.mkdir(exist_ok=True)
    out = DATA / f"{lib_id}.confs.json"
    out.write_text(json.dumps({"id": lib_id, "n_confs": args.confs, "mols": built},
                              separators=(",", ":")))
    size_mb = out.stat().st_size / 1e6

    manifest = DATA / "libraries.json"
    libs = json.loads(manifest.read_text()) if manifest.exists() else []
    libs = [l for l in libs if l.get("id") != lib_id]
    mean_confs = sum(1 + len(m.get("c", [])) for m in built) / len(built)
    libs.append({
        "id": lib_id,
        "name": args.name or lib_id.replace("_", " "),
        "count": len(built),
        "description": args.description or f"{len(built)} compounds from {args.input.name}",
        "n_confs": args.confs,
        "mean_confs": round(mean_confs, 1),
        "bundled": False,
    })
    manifest.write_text(json.dumps(libs, indent=1))

    print(f"wrote {out.name}: {len(built)} molecules, {mean_confs:.1f} conformers each, "
          f"{size_mb:.1f} MB" + (f" ({failed} could not be embedded)" if failed else ""),
          file=sys.stderr)
    if size_mb > 25:
        print("  that is a large download for a browser; consider --confs 5 or splitting "
              "the set", file=sys.stderr)
    print(f"  it will appear in the app as \"{libs[-1]['name']}\"", file=sys.stderr)
    return 0


def _worker(job):
    smi, name, n = job
    mol = ensemble(smi, n)
    if mol is None:
        return None
    entry = {"n": name, "s": smi}
    entry.update(pack(mol))
    return entry


if __name__ == "__main__":
    raise SystemExit(main())
