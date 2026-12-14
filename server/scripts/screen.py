#!/usr/bin/env python3
"""Headless batch screen - same engine as the web app, no browser.

    python scripts/screen.py --query "CC(=O)Nc1ccc(O)cc1" \
        --library data/nci_diverse_300.smi --confs 10 \
        --out hits.csv --sdf hits.sdf --top 50
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from rdkit import Chem  # noqa: E402

from app.align import iter_results, parse_library, prepare_query, rank  # noqa: E402
from app.properties import default_profile  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--query", required=True,
                    help="SMILES, or a path to a mol/sdf file to use as the 3D reference")
    ap.add_argument("--library", required=True, help="SMILES or SDF file")
    ap.add_argument("--profile", help="JSON file with a property profile "
                                      "(same shape as /api/config -> profile)")
    ap.add_argument("--confs", type=int, default=10)
    ap.add_argument("--no-minimise", action="store_true")
    ap.add_argument("--no-colour", action="store_true")
    ap.add_argument("--opt-param", type=float, default=0.5)
    ap.add_argument("--w-colour", type=float, default=0.5)
    ap.add_argument("--w-3d", type=float, default=1.0)
    ap.add_argument("--w-property", type=float, default=1.0)
    ap.add_argument("--combine", choices=["mean", "geometric"], default="mean")
    ap.add_argument("--profile-mode", choices=["mean", "geometric"], default="mean")
    ap.add_argument("--prefilter", type=float, default=0.0,
                    help="skip the 3D work below this property desirability")
    ap.add_argument("--processes", type=int, default=0, help="0 = all cores")
    ap.add_argument("--top", type=int, default=0, help="0 = all")
    ap.add_argument("--out", help="CSV of scores")
    ap.add_argument("--sdf", help="SDF of aligned poses (query first)")
    args = ap.parse_args()

    qtext = args.query
    qpath = Path(qtext)
    if qpath.exists():
        qtext = qpath.read_text()
    ref, source = prepare_query(qtext)
    print(f"query: {source}", file=sys.stderr)

    entries = parse_library(Path(args.library).read_text())
    print(f"library: {len(entries)} molecules", file=sys.stderr)

    profile = json.loads(Path(args.profile).read_text()) if args.profile else default_profile()
    settings = dict(
        profile=profile, profile_mode=args.profile_mode, n_confs=args.confs,
        minimise=not args.no_minimise, use_colour=not args.no_colour,
        opt_param=args.opt_param, w_shape=1.0, w_colour=args.w_colour,
        w_3d=args.w_3d, w_property=args.w_property, combine_mode=args.combine,
        prefilter=args.prefilter, seed=0xF00D,
    )

    import os
    nproc = args.processes or (os.cpu_count() or 2)
    ref_mb = Chem.MolToMolBlock(ref)
    records, poses = [], {}
    for i, rec in enumerate(iter_results(entries, ref_mb, settings, processes=nproc), 1):
        mb = rec.pop("molblock", "")
        if mb:
            poses[rec["idx"]] = mb
        records.append(rec)
        if i % 50 == 0 or i == len(entries):
            print(f"  {i}/{len(entries)}", end="\r", file=sys.stderr)
    print(file=sys.stderr)

    ranked = rank(records, settings)
    if args.top:
        ranked = ranked[: args.top]

    prop_keys = list((ranked[0].get("props") or {}).keys()) if ranked else []
    header = ["rank", "name", "smiles", "shape", "colour", "score_3d",
              "property_score", "combined_score", "pareto"] + prop_keys
    rows = [
        [r["rank"], r["name"], r["smiles"], r["shape"], r["colour"], r["score_3d"],
         r["property_score"], r["score"], int(bool(r.get("pareto")))]
        + [(r.get("props") or {}).get(k) for k in prop_keys]
        for r in ranked
    ]
    if args.out:
        with open(args.out, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(header)
            w.writerows(rows)
        print(f"wrote {args.out}", file=sys.stderr)
    else:
        w = csv.writer(sys.stdout)
        w.writerow(header)
        w.writerows(rows)

    if args.sdf:
        writer = Chem.SDWriter(args.sdf)
        ref.SetProp("_Name", "QUERY")
        writer.write(ref)
        for r in ranked:
            mb = poses.get(r["idx"])
            if not mb:
                continue
            mol = Chem.MolFromMolBlock(mb)
            if mol is None:
                continue
            mol.SetProp("_Name", str(r["name"]))
            for k in ("rank", "shape", "colour", "score_3d", "property_score", "score"):
                mol.SetProp(k, str(r.get(k)))
            mol.SetProp("pareto_front", "1" if r.get("pareto") else "0")
            writer.write(mol)
        writer.close()
        print(f"wrote {args.sdf}", file=sys.stderr)

    failed = [r for r in records if not r.get("ok")]
    if failed:
        print(f"{len(failed)} skipped (e.g. {failed[0]['name']}: {failed[0]['error']})",
              file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
