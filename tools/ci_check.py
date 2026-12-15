#!/usr/bin/env python3
"""Fail the build if the engine drifts away from RDKit, or the app stops working.

Run from the repository root with the app served on 127.0.0.1:8899.
Thresholds are deliberately a little below the measured values so ordinary
numerical noise does not turn the build red; a real regression will blow
through them.
"""

from __future__ import annotations

import subprocess
import sys

CHECKS = [
    # (script args, {label: minimum})
    (["tools/tune_colour.py", "cdk2_fragments", "40"], {"shipped": 0.95}),
    (["tools/validate_vs_rdkit.py", "cdk2_fragments"], {"shape": 0.90, "score_3d": 0.85}),
]


def run(args: list[str]) -> str:
    print(f"$ python {' '.join(args)}", flush=True)
    proc = subprocess.run([sys.executable, *args], capture_output=True, text=True)
    sys.stdout.write(proc.stdout)
    sys.stderr.write(proc.stderr)
    if proc.returncode != 0:
        raise SystemExit(f"{args[0]} exited {proc.returncode}")
    return proc.stdout


def spearman_from(line: str) -> float:
    parts = line.split()
    return float(parts[parts.index("spearman") + 1])


def main() -> int:
    failures = []
    for args, thresholds in CHECKS:
        out = run(args)
        for label, floor in thresholds.items():
            line = next((l for l in out.splitlines()
                         if l.strip().startswith(label) and "spearman" in l), None)
            if line is None:
                failures.append(f"{args[0]}: no '{label}' line in the output")
                continue
            value = spearman_from(line)
            status = "ok" if value >= floor else "FAILED"
            print(f"  {label}: {value:.3f} (floor {floor}) {status}")
            if value < floor:
                failures.append(f"{args[0]}: {label} {value:.3f} below {floor}")

    out = run(["tools/test_browser.py"])
    if "aligned in" not in out:
        failures.append("test_browser.py: the app did not finish a run")
    if "console errors: []" not in out and "console errors: none" not in out:
        failures.append("test_browser.py: the page logged console errors")

    if failures:
        print("\nFAILED:")
        for f in failures:
            print(f"  - {f}")
        return 1
    print("\nall checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
