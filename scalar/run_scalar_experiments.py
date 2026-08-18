#!/usr/bin/env python3
"""Run the scalar inner-c MILP experiments and save solver output.

Each model searches c=1,...,15 for a fixed cipher/round instance. The
finite-field polynomial used for c-multiplication is selected with
--poly and passed to the model through INNER_C_POLY.
"""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import subprocess
import sys
import time

INSTANCES = [
    ("present", 2), ("present", 3), ("present", 4),
    ("present", 5), ("present", 6), ("present", 7),
    ("gift64", 2), ("gift64", 3), ("gift64", 4), ("gift64", 5),
    ("gift128", 2), ("gift128", 3), ("gift128", 4),
    ("rectangle", 2), ("rectangle", 3), ("rectangle", 5),
    ("klein", 2), ("klein", 3),
    ("skinny64", 2), ("skinny64", 3), ("skinny64", 4), ("skinny64", 5),
]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--poly", default="0x13", choices=["0x13", "0x19", "0x1f"])
    ap.add_argument("--cipher", choices=sorted({c for c, _ in INSTANCES}))
    ap.add_argument("--rounds", type=int)
    ap.add_argument("--overwrite", action="store_true")
    args = ap.parse_args()

    root = Path(__file__).resolve().parent
    models = root / "models"
    results = root / "results" / f"poly_{args.poly[2:].lower()}"
    results.mkdir(parents=True, exist_ok=True)

    selected = [x for x in INSTANCES if (args.cipher is None or x[0] == args.cipher)
                and (args.rounds is None or x[1] == args.rounds)]
    if not selected:
        ap.error("no matching scalar instance")

    env = os.environ.copy()
    env["INNER_C_POLY"] = args.poly

    failures = 0
    for cipher, rounds in selected:
        model = models / f"{cipher}_r{rounds}_inner_c_milp.py"
        outdir = results / f"{cipher}_r{rounds}"
        outdir.mkdir(parents=True, exist_ok=True)
        stdout = outdir / "solver_output.txt"
        stderr = outdir / "solver_error.txt"
        if stdout.exists() and not args.overwrite:
            print(f"SKIP {cipher} R{rounds}: {stdout} already exists")
            continue

        print(f"RUN  {cipher} R{rounds}, polynomial {args.poly}", flush=True)
        start = time.time()
        with stdout.open("w") as fo, stderr.open("w") as fe:
            cp = subprocess.run([sys.executable, str(model)], cwd=root, env=env,
                                stdout=fo, stderr=fe)
        elapsed = time.time() - start
        print(f"DONE {cipher} R{rounds}: rc={cp.returncode}, {elapsed:.2f} s", flush=True)
        failures += int(cp.returncode != 0)

    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
