#!/usr/bin/env python3
"""Run the fixed-support SKINNY-64 related-tweakey MILP for all 3 GF(16) polynomials.

For each polynomial, the underlying solver runs the three paper cases:
  - table12_tk2_upper8
  - table12_tk2_lower9
  - table14_tk3_11
and, with --skip-common-loop, the modes used for the compact same-support study:
  - ordinary_c1
  - cellwise_nontrivial (ci in {2,...,F})
  - cellwise_all        (ci in {1,...,F})

Outputs are placed in results/poly_13, poly_19, poly_1f.
"""
import argparse
import csv
import os
from pathlib import Path
import subprocess
import sys
import time

POLYS = [("0x13", "13"), ("0x19", "19"), ("0x1f", "1f")]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--time-limit", type=int, default=3600)
    ap.add_argument("--output", type=int, default=0, choices=[0, 1])
    ap.add_argument("--case", default="all",
                    choices=["all", "table12_tk2_upper8", "table12_tk2_lower9", "table14_tk3_11"])
    args = ap.parse_args()

    root = Path(__file__).resolve().parent
    solver = root / "skinny64_related_tweakey_milp.py"
    results = root / "results"
    results.mkdir(exist_ok=True)

    rows = []
    for poly, tag in POLYS:
        outdir = results / f"poly_{tag}"
        outdir.mkdir(parents=True, exist_ok=True)
        env = os.environ.copy()
        env["INNER_C_POLY"] = poly
        cmd = [
            sys.executable, str(solver),
            "--case", args.case,
            "--threads", str(args.threads),
            "--time-limit", str(args.time_limit),
            "--output", str(args.output),
            "--skip-common-loop",
        ]
        print("=" * 78)
        print(f"Polynomial {poly}")
        print("Command:", " ".join(cmd))
        print("Output dir:", outdir)
        print("=" * 78, flush=True)
        t0 = time.time()
        with (outdir / "solver_output.txt").open("w") as fo, (outdir / "solver_error.txt").open("w") as fe:
            cp = subprocess.run(cmd, cwd=outdir, env=env, stdout=fo, stderr=fe)
        sec = time.time() - t0
        rows.append({"poly": poly, "returncode": cp.returncode, "seconds": f"{sec:.3f}"})
        print(f"Finished {poly}: rc={cp.returncode}, {sec:.2f}s")
        if cp.returncode != 0:
            print(f"  See {outdir/'solver_error.txt'}")

    with (results / "batch_status.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["poly", "returncode", "seconds"])
        w.writeheader(); w.writerows(rows)

    print("\nFinal status")
    for r in rows:
        print(f"  {r['poly']}: rc={r['returncode']}, {r['seconds']} s")
    print("Status CSV:", results / "batch_status.csv")


if __name__ == "__main__":
    main()
