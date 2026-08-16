#!/usr/bin/env python3
"""
Run existing patched MILP scripts for every irreducible polynomial.

This assumes you first patched the repo with patch_repo_for_poly_env.py, so that
INNER_C_POLY controls gf16_mul or gf256_mul.

Example for all 4-bit scripts:
    python run_existing_milp_scripts_all_polys.py \
        --repo Inner-c-differential-MILP-code-polyenv \
        --degree 4 \
        --scripts codes/present_2round_inner_c_milp.py codes/skinny64_5round_inner_c_milp.py \
        --out-dir poly_milp_logs

For AES degree 8, either provide --polys 0x11b 0x11d ... or --all-polys.
Running AES for all 30 degree-8 polynomials may take significant time.
"""

from __future__ import annotations

import argparse
import csv
import os
import subprocess
import sys
import time
from pathlib import Path

from innerc_poly_spectrum_survey import irreducible_polynomials, is_irreducible, poly_degree, poly_to_expr


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--repo", required=True, help="patched repository root")
    ap.add_argument("--degree", type=int, default=4)
    ap.add_argument("--scripts", nargs="+", required=True, help="script paths relative to repo root")
    ap.add_argument("--polys", nargs="*", default=None, help="explicit polynomial list, e.g. 0x13 0x19 0x1f")
    ap.add_argument("--all-polys", action="store_true")
    ap.add_argument("--out-dir", default="poly_milp_logs")
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--stop-on-error", action="store_true")
    args = ap.parse_args()

    repo = Path(args.repo).resolve()
    out_dir = Path(args.out_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.polys:
        polys = [int(p, 0) for p in args.polys]
        for p in polys:
            if poly_degree(p) != args.degree or not is_irreducible(p):
                raise SystemExit(f"Not irreducible degree {args.degree}: {hex(p)}")
    else:
        if args.degree > 4 and not args.all_polys:
            raise SystemExit("For degree > 4, pass --all-polys or explicit --polys")
        polys = irreducible_polynomials(args.degree)

    summary_path = out_dir / "milp_poly_run_summary.csv"
    with summary_path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=[
            "script", "degree", "poly_hex", "poly_expr", "returncode", "runtime_seconds", "stdout_log", "stderr_log"
        ])
        w.writeheader()

        for script in args.scripts:
            script_path = repo / script
            if not script_path.exists():
                raise SystemExit(f"Script not found: {script_path}")
            safe_script = script.replace("/", "__").replace(".py", "")
            for poly in polys:
                env = os.environ.copy()
                env["INNER_C_POLY"] = hex(poly)
                stdout_log = out_dir / f"{safe_script}__poly_{poly:0x}.stdout.txt"
                stderr_log = out_dir / f"{safe_script}__poly_{poly:0x}.stderr.txt"
                print(f"[run] {script} with INNER_C_POLY={hex(poly)}")
                t0 = time.time()
                with stdout_log.open("w") as out, stderr_log.open("w") as err:
                    proc = subprocess.run([args.python, str(script_path)], cwd=repo, env=env, stdout=out, stderr=err)
                dt = time.time() - t0
                w.writerow({
                    "script": script,
                    "degree": args.degree,
                    "poly_hex": hex(poly),
                    "poly_expr": poly_to_expr(poly),
                    "returncode": proc.returncode,
                    "runtime_seconds": f"{dt:.3f}",
                    "stdout_log": str(stdout_log),
                    "stderr_log": str(stderr_log),
                })
                f.flush()
                if proc.returncode != 0 and args.stop_on_error:
                    raise SystemExit(f"Script failed: {script} poly={hex(poly)}; see {stderr_log}")

    print("Wrote", summary_path)


if __name__ == "__main__":
    main()
