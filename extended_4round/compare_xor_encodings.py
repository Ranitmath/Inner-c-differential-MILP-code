#!/usr/bin/env python3
"""Small regression/benchmark helper for chain vs direct-parity XOR encoding."""
import argparse
import os
import time
from gurobipy import GRB


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cipher", choices=["midori", "klein"], required=True)
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--poly", default="13")
    ap.add_argument("--c", default="1")
    ap.add_argument("--threads", type=int, default=8)
    args = ap.parse_args()

    if args.cipher == "midori":
        import midori64_fast_exact as C
    else:
        import klein_fast_exact as C

    p = int(args.poly, 16) if not args.poly.startswith("0x") else int(args.poly, 0)
    c = int(args.c, 16) if not args.c.startswith("0x") else int(args.c, 0)
    os.environ["GUROBI_THREADS"] = str(args.threads)
    os.environ["GUROBI_MIP_GAP"] = "0"

    rows = []
    for enc in ("chain", "parity"):
        t0 = time.time()
        m = C.make_model(args.rounds, c, p, enc)
        m.optimize()
        sec = time.time() - t0
        if m.model.Status != GRB.OPTIMAL:
            print(enc, "status", m.model.Status, "seconds", sec)
            continue
        sol = m.extract_solution()
        rows.append((enc, sol.recomputed_weight, sec, m.model.NumVars, m.model.NumConstrs))
    print("encoding,weight,seconds,vars,constrs")
    for row in rows:
        print(",".join(map(str, row)))
    if len(rows) == 2 and abs(rows[0][1] - rows[1][1]) > 1e-9:
        raise SystemExit("ERROR: chain/parity exact weights differ")


if __name__ == "__main__":
    main()
