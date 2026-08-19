#!/usr/bin/env python3
"""Run exact 4R searches once per distinct projected c-profile.

The driver first proves exact 2R/3R bounds for each distinct first-layer
profile.  Those are then inserted as valid Matsui-style partial-round lower
bounds in the 4R MILP.  Across the three GF(16) polynomials, identical
profiles are solved only once.

Progress is checkpointed after every solved profile, so a reboot does not
lose completed profile results.
"""

from __future__ import annotations

import argparse
import csv
import json
import os
import time
from pathlib import Path
from typing import Dict, List, Tuple

from gurobipy import GRB


def parse_poly(s: str) -> int:
    return int(s, 0) if s.lower().startswith("0x") else int(s, 16)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cipher", choices=["midori", "klein"], required=True)
    ap.add_argument("--polys", nargs="+", default=["13", "19", "1f"])
    ap.add_argument("--xor", choices=["chain", "parity"], default="chain")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--focus", type=int, default=3, choices=[0, 1, 2, 3])
    ap.add_argument("--output-dir", required=True)
    ap.add_argument("--bound-eps", type=float, default=1e-4,
                    help="subtract this numerical safety margin from proved partial bounds")
    ap.add_argument("--nodefile-start", type=float, default=None)
    ap.add_argument("--nodefile-dir", default=None)
    ap.add_argument("--only-profile", type=int, default=None,
                    help="debug: solve only profile index after grouping/order")
    args = ap.parse_args()

    if args.cipher == "midori":
        import midori64_fast_exact as C
    else:
        import klein_fast_exact as C

    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    cache_path = out / "checkpoint.json"
    summary_csv = out / "summary.csv"

    os.environ["GUROBI_THREADS"] = str(args.threads)
    os.environ["GUROBI_MIPFOCUS"] = str(args.focus)
    os.environ["GUROBI_MIP_GAP"] = "0"
    if args.nodefile_start is not None:
        os.environ["GUROBI_NODEFILE_START"] = str(args.nodefile_start)
    if args.nodefile_dir:
        os.environ["GUROBI_NODEFILE_DIR"] = args.nodefile_dir

    polys = [parse_poly(x) for x in args.polys]

    groups: Dict[Tuple[int, ...], List[Tuple[int, int]]] = {}
    for p in polys:
        for c in range(1, 16):
            prof = tuple(C.first_profile(c, p))
            groups.setdefault(prof, []).append((p, c))

    print(f"{args.cipher}: {len(polys)*15} (poly,c) combinations -> {len(groups)} distinct projected profiles")
    for idx, (prof, combos) in enumerate(groups.items()):
        print(f"profile {idx:02d}: reps={[(hex(p),hex(c)) for p,c in combos]} counts={prof}")

    if cache_path.exists():
        cache = json.loads(cache_path.read_text())
    else:
        cache = {"bounds": {}, "r4": {}}

    def key(prof):
        return ",".join(map(str, prof))

    def save_cache():
        cache_path.write_text(json.dumps(cache, indent=2, sort_keys=True))

    # Prove exact 2R/3R lower bounds once per distinct profile.
    for idx, (prof, combos) in enumerate(groups.items()):
        k = key(prof)
        if k in cache["bounds"] and all(x in cache["bounds"][k] for x in ("b2", "b3")):
            continue
        p, c = combos[0]
        rec = cache["bounds"].setdefault(k, {"combos": combos})
        for r, field in ((2, "b2"), (3, "b3")):
            if field in rec:
                continue
            print(f"\nPROVING {r}R bound for profile {idx:02d}, representative poly=0x{p:x}, c=0x{c:x}")
            t0 = time.time()
            m = C.make_model(r, c, p, args.xor)
            m.optimize()
            if m.model.Status != GRB.OPTIMAL:
                raise RuntimeError(f"{r}R bound did not prove optimality; status={m.model.Status}")
            sol = m.dump_solution()
            rec[field] = sol.recomputed_weight
            rec[f"{field}_raw"] = sol.objective
            rec[f"{field}_seconds"] = time.time() - t0
            save_cache()

    # Ordinary c=1 profile.  It is polynomial independent after projection.
    ordinary_prof = tuple(C.first_profile(1, polys[0]))
    ord_rec = cache["bounds"][key(ordinary_prof)]
    bord2 = float(ord_rec["b2"])
    bord3 = float(ord_rec["b3"])
    print(f"\nOrdinary suffix bounds: B2={bord2:.12f}, B3={bord3:.12f}")

    # Solve promising profiles first using their exact 3R bound.
    ordered = sorted(
        groups.items(),
        key=lambda kv: (float(cache["bounds"][key(kv[0])]["b3"]),
                        float(cache["bounds"][key(kv[0])]["b2"])),
    )

    warm = None
    for order_idx, (prof, combos) in enumerate(ordered):
        if args.only_profile is not None and order_idx != args.only_profile:
            continue
        k = key(prof)
        if k in cache["r4"] and cache["r4"][k].get("status") == "OPTIMAL":
            continue

        p, c = combos[0]
        b2 = float(cache["bounds"][k]["b2"])
        b3 = float(cache["bounds"][k]["b3"])
        eps = args.bound_eps
        seg = {
            (0, 2): b2 - eps,
            (0, 3): b3 - eps,
            (1, 2): bord2 - eps,
            (2, 2): bord2 - eps,
            (1, 3): bord3 - eps,
        }

        log = out / f"profile_{order_idx:02d}_p{p:02x}_c{c:x}.gurobi.log"
        os.environ["GUROBI_LOGFILE"] = str(log)
        print(f"\n{'='*90}\n4R PROFILE {order_idx:02d}: representative poly=0x{p:x}, c=0x{c:x}")
        print("combos:", [(hex(pp), hex(cc)) for pp,cc in combos])
        print("segment bounds:", seg)
        t0 = time.time()
        m = C.make_model(4, c, p, args.xor, segment_bounds=seg)
        m.apply_warm_start(warm)
        m.optimize()
        status = int(m.model.Status)
        rec = {
            "combos": combos,
            "status_code": status,
            "seconds": time.time() - t0,
            "obj_bound": float(m.model.ObjBound) if m.model.SolCount or status == GRB.OPTIMAL else None,
        }
        if status == GRB.OPTIMAL:
            sol = m.dump_solution()
            rec.update({
                "status": "OPTIMAL",
                "objective_raw": sol.objective,
                "recomputed_weight": sol.recomputed_weight,
                "requires_a0": sol.round0_requires_a0,
                "a0_is_argmax": sol.round0_a0_is_argmax,
                "warm_start": sol.warm_start,
            })
            warm = sol.warm_start
        else:
            rec["status"] = f"STATUS_{status}"
            if m.model.SolCount:
                sol = m.dump_solution()
                rec["incumbent"] = sol.recomputed_weight
                rec["warm_start"] = sol.warm_start
                warm = sol.warm_start
        cache["r4"][k] = rec
        save_cache()

        # Rewrite a simple per-(poly,c) summary after each completed profile.
        rows = []
        for prof2, combos2 in groups.items():
            rr = cache["r4"].get(key(prof2))
            if not rr:
                continue
            for pp, cc in combos2:
                rows.append({
                    "poly": f"0x{pp:x}",
                    "c": f"0x{cc:x}",
                    "status": rr.get("status", ""),
                    "weight": rr.get("recomputed_weight", rr.get("incumbent", "")),
                    "requires_a0": rr.get("requires_a0", ""),
                    "profile_key": key(prof2),
                })
        with summary_csv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=["poly", "c", "status", "weight", "requires_a0", "profile_key"])
            w.writeheader()
            w.writerows(sorted(rows, key=lambda x: (x["poly"], x["c"])))

    print("\nDONE / CHECKPOINTED")
    print("checkpoint:", cache_path)
    print("summary   :", summary_csv)


if __name__ == "__main__":
    main()
