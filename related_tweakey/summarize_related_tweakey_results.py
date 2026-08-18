#!/usr/bin/env python3
"""Collect the best fixed-support SKINNY-TK result for each case/polynomial."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "results"
CASES = ["table12_tk2_upper8", "table12_tk2_lower9", "table14_tk3_11"]
POLYS = [("0x13", "13"), ("0x19", "19"), ("0x1f", "1f")]

out = []
for poly, tag in POLYS:
    f = ROOT / f"poly_{tag}" / "trail_summary.csv"
    if not f.exists():
        for case in CASES:
            out.append({"poly": poly, "case": case, "status": "MISSING", "ordinary": "", "best": "", "mode": "", "gain": "", "verify": ""})
        continue
    rows = list(csv.DictReader(f.open()))
    for case in CASES:
        rr = [r for r in rows if r.get("case") == case and r.get("sol_count") not in ("", "0")]
        if not rr:
            out.append({"poly": poly, "case": case, "status": "NO_SOLUTION", "ordinary": "", "best": "", "mode": "", "gain": "", "verify": ""})
            continue
        ordinary_rows = [r for r in rr if r.get("mode") == "ordinary_c1"]
        ordinary = float(ordinary_rows[0]["objective_weight"]) if ordinary_rows else float("nan")
        best = min(rr, key=lambda r: float(r["objective_weight"]))
        bw = float(best["objective_weight"])
        out.append({
            "poly": poly,
            "case": case,
            "status": "DONE",
            "ordinary": f"{ordinary:.12f}",
            "best": f"{bw:.12f}",
            "mode": best.get("mode", ""),
            "gain": f"{ordinary-bw:.12f}",
            "verify": best.get("verify", ""),
        })

print(f"{'Poly':5} {'Case':24} {'Ordinary':>15} {'Best':>15} {'Gain':>14} {'Best mode':22} Verify")
print("-"*112)
for r in out:
    if r['status'] != 'DONE':
        print(f"{r['poly']:5} {r['case']:24} {r['status']}")
    else:
        print(f"{r['poly']:5} {r['case']:24} {r['ordinary']:>15} {r['best']:>15} {r['gain']:>14} {r['mode']:22} {r['verify']}")

with (ROOT / "related_tweakey_summary.csv").open("w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["poly","case","status","ordinary","best","mode","gain","verify"])
    w.writeheader(); w.writerows(out)
print("\nWritten:", ROOT / "related_tweakey_summary.csv")
