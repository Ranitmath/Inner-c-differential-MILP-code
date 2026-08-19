#!/usr/bin/env python3
"""Merge the two independently solved final KLEIN profiles into the master CSV.

The all-polynomial master run already contains 41/45 OPTIMAL rows.  The final
projected profiles were solved independently for representatives (0x1f,0x3) and
(0x1f,0x4).  Profile equivalence also certifies c=0xa and c=0x8, respectively.
"""

from __future__ import annotations

import argparse
import csv
import re
from pathlib import Path

FINAL = {
    "c3": {
        "pairs": (("0x1f", "0x3"), ("0x1f", "0xa")),
        "profile_key": "3,3,3,3,3,3,2,3,2,3,3,3,5,2,5",
    },
    "c4": {
        "pairs": (("0x1f", "0x4"), ("0x1f", "0x8")),
        "profile_key": "3,3,3,4,3,3,3,3,4,3,2,2,3,2,3",
    },
}


def parse_final_log(path: Path) -> tuple[str, str]:
    text = path.read_text(errors="replace")
    status = re.findall(r"^Status\s*:\s*(\d+)\s*$", text, re.M)
    gap = re.findall(r"^MIP gap\s*:\s*([0-9.eE+-]+)\s*$", text, re.M)
    weight = re.findall(r"^Recomputed count weight\s*:\s*([0-9.eE+-]+)\s*$", text, re.M)
    required = re.findall(
        r"^round-0 cells REQUIRING a=0 for projected local optimum:\s*(\[[^\n]*\])\s*$",
        text,
        re.M,
    )
    if not status or status[-1] != "2":
        raise SystemExit(f"{path}: final solver status is not 2 (OPTIMAL)")
    if not gap or float(gap[-1]) != 0.0:
        raise SystemExit(f"{path}: final MIP gap is not zero")
    if not weight:
        raise SystemExit(f"{path}: missing recomputed count weight")
    return weight[-1], (required[-1] if required else "[]")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--master", required=True, type=Path,
                    help="41-row KLEIN master summary.csv")
    ap.add_argument("--c3-log", required=True, type=Path,
                    help="final log for representative poly=0x1f,c=0x3")
    ap.add_argument("--c4-log", required=True, type=Path,
                    help="final log for representative poly=0x1f,c=0x4")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args()

    with args.master.open(newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fields = reader.fieldnames
    expected_fields = ["poly", "c", "status", "weight", "requires_a0", "profile_key"]
    if fields != expected_fields:
        raise SystemExit(f"unexpected master columns: {fields}")

    # Remove targets defensively, so rerunning the merger is idempotent.
    targets = {p for d in FINAL.values() for p in d["pairs"]}
    rows = [r for r in rows if (r["poly"], r["c"]) not in targets]

    for name, log_path in (("c3", args.c3_log), ("c4", args.c4_log)):
        weight, required = parse_final_log(log_path)
        data = FINAL[name]
        for poly, c in data["pairs"]:
            rows.append({
                "poly": poly,
                "c": c,
                "status": "OPTIMAL",
                "weight": weight,
                "requires_a0": required,
                "profile_key": data["profile_key"],
            })

    rows.sort(key=lambda r: (int(r["poly"], 16), int(r["c"], 16)))
    if len(rows) != 45:
        raise SystemExit(f"expected 45 final rows, found {len(rows)}")
    keys = {(r["poly"], r["c"]) for r in rows}
    if len(keys) != 45 or any(r["status"] != "OPTIMAL" for r in rows):
        raise SystemExit("final summary is not 45 unique OPTIMAL rows")

    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=expected_fields)
        w.writeheader()
        w.writerows(rows)

    best = min(float(r["weight"]) for r in rows)
    mins = [(r["poly"], r["c"]) for r in rows
            if abs(float(r["weight"]) - best) < 1e-12]
    print(f"wrote {args.out}: 45/45 OPTIMAL")
    print(f"global minimum = {best:.15g}")
    print("minimizers = " + ", ".join(f"({p},{c})" for p, c in mins))


if __name__ == "__main__":
    main()
