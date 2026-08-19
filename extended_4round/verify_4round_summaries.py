#!/usr/bin/env python3
"""Structural verification of saved 4-round Midori/KLEIN summary CSVs."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path

POLYS = ("0x13", "0x19", "0x1f")


def load(path: Path):
    with path.open(newline="") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 45:
        raise SystemExit(f"{path}: expected 45 rows, found {len(rows)}")
    keys = [(r["poly"], r["c"]) for r in rows]
    if len(set(keys)) != 45:
        raise SystemExit(f"{path}: duplicate (poly,c) rows")
    expected = {(p, f"0x{c:x}") for p in POLYS for c in range(1, 16)}
    if set(keys) != expected:
        missing = sorted(expected - set(keys))
        extra = sorted(set(keys) - expected)
        raise SystemExit(f"{path}: missing={missing}, extra={extra}")
    if any(r["status"] != "OPTIMAL" for r in rows):
        bad = [(r["poly"], r["c"], r["status"]) for r in rows if r["status"] != "OPTIMAL"]
        raise SystemExit(f"{path}: non-OPTIMAL rows: {bad}")
    return rows


def report(label: str, rows):
    print(f"{label}: 45/45 unique OPTIMAL rows")
    for p in POLYS:
        sub = [r for r in rows if r["poly"] == p]
        best = min(float(r["weight"]) for r in sub)
        cs = [r["c"] for r in sub if abs(float(r["weight"]) - best) < 1e-12]
        c1 = next(float(r["weight"]) for r in sub if r["c"] == "0x1")
        print(f"  {p}: min={best:.15g}; c={{{','.join(cs)}}}; c=1={c1:.15g}")
    best = min(float(r["weight"]) for r in rows)
    mins = [(r["poly"], r["c"]) for r in rows if abs(float(r["weight"]) - best) < 1e-12]
    print(f"  global min={best:.15g}; minimizers={mins}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--midori", type=Path, default=Path("results/midori4_allpoly_summary.csv"))
    ap.add_argument("--klein", type=Path, default=Path("results/klein4_allpoly_summary.csv"))
    args = ap.parse_args()
    report("Midori-64 4R", load(args.midori))
    report("KLEIN 4R", load(args.klein))


if __name__ == "__main__":
    main()
