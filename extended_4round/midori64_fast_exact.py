#!/usr/bin/env python3
from __future__ import annotations

import argparse
import os
from typing import List, Sequence

import gurobipy as gp
from gurobipy import GRB

from fast_exact_core import (
    ActivityAwareLinearLayer,
    FastProjectedTrailMILP,
    add_xor_list,
    build_inner_cddt,
    project_first_layer,
)

MIDORI64_SBOX = [
    0xC, 0xA, 0xD, 0x3,
    0xE, 0xB, 0xF, 0x7,
    0x8, 0x9, 0x1, 0x5,
    0x0, 0x2, 0x4, 0x6,
]

MIDORI64_SHUFFLE = [
    0, 10, 5, 15,
    14, 4, 11, 1,
    9, 3, 12, 6,
    7, 13, 2, 8,
]


def gf16_mul_poly(a: int, b: int, poly: int) -> int:
    a &= 0xF
    b &= 0xF
    res = 0
    for _ in range(4):
        if b & 1:
            res ^= a
        b >>= 1
        a <<= 1
        if a & 0x10:
            a ^= poly
        a &= 0x1F
    return res & 0xF


def make_mul(poly: int):
    return lambda a, b: gf16_mul_poly(a, b, poly)


def midori64_linear_layer_on_int(x: int) -> int:
    x &= (1 << 64) - 1
    nibbles = [((x >> (4 * (15 - i))) & 0xF) for i in range(16)]
    sh = [nibbles[MIDORI64_SHUFFLE[j]] for j in range(16)]
    out = sh[:]
    for base in (0, 4, 8, 12):
        a, b, c, d = sh[base:base + 4]
        out[base] = b ^ c ^ d
        out[base + 1] = a ^ c ^ d
        out[base + 2] = a ^ b ^ d
        out[base + 3] = a ^ b ^ c
    y = 0
    for v in out:
        y = (y << 4) | v
    return y


class MidoriLinearLayerFast(ActivityAwareLinearLayer):
    """Exact ShuffleCell + MixColumn, plus exact branch-number-4 cuts."""

    @staticmethod
    def _cell_bits(bits: Sequence, i: int) -> List:
        return list(bits[4 * i:4 * i + 4])

    def apply(self, model, in_bits, out_bits, prefix: str, xor_encoding: str):
        # Shuffle is represented by references; no variables are required.
        sh = [self._cell_bits(in_bits, MIDORI64_SHUFFLE[j]) for j in range(16)]
        for base in (0, 4, 8, 12):
            for q in range(4):
                src_cells = [base + t for t in range(4) if t != q]
                for k in range(4):
                    add_xor_list(
                        model,
                        [sh[s][k] for s in src_cells],
                        out_bits[4 * (base + q) + k],
                        name=f"{prefix}_col{base//4}_out{q}_bit{k}",
                        encoding=xor_encoding,
                    )

    def strengthen_activities(self, model, in_cell_act, out_cell_act, prefix: str):
        # Midori MixColumn has branch number 4.  Activities entering MixColumn
        # must first be permuted by ShuffleCell.
        sh_act = [in_cell_act[MIDORI64_SHUFFLE[j]] for j in range(16)]
        for base in (0, 4, 8, 12):
            ins = [sh_act[base + j] for j in range(4)]
            outs = [out_cell_act[base + j] for j in range(4)]
            total = gp.quicksum(ins) + gp.quicksum(outs)
            # Both directions are valid because the layer is invertible.
            for j, u in enumerate(ins):
                model.addConstr(total >= 4 * u, name=f"{prefix}_col{base//4}_bin_{j}")
            for j, v in enumerate(outs):
                model.addConstr(total >= 4 * v, name=f"{prefix}_col{base//4}_bout_{j}")


MIDORI_LINEAR_FAST = MidoriLinearLayerFast()


def make_model(
    rounds: int,
    c: int,
    poly: int,
    xor_encoding: str = "chain",
    segment_bounds=None,
):
    return FastProjectedTrailMILP(
        sbox=MIDORI64_SBOX,
        m=4,
        n_cells=16,
        rounds=rounds,
        c=c,
        mul=make_mul(poly),
        linear_layer=MIDORI_LINEAR_FAST,
        xor_encoding=xor_encoding,
        segment_bounds=segment_bounds,
        linear_int_fn=midori64_linear_layer_on_int,
        model_name=f"midori64_fast_exact_r{rounds}_p{poly:02x}_c{c:x}",
    )


def first_profile(c: int, poly: int):
    tab = build_inner_cddt(MIDORI64_SBOX, 4, c, make_mul(poly))
    return project_first_layer(tab, 4).profile


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rounds", type=int, default=4)
    ap.add_argument("--poly", default="13", help="13, 19, 1f, or 0x13 form")
    ap.add_argument("--c", default="1", help="1..f or 0x... form")
    ap.add_argument("--xor", choices=["chain", "parity"], default="chain")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--focus", type=int, choices=[0, 1, 2, 3])
    args = ap.parse_args()

    poly = int(args.poly, 16) if not args.poly.lower().startswith("0x") else int(args.poly, 0)
    c = int(args.c, 16) if not args.c.lower().startswith("0x") else int(args.c, 0)
    if args.threads is not None:
        os.environ["GUROBI_THREADS"] = str(args.threads)
    if args.focus is not None:
        os.environ["GUROBI_MIPFOCUS"] = str(args.focus)

    print(f"MIDORI-64 FAST EXACT: R={args.rounds}, poly=0x{poly:x}, c=0x{c:x}, xor={args.xor}")
    print("projected profile:", first_profile(c, poly))
    m = make_model(args.rounds, c, poly, args.xor)
    m.optimize()
    if m.model.Status == GRB.OPTIMAL:
        m.dump_solution()
    else:
        print("status:", m.model.Status, "solcount:", m.model.SolCount)
        if m.model.SolCount:
            m.dump_solution()


if __name__ == "__main__":
    main()
