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
    add_or2,
    add_xor_list,
    build_inner_cddt,
    project_first_layer,
)

KLEIN_SBOX = [
    0x7, 0x4, 0xA, 0x9, 0x1, 0xF, 0xB, 0x0,
    0xC, 0x3, 0x2, 0x6, 0x8, 0xE, 0xD, 0x5,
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


def gf256_xtime(x: int) -> int:
    x &= 0xFF
    x <<= 1
    if x & 0x100:
        x ^= 0x11B
    return x & 0xFF


def gf256_mul2(x: int) -> int:
    return gf256_xtime(x)


def gf256_mul3(x: int) -> int:
    return gf256_mul2(x) ^ x


def klein_mixcolumn4(col: Sequence[int]) -> List[int]:
    a0, a1, a2, a3 = [x & 0xFF for x in col]
    return [
        gf256_mul2(a0) ^ gf256_mul3(a1) ^ a2 ^ a3,
        a0 ^ gf256_mul2(a1) ^ gf256_mul3(a2) ^ a3,
        a0 ^ a1 ^ gf256_mul2(a2) ^ gf256_mul3(a3),
        gf256_mul3(a0) ^ a1 ^ a2 ^ gf256_mul2(a3),
    ]


def klein_linear_layer_on_int(x: int) -> int:
    x &= (1 << 64) - 1
    nibbles = [((x >> (4 * (15 - i))) & 0xF) for i in range(16)]
    nibbles = nibbles[4:] + nibbles[:4]
    bytes_in = [(nibbles[2*j] << 4) | nibbles[2*j+1] for j in range(8)]
    bytes_out = klein_mixcolumn4(bytes_in[:4]) + klein_mixcolumn4(bytes_in[4:])
    out = []
    for b in bytes_out:
        out.extend([(b >> 4) & 0xF, b & 0xF])
    y = 0
    for v in out:
        y = (y << 4) | v
    return y


def build_klein_supports():
    n = 64
    M = [[0] * n for _ in range(n)]
    for j in range(n):
        x = 1 << (63 - j)
        y = klein_linear_layer_on_int(x)
        for i in range(n):
            M[i][j] = (y >> (63 - i)) & 1
    return [[k for k, v in enumerate(row) if v] for row in M]


KLEIN_SUPPORTS = build_klein_supports()


class KleinLinearLayerFast(ActivityAwareLinearLayer):
    def apply(self, model, in_bits, out_bits, prefix: str, xor_encoding: str):
        for j, supp in enumerate(KLEIN_SUPPORTS):
            add_xor_list(
                model,
                [in_bits[k] for k in supp],
                out_bits[j],
                name=f"{prefix}_row_{j}",
                encoding=xor_encoding,
            )

    def strengthen_activities(self, model, in_cell_act, out_cell_act, prefix: str):
        # Build byte activities directly from the exact nibble activities,
        # rather than re-deriving them from 8 state bits.
        in_byte = []
        out_byte = []
        for j in range(8):
            # RotateNibbles is left rotation by 4 nibbles (2 bytes).
            src_byte = (j + 2) % 8
            in_byte.append(
                add_or2(
                    model,
                    in_cell_act[2 * src_byte],
                    in_cell_act[2 * src_byte + 1],
                    name=f"{prefix}_inbyte_{j}",
                )
            )
            out_byte.append(
                add_or2(
                    model,
                    out_cell_act[2 * j],
                    out_cell_act[2 * j + 1],
                    name=f"{prefix}_outbyte_{j}",
                )
            )

        for h, idxs in enumerate((range(0, 4), range(4, 8))):
            idxs = list(idxs)
            total = gp.quicksum(in_byte[j] for j in idxs) + gp.quicksum(out_byte[j] for j in idxs)
            # AES MixColumns branch number 5; both directions strengthen.
            for j in idxs:
                model.addConstr(total >= 5 * in_byte[j], name=f"{prefix}_half{h}_bin_{j}")
                model.addConstr(total >= 5 * out_byte[j], name=f"{prefix}_half{h}_bout_{j}")


KLEIN_LINEAR_FAST = KleinLinearLayerFast()


def make_model(
    rounds: int,
    c: int,
    poly: int,
    xor_encoding: str = "chain",
    segment_bounds=None,
):
    return FastProjectedTrailMILP(
        sbox=KLEIN_SBOX,
        m=4,
        n_cells=16,
        rounds=rounds,
        c=c,
        mul=make_mul(poly),
        linear_layer=KLEIN_LINEAR_FAST,
        xor_encoding=xor_encoding,
        segment_bounds=segment_bounds,
        linear_int_fn=klein_linear_layer_on_int,
        model_name=f"klein_fast_exact_r{rounds}_p{poly:02x}_c{c:x}",
    )


def first_profile(c: int, poly: int):
    tab = build_inner_cddt(KLEIN_SBOX, 4, c, make_mul(poly))
    return project_first_layer(tab, 4).profile


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rounds", type=int, default=4)
    ap.add_argument("--poly", default="13")
    ap.add_argument("--c", default="1")
    ap.add_argument("--xor", choices=["chain", "parity"], default="chain")
    ap.add_argument("--threads", type=int)
    ap.add_argument("--focus", type=int, choices=[0, 1, 2, 3])
    ap.add_argument("--nodefile-start", type=float)
    ap.add_argument("--nodefile-dir")
    args = ap.parse_args()

    poly = int(args.poly, 16) if not args.poly.lower().startswith("0x") else int(args.poly, 0)
    c = int(args.c, 16) if not args.c.lower().startswith("0x") else int(args.c, 0)
    if args.threads is not None:
        os.environ["GUROBI_THREADS"] = str(args.threads)
    if args.focus is not None:
        os.environ["GUROBI_MIPFOCUS"] = str(args.focus)
    if args.nodefile_start is not None:
        os.environ["GUROBI_NODEFILE_START"] = str(args.nodefile_start)
    if args.nodefile_dir:
        os.environ["GUROBI_NODEFILE_DIR"] = args.nodefile_dir

    print(f"KLEIN FAST EXACT: R={args.rounds}, poly=0x{poly:x}, c=0x{c:x}, xor={args.xor}")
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
