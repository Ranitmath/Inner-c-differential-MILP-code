#!/usr/bin/env python3
"""
Hybrid inner-c / related-tweakey exact trail search for the remaining SKINNY-64
trails explicitly tabulated in Liu--Ghosh--Song.

Included cases:
  1. table12_tk2_upper8  : SKINNY-64-128, TK2, 8-round upper trail, p=2^-12
  2. table12_tk2_lower9  : SKINNY-64-128, TK2, 9-round lower trail, q=2^-20
  3. table14_tk3_11      : SKINNY-64-192, TK3, 11-round trail, p=2^-20

The script keeps the same published round-tweakey differences and the same
X/Y support pattern. It re-optimizes exact nibble values. The first SubCells
layer can use inner-cDDT, while rounds 2..R use the ordinary XOR DDT.

Round model used here:
    X_r --SC--> Y_r --ART(Delta tk_r)--> Z_r --SR--> W_r --MC--> X_{r+1}

Run examples:
    python3 skinny64_lgs_remaining_hybrid_milp.py --case all --output 0 --skip-common-loop
    python3 skinny64_lgs_remaining_hybrid_milp.py --case table12_tk2_upper8 --output 0

Outputs:
    skinny64_lgs_remaining_hybrid_summary.csv
    skinny64_lgs_remaining_hybrid_trails.txt
"""

import argparse
import csv
import math
import os
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import gurobipy as gp
from gurobipy import GRB

SBOX = [0xC, 0x6, 0x9, 0x0, 0x1, 0xA, 0x2, 0xB,
        0x3, 0x8, 0x5, 0xD, 0x4, 0xE, 0x7, 0xF]


def A(s: str) -> List[int]:
    vals = [int(x, 16) for x in s.replace(',', ' ').split()]
    if len(vals) not in (8, 16):
        raise ValueError(f"Expected 8 or 16 hex cells, got {len(vals)} from {s}")
    return vals


@dataclass
class TrailCase:
    key: str
    description: str
    model: str
    rounds: int
    published_weight: float
    X: List[List[int]]
    Y: List[List[int]]
    RTK: List[List[int]]  # 8 cells per round: first two rows only

    def __post_init__(self):
        assert len(self.X) == self.rounds
        assert len(self.Y) == self.rounds
        assert len(self.RTK) == self.rounds
        for r in range(self.rounds):
            assert len(self.X[r]) == 16, (self.key, r, self.X[r])
            assert len(self.Y[r]) == 16, (self.key, r, self.Y[r])
            assert len(self.RTK[r]) == 8, (self.key, r, self.RTK[r])


# ---------------------------------------------------------------------------
# Liu--Ghosh--Song Table 12: SKINNY-64-128, TK2.
# The PDF has two trails side-by-side. For each round, the three entries are:
# X_r, Y_r, DeltaTK_r(first 8 cells).
# ---------------------------------------------------------------------------

TABLE12_TK2_UPPER8 = TrailCase(
    key='table12_tk2_upper8',
    description='LGS Table 12, SKINNY-64-128 TK2, 8-round upper trail, p=2^-12',
    model='TK2',
    rounds=8,
    published_weight=12.0,
    X=[
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,1'),
        A('0,0,8,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,b, 0,0,0,0'),
        A('0,1,0,0, 0,0,0,0, 0,1,0,0, 0,1,0,0'),
    ],
    Y=[
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,8'),
        A('0,0,5,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,1, 0,0,0,0'),
        A('0,8,0,0, 0,0,0,0, 0,8,0,0, 0,8,0,0'),
    ],
    RTK=[
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,5,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,b,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,c,0,0'),
    ]
)

TABLE12_TK2_LOWER9 = TrailCase(
    key='table12_tk2_lower9',
    description='LGS Table 12, SKINNY-64-128 TK2, 9-round lower trail, q=2^-20',
    model='TK2',
    rounds=9,
    published_weight=20.0,
    X=[
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,2'),
        A('0,0,0,0, 0,0,3,0, 0,0,0,0, 0,0,3,0'),
        A('0,c,0,0, 0,0,0,0, 0,0,0,4, 0,0,0,0'),
        A('0,0,0,0, 0,2,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,4,0, 0,0,0,0'),
        A('2,0,0,0, 0,0,0,0, 0,0,0,0, 2,0,0,0'),
    ],
    Y=[
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,3'),
        A('0,0,0,0, 0,0,d,0, 0,0,0,0, 0,0,c,0'),
        A('0,2,0,0, 0,0,0,0, 0,0,0,2, 0,0,0,0'),
        A('0,0,0,0, 0,1,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,2,0, 0,0,0,0'),
        A('6,0,0,0, 0,0,0,0, 0,0,0,0, 5,0,0,0'),
    ],
    RTK=[
        A('0,0,3,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,9,0'),
        A('0,0,0,0, 2,0,0,0'),
        A('0,0,0,0, 0,1,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,4,0,0'),
        A('0,0,0,0, 0,0,0,2'),
        A('0,0,0,d, 0,0,0,0'),
    ]
)

# Table 14 TK3 11-round SKINNY-64, included only for comparison/rechecking.
TABLE14_TK3_11 = TrailCase(
    key='table14_tk3_11',
    description='LGS Table 14, SKINNY-64-192 TK3, 11-round trail, p=2^-20',
    model='TK3',
    rounds=11,
    published_weight=20.0,
    X=[
        A('0,2,0,0, 1,0,0,0, 0,0,0,1, 0,0,1,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,b,0,0'),
        A('1,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,8, 0,0,0,0'),
        A('0,4,0,0, 0,0,0,0, 0,4,0,0, 0,4,0,0'),
    ],
    Y=[
        A('0,5,0,0, b,0,0,0, 0,0,0,b, 0,0,b,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,1,0,0'),
        A('8,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0, 0,0,0,4, 0,0,0,0'),
        A('0,2,0,0, 0,0,0,0, 0,2,0,0, 0,2,0,0'),
    ],
    RTK=[
        A('0,5,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('8,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,0,8,0'),
        A('0,0,0,0, 0,0,0,0'),
        A('0,0,0,0, 0,5,0,0'),
    ]
)

CASES: Dict[str, TrailCase] = {
    c.key: c for c in [TABLE12_TK2_UPPER8, TABLE12_TK2_LOWER9, TABLE14_TK3_11]
}

# ---------------------------------------------------------------------------
# Utility and MILP functions
# ---------------------------------------------------------------------------

def int_to_bits(x: int, width: int = 4) -> List[int]:
    return [(x >> (width - 1 - i)) & 1 for i in range(width)]


def bits_to_int(bs: List[float]) -> int:
    x = 0
    for b in bs:
        x = (x << 1) | int(round(b))
    return x


def gf16_mul(a: int, b: int, poly: int = None) -> int:
    if poly is None:
        poly = int(os.environ.get("INNER_C_POLY", "0x13"), 0)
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


def build_ddt() -> List[List[int]]:
    T = [[0] * 16 for _ in range(16)]
    for a in range(16):
        for x in range(16):
            T[a][SBOX[x ^ a] ^ SBOX[x]] += 1
    return T


def build_cddt(c: int) -> List[List[int]]:
    T = [[0] * 16 for _ in range(16)]
    for a in range(16):
        for x in range(16):
            T[a][SBOX[gf16_mul(c, x) ^ a] ^ SBOX[x]] += 1
    return T


def wt(cnt: int) -> float:
    assert cnt > 0
    return 4.0 - math.log2(cnt)


DDT = build_ddt()
CDDT = {c: build_cddt(c) for c in range(1, 16)}


def support(vals: List[int]) -> List[bool]:
    return [v != 0 for v in vals]


def hex_state(vals: List[int]) -> str:
    return ''.join(f'{v:x}' for v in vals)


def rotr4(row: List, r: int) -> List:
    r %= 4
    return row[-r:] + row[:-r] if r else row[:]


def add_xor2(model: gp.Model, x, y, z, name: str):
    u = model.addVar(vtype=GRB.BINARY, name=name + '_u')
    model.addConstr(z == x + y - 2 * u, name=name)


def add_xor_const(model: gp.Model, x, const_bit: int, z, name: str):
    if const_bit == 0:
        model.addConstr(z == x, name=name)
    else:
        model.addConstr(z == 1 - x, name=name)


def add_xor_list(model: gp.Model, xs: List, z, name: str):
    if len(xs) == 0:
        model.addConstr(z == 0, name=name)
    elif len(xs) == 1:
        model.addConstr(z == xs[0], name=name)
    else:
        cur = xs[0]
        for i in range(1, len(xs) - 1):
            t = model.addVar(vtype=GRB.BINARY, name=f'{name}_tmp{i}')
            add_xor2(model, cur, xs[i], t, f'{name}_xor{i}')
            cur = t
        add_xor2(model, cur, xs[-1], z, f'{name}_last')


def first_transitions(active: bool, c_values: List[int], common_c: Optional[int]):
    if not active:
        return [{'a': 0, 'b': 0, 'c': 1, 'cnt': 16, 'w': 0.0}]
    if common_c is not None:
        c_values = [common_c]
    out = []
    for c in c_values:
        T = CDDT[c]
        for a in range(1, 16):
            for b in range(1, 16):
                cnt = T[a][b]
                if cnt:
                    out.append({'a': a, 'b': b, 'c': c, 'cnt': cnt, 'w': wt(cnt)})
    return out


def usual_transitions(active: bool):
    if not active:
        return [{'a': 0, 'b': 0, 'c': 1, 'cnt': 16, 'w': 0.0}]
    out = []
    for a in range(1, 16):
        for b in range(1, 16):
            cnt = DDT[a][b]
            if cnt:
                out.append({'a': a, 'b': b, 'c': 1, 'cnt': cnt, 'w': wt(cnt)})
    return out


def add_transition_selector(model: gp.Model, in_bits: List, out_bits: List, trans: List[dict], prefix: str):
    sel = [model.addVar(vtype=GRB.BINARY, name=f'{prefix}_sel_{k}') for k in range(len(trans))]
    model.addConstr(gp.quicksum(sel) == 1, name=f'{prefix}_one')
    for bit in range(4):
        model.addConstr(in_bits[bit] == gp.quicksum(int_to_bits(tr['a'])[bit] * sel[k]
                                                    for k, tr in enumerate(trans)),
                        name=f'{prefix}_a_bit{bit}')
        model.addConstr(out_bits[bit] == gp.quicksum(int_to_bits(tr['b'])[bit] * sel[k]
                                                     for k, tr in enumerate(trans)),
                        name=f'{prefix}_b_bit{bit}')
    w_expr = gp.quicksum(tr['w'] * sel[k] for k, tr in enumerate(trans))
    return sel, w_expr, trans


def apply_round_linear_constraints(model: gp.Model, Ybits: List[List], Xnext_bits: List[List], rtk8: List[int], prefix: str):
    # ART: round tweakey differences affect first two rows only.
    Z = [[model.addVar(vtype=GRB.BINARY, name=f'{prefix}_Z_{i}_{b}') for b in range(4)] for i in range(16)]
    for i in range(16):
        const = rtk8[i] if i < 8 else 0
        cb = int_to_bits(const)
        for b in range(4):
            add_xor_const(model, Ybits[i][b], cb[b], Z[i][b], f'{prefix}_art_{i}_{b}')

    # SKINNY ShiftRows: row r is rotated right by r cells.
    SR = rotr4(Z[0:4], 0) + rotr4(Z[4:8], 1) + rotr4(Z[8:12], 2) + rotr4(Z[12:16], 3)

    # SKINNY-64 MixColumns per column:
    # y0 = x0 ^ x2 ^ x3, y1 = x0, y2 = x1 ^ x2, y3 = x0 ^ x2.
    for c in range(4):
        a0, a1, a2, a3 = SR[c], SR[4 + c], SR[8 + c], SR[12 + c]
        outs = [Xnext_bits[c], Xnext_bits[4 + c], Xnext_bits[8 + c], Xnext_bits[12 + c]]
        for b in range(4):
            add_xor_list(model, [a0[b], a2[b], a3[b]], outs[0][b], f'{prefix}_mc_c{c}_r0_b{b}')
            model.addConstr(outs[1][b] == a0[b], name=f'{prefix}_mc_c{c}_r1_b{b}')
            add_xor2(model, a1[b], a2[b], outs[2][b], f'{prefix}_mc_c{c}_r2_b{b}')
            add_xor2(model, a0[b], a2[b], outs[3][b], f'{prefix}_mc_c{c}_r3_b{b}')


class HybridMILP:
    def __init__(self, case: TrailCase, mode: str, c_values: List[int], common_c: Optional[int], args):
        self.case = case
        self.mode = mode
        self.c_values = c_values
        self.common_c = common_c
        self.model = gp.Model(f'{case.key}_{mode}')
        self.model.Params.OutputFlag = args.output
        self.model.Params.Threads = args.threads
        self.model.Params.TimeLimit = args.time_limit
        self.model.Params.MIPGap = 0
        self.model.Params.Presolve = 2
        self.model.Params.Cuts = 2
        self.model.Params.NodefileStart = 1.0
        self.model.Params.NodefileDir = '.'
        self.X = []
        self.Y = []
        self.selectors = {}
        self.weight_terms = []

    def build(self):
        R = self.case.rounds
        for r in range(R):
            self.X.append([[self.model.addVar(vtype=GRB.BINARY, name=f'X_{r}_{i}_{b}') for b in range(4)] for i in range(16)])
            self.Y.append([[self.model.addVar(vtype=GRB.BINARY, name=f'Y_{r}_{i}_{b}') for b in range(4)] for i in range(16)])
        self.X.append([[self.model.addVar(vtype=GRB.BINARY, name=f'X_{R}_{i}_{b}') for b in range(4)] for i in range(16)])

        for r in range(R):
            sx = support(self.case.X[r])
            sy = support(self.case.Y[r])
            for i in range(16):
                # Same support convention as the previous Table-14 script: active cells follow X support.
                # We still warn externally if X/Y support differ.
                active = sx[i]
                if r == 0:
                    trans = first_transitions(active, self.c_values, self.common_c)
                else:
                    trans = usual_transitions(active)
                sel, w, stored = add_transition_selector(self.model, self.X[r][i], self.Y[r][i], trans,
                                                         f'R{r+1}_C{i}')
                self.selectors[(r, i)] = (sel, stored)
                self.weight_terms.append(w)

        for r in range(R):
            apply_round_linear_constraints(self.model, self.Y[r], self.X[r + 1], self.case.RTK[r], f'R{r+1}')
        self.model.setObjective(gp.quicksum(self.weight_terms), GRB.MINIMIZE)

    def optimize(self):
        self.model.optimize()

    def cell_val(self, arr, r: int, i: int) -> int:
        return bits_to_int([v.X for v in arr[r][i]])

    def Xval(self, r: int) -> List[int]:
        return [self.cell_val(self.X, r, i) for i in range(16)]

    def Yval(self, r: int) -> List[int]:
        return [self.cell_val(self.Y, r, i) for i in range(16)]

    def chosen_transition(self, r: int, i: int):
        sel, trans = self.selectors[(r, i)]
        for k, v in enumerate(sel):
            if v.X > 0.5:
                return trans[k]
        return None

    def first_layer_weight(self) -> float:
        return sum((self.chosen_transition(0, i) or {'w': 0})['w'] for i in range(16))

    def later_weight(self) -> float:
        return self.model.ObjVal - self.first_layer_weight()

    def verify_solution(self) -> Tuple[bool, str]:
        if self.model.SolCount == 0:
            return False, 'no solution'
        # Check support and S-box counts.
        for r in range(self.case.rounds):
            sx = support(self.case.X[r])
            sy = support(self.case.Y[r])
            xv = self.Xval(r)
            yv = self.Yval(r)
            for i in range(16):
                if (xv[i] != 0) != sx[i]:
                    return False, f'X support mismatch r={r+1} cell={i}'
                # This code fixes the exact support pattern of the published Y layer as well.
                if (yv[i] != 0) != sy[i]:
                    return False, f'Y support mismatch r={r+1} cell={i}'
                tr = self.chosen_transition(r, i)
                if r == 0:
                    cnt = CDDT[tr['c']][tr['a']][tr['b']]
                else:
                    cnt = DDT[tr['a']][tr['b']]
                if cnt != tr['cnt']:
                    return False, f'count mismatch r={r+1} cell={i}'
        return True, 'OK'

    def summary_row(self) -> Dict[str, object]:
        ok, msg = self.verify_solution()
        return {
            'case': self.case.key,
            'model': self.case.model,
            'rounds': self.case.rounds,
            'mode': self.mode,
            'status': self.model.Status,
            'sol_count': self.model.SolCount,
            'published_weight': self.case.published_weight,
            'objective_weight': self.model.ObjVal if self.model.SolCount else '',
            'first_layer_weight': self.first_layer_weight() if self.model.SolCount else '',
            'later_weight': self.later_weight() if self.model.SolCount else '',
            'gain_vs_published': (self.case.published_weight - self.model.ObjVal) if self.model.SolCount else '',
            'verify': msg,
            'final_state': hex_state(self.Xval(self.case.rounds)) if self.model.SolCount else '',
        }

    def trail_text(self) -> str:
        if self.model.SolCount == 0:
            return f'[{self.case.key} / {self.mode}] no solution\n'
        lines = []
        lines.append('=' * 90)
        lines.append(f'{self.case.key} / {self.mode}')
        lines.append(self.case.description)
        lines.append(f'objective weight = {self.model.ObjVal:.12f}')
        lines.append(f'probability      = 2^(-{self.model.ObjVal:.12f})')
        ok, msg = self.verify_solution()
        lines.append(f'verify           = {msg}')
        lines.append('First-round active transitions:')
        for i in range(16):
            tr = self.chosen_transition(0, i)
            if tr and tr['a'] != 0:
                lines.append(f'  cell {i:2d}: c={tr["c"]:x}, a={tr["a"]:x}, b={tr["b"]:x}, cnt={tr["cnt"]}, w={tr["w"]:.12f}')
        for r in range(self.case.rounds):
            lines.append(f'R{r+1:02d} X : {self.Xval(r)}   hex={hex_state(self.Xval(r))}')
            lines.append(f'R{r+1:02d} Y : {self.Yval(r)}   hex={hex_state(self.Yval(r))}')
        lines.append(f'Final X : {self.Xval(self.case.rounds)}   hex={hex_state(self.Xval(self.case.rounds))}')
        lines.append('')
        return '\n'.join(lines)


def solve_one(case: TrailCase, mode: str, c_values: List[int], common_c: Optional[int], args) -> HybridMILP:
    print('\n' + '=' * 90)
    print(f'Case: {case.key}')
    print(case.description)
    print(f'Mode: {mode}')
    print('=' * 90)
    m = HybridMILP(case, mode, c_values, common_c, args)
    m.build()
    m.optimize()
    if m.model.SolCount:
        ok, msg = m.verify_solution()
        print(f'weight       : {m.model.ObjVal:.12f}')
        print(f'probability  : 2^(-{m.model.ObjVal:.12f})')
        print(f'published    : 2^(-{case.published_weight:.12f})')
        print(f'gain         : {case.published_weight - m.model.ObjVal:.12f} bits')
        print(f'first/later  : {m.first_layer_weight():.12f} + {m.later_weight():.12f}')
        print(f'verify       : {msg}')
        print('first-round transitions:')
        for i in range(16):
            tr = m.chosen_transition(0, i)
            if tr and tr['a'] != 0:
                print(f'  cell {i:2d}: c={tr["c"]:x}, a={tr["a"]:x}, b={tr["b"]:x}, cnt={tr["cnt"]}, w={tr["w"]:.12f}')
    else:
        print('No solution found.')
    return m


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--case', default='all', choices=['all'] + sorted(CASES.keys()))
    ap.add_argument('--threads', type=int, default=8)
    ap.add_argument('--time-limit', type=int, default=3600)
    ap.add_argument('--output', type=int, default=1)
    ap.add_argument('--skip-common-loop', action='store_true')
    ap.add_argument('--only-baseline', action='store_true')
    args = ap.parse_args()

    selected = list(CASES.values()) if args.case == 'all' else [CASES[args.case]]

    print('SKINNY-64 LGS remaining hybrid inner-c MILP')
    print('Included explicit SKINNY-64 trails: Table 12 TK2 upper/lower and Table 14 TK3.')
    print('First layer: inner-cDDT allowed depending on mode. Later rounds: ordinary DDT.')
    print('The same published X/Y support and round-tweakey differences are fixed.\n')

    rows = []
    trail_blocks = []
    for case in selected:
        modes = [
            ('ordinary_c1', [1], None),
        ]
        if not args.only_baseline:
            modes.extend([
                ('cellwise_nontrivial', list(range(2, 16)), None),
                ('cellwise_all', list(range(1, 16)), None),
            ])
            if not args.skip_common_loop:
                for c in range(2, 16):
                    modes.append((f'common_c_{c:x}', [c], c))

        for mode, cvals, common_c in modes:
            m = solve_one(case, mode, cvals, common_c, args)
            rows.append(m.summary_row())
            trail_blocks.append(m.trail_text())

    summary_file = 'skinny64_lgs_remaining_hybrid_summary.csv'
    with open(summary_file, 'w', newline='') as f:
        fieldnames = list(rows[0].keys()) if rows else []
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    trail_file = 'skinny64_lgs_remaining_hybrid_trails.txt'
    with open(trail_file, 'w') as f:
        f.write('\n'.join(trail_blocks))

    print('\n' + '=' * 90)
    print('Summary')
    print('=' * 90)
    for case in selected:
        case_rows = [r for r in rows if r['case'] == case.key and r['sol_count']]
        if not case_rows:
            print(f'{case.key}: no solution')
            continue
        best = min(case_rows, key=lambda r: float(r['objective_weight']))
        print(f'{case.key}: published={case.published_weight:.12f}, best={float(best["objective_weight"]):.12f}, '
              f'mode={best["mode"]}, gain={float(best["gain_vs_published"]):.12f}, verify={best["verify"]}')
    print(f'CSV written  : {summary_file}')
    print(f'Trails written: {trail_file}')


if __name__ == '__main__':
    main()
