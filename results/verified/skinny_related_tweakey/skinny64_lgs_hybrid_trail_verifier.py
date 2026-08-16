#!/usr/bin/env python3
"""
Independent verifier for the Liu--Ghosh--Song Table-14 SKINNY-64 TK3
hybrid inner-c related-tweakey trails.

This script does NOT use Gurobi.  It verifies already found trails by checking:

  1. support pattern of every X_r and Y_r against the Table-14 support;
  2. S-box transition counts:
       - round 1 uses cDDT_c[a,b] cell-wise;
       - rounds 2..11 use ordinary DDT[a,b];
  3. deterministic related-tweakey propagation:
       X_r --SubCells--> Y_r --ART(Delta RTK_r)--> Z_r --SR--> W_r --MC--> X_{r+1};
  4. total trail weight and probability exponent.

The included trails are taken from the solver output:
  - ordinary baseline: weight 20;
  - cell-wise nontrivial: weight 19.660149997115;
  - cell-wise all-c allowed: weight 19.245112497837.

Output files:
  skinny64_lgs_hybrid_verified_summary.csv
  skinny64_lgs_hybrid_verified_transitions.csv
"""

import csv
import math
import os
from typing import Dict, List, Tuple

# ---------------------------------------------------------------------------
# SKINNY-64 S-box and arithmetic for inner-cDDT over GF(16), poly x^4+x+1
# ---------------------------------------------------------------------------

SBOX = [0xC, 0x6, 0x9, 0x0, 0x1, 0xA, 0x2, 0xB,
        0x3, 0x8, 0x5, 0xD, 0x4, 0xE, 0x7, 0xF]

TOTAL_ROUNDS = 11


def gf16_mul(a: int, b: int, poly: int = None) -> int:
    if poly is None:
        poly = int(os.environ.get("INNER_C_POLY", "0x13"), 0)
    """Multiply in GF(16)=F2[x]/(x^4+x+1), encoded by poly 0x13."""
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


def ddt_count(a: int, b: int) -> int:
    return sum(1 for x in range(16) if (SBOX[x ^ a] ^ SBOX[x]) == b)


def cddt_count(c: int, a: int, b: int) -> int:
    return sum(1 for x in range(16) if (SBOX[gf16_mul(c, x) ^ a] ^ SBOX[x]) == b)


def wt_from_count(cnt: int) -> float:
    if cnt <= 0:
        return float("inf")
    return 4.0 - math.log2(cnt)

# ---------------------------------------------------------------------------
# State utilities and SKINNY linear layer
# ---------------------------------------------------------------------------


def A(s: str) -> List[int]:
    return [int(x, 16) for x in s.replace(',', ' ').split()]


def H(s: str) -> List[int]:
    s = s.strip().replace(' ', '').replace(',', '').lower()
    assert len(s) == 16, f"state hex must have 16 nibbles, got {s!r}"
    return [int(ch, 16) for ch in s]


def state_hex(x: List[int]) -> str:
    return ''.join(f'{v:x}' for v in x)


def support(x: List[int]) -> List[int]:
    return [1 if v else 0 for v in x]


def rotr4(row: List[int], r: int) -> List[int]:
    r %= 4
    return row[-r:] + row[:-r] if r else row[:]


def add_round_tweakey(y: List[int], rtk8: List[int]) -> List[int]:
    """ART difference: RTK is added only to first two rows, cells 0..7."""
    z = y[:]
    for i in range(8):
        z[i] ^= rtk8[i]
    return z


def shift_rows(z: List[int]) -> List[int]:
    rows = [z[0:4], z[4:8], z[8:12], z[12:16]]
    return rotr4(rows[0], 0) + rotr4(rows[1], 1) + rotr4(rows[2], 2) + rotr4(rows[3], 3)


def mix_columns(s: List[int]) -> List[int]:
    """SKINNY MixColumns used in the solver.

    For each column (a0,a1,a2,a3):
      y0 = a0 ^ a2 ^ a3
      y1 = a0
      y2 = a1 ^ a2
      y3 = a0 ^ a2
    """
    out = [0] * 16
    for c in range(4):
        a0, a1, a2, a3 = s[c], s[4+c], s[8+c], s[12+c]
        out[c]      = a0 ^ a2 ^ a3
        out[4+c]    = a0
        out[8+c]    = a1 ^ a2
        out[12+c]   = a0 ^ a2
    return out


def linear_after_sbox(y: List[int], rtk8: List[int]) -> List[int]:
    z = add_round_tweakey(y, rtk8)
    w = shift_rows(z)
    return mix_columns(w)

# ---------------------------------------------------------------------------
# Liu--Ghosh--Song Table-14 supports and RTK differences.
# These are the same hard-coded data used in the MILP search file.
# ---------------------------------------------------------------------------

TABLE14_X_SUPPORT_STATES = [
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
]

TABLE14_Y_SUPPORT_STATES = [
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
]

TABLE14_RTK = [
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

# ---------------------------------------------------------------------------
# Trails from the solver output.
# X has 12 states: X_1,...,X_11,Final X.
# Y has 11 states: Y_1,...,Y_11.
# first_c has 16 entries; only active first-round cells matter.
# ---------------------------------------------------------------------------

TRAILS: Dict[str, Dict] = {
    'ordinary_baseline': {
        'description': 'ordinary Table-14 baseline, all first-round c=1',
        'first_c': [1] * 16,
        'expected_weight': 20.0,
        'X': [
            H('0200100000010010'), H('0000000000000b00'), H('1000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000080000'), H('0400000004000400'), H('2202020000520202'),
        ],
        'Y': [
            H('0500b000000b00b0'), H('0000000000000100'), H('8000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000040000'), H('0200000002000200'),
        ],
    },
    'cellwise_nontrivial': {
        'description': 'cell-wise first-round c_i forced nontrivial',
        'first_c': [1, 0xE, 1, 1, 0x4, 1, 1, 1, 1, 1, 1, 0x4, 1, 1, 0x4, 1],
        'expected_weight': 19.660149997115,
        'X': [
            H('0100400000040040'), H('0000000000000a00'), H('6000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000080000'), H('0400000004000400'), H('2202020000520202'),
        ],
        'Y': [
            H('0500a000000a00a0'), H('0000000000000600'), H('8000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000040000'), H('0200000002000200'),
        ],
    },
    'cellwise_all': {
        'description': 'cell-wise first-round c_i in {1,...,15}; best found improvement',
        'first_c': [1, 0x1, 1, 1, 0xD, 1, 1, 1, 1, 1, 1, 0xD, 1, 1, 0xD, 1],
        'expected_weight': 19.245112497837,
        'X': [
            H('0200100000010010'), H('0000000000000a00'), H('6000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000080000'), H('0400000004000400'), H('2202020000520202'),
        ],
        'Y': [
            H('0500a000000a00a0'), H('0000000000000600'), H('8000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000000000'), H('0000000000000000'), H('0000000000000000'),
            H('0000000000040000'), H('0200000002000200'),
        ],
    },
}

# ---------------------------------------------------------------------------
# Verification core
# ---------------------------------------------------------------------------


def verify_support(name: str, X: List[List[int]], Y: List[List[int]]) -> List[str]:
    errors = []
    for r in range(TOTAL_ROUNDS):
        if support(X[r]) != support(TABLE14_X_SUPPORT_STATES[r]):
            errors.append(f'{name}: X support mismatch at round {r+1}')
        if support(Y[r]) != support(TABLE14_Y_SUPPORT_STATES[r]):
            errors.append(f'{name}: Y support mismatch at round {r+1}')
    return errors


def verify_linear(name: str, X: List[List[int]], Y: List[List[int]]) -> List[str]:
    errors = []
    for r in range(TOTAL_ROUNDS):
        computed = linear_after_sbox(Y[r], TABLE14_RTK[r])
        if computed != X[r+1]:
            errors.append(
                f'{name}: linear mismatch after round {r+1}: computed {state_hex(computed)}, expected {state_hex(X[r+1])}'
            )
    return errors


def verify_sbox_and_weights(name: str, trail: Dict) -> Tuple[List[str], List[Dict], float, float, float]:
    errors = []
    rows = []
    first_weight = 0.0
    later_weight = 0.0
    X = trail['X']
    Y = trail['Y']
    first_c = trail['first_c']

    for r in range(TOTAL_ROUNDS):
        for cell in range(16):
            a = X[r][cell]
            b = Y[r][cell]
            if r == 0:
                c = first_c[cell]
                # Inactive first-round cells must be 0 -> 0.  We set count 16 and weight 0.
                if a == 0 and b == 0:
                    cnt = 16
                    w = 0.0
                else:
                    cnt = cddt_count(c, a, b)
                    w = wt_from_count(cnt)
                if cnt <= 0:
                    errors.append(f'{name}: impossible first cDDT transition r=1 cell={cell}, c={c:x}, a={a:x}, b={b:x}')
                first_weight += w
            else:
                c = 1
                cnt = ddt_count(a, b)
                if cnt <= 0:
                    errors.append(f'{name}: impossible DDT transition r={r+1} cell={cell}, a={a:x}, b={b:x}')
                w = wt_from_count(cnt) if not (a == 0 and b == 0) else 0.0
                later_weight += w

            if a == 0 and b != 0:
                errors.append(f'{name}: zero input to nonzero output at r={r+1} cell={cell}')
            if a != 0 and b == 0 and cnt != 0:
                # For a permutation S-box this should not happen for XOR DDT, but keep visible.
                pass

            if a != 0 or b != 0:
                rows.append({
                    'trail': name,
                    'round': r + 1,
                    'cell': cell,
                    'mode': 'cDDT' if r == 0 else 'DDT',
                    'c': f'{c:x}',
                    'a': f'{a:x}',
                    'b': f'{b:x}',
                    'count': cnt,
                    'weight': f'{w:.12f}',
                })

    total_weight = first_weight + later_weight
    return errors, rows, first_weight, later_weight, total_weight


def verify_all():
    summary_rows = []
    transition_rows = []
    all_ok = True

    print('SKINNY-64 LGS Table-14 hybrid trail verifier')
    print('=' * 78)

    ordinary_weight = None
    for name, trail in TRAILS.items():
        X = trail['X']
        Y = trail['Y']
        errors = []
        errors += verify_support(name, X, Y)
        errors += verify_linear(name, X, Y)
        e2, trans, first_w, later_w, total_w = verify_sbox_and_weights(name, trail)
        errors += e2
        transition_rows.extend(trans)

        expected = trail['expected_weight']
        diff = abs(total_w - expected)
        if diff > 1e-9:
            errors.append(f'{name}: total weight {total_w:.12f} != expected {expected:.12f}')

        if name == 'ordinary_baseline':
            ordinary_weight = total_w
            gain = 0.0
            factor = 1.0
        else:
            gain = (ordinary_weight - total_w) if ordinary_weight is not None else float('nan')
            factor = 2.0 ** gain

        ok = not errors
        all_ok = all_ok and ok

        print(f'\n{name}')
        print('-' * 78)
        print(f'description         : {trail["description"]}')
        print(f'support check       : {"OK" if not verify_support(name, X, Y) else "FAIL"}')
        print(f'linear check        : {"OK" if not verify_linear(name, X, Y) else "FAIL"}')
        print(f'sbox count check    : {"OK" if not e2 else "FAIL"}')
        print(f'first-layer weight  : {first_w:.12f}')
        print(f'later-round weight  : {later_w:.12f}')
        print(f'total weight        : {total_w:.12f}')
        print(f'probability         : 2^(-{total_w:.12f})')
        if name != 'ordinary_baseline':
            print(f'gain over ordinary  : {gain:.12f} bits')
            print(f'probability factor  : {factor:.12f} x')
        print(f'final state         : {state_hex(X[-1])}')

        if errors:
            print('ERRORS:')
            for err in errors:
                print('  -', err)

        summary_rows.append({
            'trail': name,
            'description': trail['description'],
            'first_layer_weight': f'{first_w:.12f}',
            'later_round_weight': f'{later_w:.12f}',
            'total_weight': f'{total_w:.12f}',
            'probability': f'2^-{total_w:.12f}',
            'gain_over_ordinary_bits': f'{gain:.12f}',
            'probability_factor': f'{factor:.12f}',
            'final_state': state_hex(X[-1]),
            'verified': 'YES' if ok else 'NO',
        })

    with open('skinny64_lgs_hybrid_verified_summary.csv', 'w', newline='') as f:
        fieldnames = list(summary_rows[0].keys())
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(summary_rows)

    with open('skinny64_lgs_hybrid_verified_transitions.csv', 'w', newline='') as f:
        fieldnames = ['trail', 'round', 'cell', 'mode', 'c', 'a', 'b', 'count', 'weight']
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(transition_rows)

    print('\n' + '=' * 78)
    print('Final verdict:', 'ALL VERIFIED' if all_ok else 'SOME CHECKS FAILED')
    print('CSV written  : skinny64_lgs_hybrid_verified_summary.csv')
    print('CSV written  : skinny64_lgs_hybrid_verified_transitions.csv')


if __name__ == '__main__':
    verify_all()
