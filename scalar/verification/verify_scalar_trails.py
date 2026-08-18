#!/usr/bin/env python3
"""Independent verifier for the scalar inner-c MILP experiments.

The verifier does not import Gurobi and does not solve a MILP. It reads
the saved solver outputs, reconstructs every printed trail for c=1,...,15,
and independently checks first-round IDDT multiplicities, later-round DDT
multiplicities, exact linear propagation, model nontriviality, solver
status, and the exact trail probability obtained from integer transition
multiplicities.

Expected layout:
    scalar/results/poly_13/<cipher>_r<rounds>/solver_output.txt

Typical use from the repository root:
    python3 scalar/verification/verify_scalar_trails.py --results scalar/results

The generated CSV files are written to --out-dir. No external Python
packages are required.
"""

from __future__ import annotations

import argparse
import ast
import csv
import math
import re
import sys
from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple


# =============================================================================
# 1. S-boxes exactly matching the experiment scripts
# =============================================================================

PRESENT_SBOX = [
    0xC, 0x5, 0x6, 0xB,
    0x9, 0x0, 0xA, 0xD,
    0x3, 0xE, 0xF, 0x8,
    0x4, 0x7, 0x1, 0x2,
]

GIFT_SBOX = [
    0x1, 0xA, 0x4, 0xC,
    0x6, 0xF, 0x3, 0x9,
    0x2, 0xD, 0xB, 0x7,
    0x5, 0x0, 0x8, 0xE,
]

RECTANGLE_SBOX = [
    0x6, 0x5, 0xC, 0xA,
    0x1, 0xE, 0x7, 0x9,
    0xB, 0x0, 0x3, 0xD,
    0x8, 0xF, 0x4, 0x2,
]

KLEIN_SBOX = [
    0x7, 0x4, 0xA, 0x9,
    0x1, 0xF, 0xB, 0x0,
    0xC, 0x3, 0x2, 0x6,
    0x8, 0xE, 0xD, 0x5,
]

SKINNY64_SBOX = [
    0xC, 0x6, 0x9, 0x0,
    0x1, 0xA, 0x2, 0xB,
    0x3, 0x8, 0x5, 0xD,
    0x4, 0xE, 0x7, 0xF,
]


# =============================================================================
# 2. Table arithmetic
# =============================================================================

def gf16_mul(a: int, b: int, poly: int) -> int:
    """GF(16) multiplication exactly as in the experiment scripts."""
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


def ddt_count(sbox: Sequence[int], a: int, b: int) -> int:
    return sum(1 for x in range(16) if (sbox[x ^ a] ^ sbox[x]) == b)


def iddt_count(sbox: Sequence[int], c: int, a: int, b: int, poly: int) -> int:
    return sum(
        1
        for x in range(16)
        if (sbox[gf16_mul(c, x, poly) ^ a] ^ sbox[x]) == b
    )


def verified_weight(active_count: int, multiplicity_product: int) -> float:
    if active_count == 0:
        return 0.0
    if multiplicity_product <= 0:
        return float("inf")
    return 4.0 * active_count - math.log2(multiplicity_product)


# =============================================================================
# 3. Cell/bit conversion helpers
# =============================================================================

def int_to_bits4(x: int) -> List[int]:
    return [(x >> (3 - i)) & 1 for i in range(4)]


def bits_to_int(bits: Sequence[int]) -> int:
    x = 0
    for b in bits:
        x = (x << 1) | int(b)
    return x


def contiguous_positions(ncells: int) -> List[List[int]]:
    return [[4 * i + k for k in range(4)] for i in range(ncells)]


def gift128_positions() -> List[List[int]]:
    # Exact grouping from gift128_*_inner_c_milp_a0.py
    return [[96 + j, 64 + j, 32 + j, j] for j in range(32)]


def rectangle_positions() -> List[List[int]]:
    # Exact grouping from rectangle_*_inner_c_milp_a0.py
    return [[48 + j, 32 + j, 16 + j, j] for j in range(16)]


def cells_to_flat(cells: Sequence[int], positions: Sequence[Sequence[int]]) -> List[int]:
    nbits = 4 * len(cells)
    out = [0] * nbits
    if len(positions) != len(cells):
        raise ValueError("cell/position length mismatch")
    for value, pos in zip(cells, positions):
        bits = int_to_bits4(value)
        for k, p in enumerate(pos):
            out[p] = bits[k]
    return out


def flat_to_cells(bits: Sequence[int], positions: Sequence[Sequence[int]]) -> List[int]:
    return [bits_to_int([bits[p] for p in pos]) for pos in positions]


def apply_bit_permutation(
    cells: Sequence[int],
    positions: Sequence[Sequence[int]],
    perm: Sequence[int],
) -> List[int]:
    flat = cells_to_flat(cells, positions)
    if len(flat) != len(perm):
        raise ValueError("permutation size mismatch")
    out = [flat[perm[j]] for j in range(len(perm))]
    return flat_to_cells(out, positions)


# =============================================================================
# 4. Cipher linear layers, copied independently from the experiment definitions
# =============================================================================

def build_present_perm() -> List[int]:
    P = [0] * 64
    for i in range(63):
        P[i] = (16 * i) % 63
    P[63] = 63
    perm = [0] * 64
    for i in range(64):
        perm[P[i]] = i
    return perm


_PRESENT_PERM = build_present_perm()


def present_linear(cells: Sequence[int]) -> List[int]:
    return apply_bit_permutation(cells, contiguous_positions(16), _PRESENT_PERM)


def gift64_forward(i: int) -> int:
    return (
        4 * (i // 16)
        + 16 * ((3 * ((i % 16) // 4) + (i % 4)) % 4)
        + (i % 4)
    )


def build_gift64_perm() -> List[int]:
    P = [gift64_forward(i) for i in range(64)]
    perm = [0] * 64
    for i in range(64):
        perm[P[i]] = i
    return perm


_GIFT64_PERM = build_gift64_perm()


def gift64_linear(cells: Sequence[int]) -> List[int]:
    return apply_bit_permutation(cells, contiguous_positions(16), _GIFT64_PERM)


_GIFT128_P_S0 = [
    0, 4, 8, 12, 16, 20, 24, 28,
    3, 7, 11, 15, 19, 23, 27, 31,
    2, 6, 10, 14, 18, 22, 26, 30,
    1, 5, 9, 13, 17, 21, 25, 29,
]
_GIFT128_P_S1 = [
    1, 5, 9, 13, 17, 21, 25, 29,
    0, 4, 8, 12, 16, 20, 24, 28,
    3, 7, 11, 15, 19, 23, 27, 31,
    2, 6, 10, 14, 18, 22, 26, 30,
]
_GIFT128_P_S2 = [
    2, 6, 10, 14, 18, 22, 26, 30,
    1, 5, 9, 13, 17, 21, 25, 29,
    0, 4, 8, 12, 16, 20, 24, 28,
    3, 7, 11, 15, 19, 23, 27, 31,
]
_GIFT128_P_S3 = [
    3, 7, 11, 15, 19, 23, 27, 31,
    2, 6, 10, 14, 18, 22, 26, 30,
    1, 5, 9, 13, 17, 21, 25, 29,
    0, 4, 8, 12, 16, 20, 24, 28,
]


def build_gift128_perm() -> List[int]:
    row_maps = [_GIFT128_P_S0, _GIFT128_P_S1, _GIFT128_P_S2, _GIFT128_P_S3]
    perm = [0] * 128
    for row in range(4):
        base = 32 * row
        for i in range(32):
            perm[base + row_maps[row][i]] = base + i
    return perm


_GIFT128_PERM = build_gift128_perm()


def gift128_linear(cells: Sequence[int]) -> List[int]:
    return apply_bit_permutation(cells, gift128_positions(), _GIFT128_PERM)


def rectangle_linear(cells: Sequence[int]) -> List[int]:
    positions = rectangle_positions()
    flat = cells_to_flat(cells, positions)
    rotations = [0, 1, 12, 13]
    out = [0] * 64
    for row in range(4):
        base = 16 * row
        rot = rotations[row]
        for out_pos in range(16):
            in_pos = (out_pos + rot) % 16
            out[base + out_pos] = flat[base + in_pos]
    return flat_to_cells(out, positions)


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


def klein_linear(cells: Sequence[int]) -> List[int]:
    if len(cells) != 16:
        raise ValueError("KLEIN expects 16 nibbles")
    nibbles = list(cells)
    nibbles = nibbles[4:] + nibbles[:4]
    bytes_in = [(nibbles[2 * j] << 4) | nibbles[2 * j + 1] for j in range(8)]
    bytes_out = klein_mixcolumn4(bytes_in[:4]) + klein_mixcolumn4(bytes_in[4:])
    out: List[int] = []
    for b in bytes_out:
        out.extend([(b >> 4) & 0xF, b & 0xF])
    return out


def rotr4(row: Sequence[int], r: int) -> List[int]:
    r %= 4
    row = list(row)
    return row[-r:] + row[:-r] if r else row[:]


def skinny64_linear(cells: Sequence[int]) -> List[int]:
    if len(cells) != 16:
        raise ValueError("SKINNY-64 expects 16 nibbles")
    state = [
        list(cells[0:4]),
        list(cells[4:8]),
        list(cells[8:12]),
        list(cells[12:16]),
    ]
    sr = [
        rotr4(state[0], 0),
        rotr4(state[1], 1),
        rotr4(state[2], 2),
        rotr4(state[3], 3),
    ]
    mc = [[0] * 4 for _ in range(4)]
    for c in range(4):
        a0, a1, a2, a3 = sr[0][c], sr[1][c], sr[2][c], sr[3][c]
        mc[0][c] = a0 ^ a2 ^ a3
        mc[1][c] = a0
        mc[2][c] = a1 ^ a2
        mc[3][c] = a0 ^ a2
    return mc[0] + mc[1] + mc[2] + mc[3]


@dataclass(frozen=True)
class CipherSpec:
    key: str
    display: str
    sbox: Tuple[int, ...]
    ncells: int
    linear: Callable[[Sequence[int]], List[int]]


SPECS: Dict[str, CipherSpec] = {
    "present": CipherSpec("present", "PRESENT", tuple(PRESENT_SBOX), 16, present_linear),
    "gift64": CipherSpec("gift64", "GIFT-64", tuple(GIFT_SBOX), 16, gift64_linear),
    "gift128": CipherSpec("gift128", "GIFT-128", tuple(GIFT_SBOX), 32, gift128_linear),
    "rectangle": CipherSpec("rectangle", "RECTANGLE", tuple(RECTANGLE_SBOX), 16, rectangle_linear),
    "klein": CipherSpec("klein", "KLEIN", tuple(KLEIN_SBOX), 16, klein_linear),
    "skinny64": CipherSpec("skinny64", "SKINNY-64", tuple(SKINNY64_SBOX), 16, skinny64_linear),
}


# =============================================================================
# 5. Reported manuscript values under 0x13
# =============================================================================

# Values reported in the manuscript (rounded to 10 decimals).
# The verifier itself does NOT use these to calculate anything; it merely reports
# Values reported in the manuscript, used only for a consistency check.
HEADLINE_0X13: Dict[Tuple[str, int], Tuple[float, float]] = {
    ("present", 2): (3.4150374993, 4.0),
    ("present", 3): (6.8300749986, 8.0),
    ("present", 4): (10.8300749986, 12.0),
    ("present", 5): (18.6601499971, 20.0),
    ("present", 6): (23.3561438102, 24.0),
    ("present", 7): (27.3561438102, 28.0),
    ("gift64", 2): (3.4150374993, 3.4150374993),
    ("gift64", 3): (7.0, 7.0),
    ("gift64", 4): (11.4150374993, 11.4150374993),
    ("gift64", 5): (16.4150374993, 17.0),
    ("gift128", 2): (3.4150374993, 3.4150374993),
    ("gift128", 3): (7.0, 7.0),
    ("gift128", 4): (11.4150374993, 11.4150374993),
    ("rectangle", 2): (4.0, 4.0),
    ("rectangle", 3): (6.6780719051, 7.0),
    ("rectangle", 5): (14.0, 14.0),
    ("klein", 2): (9.0342157153, 10.0),
    ("klein", 3): (17.0, 17.0),
    ("skinny64", 2): (3.4150374993, 4.0),
    ("skinny64", 3): (8.2451124978, 10.0),
    ("skinny64", 4): (14.2451124978, 16.0),
    ("skinny64", 5): (21.6601499971, 24.0),
}


# =============================================================================
# 6. Saved log parser
# =============================================================================

RESULT_DIR_RE = re.compile(
    r"^(present|gift64|gift128|rectangle|klein|skinny64)_r(\d+)$"
)

HEADER_RE = re.compile(r"Rounds\s*=\s*(\d+)\s*,\s*c\s*=\s*(\d+)")
ROUND_IN_RE = re.compile(r"Round\s+(\d+)\s+input cells\s*:\s*(\[[^\n]+\])")
ROUND_OUT_RE = re.compile(r"Round\s+(\d+)\s+output cells\s*:\s*(\[[^\n]+\])")
FINAL_RE = re.compile(r"Final state cells\s*:\s*(\[[^\n]+\])")
OBJ_RE = re.compile(r"Objective weight\s*:\s*([0-9.eE+\-]+)")
BEST_RE = re.compile(
    r"Best objective\s+([0-9.eE+\-]+),\s*best bound\s+([0-9.eE+\-]+),\s*gap\s+([0-9.eE+\-]+)%"
)


@dataclass
class ParsedTrail:
    c: int
    rounds: int
    X: List[List[int]]
    Y: List[List[int]]
    final: List[int]
    raw_objective: float
    solver_optimal: bool
    best_objective: Optional[float]
    best_bound: Optional[float]
    gap_percent: Optional[float]


def parse_list(text: str) -> List[int]:
    value = ast.literal_eval(text)
    if not isinstance(value, list) or not all(isinstance(x, int) for x in value):
        raise ValueError(f"not an integer list: {text!r}")
    return value


def parse_stdout(path: Path) -> List[ParsedTrail]:
    text = path.read_text(errors="replace")
    matches = list(HEADER_RE.finditer(text))
    trails: List[ParsedTrail] = []

    for idx, hm in enumerate(matches):
        start = hm.start()
        end = matches[idx + 1].start() if idx + 1 < len(matches) else len(text)
        block = text[start:end]

        if "=== Trail summary ===" not in block:
            continue

        rounds = int(hm.group(1))
        c = int(hm.group(2))

        Xin: Dict[int, List[int]] = {}
        Yout: Dict[int, List[int]] = {}

        for m in ROUND_IN_RE.finditer(block):
            Xin[int(m.group(1))] = parse_list(m.group(2))
        for m in ROUND_OUT_RE.finditer(block):
            Yout[int(m.group(1))] = parse_list(m.group(2))

        fm = FINAL_RE.search(block)
        om = OBJ_RE.search(block)
        if fm is None or om is None:
            continue

        if any(r not in Xin for r in range(rounds)) or any(r not in Yout for r in range(rounds)):
            continue

        X = [Xin[r] for r in range(rounds)]
        Y = [Yout[r] for r in range(rounds)]
        final = parse_list(fm.group(1))
        raw_obj = float(om.group(1))

        bm_all = list(BEST_RE.finditer(block))
        if bm_all:
            bm = bm_all[-1]
            best_obj = float(bm.group(1))
            best_bound = float(bm.group(2))
            gap = float(bm.group(3))
        else:
            best_obj = best_bound = gap = None

        solver_optimal = "Optimal solution found" in block

        trails.append(
            ParsedTrail(
                c=c,
                rounds=rounds,
                X=X,
                Y=Y,
                final=final,
                raw_objective=raw_obj,
                solver_optimal=solver_optimal,
                best_objective=best_obj,
                best_bound=best_bound,
                gap_percent=gap,
            )
        )

    return trails


# =============================================================================
# 7. Independent verification of one trail
# =============================================================================

@dataclass
class VerifiedTrail:
    cipher: str
    rounds: int
    poly: int
    c: int
    raw_objective: float
    verified_weight: float
    active_sboxes: int
    multiplicity_product: int
    probability: Fraction
    first_active: int
    first_product: int
    first_weight: float
    later_active: int
    later_product: int
    later_weight: float
    a0_cells: Tuple[int, ...]
    transition_ok: bool
    linear_ok: bool
    final_nonzero: bool
    entry_nontrivial: bool
    solver_optimal: bool
    gap_percent: Optional[float]
    objective_class: str
    objective_delta: float
    verdict: str
    details: str


def compare_objective(raw: float, verified: float) -> Tuple[str, float]:
    delta = raw - verified
    ad = abs(delta)
    if ad <= 1e-9:
        return "MATCH", delta
    if ad <= 1e-4:
        return "NUMERIC", delta
    return "MISMATCH", delta


def verify_trail(
    spec: CipherSpec,
    rounds: int,
    poly: int,
    tr: ParsedTrail,
) -> VerifiedTrail:
    errors: List[str] = []

    expected_n = spec.ncells
    for r in range(rounds):
        if len(tr.X[r]) != expected_n:
            errors.append(f"R{r} X has {len(tr.X[r])} cells, expected {expected_n}")
        if len(tr.Y[r]) != expected_n:
            errors.append(f"R{r} Y has {len(tr.Y[r])} cells, expected {expected_n}")
    if len(tr.final) != expected_n:
        errors.append(f"final has {len(tr.final)} cells, expected {expected_n}")

    if errors:
        return VerifiedTrail(
            spec.key, rounds, poly, tr.c, tr.raw_objective, float("nan"),
            0, 0, Fraction(0, 1), 0, 0, float("nan"), 0, 0, float("nan"),
            tuple(), False, False, False, False, tr.solver_optimal, tr.gap_percent,
            "MISMATCH", float("nan"), "FAIL", "; ".join(errors)
        )

    # First layer: dummy (0,0) or active b != 0 with a unrestricted.
    first_active = 0
    first_product = 1
    transition_ok = True
    a0_cells: List[int] = []

    for i, (a, b) in enumerate(zip(tr.X[0], tr.Y[0])):
        if a == 0 and b == 0:
            # Artificial zero-weight dummy in the model; do not use IDDT(0,0).
            continue

        if b == 0:
            transition_ok = False
            errors.append(f"R0 cell {i}: non-dummy transition has b=0 (a={a:x})")
            continue

        cnt = iddt_count(spec.sbox, tr.c, a, b, poly)
        if cnt <= 0:
            transition_ok = False
            errors.append(f"R0 cell {i}: IDDT count 0 for c={tr.c:x}, a={a:x}, b={b:x}")
            continue

        first_active += 1
        first_product *= cnt
        if a == 0:
            a0_cells.append(i)

    # Later ordinary layers.
    later_active = 0
    later_product = 1

    for r in range(1, rounds):
        for i, (a, b) in enumerate(zip(tr.X[r], tr.Y[r])):
            cnt = ddt_count(spec.sbox, a, b)
            if cnt <= 0:
                transition_ok = False
                errors.append(f"R{r} cell {i}: DDT count 0 for a={a:x}, b={b:x}")
                continue
            if a != 0 or b != 0:
                later_active += 1
                later_product *= cnt

    first_w = verified_weight(first_active, first_product)
    later_w = verified_weight(later_active, later_product)
    active_total = first_active + later_active
    product_total = first_product * later_product
    total_w = verified_weight(active_total, product_total)
    probability = Fraction(product_total, 16 ** active_total) if active_total else Fraction(1, 1)

    # Exact linear propagation, including the final state after the last linear layer.
    linear_ok = True
    for r in range(rounds):
        predicted = spec.linear(tr.Y[r])
        target = tr.X[r + 1] if r + 1 < rounds else tr.final
        if predicted != target:
            linear_ok = False
            errors.append(
                f"linear R{r}: predicted {predicted}, expected {target}"
            )

    # Nontriviality as used by the expanded code/model.
    entry_nontrivial = any(b != 0 for b in tr.Y[0])
    final_nonzero = any(x != 0 for x in tr.final)
    if not entry_nontrivial:
        errors.append("round-0 output/activity is all zero")
    if not final_nonzero:
        errors.append("final state is all zero")

    obj_class, obj_delta = compare_objective(tr.raw_objective, total_w)
    if obj_class == "MISMATCH":
        errors.append(
            f"raw objective {tr.raw_objective:.12f} differs from verified weight {total_w:.12f}"
        )

    if not tr.solver_optimal:
        errors.append("saved block does not contain 'Optimal solution found'")

    valid = (
        transition_ok
        and linear_ok
        and entry_nontrivial
        and final_nonzero
        and tr.solver_optimal
        and obj_class != "MISMATCH"
    )

    return VerifiedTrail(
        cipher=spec.key,
        rounds=rounds,
        poly=poly,
        c=tr.c,
        raw_objective=tr.raw_objective,
        verified_weight=total_w,
        active_sboxes=active_total,
        multiplicity_product=product_total,
        probability=probability,
        first_active=first_active,
        first_product=first_product,
        first_weight=first_w,
        later_active=later_active,
        later_product=later_product,
        later_weight=later_w,
        a0_cells=tuple(a0_cells),
        transition_ok=transition_ok,
        linear_ok=linear_ok,
        final_nonzero=final_nonzero,
        entry_nontrivial=entry_nontrivial,
        solver_optimal=tr.solver_optimal,
        gap_percent=tr.gap_percent,
        objective_class=obj_class,
        objective_delta=obj_delta,
        verdict="ALL VERIFIED" if valid else "FAIL",
        details=" | ".join(errors) if errors else "-",
    )


# =============================================================================
# 8. Result discovery and summary construction
# =============================================================================

@dataclass
class Instance:
    cipher: str
    rounds: int
    poly: int
    result_dir: Path
    stdout: Path


def discover_instances(results: Path, selected_poly: Optional[int]) -> List[Instance]:
    found: List[Instance] = []
    if not results.exists():
        raise FileNotFoundError(f"results directory not found: {results}")

    for pdir in sorted(results.glob("poly_*")):
        if not pdir.is_dir():
            continue
        try:
            poly = int(pdir.name.split("_", 1)[1], 16)
        except (IndexError, ValueError):
            continue
        if selected_poly is not None and poly != selected_poly:
            continue
        for d in sorted(pdir.iterdir()):
            if not d.is_dir():
                continue
            m = RESULT_DIR_RE.match(d.name)
            if not m:
                continue
            cipher = m.group(1)
            rounds = int(m.group(2))
            stdout = d / "solver_output.txt"
            if stdout.exists():
                found.append(Instance(cipher, rounds, poly, d, stdout))

    return found

def best_verified(trails: Sequence[VerifiedTrail]) -> Tuple[Optional[VerifiedTrail], List[int]]:
    good = [t for t in trails if t.verdict == "ALL VERIFIED"]
    if not good:
        return None, []
    # Probability comparison is exact because Fraction uses integer multiplicities.
    pbest = max(t.probability for t in good)
    tied = [t for t in good if t.probability == pbest]
    # Prefer the smallest c only for deterministic display; report all ties separately.
    tied.sort(key=lambda t: t.c)
    return tied[0], [t.c for t in tied]


def c1_verified(trails: Sequence[VerifiedTrail]) -> Optional[VerifiedTrail]:
    for t in trails:
        if t.c == 1 and t.verdict == "ALL VERIFIED":
            return t
    return None


def float_match(a: Optional[float], b: float, tol: float = 5e-10) -> bool:
    if a is None or math.isnan(a):
        return False
    return abs(a - b) <= tol


REPO_ROOT = Path(__file__).resolve().parents[2]

def display_path(path: Path) -> str:
    """Return a repository-relative path when possible."""
    try:
        return str(path.resolve().relative_to(REPO_ROOT))
    except ValueError:
        return path.name


def trail_row(v: VerifiedTrail, spec: CipherSpec, source: Path) -> Dict[str, object]:
    return {
        "cipher": spec.display,
        "rounds": v.rounds,
        "poly": f"0x{v.poly:x}",
        "c": f"0x{v.c:x}",
        "raw_objective": f"{v.raw_objective:.15f}",
        "verified_weight": f"{v.verified_weight:.15f}",
        "objective_delta": f"{v.objective_delta:.3e}",
        "objective_class": v.objective_class,
        "first_active": v.first_active,
        "first_multiplicity_product": v.first_product,
        "first_weight": f"{v.first_weight:.15f}",
        "later_active": v.later_active,
        "later_multiplicity_product": v.later_product,
        "later_weight": f"{v.later_weight:.15f}",
        "active_sboxes_total": v.active_sboxes,
        "multiplicity_product_total": v.multiplicity_product,
        "probability_num": v.probability.numerator,
        "probability_den": v.probability.denominator,
        "a0_bnonzero_cells": ",".join(map(str, v.a0_cells)) if v.a0_cells else "-",
        "transition_check": "OK" if v.transition_ok else "FAIL",
        "linear_check": "OK" if v.linear_ok else "FAIL",
        "entry_nontrivial": "OK" if v.entry_nontrivial else "FAIL",
        "final_nonzero": "OK" if v.final_nonzero else "FAIL",
        "solver_optimal": "YES" if v.solver_optimal else "NO",
        "solver_gap_percent": "" if v.gap_percent is None else f"{v.gap_percent:.8g}",
        "verdict": v.verdict,
        "details": v.details,
        "source_stdout": display_path(source),
    }


# =============================================================================
# 9. Self-tests
# =============================================================================

def self_test() -> None:
    # Basic permutations must be bijections.
    assert sorted(_PRESENT_PERM) == list(range(64))
    assert sorted(_GIFT64_PERM) == list(range(64))
    assert sorted(_GIFT128_PERM) == list(range(128))

    # Cell/flat conversion round trips for every layout.
    for positions, ncells in [
        (contiguous_positions(16), 16),
        (gift128_positions(), 32),
        (rectangle_positions(), 16),
    ]:
        cells = [(7 * i + 3) & 0xF for i in range(ncells)]
        assert flat_to_cells(cells_to_flat(cells, positions), positions) == cells

    # Linear maps preserve all-zero and expected state lengths.
    for spec in SPECS.values():
        z = [0] * spec.ncells
        assert spec.linear(z) == z
        test = [(5 * i + 1) & 0xF for i in range(spec.ncells)]
        assert len(spec.linear(test)) == spec.ncells

    # DDT c=1 identity: IDDT^(1) equals ordinary DDT for every supported S-box.
    for spec in SPECS.values():
        for a in range(16):
            for b in range(16):
                assert iddt_count(spec.sbox, 1, a, b, 0x13) == ddt_count(spec.sbox, a, b)


# =============================================================================
# 10. Main
# =============================================================================

def main() -> int:
    ap = argparse.ArgumentParser(description="Independent verifier for scalar inner-c MILP trails")
    ap.add_argument(
        "--results",
        type=Path,
        default=Path("scalar/results"),
        help="root containing poly_*/<cipher>_r<rounds>/solver_output.txt",
    )
    ap.add_argument(
        "--poly",
        default=None,
        help="optional polynomial filter, e.g. 0x13",
    )
    ap.add_argument(
        "--out-dir",
        type=Path,
        default=None,
        help="output directory (default: scalar/verification/generated)",
    )
    ap.add_argument(
        "--headline-only",
        action="store_true",
        help="only process the 22 default-0x13 instances appearing in revised Table 5",
    )
    args = ap.parse_args()

    self_test()

    selected_poly = int(args.poly, 0) if args.poly else None
    if args.headline_only:
        if selected_poly is not None and selected_poly != 0x13:
            ap.error("--headline-only is defined for polynomial 0x13")
        selected_poly = 0x13

    results = args.results.expanduser().resolve()
    default_out = Path(__file__).resolve().parent / "generated"
    out_dir = (args.out_dir or default_out).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    instances = discover_instances(results, selected_poly)
    if args.headline_only:
        instances = [i for i in instances if (i.cipher, i.rounds) in HEADLINE_0X13]

    if not instances:
        print(f"No scalar result directories found under: {results}", file=sys.stderr)
        print("Expected names like poly_13/present_r2/solver_output.txt", file=sys.stderr)
        return 2

    all_rows: List[Dict[str, object]] = []
    summaries: List[Dict[str, object]] = []
    headline_rows: List[Dict[str, object]] = []

    total_trails = 0
    total_verified = 0

    print()
    print("Independent scalar inner-c verification")
    print("=" * 152)
    print(
        f"{'Cipher':11} {'R':>2} {'Poly':>5} {'Parsed':>6} {'Verified':>8} "
        f"{'Best c':>10} {'Best verified':>16} {'c=1 verified':>16} "
        f"{'a=0 used':>10} {'Reported 0x13':>13}"
    )
    print("-" * 152)

    for inst in instances:
        spec = SPECS[inst.cipher]
        parsed = parse_stdout(inst.stdout)
        # Defensive: only accept blocks whose declared round count matches directory name.
        parsed = [p for p in parsed if p.rounds == inst.rounds]

        verified: List[VerifiedTrail] = []
        for p in parsed:
            v = verify_trail(spec, inst.rounds, inst.poly, p)
            verified.append(v)
            all_rows.append(trail_row(v, spec, inst.stdout))

        total_trails += len(verified)
        n_ok = sum(v.verdict == "ALL VERIFIED" for v in verified)
        total_verified += n_ok

        best, tied_cs = best_verified(verified)
        base = c1_verified(verified)

        a0_best = "-"
        if best is not None and best.a0_cells:
            a0_best = ",".join(map(str, best.a0_cells))

        expected = HEADLINE_0X13.get((inst.cipher, inst.rounds)) if inst.poly == 0x13 else None
        if expected is None:
            reported_status = "n/a"
        elif best is None or base is None:
            reported_status = "FAIL"
        else:
            reported_status = (
                "MATCH"
                if float_match(best.verified_weight, expected[0])
                and float_match(base.verified_weight, expected[1])
                else "DIFF"
            )

        best_c_text = "-" if best is None else "/".join(f"{c:x}" for c in tied_cs)
        best_w_text = "-" if best is None else f"{best.verified_weight:.12f}"
        base_w_text = "-" if base is None else f"{base.verified_weight:.12f}"

        print(
            f"{spec.display:11} {inst.rounds:2d} 0x{inst.poly:02x} {len(verified):6d} {n_ok:8d} "
            f"{best_c_text:>10} {best_w_text:>16} {base_w_text:>16} "
            f"{a0_best:>10} {reported_status:>11}"
        )

        summary = {
            "cipher": spec.display,
            "rounds": inst.rounds,
            "poly": f"0x{inst.poly:x}",
            "parsed_c_trails": len(verified),
            "verified_c_trails": n_ok,
            "all_15_c_present": "YES" if len(verified) == 15 else "NO",
            "best_c_all_ties": best_c_text,
            "best_verified_weight": "" if best is None else f"{best.verified_weight:.15f}",
            "best_raw_objective": "" if best is None else f"{best.raw_objective:.15f}",
            "best_first_weight": "" if best is None else f"{best.first_weight:.15f}",
            "best_later_weight": "" if best is None else f"{best.later_weight:.15f}",
            "best_a0_bnonzero_cells": a0_best,
            "c1_verified_weight": "" if base is None else f"{base.verified_weight:.15f}",
            "c1_raw_objective": "" if base is None else f"{base.raw_objective:.15f}",
            "reported_0x13_check": reported_status,
            "instance_verdict": "ALL VERIFIED" if len(verified) == 15 and n_ok == 15 else "INCOMPLETE/FAIL",
            "source_stdout": display_path(inst.stdout),
        }
        summaries.append(summary)

        if expected is not None:
            headline_rows.append(
                {
                    "cipher": spec.display,
                    "rounds": inst.rounds,
                    "expected_best_weight": f"{expected[0]:.10f}",
                    "verified_best_weight": "" if best is None else f"{best.verified_weight:.15f}",
                    "best_c_all_ties": best_c_text,
                    "expected_c1_weight": f"{expected[1]:.10f}",
                    "verified_c1_weight": "" if base is None else f"{base.verified_weight:.15f}",
                    "best_uses_a0_bnonzero": "YES" if best is not None and best.a0_cells else "NO",
                    "best_a0_cells": a0_best,
                    "reported_match": reported_status,
                    "all_15_c_verified": "YES" if len(verified) == 15 and n_ok == 15 else "NO",
                }
            )

    print("-" * 152)
    print(f"Per-c trails independently verified: {total_verified}/{total_trails}")

    # CSV 1: every c trail.
    all_csv = out_dir / "scalar_all_trails_verification.csv"
    if all_rows:
        with all_csv.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
            w.writeheader()
            w.writerows(all_rows)

    # CSV 2: one row per cipher/round/poly instance.
    summary_csv = out_dir / "scalar_best_verified_summary.csv"
    if summaries:
        with summary_csv.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(summaries[0].keys()))
            w.writeheader()
            w.writerows(summaries)

    # CSV 3: headline manuscript-value audit.
    headline_csv = out_dir / "scalar_headline_summary.csv"
    if headline_rows:
        headline_rows.sort(key=lambda r: (r["cipher"], int(r["rounds"])))
        with headline_csv.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(headline_rows[0].keys()))
            w.writeheader()
            w.writerows(headline_rows)

    print(f"All-trails CSV : {all_csv}")
    print(f"Best-summary CSV: {summary_csv}")
    if headline_rows:
        print(f"Headline CSV   : {headline_csv}")

    # Strong exit criterion for headline-only verification.
    if args.headline_only:
        expected_count = len(HEADLINE_0X13)
        got = {(r["cipher"], int(r["rounds"])) for r in headline_rows}
        # Convert expected keys to display names.
        expected_display = {(SPECS[c].display, r) for (c, r) in HEADLINE_0X13}
        all_match = (
            len(headline_rows) == expected_count
            and got == expected_display
            and all(r["reported_match"] == "MATCH" for r in headline_rows)
            and all(r["all_15_c_verified"] == "YES" for r in headline_rows)
        )
        print()
        print(f"Headline instances found: {len(headline_rows)}/{expected_count}")
        print("Final headline verdict:", "ALL VERIFIED" if all_match else "INCOMPLETE/FAIL")
        return 0 if all_match else 1

    # General mode: fail only if a parsed trail failed; directories with missing expected results are highlighted.
    any_fail = any(r["verdict"] != "ALL VERIFIED" for r in all_rows)
    return 1 if any_fail else 0


if __name__ == "__main__":
    raise SystemExit(main())
