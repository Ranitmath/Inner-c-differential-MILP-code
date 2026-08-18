#!/usr/bin/env python3
"""
Independent verifier for all 9 fixed-support SKINNY-64 related-tweakey results.

It verifies the BEST trail for each:
    3 polynomials x 3 cases = 9 entries

Polynomials:
    0x13, 0x19, 0x1f

Cases:
    table12_tk2_upper8
    table12_tk2_lower9
    table14_tk3_11

The verifier DOES NOT import gurobipy and DOES NOT solve any MILP.

Inputs expected in the same directory:
    skinny64_related_tweakey_milp.py
    results/
        poly_13/
            trail_summary.csv
            trails.txt
        poly_19/...
        poly_1f/...

Checks:
  1. extracts the published support/RTK data from the solver SOURCE via Python AST
     (the solver module is not imported or executed);
  2. reads the solver summary and selects the best mode for each case;
  3. parses the corresponding saved trail;
  4. checks X/Y support round by round;
  5. checks every first-round inner-cDDT multiplicity;
  6. checks every later-round ordinary DDT multiplicity;
  7. checks the full SKINNY related-tweakey recurrence
         Z_r = Y_r XOR DeltaTK_r
         X_{r+1} = MC(SR(Z_r));
  8. checks the final state after the last linear layer;
  9. recomputes the total weight from integer multiplicities;
 10. compares the independently recomputed weight with the saved objective.

Outputs:
    generated/related_tweakey_independent_verification.csv
"""

from __future__ import annotations

import ast
import csv
import math
import re
import sys
from pathlib import Path
from typing import Dict, List, Tuple


ROOT = Path(__file__).resolve().parent
SOLVER_SOURCE = ROOT / "skinny64_related_tweakey_milp.py"
RESULTS_ROOT = ROOT / "results"

POLYS = {
    "0x13": 0x13,
    "0x19": 0x19,
    "0x1f": 0x1F,
}

CASE_NAMES = [
    "table12_tk2_upper8",
    "table12_tk2_lower9",
    "table14_tk3_11",
]

SBOX = [
    0xC, 0x6, 0x9, 0x0,
    0x1, 0xA, 0x2, 0xB,
    0x3, 0x8, 0x5, 0xD,
    0x4, 0xE, 0x7, 0xF,
]


# ---------------------------------------------------------------------------
# Basic helpers
# ---------------------------------------------------------------------------

def A(s: str) -> List[int]:
    vals = [int(x, 16) for x in s.replace(",", " ").split()]
    return vals


def H(s: str) -> List[int]:
    s = s.strip().replace(" ", "").replace(",", "").lower()
    if len(s) != 16:
        raise ValueError(f"Expected 16 nibbles, got {s!r}")
    return [int(ch, 16) for ch in s]


def state_hex(x: List[int]) -> str:
    return "".join(f"{v:x}" for v in x)


def support(x: List[int]) -> List[int]:
    return [1 if v else 0 for v in x]


def gf16_mul(a: int, b: int, poly: int) -> int:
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
    return sum(
        1 for x in range(16)
        if (SBOX[x ^ a] ^ SBOX[x]) == b
    )


def cddt_count(c: int, a: int, b: int, poly: int) -> int:
    return sum(
        1 for x in range(16)
        if (SBOX[gf16_mul(c, x, poly) ^ a] ^ SBOX[x]) == b
    )


def wt(cnt: int) -> float:
    if cnt <= 0:
        return float("inf")
    return 4.0 - math.log2(cnt)


# ---------------------------------------------------------------------------
# SKINNY linear layer
# ---------------------------------------------------------------------------

def rotr4(row: List[int], r: int) -> List[int]:
    r %= 4
    return row[-r:] + row[:-r] if r else row[:]


def add_round_tweakey(y: List[int], rtk8: List[int]) -> List[int]:
    z = y[:]
    for i in range(8):
        z[i] ^= rtk8[i]
    return z


def shift_rows(z: List[int]) -> List[int]:
    rows = [
        z[0:4],
        z[4:8],
        z[8:12],
        z[12:16],
    ]
    return (
        rotr4(rows[0], 0)
        + rotr4(rows[1], 1)
        + rotr4(rows[2], 2)
        + rotr4(rows[3], 3)
    )


def mix_columns(s: List[int]) -> List[int]:
    out = [0] * 16
    for col in range(4):
        a0 = s[col]
        a1 = s[4 + col]
        a2 = s[8 + col]
        a3 = s[12 + col]

        out[col]      = a0 ^ a2 ^ a3
        out[4 + col]  = a0
        out[8 + col]  = a1 ^ a2
        out[12 + col] = a0 ^ a2
    return out


def linear_after_sbox(y: List[int], rtk8: List[int]) -> List[int]:
    return mix_columns(shift_rows(add_round_tweakey(y, rtk8)))


# ---------------------------------------------------------------------------
# Extract TrailCase data from solver source WITHOUT importing gurobipy.
# ---------------------------------------------------------------------------

def eval_ast_value(node):
    if isinstance(node, ast.Constant):
        return node.value

    if isinstance(node, ast.List):
        return [eval_ast_value(x) for x in node.elts]

    if isinstance(node, ast.Call):
        if isinstance(node.func, ast.Name) and node.func.id == "A":
            if len(node.args) != 1:
                raise ValueError("Unexpected A(...) call")
            s = eval_ast_value(node.args[0])
            return A(s)

    if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
        return -eval_ast_value(node.operand)

    raise ValueError(f"Unsupported AST expression: {ast.dump(node)}")


def load_cases_from_solver_source(path: Path) -> Dict[str, Dict]:
    if not path.exists():
        raise FileNotFoundError(
            f"Missing solver source: {path}\n"
            "Keep this verifier beside skinny64_related_tweakey_milp.py."
        )

    tree = ast.parse(path.read_text())

    wanted_assignments = {
        "TABLE12_TK2_UPPER8",
        "TABLE12_TK2_LOWER9",
        "TABLE14_TK3_11",
    }

    cases = {}

    for node in tree.body:
        if not isinstance(node, ast.Assign):
            continue
        if len(node.targets) != 1 or not isinstance(node.targets[0], ast.Name):
            continue

        varname = node.targets[0].id
        if varname not in wanted_assignments:
            continue

        call = node.value
        if not isinstance(call, ast.Call):
            continue
        if not isinstance(call.func, ast.Name) or call.func.id != "TrailCase":
            continue

        kw = {k.arg: eval_ast_value(k.value) for k in call.keywords}

        key = kw["key"]
        cases[key] = {
            "description": kw["description"],
            "model": kw["model"],
            "rounds": int(kw["rounds"]),
            "published_weight": float(kw["published_weight"]),
            "X_support_states": kw["X"],
            "Y_support_states": kw["Y"],
            "RTK": kw["RTK"],
        }

    missing = [c for c in CASE_NAMES if c not in cases]
    if missing:
        raise RuntimeError(
            "Could not extract case definitions from solver source: "
            + ", ".join(missing)
        )

    return cases


# ---------------------------------------------------------------------------
# Parse saved solver outputs
# ---------------------------------------------------------------------------

TRANS_RE = re.compile(
    r"cell\s+(\d+):\s*c=([0-9a-fA-F]+),\s*"
    r"a=([0-9a-fA-F]+),\s*b=([0-9a-fA-F]+),\s*"
    r"cnt=(\d+),\s*w=([0-9.eE+\-]+)"
)

RX_RE = re.compile(r"R(\d+)\s+X\s*:.*hex=([0-9a-fA-F]{16})")
RY_RE = re.compile(r"R(\d+)\s+Y\s*:.*hex=([0-9a-fA-F]{16})")
FINAL_RE = re.compile(r"Final X\s*:.*hex=([0-9a-fA-F]{16})")
OBJ_RE = re.compile(r"objective weight\s*=\s*([0-9.eE+\-]+)")


def parse_trail_blocks(path: Path) -> Dict[Tuple[str, str], Dict]:
    if not path.exists():
        raise FileNotFoundError(f"Missing trail file: {path}")

    lines = path.read_text(errors="replace").splitlines()
    blocks = {}
    i = 0

    while i < len(lines):
        if len(lines[i]) >= 20 and set(lines[i]) == {"="}:
            if i + 1 >= len(lines):
                break

            title = lines[i + 1].strip()
            if " / " not in title:
                i += 1
                continue

            case, mode = [x.strip() for x in title.split(" / ", 1)]

            j = i + 2
            buf = []
            while j < len(lines):
                if len(lines[j]) >= 20 and set(lines[j]) == {"="}:
                    break
                buf.append(lines[j])
                j += 1

            block = {
                "case": case,
                "mode": mode,
                "objective": None,
                "transitions": {},
                "X": {},
                "Y": {},
                "final": None,
            }

            for line in buf:
                m = OBJ_RE.search(line)
                if m:
                    block["objective"] = float(m.group(1))

                m = TRANS_RE.search(line)
                if m:
                    cell = int(m.group(1))
                    block["transitions"][cell] = {
                        "c": int(m.group(2), 16),
                        "a": int(m.group(3), 16),
                        "b": int(m.group(4), 16),
                        "cnt": int(m.group(5)),
                        "w": float(m.group(6)),
                    }

                m = RX_RE.search(line)
                if m:
                    block["X"][int(m.group(1))] = H(m.group(2))

                m = RY_RE.search(line)
                if m:
                    block["Y"][int(m.group(1))] = H(m.group(2))

                m = FINAL_RE.search(line)
                if m:
                    block["final"] = H(m.group(1))

            blocks[(case, mode)] = block
            i = j
        else:
            i += 1

    return blocks


def load_best_rows(summary_path: Path) -> Dict[str, Dict]:
    if not summary_path.exists():
        raise FileNotFoundError(f"Missing summary CSV: {summary_path}")

    rows = []
    with summary_path.open(newline="", errors="replace") as f:
        reader = csv.DictReader(f)
        for row in reader:
            try:
                sol_count = int(float(row.get("sol_count", "0") or 0))
                objective = float(row["objective_weight"])
            except Exception:
                continue

            if sol_count <= 0:
                continue

            row["_objective"] = objective
            rows.append(row)

    best = {}
    for case in CASE_NAMES:
        case_rows = [r for r in rows if r.get("case") == case]
        if not case_rows:
            raise RuntimeError(f"No solved summary row for {case} in {summary_path}")
        best[case] = min(case_rows, key=lambda r: r["_objective"])

    return best


# ---------------------------------------------------------------------------
# Independent verification
# ---------------------------------------------------------------------------

def verify_one(
    poly_name: str,
    poly: int,
    case_name: str,
    case: Dict,
    best_row: Dict,
    block: Dict,
) -> Dict:

    errors = []
    rounds = case["rounds"]
    mode = best_row["mode"]

    # Ensure the parsed block is complete.
    for r in range(1, rounds + 1):
        if r not in block["X"]:
            errors.append(f"missing X round {r}")
        if r not in block["Y"]:
            errors.append(f"missing Y round {r}")

    if block["final"] is None:
        errors.append("missing final state")

    if errors:
        return {
            "poly": poly_name,
            "case": case_name,
            "mode": mode,
            "published_weight": case["published_weight"],
            "saved_objective": best_row["_objective"],
            "recomputed_weight": "",
            "first_weight": "",
            "later_weight": "",
            "support": "FAIL",
            "linear": "FAIL",
            "counts": "FAIL",
            "weight": "FAIL",
            "final_verdict": "FAIL",
            "details": "; ".join(errors),
        }

    X = [block["X"][r] for r in range(1, rounds + 1)]
    Y = [block["Y"][r] for r in range(1, rounds + 1)]
    final_x = block["final"]

    # 1. Support checks
    support_errors = []

    for r in range(rounds):
        if support(X[r]) != support(case["X_support_states"][r]):
            support_errors.append(f"X support r{r+1}")
        if support(Y[r]) != support(case["Y_support_states"][r]):
            support_errors.append(f"Y support r{r+1}")

    support_ok = not support_errors

    # 2. Linear recurrence, including final state
    linear_errors = []

    for r in range(rounds):
        predicted = linear_after_sbox(Y[r], case["RTK"][r])
        target = X[r + 1] if r + 1 < rounds else final_x

        if predicted != target:
            linear_errors.append(
                f"linear r{r+1}: got {state_hex(predicted)}, "
                f"expected {state_hex(target)}"
            )

    linear_ok = not linear_errors

    # 3. Transition counts + independently recomputed weights.
    count_errors = []
    first_weight = 0.0
    later_weight = 0.0

    # First round: active support is fixed and all active X offsets are nonzero.
    active_first_cells = [
        i for i in range(16)
        if X[0][i] != 0 or Y[0][i] != 0
    ]

    for i in range(16):
        a = X[0][i]
        b = Y[0][i]

        if a == 0 and b == 0:
            # Fixed-support dummy/inactive cell.
            continue

        if i not in block["transitions"]:
            count_errors.append(f"missing first transition cell {i}")
            continue

        tr = block["transitions"][i]

        if tr["a"] != a or tr["b"] != b:
            count_errors.append(
                f"first transition mismatch cell {i}: "
                f"trail=({a:x},{b:x}), printed=({tr['a']:x},{tr['b']:x})"
            )

        cnt = cddt_count(tr["c"], a, b, poly)

        if cnt <= 0:
            count_errors.append(
                f"zero cDDT count first round cell {i}: "
                f"c={tr['c']:x},a={a:x},b={b:x}"
            )
            continue

        if cnt != tr["cnt"]:
            count_errors.append(
                f"cDDT count mismatch cell {i}: "
                f"computed {cnt}, printed {tr['cnt']}"
            )

        first_weight += wt(cnt)

    printed_cells = set(block["transitions"])
    expected_cells = set(active_first_cells)
    extra = printed_cells - expected_cells
    if extra:
        count_errors.append(
            "unexpected printed first-round cells: "
            + ",".join(str(x) for x in sorted(extra))
        )

    # Later ordinary DDT layers.
    for r in range(1, rounds):
        for i in range(16):
            a = X[r][i]
            b = Y[r][i]
            cnt = ddt_count(a, b)

            if cnt <= 0:
                count_errors.append(
                    f"zero DDT count r{r+1} cell {i}: a={a:x},b={b:x}"
                )
                continue

            later_weight += wt(cnt)

    counts_ok = not count_errors

    recomputed = first_weight + later_weight
    saved = float(best_row["_objective"])

    # The solver prints floating logarithmic weights, so use a tight arithmetic
    # comparison but do not demand bit-for-bit decimal equality.
    weight_ok = abs(recomputed - saved) <= 1e-9

    objective_in_block_ok = (
        block["objective"] is not None
        and abs(block["objective"] - saved) <= 1e-9
    )

    if not objective_in_block_ok:
        count_errors.append(
            f"trail-file objective {block['objective']} != summary {saved}"
        )

    verdict = (
        support_ok
        and linear_ok
        and counts_ok
        and weight_ok
        and objective_in_block_ok
    )

    details = []
    details.extend(support_errors)
    details.extend(linear_errors)
    details.extend(count_errors)

    if not weight_ok:
        details.append(
            f"weight mismatch: recomputed={recomputed:.12f}, saved={saved:.12f}"
        )

    return {
        "poly": poly_name,
        "case": case_name,
        "mode": mode,
        "published_weight": f"{case['published_weight']:.12f}",
        "saved_objective": f"{saved:.12f}",
        "recomputed_weight": f"{recomputed:.12f}",
        "first_weight": f"{first_weight:.12f}",
        "later_weight": f"{later_weight:.12f}",
        "support": "OK" if support_ok else "FAIL",
        "linear": "OK" if linear_ok else "FAIL",
        "counts": "OK" if counts_ok else "FAIL",
        "weight": "OK" if weight_ok and objective_in_block_ok else "FAIL",
        "final_verdict": "ALL VERIFIED" if verdict else "FAIL",
        "details": " | ".join(details) if details else "-",
    }


def main():
    cases = load_cases_from_solver_source(SOLVER_SOURCE)

    out_rows = []

    for poly_name, poly in POLYS.items():
        pdir = RESULTS_ROOT / f"poly_{poly_name[2:]}"
        summary = pdir / "trail_summary.csv"
        trails = pdir / "trails.txt"

        best_rows = load_best_rows(summary)
        blocks = parse_trail_blocks(trails)

        for case_name in CASE_NAMES:
            row = best_rows[case_name]
            key = (case_name, row["mode"])

            if key not in blocks:
                raise RuntimeError(
                    f"Could not find trail block {key} in {trails}"
                )

            result = verify_one(
                poly_name,
                poly,
                case_name,
                cases[case_name],
                row,
                blocks[key],
            )
            out_rows.append(result)

    print()
    print("Independent SKINNY-TK verification: 3 polynomials x 3 cases")
    print("=" * 132)
    print(
        f"{'Poly':5} {'Case':25} {'Best mode':22} "
        f"{'Saved':>15} {'Recomputed':>15} "
        f"{'Support':>8} {'Linear':>8} {'Counts':>8} {'Weight':>8} {'Verdict'}"
    )
    print("-" * 132)

    for r in out_rows:
        print(
            f"{r['poly']:5} "
            f"{r['case']:25} "
            f"{r['mode']:22} "
            f"{r['saved_objective']:>15} "
            f"{r['recomputed_weight']:>15} "
            f"{r['support']:>8} "
            f"{r['linear']:>8} "
            f"{r['counts']:>8} "
            f"{r['weight']:>8} "
            f"{r['final_verdict']}"
        )

        if r["final_verdict"] != "ALL VERIFIED":
            print(f"      details: {r['details']}")

    outfile = ROOT / "generated" / "related_tweakey_independent_verification.csv"
    outfile.parent.mkdir(parents=True, exist_ok=True)

    with outfile.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
        writer.writeheader()
        writer.writerows(out_rows)

    n_ok = sum(r["final_verdict"] == "ALL VERIFIED" for r in out_rows)

    print()
    print(f"Verified: {n_ok}/{len(out_rows)}")
    print(f"CSV written: {outfile}")

    if n_ok != len(out_rows):
        sys.exit(1)


if __name__ == "__main__":
    main()
