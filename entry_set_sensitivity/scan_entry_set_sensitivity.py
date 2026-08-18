#!/usr/bin/env python3
"""
scan_entry_set_sensitivity.py

Purpose
-------
For each 4-bit S-box, each irreducible polynomial
    0x13 = x^4 + x + 1
    0x19 = x^4 + x^3 + 1
    0x1f = x^4 + x^3 + x^2 + x + 1
and each nonzero multiplier c in GF(16), compute the inner-c DDT

    IDDT_c[a][b] = #{ x in GF(16) :
                      S(c*x XOR a) XOR S(x) = b }.

The script compares:

    M_restricted(c) = max_{a != 0, b != 0} IDDT_c[a][b]

with the previously omitted a=0 row:

    M_zero_offset(c)  = max_{b != 0} IDDT_c[0][b]

and the corrected positive-output maximum:

    M_full_active(c) = max_{a, b != 0} IDDT_c[a][b]
             = max(M_restricted(c), M_zero_offset(c)).

Classification:
    STRICTLY_HIGHER : M_zero_offset(c) > M_restricted(c)
             -> excluding a=0 really underestimates the best allowed b!=0 entry.
    EQUAL           : M_zero_offset(c) = M_restricted(c)
             -> a=0 attains the same best value, but does not increase it.
    LOWER  : M_zero_offset(c) < M_restricted(c)
             -> a=0 cannot improve the local maximum.

Outputs
-------
1. entry_sensitivity_by_multiplier.csv
   One row for every S-box / polynomial / c.

2. entry_sensitivity_summary.csv
   One row for every S-box / polynomial, listing c values in
   STRICTLY_HIGHER, EQUAL, LOWER categories and restricted/full-active spectra.

3. zero_offset_sensitive_cases.csv
   Only the important cases where M_zero_offset(c) > M_restricted(c).

No third-party packages are required.
"""

from __future__ import annotations

import csv
from pathlib import Path

# ---------------------------------------------------------------------
# 4-bit S-boxes used in the experiments.
# GIFT-64 and GIFT-128 use the same GIFT S-box.
# ---------------------------------------------------------------------

SBOXES = {
    "PRESENT": [
        0xC, 0x5, 0x6, 0xB,
        0x9, 0x0, 0xA, 0xD,
        0x3, 0xE, 0xF, 0x8,
        0x4, 0x7, 0x1, 0x2,
    ],

    "GIFT-64/128": [
        0x1, 0xA, 0x4, 0xC,
        0x6, 0xF, 0x3, 0x9,
        0x2, 0xD, 0xB, 0x7,
        0x5, 0x0, 0x8, 0xE,
    ],

    "RECTANGLE": [
        0x6, 0x5, 0xC, 0xA,
        0x1, 0xE, 0x7, 0x9,
        0xB, 0x0, 0x3, 0xD,
        0x8, 0xF, 0x4, 0x2,
    ],

    "KLEIN": [
        0x7, 0x4, 0xA, 0x9,
        0x1, 0xF, 0xB, 0x0,
        0xC, 0x3, 0x2, 0x6,
        0x8, 0xE, 0xD, 0x5,
    ],

    "Midori-64": [
        0xC, 0xA, 0xD, 0x3,
        0xE, 0xB, 0xF, 0x7,
        0x8, 0x9, 0x1, 0x5,
        0x0, 0x2, 0x4, 0x6,
    ],

    "SKINNY-64": [
        0xC, 0x6, 0x9, 0x0,
        0x1, 0xA, 0x2, 0xB,
        0x3, 0x8, 0x5, 0xD,
        0x4, 0xE, 0x7, 0xF,
    ],
}

POLYNOMIALS = {
    "0x13": 0x13,
    "0x19": 0x19,
    "0x1f": 0x1F,
}


# ---------------------------------------------------------------------
# GF(16)
# ---------------------------------------------------------------------

def gf16_mul(a: int, b: int, poly: int) -> int:
    """Multiply a,b in GF(2^4) using the given degree-4 reduction polynomial."""
    a &= 0xF
    b &= 0xF

    out = 0
    aa = a
    bb = b

    while bb:
        if bb & 1:
            out ^= aa

        bb >>= 1
        aa <<= 1

        # x^4 term appeared.
        if aa & 0x10:
            aa ^= poly

    return out & 0xF


def inner_c_ddt(sbox: list[int], c: int, poly: int) -> list[list[int]]:
    """
    IDDT_c[a][b] =
        #{x : S(c*x XOR a) XOR S(x) = b}.
    """
    table = [[0 for _ in range(16)] for _ in range(16)]

    for a in range(16):
        for x in range(16):
            cx = gf16_mul(c, x, poly)
            b = sbox[cx ^ a] ^ sbox[x]
            table[a][b] += 1

    return table


# ---------------------------------------------------------------------
# Maxima helpers
# ---------------------------------------------------------------------

def max_pairs(table, a_values, b_values):
    """Return (maximum, all (a,b) pairs attaining it)."""
    best = -1
    pairs = []

    for a in a_values:
        for b in b_values:
            v = table[a][b]

            if v > best:
                best = v
                pairs = [(a, b)]
            elif v == best:
                pairs.append((a, b))

    return best, pairs


def fmt_hex_list(values):
    if not values:
        return "-"
    return ",".join(f"{v:X}" for v in values)


def fmt_pairs(pairs):
    if not pairs:
        return "-"
    return ";".join(f"({a:X},{b:X})" for a, b in pairs)


# ---------------------------------------------------------------------
# Main scan
# ---------------------------------------------------------------------

def main():
    detailed_rows = []
    summary_rows = []
    higher_rows = []

    for sbox_name, sbox in SBOXES.items():

        if sorted(sbox) != list(range(16)):
            raise ValueError(f"{sbox_name} S-box is not a permutation.")

        for poly_name, poly in POLYNOMIALS.items():

            higher_cs = []
            tie_cs = []
            lower_cs = []

            # For the spectrum comparison over c != 1.
            restricted_by_c = {}
            full_active_by_c = {}

            for c in range(1, 16):

                table = inner_c_ddt(sbox, c, poly)

                # Restricted entry set: a != 0, b != 0
                m_restricted, restricted_pairs = max_pairs(
                    table,
                    range(1, 16),
                    range(1, 16),
                )

                # Zero-offset row: a = 0, b != 0
                m_zero_offset, zero_offset_pairs = max_pairs(
                    table,
                    [0],
                    range(1, 16),
                )

                # Full active-output entry set: all a, b != 0
                m_full_active, full_active_pairs = max_pairs(
                    table,
                    range(16),
                    range(1, 16),
                )

                # Unrestricted table, retained as a reference quantity.
                m_full, full_pairs = max_pairs(
                    table,
                    range(16),
                    range(16),
                )

                if m_zero_offset > m_restricted:
                    relation = "STRICTLY_HIGHER"
                    higher_cs.append(c)
                elif m_zero_offset == m_restricted:
                    relation = "EQUAL"
                    tie_cs.append(c)
                else:
                    relation = "LOWER"
                    lower_cs.append(c)

                # Does a=0 itself attain the full active-output maximum?
                zero_offset_attains_full_active = any(a == 0 for a, b in full_active_pairs)

                # Is every maximizing positive-output pair at a=0?
                only_zero_offset_at_full_active = bool(full_active_pairs) and all(
                    a == 0 for a, b in full_active_pairs
                )

                row = {
                    "sbox": sbox_name,
                    "poly": poly_name,
                    "c_hex": f"{c:X}",
                    "c_dec": c,

                    "M_restricted_a_nonzero_b_nonzero": m_restricted,
                    "restricted_max_pairs": fmt_pairs(restricted_pairs),

                    "M_zero_offset_b_nonzero": m_zero_offset,
                    "zero_offset_max_pairs": fmt_pairs(zero_offset_pairs),

                    "M_full_active_all_a_b_nonzero": m_full_active,
                    "full_active_max_pairs": fmt_pairs(full_active_pairs),

                    "relation_zero_offset_vs_restricted": relation,
                    "zero_offset_attains_full_active_max": "YES" if zero_offset_attains_full_active else "NO",
                    "full_active_max_only_at_zero_offset": "YES" if only_zero_offset_at_full_active else "NO",

                    "M_full_all_a_all_b": m_full,
                    "full_max_pairs": fmt_pairs(full_pairs),
                }

                detailed_rows.append(row)

                if c != 1:
                    restricted_by_c[c] = m_restricted
                    full_active_by_c[c] = m_full_active

                if relation == "STRICTLY_HIGHER":
                    higher_rows.append(row)

            restricted_nontrivial_spectrum = max(restricted_by_c.values())
            full_active_nontrivial_spectrum = max(full_active_by_c.values())

            restricted_spectrum_cs = sorted(
                c for c, v in restricted_by_c.items()
                if v == restricted_nontrivial_spectrum
            )

            full_active_spectrum_cs = sorted(
                c for c, v in full_active_by_c.items()
                if v == full_active_nontrivial_spectrum
            )

            summary_rows.append({
                "sbox": sbox_name,
                "poly": poly_name,

                "STRICTLY_HIGHER_c": fmt_hex_list(higher_cs),
                "EQUAL_c": fmt_hex_list(tie_cs),
                "LOWER_c": fmt_hex_list(lower_cs),

                "num_STRICTLY_HIGHER": len(higher_cs),
                "num_EQUAL": len(tie_cs),
                "num_LOWER": len(lower_cs),

                "restricted_nontrivial_spectrum": restricted_nontrivial_spectrum,
                "restricted_spectrum_c": fmt_hex_list(restricted_spectrum_cs),

                "full_active_nontrivial_spectrum": full_active_nontrivial_spectrum,
                "full_active_spectrum_c": fmt_hex_list(full_active_spectrum_cs),

                "spectrum_changed":
                    "YES"
                    if full_active_nontrivial_spectrum > restricted_nontrivial_spectrum
                    else "NO",
            })

    # ---------------------------------------------------------------
    # Write CSVs
    # ---------------------------------------------------------------

    detailed_file = Path("entry_sensitivity_by_multiplier.csv")
    summary_file = Path("entry_sensitivity_summary.csv")
    higher_file = Path("zero_offset_sensitive_cases.csv")

    with detailed_file.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(detailed_rows[0].keys())
        )
        writer.writeheader()
        writer.writerows(detailed_rows)

    with summary_file.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(summary_rows[0].keys())
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    with higher_file.open("w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=list(detailed_rows[0].keys())
        )
        writer.writeheader()
        writer.writerows(higher_rows)

    # ---------------------------------------------------------------
    # Console: compact summary
    # ---------------------------------------------------------------

    print()
    print("Definitions:")
    print("  M_restricted = max_{a!=0,b!=0} IDDT_c[a][b]")
    print("  M_zero_offset  = max_{b!=0}      IDDT_c[0][b]")
    print("  M_full_active = max_{a,b!=0}     IDDT_c[a][b]")
    print()
    print("STRICTLY_HIGHER means the zero-offset row strictly exceeds the restricted active maximum.")
    print()

    header = (
        f"{'S-box':13} {'Poly':5} "
        f"{'STRICTLY_HIGHER c':20} {'EQUAL c':18} "
        f"{'restricted spec':>15} {'restricted c':14} "
        f"{'full-active spec':>16} {'full-active c':14} {'spec changed':>12}"
    )

    print(header)
    print("-" * len(header))

    for r in summary_rows:
        print(
            f"{r['sbox']:13} "
            f"{r['poly']:5} "
            f"{r['STRICTLY_HIGHER_c']:20} "
            f"{r['EQUAL_c']:18} "
            f"{r['restricted_nontrivial_spectrum']:8d} "
            f"{r['restricted_spectrum_c']:12} "
            f"{r['full_active_nontrivial_spectrum']:8d} "
            f"{r['full_active_spectrum_c']:12} "
            f"{r['spectrum_changed']:>12}"
        )

    print()
    print("=" * 80)
    print("STRICTLY IMPORTANT CASES: M_zero_offset > M_restricted")
    print("=" * 80)

    if not higher_rows:
        print("None.")
    else:
        print(
            f"{'S-box':13} {'Poly':5} {'c':>2} "
            f"{'M_restricted':>6} {'M_zero_offset':>6} {'M_full_active':>6} "
            f"{'a=0 maximizing pair(s)'}"
        )
        print("-" * 80)

        for r in higher_rows:
            print(
                f"{r['sbox']:13} "
                f"{r['poly']:5} "
                f"{r['c_hex']:>2} "
                f"{r['M_restricted_a_nonzero_b_nonzero']:6d} "
                f"{r['M_zero_offset_b_nonzero']:6d} "
                f"{r['M_full_active_all_a_b_nonzero']:6d} "
                f"{r['zero_offset_max_pairs']}"
            )

    print()
    print("Created:")
    print(f"  {detailed_file}")
    print(f"  {summary_file}")
    print(f"  {higher_file}")


if __name__ == "__main__":
    main()
