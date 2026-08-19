# Exact 4-round extensions for Midori-64 and KLEIN

This directory contains the reduced exact MILP implementation used for the
4-round Midori-64 and KLEIN extensions.  It is mathematically equivalent to the
full boundary-variable formulation for the reported optimization problem, but
projects out variables that are free at the first and final nonlinear boundaries.

## Exact reductions

For a fixed nonzero first-round output difference `b`, the free input offset is
projected exactly by using

`4 - log2(max_a IDDT_c[a][b])`.

The inactive identity choice remains separate and has zero weight.  At the last
S-box layer, the unconstrained output difference is projected by using

`4 - log2(max_b DDT[a][b])`.

The final invertible linear layer is omitted because its output is otherwise
unconstrained.  The implementation additionally uses redundant branch-number
inequalities (4 for Midori-64 MixColumn and 5 for the KLEIN byte diffusion),
previously certified 2- and 3-round minima as Matsui-style lower bounds, and groups
identical projected first-layer profiles across `(polynomial,c)` pairs.

Two exact XOR encodings are available.  `chain` uses pairwise XOR relations;
`parity` imposes the equivalent integer parity equation directly.  Both are
checked by `compare_xor_encodings.py`.  The production KLEIN sweep used the
smaller `parity` encoding; the Midori sweep may be reproduced with either exact
encoding after the regression check.

## Regression check

From this directory:

```bash
python3 midori64_fast_exact.py --rounds 3 --poly 13 --c 5 --xor chain --threads 8 --focus 3
python3 klein_fast_exact.py    --rounds 3 --poly 13 --c 8 --xor parity --threads 8 --focus 3
```

The reconstructed integer-count weight must agree with the saved exact 3-round
reference result.

## Complete 4-round sweep

```bash
python3 run_fast_allpoly_4r.py \
  --cipher midori --polys 13 19 1f --xor chain --threads 8 --focus 3 \
  --output-dir generated/midori4

python3 run_fast_allpoly_4r.py \
  --cipher klein --polys 13 19 1f --xor parity --threads 8 --focus 3 \
  --output-dir generated/klein4
```

For long KLEIN runs, `--nodefile-start` and `--nodefile-dir` may be supplied to
control Gurobi node-file storage.  These options affect runtime/memory handling,
not the feasible trail set.

## Saved final results

The completed all-polynomial experiments cover all 45 `(polynomial,c)` pairs for
each cipher.

- Midori-64, 4 rounds: global minimum `29.10264714601374`; the ordinary `c=1`
  weight is `32` for all three tested polynomial representations.
- KLEIN, 4 rounds: global minimum `30.67807190511264`, attained for polynomial
  `0x1f` at `c in {0x2,0xf}`.  For `0x13` and `0x19`, the minimum is the ordinary
  `c=1` value `31`.

`results/midori4_allpoly_summary.csv` and
`results/klein4_allpoly_summary.csv` contain the complete 45-row final summaries.
`verify_4round_summaries.py` checks row counts, uniqueness, solver status, and
reports the per-polynomial and global minima from these files.

For archival provenance, `merge_klein_final_summary.py` can reconstruct the
included KLEIN summary from the sequential-master summary and the two independently
solved projected-profile logs when those raw files are available.  This merge step
is not required to verify the final CSV included in the repository.

For reported values, use the reconstructed count weight rather than insignificant
floating-point differences in the raw MILP objective.
