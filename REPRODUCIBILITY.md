# Reproducibility notes

The saved scalar solver outputs correspond to the default multiplication
polynomial `0x13`.  The independent verifier checks every printed transition and
reconstructs each trail probability from integer multiplicities.

The related-tweakey directory contains saved solver outputs for `0x13`, `0x19`,
and `0x1f`, together with an independent verifier for the nine reported cases.

The `extended_4round/` directory contains the exact reduced 4-round Midori-64 and
KLEIN models used for the diffusion-heavy extensions.  The reductions project
free first-round offsets and free final S-box outputs, omit the final invertible
linear layer, add only redundant valid branch-number inequalities/lower bounds,
and group equivalent projected first-layer profiles.  These operations preserve
the optimum of the stated trail-search problem.

The Midori-64 all-polynomial result is saved directly as
`extended_4round/results/midori4_allpoly_summary.csv` (45/45 OPTIMAL).  For KLEIN,
the sequential master run contains 41 final rows and the two last projected
profiles were solved independently in parallel.  The helper
`extended_4round/merge_klein_final_summary.py` checks the final logs have solver
status 2 and zero MIP gap, then produces the complete 45-row KLEIN summary.

Example merge command:

```bash
python3 extended_4round/merge_klein_final_summary.py \
  --master /path/to/klein4/summary.csv \
  --c3-log /path/to/p1f_c3.log \
  --c4-log /path/to/p1f_c4.log \
  --out extended_4round/results/klein4_allpoly_summary.csv
```

Then check both completed sweeps with

```bash
cd extended_4round
python3 verify_4round_summaries.py
```

The expected headline output is 45/45 unique OPTIMAL rows for each cipher, with
global minima `29.10264714601374` for Midori-64 and `30.67807190511264` for
KLEIN.

Raw solver output is retained intentionally because it records the optimization
status, objective value, best bound, printed MIP gap, solver version, and thread
configuration.  Generated machine-specific paths are not required for any
verification command.
