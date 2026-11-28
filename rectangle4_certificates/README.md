# Four-round RECTANGLE evidence (polynomial 0x13)

This folder supplies original saved data that were absent from the first public
GitHub main-branch code snapshot but are reported in the revised manuscript.
The source and archived records originate in the author's
`INNERC_REVIEWER_PRECISION_RESOLUTION_2026-10-29(1).zip`, entries under
`source/` and `results/`. The supplied copies retain their exact original
bytes. The verifier and this README are newly written 28 November 2026.

- `rectangle_exact_scipy.py`: original SciPy/HiGHS exact binary MILP model,
  with exact first/last boundary projections and RECTANGLE bit diffusion
- `rectangle_4round_15_c_certified.csv`: all 15 multiplier labels, weight,
  optimum status, primal/dual bounds and inverse-profile relationship
- `rectangle_r4_pilot.json`, `rectangle_r4_b{1,2,3}.json`: original complete
  selected trail records for direct representatives
- `rectangle_r3_control.json`: saved three-round control check
- `verify_rectangle4_saved.py`: new standard-library read-only consistency check

To audit the saved data from the repository root:

```sh
python3 rectangle4_certificates/verify_rectangle4_saved.py
```

To rerun the solver independently (SciPy and NumPy required):

```sh
python3 rectangle4_certificates/rectangle_exact_scipy.py \
  --rounds 4 --c 1 5 --time 60 --output /tmp/rectangle_r4_recheck.json
```

An independent rerun on 28 November 2026 obtained for c=1 a minimum
weight of 10.0 with zero gap, and for c=5 minimum 10.415037499277082
with zero gap. This is independent corroboration, not a guarantee that
all optimizer versions produce identical raw logs.

The 15-row certificate table uses inverse-multiplier projected-profile
identities for seven cases; there are eight direct representative profiles
(c=1,2,3,4,5,6,8,a). Thus, do not describe the 15 rows as 15 separate
fresh solver runs. Original documents record their proof-status and
individual selected transitions. No external S-box changes are made.
