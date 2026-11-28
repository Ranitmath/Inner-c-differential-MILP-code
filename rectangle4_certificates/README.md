# Four-round RECTANGLE experiments

This directory contains the saved results and independent SciPy/HiGHS implementation for four-round RECTANGLE using the field polynomial `0x13`.

## Contents

| File | Description |
| --- | --- |
| `rectangle_exact_scipy.py` | MILP model with first- and last-layer boundary projection |
| `rectangle_4round_15_c_certified.csv` | Multipliers 1–15, objective weights, solver statuses and associated bounds |
| `rectangle_r4_pilot.json`, `rectangle_r4_b1.json`, `rectangle_r4_b2.json`, `rectangle_r4_b3.json` | Saved four-round solutions |
| `rectangle_r3_control.json` | Three-round control results |
| `verify_rectangle4_saved.py` | Read-only consistency checks for the archived records |
| `ORIGINAL_SHA256SUMS.txt` | Digests of the original source and data files |

The fifteen multiplier labels correspond to eight directly solved profiles (`c=1,2,3,4,5,6,8,10`) and seven additional inverse-profile identities. They should not be interpreted as fifteen separate independent solver runs.

## Verify the saved records

From the repository root:

```bash
python3 rectangle4_certificates/verify_rectangle4_saved.py
```

The verifier requires only Python 3. It checks the saved multiplier results and reported solver gaps.

## Reoptimize selected cases

Install NumPy and SciPy, then run:

```bash
python3 rectangle4_certificates/rectangle_exact_scipy.py \
  --rounds 4 --c 1 5 --time 60 \
  --output /tmp/rectangle_r4_check.json
```

The saved results report minimum weight 10 for `c=1` and approximately 10.4150374993 for `c=5`, with zero reported MIP gap for the corresponding representative solutions. Reoptimization can produce different raw logs depending on solver version and configuration.
