# Reproducibility Guide

## KLEIN 4-round, polynomial 0x13, single-c run

Example for c=0x4:

```bash
INNER_C_ONLY=0x4 GUROBI_THREADS=24 \
python -u src/experiment_drivers/run_irreducible_polynomial_experiments.py \
  --repo "$PWD" \
  --degree 4 \
  --scripts src/milp_models/klein_4round_inner_c_milp.py \
  --polys 0x13 \
  --out-dir results/verified/klein4_poly13_c4
```

A result is verified only if the solver output reports:

```text
Optimal solution found
gap 0.0000%
```

## Extended KLEIN runs

Extended KLEIN computations are launched from:

```bash
bash experiments/klein_extended/launch_klein4_poly13_pending_parallel.sh
```

These results should be moved to `results/verified/` only after solver optimality
is confirmed.
