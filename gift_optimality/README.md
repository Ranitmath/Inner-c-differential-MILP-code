# Five-round GIFT-64 optimization records

This directory contains the optimization sources, reference characteristics, and solver outputs used for the five-round GIFT-64 scalar inner-`c` trail comparisons.

## Files

- `source/gift64_workstation.py`: reference-coordinate Gurobi model, projected-boundary treatment, and partial-round lower bounds.
- `source/gift_exact_scipy.py`: independent SciPy/HiGHS formulation.
- `source/weight_gap_proof.py` and `reference/weight_gap_proof.json`: saved weight-comparison calculations.
- `reference/certified/`: archived reference characteristics and optimization records.
- `reference/warmstarts/`: saved feasible trails used as optimizer initial solutions.
- `reference/gift64_certified_segment_bounds.json`: recorded segment bounds.
- `outputs/gift64/`: saved Gurobi logs, status files, and results for selected multiplier representatives.

The multiplier classes are analyzed through their projected first-layer profiles. Results for class representatives must be interpreted with the recorded class-equivalence and bound arguments; not every multiplier has a distinct full solver log.

## Execution

The Gurobi model requires a working `gurobipy` installation and solver license. The SciPy formulation additionally requires NumPy and SciPy.

```bash
python3 gift_optimality/source/gift64_workstation.py --help
python3 gift_optimality/source/gift_exact_scipy.py --help
```

Saved solutions and logs document the computed MILP objectives, bounds, and solver statuses. They are not exported formal branch-and-bound proof certificates.
