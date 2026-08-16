# Inner c-Differential MILP Framework

This repository contains source codes, MILP models, experiment drivers, and
verification data for inner c-differential trail search in SPN-based block ciphers.

The implementation supports experiments involving PRESENT, GIFT, RECTANGLE,
SKINNY-64, KLEIN, Midori64, and AES-related representation diagnostics.

## Repository layout

- `src/common/`: common finite-field and difference-table utilities.
- `src/sboxes/`: S-box definitions used in the experiments.
- `src/milp_models/`: cipher-specific MILP models.
- `src/experiment_drivers/`: scripts for launching reproducibility experiments.
- `experiments/`: experiment-specific launch scripts and instructions.
- `results/verified/`: solver-verified or independently verified results.
- `results/exploratory/`: extended computations not used as final claims unless verified.
- `results/paper_tables/`: CSV versions of tables reported in the paper.
- `results/sanitized_logs/`: selected sanitized solver logs.
- `docs/`: reproducibility and result-status documentation.
- `archive/original_scripts/`: curated development scripts retained for traceability.

## Solver requirement

The MILP experiments require Gurobi with a valid license.

The experiments were run under Linux/Ubuntu with Python 3 and Gurobi.

## Verification policy

Only results in `results/verified/` are treated as completed verified results.
Results in `results/exploratory/` are included for transparency and are not used
as final claims unless optimality or independent verification is available.
