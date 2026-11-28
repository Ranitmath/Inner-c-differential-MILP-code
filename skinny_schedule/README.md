# SKINNY-64 schedule-constrained experiments

This directory contains models, saved differential characteristics, schedule-reachability calculations, and paired-encryption records for related-tweakey SKINNY-64 experiments.

## Main components

- `milp_builder.py`, `key_scheduled_milp.py`, and `create_cases.py`: schedule-constrained optimization and case construction.
- `schedule_reachability.py`, `linear_support_certificate.py`: reachability and linear-support calculations.
- `original_trail_cases.json` and `*_tk*.json` files: saved characteristics and configurations.
- `verify_optimized_trails.py`, `verify_witnesses.py`: saved-trail and paired-encryption witness checks.
- `paired_exact_witnesses.tsv`, `paired_experiment_summary.csv`, and `INNERC_TK3_OUTPUT_EVENT_VALIDATION_32KEYS.csv`: recorded experiment data.

The output-event CSV contains 32 sampled-key contexts for each of three 11-round candidate relations, with totals of 468, 229, and 171 matching events. These are related-tweakey measurements and are distinct from the five-round single-key SKINNY experiment in `skinny5_single_key/`.

The programs retain the original relative-path layout. Commands that regenerate a summary or witness report may update files in this directory; run them on a separate working copy when retaining the archived records is necessary.

For read-only aggregate checks, run `python3 verify_additions.py` from the repository root. Further reproduction details are given in [the repository reproducibility guide](../REPRODUCIBILITY.md).
