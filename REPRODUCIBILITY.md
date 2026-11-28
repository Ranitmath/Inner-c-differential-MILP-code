# Reproducibility

This document describes the saved computational records and the checks available for *MILP Search for Extended Differential Trails in SPN Block Ciphers*. Verification of archived results and repetition of the original computations are separate procedures.

## Software environment

| Task | Requirements |
| --- | --- |
| Archived CSV, hash, trail, and summary checks | Python 3 (standard library) |
| Scalar and schedule-constrained MILP optimization | Python 3, `gurobipy`, valid Gurobi license |
| Independent SciPy/HiGHS optimization | Python 3, NumPy, SciPy |
| Keyed-encryption simulations and known-answer tests | C++17 compiler |

The repository does not bundle the commercial optimizer or a license. The saved solver logs identify numerical statuses for the corresponding MILP instances.

## Verification of archived records

All commands in this section are run from the repository root, except the one explicitly entering a subdirectory.

```bash
python3 verify_additions.py
python3 rectangle4_certificates/verify_rectangle4_saved.py
python3 verification/reproduce_event_statistics.py
python3 gl4/source/verify_gl4_independent.py
(cd extended_4round && python3 verify_4round_summaries.py)
```

The checks cover the following data:

- **Scalar model:** `scalar/results/poly_13/` contains saved searches for 22 cipher/round instances, with multipliers 1–15. `scalar/verification/verify_scalar_trails.py` independently reconstructs transition weights and propagation constraints for the saved characteristics.
- **Midori-64 and KLEIN (four rounds):** `extended_4round/results/` stores 45 polynomial/multiplier labels per cipher. The 44 corresponding solver logs in `four_round_solver_logs/` represent 22 distinct projected profiles per cipher.
- **RECTANGLE (four rounds):** `rectangle4_certificates/` contains the SciPy/HiGHS source, saved solution records, and a 15-label summary derived from eight solved profiles and seven inverse-profile correspondences.
- **GIFT-64:** `gift_optimality/` retains reference characteristics, class bounds, optimization sources, and saved solver runs. `gift_keyed_events/` contains 64 million sampled pairs per relation across four key batches, reporting 426 XOR and 706 inner-`c` events at five rounds.
- **SKINNY-64, single key:** `skinny5_single_key/` contains two original sampled-key batches with 64 million pairs per relation and five-round totals of 550 XOR and 329 inner-`c` events.
- **SKINNY-64, related tweakey:** `related_tweakey/` and `skinny_schedule/` store schedule-constrained characteristics, witnesses, and a separate 11-round experiment with respective counts 468, 229, and 171.
- **Non-scalar linear maps:** `gl4/` contains 20,160 invertible four-bit maps, the reference generator, an independent verifier, and its saved table.

The corresponding file locations are indexed in [the manuscript result index](docs/PAPER_TO_CODE_MAP.md).

## File-integrity checks

The baseline SHA-256 manifest is verified using:

```bash
# macOS
shasum -a 256 -c MANIFEST.sha256

# Linux
sha256sum -c MANIFEST.sha256
```

`MANIFEST.sha256` contains baseline tracked files, not every supplementary file. `verify_additions.py` checks 141 additional evidence files against `SOURCE_PROVENANCE.csv`, which records archived and repository SHA-256 hashes, byte sizes, and whether nonnumerical local metadata was removed. The RECTANGLE saved-record verifier and `rectangle4_certificates/ORIGINAL_SHA256SUMS.txt` provide additional checks for the separately included source records.

Redaction of certain solver logs is limited to local filesystem paths and license-identifying metadata; reported objective values, bounds, gaps, and experiment data are preserved.

## Repeating calculations

To run a scalar MILP example (requires Gurobi):

```bash
python3 -m pip install -r requirements.txt
python3 scalar/run_scalar_experiments.py --poly 0x13 --cipher rectangle --rounds 3 --overwrite
```

To check saved scalar trails without Gurobi:

```bash
python3 scalar/verification/verify_scalar_trails.py \
  --results scalar/results --poly 0x13 \
  --out-dir scalar/verification/generated
```

To rerun two independent RECTANGLE cases (requires NumPy and SciPy):

```bash
python3 rectangle4_certificates/rectangle_exact_scipy.py \
  --rounds 4 --c 1 5 --time 60 --output /tmp/rectangle_r4_check.json
```

Instructions for the complete Midori-64/KLEIN experiments are provided in [`extended_4round/README.md`](extended_4round/README.md). C++17 compilation and sampling commands are documented separately in [`gift_keyed_events/`](gift_keyed_events/) and [`skinny5_single_key/`](skinny5_single_key/). A full solver rerun or sampled-key campaign is substantially more resource-intensive than reading the saved results.

## Statistical calculations

The `verification/reproduce_event_statistics.py` script takes the recorded per-key event counts as input. It computes observed event ratios, finite-sample GIFT one-hit probabilities and query thresholds, and key-cluster percentile bootstrap intervals. Its default bootstrap resampling seed is fixed for repeatable execution. This script is an independent implementation; the original historical interval-generation code and resampling seed are not available.

The exact two random seeds used for the saved SKINNY-64 single-key sampling batches are also not available. Consequently, the original CSVs can be verified and reanalyzed, and fresh experiments can be generated, but an exact pseudorandom replay of those historical batches has not been established.

## Scope of the computational evidence

Optimizer status and objective values apply to the stated MILP formulations. They do not constitute exported, machine-checkable branch-and-bound proofs or identify full differential-hull probabilities. Empirical event counts refer to the input relations and output targets defined for each experiment. In particular, the single-key and related-tweakey SKINNY datasets must not be pooled or directly equated.
