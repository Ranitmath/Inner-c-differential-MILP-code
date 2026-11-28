# Manuscript results and corresponding files

This index identifies the source code, saved results, and independent checks associated with *MILP Search for Extended Differential Trails in SPN Block Ciphers*.

| Result or experiment | Implementation and records | Verification |
| --- | --- | --- |
| Scalar-`c` trail search (22 cipher/round instances) | `scalar/models/`, `scalar/results/poly_13/`, `paper_tables/scalar_headline_results.csv` | `scalar/verification/verify_scalar_trails.py` and saved verification CSVs (330 multiplier cases) |
| First-layer entry-set sensitivity | `entry_set_sensitivity/` | `scan_entry_set_sensitivity.py` and saved CSV summaries |
| Local four-bit S-box spectra | `local_spectra/` | `active_sbox_spectra.csv` and summary |
| GIFT-64 five-round optimization | `scalar/results/poly_13/gift64_r5/`, `gift_optimality/` | Solver output, independent trail reconstruction, and saved profile bounds |
| Midori-64 and KLEIN four-round experiments | `extended_4round/`, `four_round_solver_logs/` | 45 labelled polynomial/multiplier cases per cipher, represented by 22 distinct profile logs per cipher |
| RECTANGLE four-round experiments | `rectangle4_certificates/` | 15 multiplier labels from eight directly solved profiles and seven inverse-profile correspondences; stored results and consistency verifier |
| GIFT-64 two-round linear-map comparison | `gl4/` | 20,160 invertible maps, independent enumeration, and saved CSV |
| GIFT-64 five-round keyed-output events | `gift_keyed_events/` | Original C++ generator and four data batches, 426 XOR and 706 inner-`c` events |
| SKINNY-64 five-round single-key events | `skinny5_single_key/` | Original C++ generator and two per-key data batches, 550 XOR and 329 inner-`c` events |
| Key-level confidence intervals and GIFT detection budgets | `verification/reproduce_event_statistics.py` | Fixed-seed independent calculation from saved per-key measurements |
| SKINNY-64 related-tweakey trail experiments | `related_tweakey/`, `skinny_schedule/` | Schedule-constrained witness verification, saved models, and trail records |
| SKINNY-64 related-tweakey output events | `skinny_schedule/INNERC_TK3_OUTPUT_EVENT_VALIDATION_32KEYS.csv` | Recorded counts of 468, 229, and 171 for three candidate relations |
| Original/released file integrity | `MANIFEST.sha256`, `SOURCE_PROVENANCE.csv` | Baseline digests and supplemental evidence hashes |

## Scalar and extended instances

The `scalar/` driver provides 22 baseline instances: PRESENT (2–7 rounds), GIFT-64 (2–5), GIFT-128 (2–4), RECTANGLE (2, 3, 5), KLEIN (2–3), and SKINNY-64 (2–5). Each saved instance searches the 15 nonzero field multipliers for polynomial `0x13`.

Five further cipher/round entries in the manuscript use the separate exact models: Midori-64 (2, 3, 4 rounds), KLEIN (4 rounds), and RECTANGLE (4 rounds). Midori-64 and KLEIN use the `extended_4round/` implementation. The RECTANGLE four-round source and original saved records are in `rectangle4_certificates/`.

## Verification commands

Execute from the repository root unless otherwise indicated:

```bash
python3 verify_additions.py
python3 rectangle4_certificates/verify_rectangle4_saved.py
python3 verification/reproduce_event_statistics.py
python3 gl4/source/verify_gl4_independent.py
python3 extended_4round/verify_4round_summaries.py
```

These commands examine stored results; they do not rerun every underlying MILP search or every keyed-encryption sampling campaign. Each subdirectory documents any additional software needed for full experiment execution.

## Interpretation

The reported trail weights are optimization results for the selected first-layer relation and subsequent XOR propagation. They are not statements about full differential-hull probabilities. The single-key SKINNY-64 experiment and the separate related-tweakey SKINNY-64 experiment use different assumptions and data.

The exact original random seeds for two SKINNY-64 single-key sampling batches are unavailable. Independent bootstrap calculations reproduce approximate confidence intervals, but the original bootstrap program and historical resampling seed were not recovered. The original datasets and corresponding generator sources are included.

See [Reproducibility](../REPRODUCIBILITY.md) for further detail.
