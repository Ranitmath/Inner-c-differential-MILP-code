# Reproducibility release checklist — Stănică revision (28 November 2026)

**Status as of 28 November 2026: public and merged into `main`.** The evidence supplement was committed as `14675ad893b801a64ec07346f51348bc3b0e596a` and is incorporated in the public default branch of `https://github.com/Ranitmath/Inner-c-differential-MILP-code`. This document is a provenance record, not an instruction to upload the old ZIP again. A separate submission-audit branch proposes independent bootstrap replay and documentation precision changes. The revised manuscript is a separate author-controlled LaTeX file, not stored in this repository.

## Recovered and checked from the authors' archives

The original `INNERC_FINAL_REVIEW_AND_REPRODUCIBILITY_2026-11-09(1).zip` (276 files) passes its archived offline verification suite. The independently preserved `INNERC_REVIEWER_PRECISION_RESOLUTION_2026-10-29(1).zip` (27 files) contains the previously missing five-round single-key SKINNY-64/TK3 experiment:
- `source/scalar_skinny5_output_paired.cpp` — **original C++ same-key 1–5-round pair generator**
- `source/check_cpp_vectors.cpp` and `skinny_vec_base.cpp` — SKINNY-64-128/192 known-answer tests, both passed
- `results/skinny5_paired_seedA.csv` and `seedB.csv` — **320 actual per-key/per-round result rows**; independent aggregation reproduces the paper's 329 inner-c and 550 XOR five-round counts, 64 million pairs per candidate
- `results/skinny5_paired_summary.{csv,json}` — 1–5R summaries and exploratory bootstrap interval, independently checked for totals and 21/8/3 per-key ordering.

**Important provenance caveat:** The exact two RNG seeds originally used for the seed-A and seed-B CSVs are *not* documented in that archival source. The example command seed shown in its README generated different per-key results on an attempted 2-million-pair/16-key replay. Thus the original raw data are preserved and independently checked, the generator and known-answer harness compile and pass, but a **bit-for-bit reproduction of the original sampling batches has not been established**.

The complete local release candidate `InnerC_Repository_Additions_COMPLETE_EVIDENCE_2026-11-28.zip` now contains 149 files and 141 SHA-256-tracked evidentiary files. Its read-only `python3 verify_additions.py` passes:
- GIFT-64: 64 million pairs per relation, **426 XOR vs 706 inner-c** at round five; original generator and independent encryption test
- SKINNY-64 single-key: 64 million pairs per relation, **550 XOR vs 329 inner-c** at round five; original generator, raw CSVs, known-answer tests
- Exhaustive GL(4,2) analysis, 20,160 matrices, 43 field matrices, 773 better two-round matrices
- 44 archived zero-gap Midori-64/KLEIN solver logs
- Separately identified *11R related-tweakey* SKINNY-64: 468/229/171 events, 32 million pairs per relation

The package retains the original code/CSV files byte-for-byte. Redactions in the other original solver-log copies remove only machine paths and license identifiers; the release provenance file records source and public hashes.

## Final scientific and editorial caveats (not publication blockers for the repository URL)

1. **Completed:** the 149 supplemental files were uploaded, verified, merged into `main`, and the repository made public. The reported local `python3 verify_additions.py` check passed; this check verifies archived hashes and results but does not rerun complete Gurobi searches or the original 64-million-pair simulations.
2. Recover the precise October 29 two-seed provenance, or explain transparently in the release README that the original batch RNG seeds were not retained.
3. A **new** deterministic independent percentile bootstrap in `verification/reproduce_event_statistics.py` recomputes approximate confidence intervals and exact GIFT one-hit thresholds from archived key-level CSVs. Original historical bootstrap script/seed not recovered; do not mislabel the new script as the original.
4. Public access is confirmed. Coauthors should still review the public research records and decide which explicit software/data license, if any, to adopt; the repository currently has no root `LICENSE` file.
5. **Completed in the manuscript candidate:** `DMSrepo` now points to the public canonical repository URL and the data-availability wording is present tense. Amend Appendix H / the SKINNY discussion to disclose missing historical seeds before submission; preserve Professor Stănică's LaTeX comments.

No mathematical content or manuscript formatting has been altered.
