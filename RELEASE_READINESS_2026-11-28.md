# Reproducibility release checklist — Stănică revision (28 November 2026)

**Status: reviewed 149-file evidence supplement committed and confirmed on the private GitHub review branch; public release pending.** The original manuscript and repository `main` branch remain unchanged. Git commit `14675ad893b801a64ec07346f51348bc3b0e596a` contains the supplemental evidence; the review branch's README was subsequently updated for navigation.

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

## Remaining pre-publication actions

1. **Completed 28 November 2026:** the 149 supplemental files were committed and pushed to this review branch. A fresh remote tree check confirmed the original GIFT/SKINNY raw data and 48 uploaded Gurobi log files. The author executed `python3 verify_additions.py` successfully before committing. A fresh-clone verification after the push is still recommended before a publication release.
2. Recover the precise October 29 two-seed provenance, or explain transparently in the release README that the original batch RNG seeds were not retained.
3. If claiming exact reproduction of confidence intervals, include the underlying bootstrap implementation/seed or mark the reported interval as exploratory. The raw key-level counts are available to compute a new reproducible bootstrap.
4. Review privacy/licensing, then publish or provide journal-authorized external access after coauthor approval; currently the main repository is private.
5. **Only after the GitHub evidence is actually uploaded and externally accessible**, insert its verified URL into `DMSrepo` and the paper's Data and code availability statement.

No mathematical content or manuscript formatting has been altered.
