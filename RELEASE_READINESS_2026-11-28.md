# Reproducibility release checklist — Stănică revision (28 November 2026)

**Status: staging only; not submission-ready.** The manuscript and repository `main` branch are unchanged.

## Evidence located and independently checked

The author-supplied `INNERC_FINAL_REVIEW_AND_REPRODUCIBILITY_2026-11-09(1).zip` has 276 archive members. Its SHA-256 manifest passes and its complete `verification/RUN_OFFLINE_CHECKS.sh` passes (GIFT/GL4, SKINNY related-tweakey, Midori/KLEIN Gurobi snapshot). The NOV 9 file should not be uploaded wholesale: it contains an old manuscript and historical research status text.

The **140-file upload candidate** `InnerC_Repository_Additions_UPDATED_2026-11-28.zip`, produced and checked in the authors' ChatGPT workspace, contains 133 SHA-256-tracked evidence files:
- 20,160 GL(4,2) matrix enumeration, 43 distinct multiplier matrices, 773 better GIFT two-round matrix choices
- 44 original Midori-64/KLEIN Gurobi zero-gap profile logs
- GIFT-64 four original keyed-event batches (64 million pairs per relation), reproducing 426 XOR and 706 inner-c five-round events
- **Original GIFT-64 C++ keyed-event generator and independent encryption test recovered from the 9 November archive**, compiled and smoke-tested
- SKINNY-64 *related-tweakey* schedule-coupled witness and ciphertext-event records reproducing 468, 229 and 171 for three independently selected events
- Provenance manifest, privacy screening, read-only verification, and GitHub upload instructions.

All original C++ files and event CSVs in this updated package retain their bytes; original and privacy-screened solver-log hashes are recorded separately.

## Evidence still missing — IMPORTANT

**Five-round single-key SKINNY-64:** the paper reports 329 inner-c and 550 XOR events over 64 million pairs per relation, 32 key contexts. These numbers appear in `audit/SCIENTIFIC_AUDIT.md` in the November 9 archive, but the required **320-row raw per-key/per-round CSV and its exact generator are not present** in its 276 files. The available `output_event_pilot.cpp` and 32-key event CSV concern the **11-round related-tweakey** test and must not be substituted.

Suggested next original archive to inspect: `INNERC_REVIEWER_PRECISION_RESOLUTION_2026-10-29.zip`. The old research conversation says it contained the single-key C++ code and measurements; this description has not yet been validated by inspecting those bytes.

Complete bootstrap interval reproduction code for Section 7 has not been recovered.

## GitHub publication gates

1. Add all files from the verified updated ZIP into this review branch, then run `python3 verify_additions.py`.
2. Inspect the October 29 archive and recover the original single-key SKINNY-64 source and raw data; verify counts, seeds, key schedule and distinction from related-tweakey data.
3. Reconcile the confidence-interval source and sampling assumptions with the final paper.
4. Confirm author agreement, privacy and licensing, then make the finished repository externally readable under the journal's review policy.
5. Replace `DMSrepo` and the data-availability statement only after live external access and included evidence have been checked.

No mathematical, experimental, or manuscript claim is changed by this checklist.
