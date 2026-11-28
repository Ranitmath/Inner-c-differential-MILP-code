# Reproducibility release checklist — Stănică revision (28 November 2026)

This branch is a **pre-submission staging branch**, not the public data-release version.

## Already in the default branch
- Scalar inner-c MILP models and verification records
- Entry-offset sensitivity and local spectra
- Midori-64/KLEIN four-round programs and numerical summaries
- Fixed-support SKINNY related-tweakey models

## Recovered from authors' original computation archives; not yet uploaded here
- Full GL(4,2) 20,160-map enumeration, C++ and independent Python verifier
- The 44 zero-gap Gurobi projected-profile logs (22 per 4R cipher)
- Four GIFT-64 keyed-event CSV batches, 64 million pairs/relation, reproducing 426 XOR and 706 inner-c five-round output events
- GIFT-64 representative multiplier proof logs and saved reference trails
- Related-TK3 SKINNY-64 schedule-coupled source/witnesses and 32-million-pair event CSV, reproducing 468 / 229 / 171 for three separately selected events

The original files have been assembled into a local supplemental archive with a SHA-256 provenance index, an offline verification script, and a second privacy-screened release candidate. The supplemental archive must be copied into this branch and reviewed before release.

## Unresolved underlying evidence
- Five-round **single-key** SKINNY-64 input/output event data and exact driver for the 329 inner-c / 550 XOR counts.
- GIFT-64 64-million-pair output-event generator source (the original per-key counts are available).
- Complete source for all reported bootstrap uncertainty intervals.

These gaps should not be hidden by citing related-tweakey SKINNY data as if they were the five-round single-key experiment.

## Before updating the manuscript
- Upload and verify the recovered supplemental files; check licences and external-read access.
- Obtain and verify the missing five-round SKINNY experiment files and remaining event-generation sources.
- Make the finished repository readable to reviewers according to journal requirements.
- Only then replace the DMSrepo placeholder and the data-availability text.

No paper content or mathematical result is altered on this branch.
