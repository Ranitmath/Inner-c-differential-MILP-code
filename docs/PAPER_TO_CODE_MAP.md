# Manuscript-to-repository correspondence (28 November 2026 audit)

Companion to R. Dutta, B. Mandal and P. Stănică, *MILP search for extended
differential trails in SPN block ciphers* (28 November 2026 manuscript).
This map gives source/evidence locations, not additional scientific claims.

| Manuscript component | Repository paths | Nature of verification |
| --- | --- | --- |
| Scalar-c model, 22 baseline cipher/round cases | `scalar/models/`, `scalar/results/poly_13/`, `scalar/verification/`, `paper_tables/scalar_headline_results.csv` | 22 saved per-instance solver outputs and independent 330 trail checks |
| Entry-set restriction and 4-bit local spectra | `entry_set_sensitivity/`, `local_spectra/`, `paper_tables/` | saved scalar and S-box-level CSVs; separate `a=0` control |
| GIFT-64 five-round 16.4150 minimum and optimality discussion | `scalar/results/poly_13/gift64_r5/`, `gift_optimality/` | original solver records, selected witnesses, field-multiplier class bounds; not an export of Gurobi's internal search tree |
| Midori-64 and KLEIN four-round three-polynomial sweeps | `extended_4round/`, `four_round_solver_logs/` | 22 distinct zero-gap solver logs per cipher, mapping to 45 labelled cases per cipher |
| RECTANGLE four-round polynomial `0x13` | `rectangle4_certificates/` | 15 labelled multipliers represented by eight directly solved profiles and seven inverse-profile identities; original source, saved trails and read-only verifier |
| Two-round GL(4,2) non-scalar comparison | `gl4/` | 20,160 maps; original generator, 20,160-row CSV and independent verifier |
| GIFT-64 five-round keyed-output events | `gift_keyed_events/` | archived original C++ generator and four 16-key CSV batches; 426 XOR/706 inner-c |
| GIFT one-hit probabilities, budget table and GIFT/SKINNY bootstrap CIs | `verification/reproduce_event_statistics.py` plus original event CSVs | **new** fixed-seed independent verification; exact GIFT threshold rows; bootstrap intervals agree approximately, but historical bootstrap program was not recovered |
| SKINNY-64 five-round single-key output events | `skinny5_single_key/` | original source, known-answer test harness and both per-key CSV batches; 550 XOR/329 inner-c; **two original sampling RNG seeds unavailable** |
| SKINNY-64 related-tweakey Appendix C | `related_tweakey/`, `skinny_schedule/` | schedule-aware MILP, related-master witnesses, linear-support certificates and the separate 11R output events 468/229/171 |
| Auditable local raw solver records and source hashes | `MANIFEST.sha256`, `SOURCE_PROVENANCE.csv`, `REDACTION_CHANGED_FILES.txt` | baseline manifest plus 141 recorded supplemental evidentiary file hashes |

## Coverage of the 27 manuscript scalar-c table rows

The original `scalar/` driver has **22** explicit cipher/round model files:
PRESENT 2–7R (6), GIFT-64 2–5R (4), GIFT-128 2–4R (3),
RECTANGLE 2R,3R,5R (3), KLEIN 2–3R (2),
and SKINNY-64 2–5R (4). These total 22.

The remaining **five** table rows use separate exact-projection work:
Midori-64 2R, 3R and 4R; KLEIN 4R; and RECTANGLE 4R.
The Midori/KLEIN `extended_4round/` sources support earlier-round
bounds and the 4R sweeps. The original RECTANGLE 4R code and 15-case
solver-status summary were recovered from the authors' 29 October
archive and committed to the audit branch as
`rectangle4_certificates/` (commit `12a5752`). It contains eight
direct representative profiles and seven inverse-profile
identifications, **not** 15 separate optimizer reruns. Its original
model and saved records are distinct from `scalar/`'s existing
RECTANGLE 2R/3R/5R files. These additional files become part of
public `main` after the audit pull request is merged.

## Minimal reviewer workflow

```sh
python3 verify_additions.py
python3 rectangle4_certificates/verify_rectangle4_saved.py
python3 verification/reproduce_event_statistics.py
python3 gl4/source/verify_gl4_independent.py
python3 extended_4round/verify_4round_summaries.py
```

All five commands above require only Python's standard library (the GL4
verification is an exhaustive local computation). The last checks saved
summaries without a solver. To reproduce optimization runs, install
Gurobi and a valid license; for RECTANGLE's independent HiGHS model,
install NumPy and SciPy. Original 64-million-pair experiments require
a C++17 compiler and substantial CPU time.

**Interpretation:** A stored zero-gap solver log is evidence of the
solver-reported optimum for the stated MILP, not a cryptographic
differential-hull probability or a formally exported solver proof.
The tested GIFT and SKINNY events have different preselected input
relations and output targets. Single-key and related-tweakey SKINNY
results have different oracle assumptions and must be kept separate.

**Historical limitations:** The original two SKINNY 5R sampling seeds
and original confidence-interval scripts were not recovered. The
new independent bootstrap seed is not an original encryption seed.
There is no root `LICENSE` yet; the authors should decide the
redistribution license together before asserting permissive reuse.
