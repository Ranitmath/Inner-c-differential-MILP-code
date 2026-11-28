# Supplemental replication files for *MILP search for extended differential trails in SPN block ciphers*

Authors: Ranit Dutta, Bimal Mandal, Pantelimon Stănică. This supplement is incorporated into the authors' **existing** repository `Ranitmath/Inner-c-differential-MILP-code`; it does not replace the code already there.

This public reproducibility supplement was assembled from archived computations (29 October–5 November 2026). All mathematical source files and empirical CSV data remain unchanged. Before release, original raw solver logs and provenance JSON were sanitized **only** to remove machine-private paths and academic-license identifiers. `SOURCE_PROVENANCE.csv` records both original archive SHA-256 digests and public-release SHA-256 digests, sizes, and redaction flags. The archives themselves are retained by the authors; they are not included here.

## Contents and correspondence to the 30-page revised manuscript

| Directory | Actual records | Corresponding result |
| --- | --- | --- |
| `gl4/` | Complete 20,160-row GL(4,2) matrix survey, original C++ source, independent Python verifier | Section 6, Proposition 5, 43 distinct field-multiplier matrices and 773 better GIFT two-round matrices |
| `gift_optimality/` | Five-round GIFT-64 solver logs and exact results for four multiplier representatives; pre-existing certified results for c=1,2,3; segment bounds, solver source and warm starts | Section 6 and Appendix A; **a collection of original numerical records, not a formal branch-and-bound proof object** |
| `four_round_solver_logs/` | 22 projected-profile Gurobi logs per cipher (44 total), each reporting an optimum at zero gap; 45-row summaries per cipher | Midori-64 and KLEIN four-round sweeps and Appendix A |
| `gift_keyed_events/` | Four CSVs and the original keyed-pair C++ generation/test source, each CSV with 16 key samples, 10^6 pairs per relation and per key, rounds 1–5 | GIFT-64 Section 7 counts (426 XOR vs 706 inner-c at round 5), Tables 7 and 8 |
| `skinny5_single_key/` | Original seed-A/seed-B per-key CSVs (160 rows each), standalone C++ SKINNY-64/TK3 generator, known-answer test harness, original summary | Section 7, Table 9: 64 million pairs per relation, 329 inner-c and 550 XOR five-round events |
| `skinny_schedule/` | Exact related-master-tweakey MILP code, original trail witnesses and data, C++ event source, linear support certificates, and 32-key ciphertext-event CSV | **Related-tweakey** SKINNY-64 in Appendix C, Tables C6–C9 (468 / 229 / 171 output events) |

## Verification commands

From the root of this supplement, run:

```bash
python3 verify_additions.py
```

This read-only check verifies SHA-256 provenance, the GIFT 64-million-pair totals and finite-sample unbiased one-hit estimates at Q=2^19, both the single-key five-round SKINNY-64 64-million-pair counts and the separate related-tweakey 32-million-pair counts, the 44 zero-gap solver logs, and independently recomputes the GL(4,2) survey.

To check the SKINNY-64 event-record counts and compile its official known-answer vector harness:

```bash
python3 verify_additions.py
g++ -O2 -std=c++17 skinny5_single_key/source/check_cpp_vectors.cpp -o /tmp/skinny_vectors
/tmp/skinny_vectors
```

The original seed-A and seed-B CSVs are preserved **without modifications**. Do not label the included example-seed command as an exact replay of those CSVs.

To run just the full independent matrix enumeration:

```bash
python3 gl4/source/verify_gl4_independent.py
```

To recheck the stored SKINNY schedule-coupled characteristics (with NumPy/SciPy installed if required by the selected command):

```bash
cd skinny_schedule
python3 verify_optimized_trails.py
python3 linear_support_certificate.py
```

The C++ programs require a C++17 compiler. Gurobi reoptimization requires a licensed Gurobi installation. Archived solver logs document the computations; they do not replace an independent solver rerun.

## Reproducibility scope and remaining historical limitations

1. **SKINNY-64 five-round single-key event data (recovered):** The original 29 October reviewer-resolution bundle contains the standalone C++ code, two original per-key CSV batches and summary, now included under `skinny5_single_key/`. Summing 320 records independently reproduces 329 inner-c and 550 XOR five-round events across 64 million plaintext pairs per relation and the 21/8/3 key-level ordering. The original C++ key-schedule reference harness passes both published full-round SKINNY-64-128/192 known-answer tests. **Limitation:** the precise two RNG seed values used for `seedA.csv` and `seedB.csv` are not recorded in the source archive; `0x47f0b48f0a881233` in its README is an example command and did not reproduce the original CSVs when replayed. Therefore exact byte-for-byte re-generation of the archived random sampling campaign is not yet established, although the original raw data and generator are present.
2. **GIFT-64 five-round event generation code:** Recovered from the 9 November archive and included in `gift_keyed_events/source/`, with the original C++ encryption test. The saved 64-key CSV measurements and generator now appear together, although a new complete 64-million-pair rerun has not been performed in this session.
3. **Key-level bootstrap:** The original bootstrap scripts and historical resampling seeds were not recovered. A newly written, independently checked standard-library script (`verification/reproduce_event_statistics.py`) now applies a fixed-seed paired key-cluster percentile bootstrap to the **original saved per-key CSVs**. Its intervals agree with the manuscript's exploratory rounded intervals up to Monte Carlo/resampling variation. It also exactly reconstructs the three GIFT unbiased one-hit budget thresholds. This is a new verification, **not** proof that the original bootstrap algorithm or historical bootstrap seed has been recovered.
4. **Publication status as checked on 28 November 2026:** The evidence supplement is merged into `main` and `https://github.com/Ranitmath/Inner-c-differential-MILP-code` is public. Solver logs have been privacy-screened for machine paths and academic-license identifiers. Public access does not replace coauthor review of repository content or a license decision.

Any remaining provenance limitations should be disclosed rather than described as fully independently reproduced.

## Historical merge notes (already completed)

Keep the existing scalar MILP, entry-set, local spectra, related-tweakey baseline, and Midori/KLEIN scripts; they are not duplicated here. Copy the directories in this supplement into the repository root. The `skinny_schedule/` programs intentionally retain their original flat layout because they load witness and source files from the same working directory. The `gift_optimality/` code retains the original expected `source/` and `reference/` relative paths.

The original 149-file supplemental archive was committed on the authors' reproducibility review branch on 28 November 2026 and subsequently merged into public `main`. The canonical public URL is `https://github.com/Ranitmath/Inner-c-differential-MILP-code`. Run `python3 verify_additions.py` on a fresh checkout; run `python3 verification/reproduce_event_statistics.py` to check independently recalculated confidence intervals and GIFT one-hit thresholds.

## Redaction scope

The released solver logs differ from their archived originals **only in local machine paths and academic-license identifying metadata**. Numeric optimization results, solver-gap lines, trial counts, code, CSVs, and saved transition data are not modified. Original-file and release-file digests are both recorded in `SOURCE_PROVENANCE.csv`.


## Original GIFT-64 sampling generator recovered (28 November audit)

The previously missing original five-round *keyed sampling* C++ generator was recovered from the authors' 9 November reproducibility archive; it was not present in the original 28 November supplemental package. It is now included **byte-for-byte** as `gift_keyed_events/source/gift64_reference_keyed_pairs.cpp`, with its original independent-test program `gift64_test_encryption.cpp`. Both are recorded in `SOURCE_PROVENANCE.csv`.

Compile and perform a small smoke check (not the complete 64-million-pair run):

```bash
g++ -O2 -std=c++17 gift_keyed_events/source/gift64_reference_keyed_pairs.cpp -o /tmp/gift64_keyed_pairs
/tmp/gift64_keyed_pairs 128 1 0x237a1b5d1 > /tmp/gift64_smoke.csv
```

To reproduce the recorded original sampling campaigns from scratch, run the generator with **1,000,000 pairs per key and 16 keys** for each of the four original seeds `0x237a1b5d1`, `0x31415926ab`, `0x7cd64a5f27`, and `0x99463b11b`. The four full runs yield 64 million pairs *per relation*. The saved CSVs are already included and checked by `verify_additions.py`; the smoke check only tests executable format and does not prove the full original empirical count.

**Resolved by the 29 October archive:** The single-key SKINNY-64 C++ generator and raw 329/550 data are now present under `skinny5_single_key/`. The precise two archive RNG seeds, however, remain unrecorded. Related-tweakey records remain separate. The original bootstrap program is still unlocated, but the new independent reproducibility script is available.
