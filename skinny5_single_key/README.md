# Five-round single-key SKINNY-64/TK3 experiment (29 October 2026)

This folder contains the **original, unchanged** C++ source and per-key event-count
CSVs from `INNERC_REVIEWER_PRECISION_RESOLUTION_2026-10-29(1).zip`.
The first-round pair relation is independently prescribed for each of two candidates:
ordinary XOR with c=1 and inner-c with c=4. The two candidates use different
input generators and different fixed output targets; the **same master tweakey**
is used for both members of every plaintext pair. This experiment is **not**
the Appendix C related-tweakey experiment.

- `source/scalar_skinny5_output_paired.cpp`: SKINNY-64/TK3 generation and 1--5R keyed-output event counter
- `source/skinny_vec_base.cpp` and `source/check_cpp_vectors.cpp`: official known-answer-vector harness (SKINNY-64-128/192)
- `source/indocrypt_skinny_audit_reference.py`: independent Python reference source
- `results/skinny5_paired_seedA.csv`, `seedB.csv`: 160 per-key/condition/round rows each; 32 key contexts total
- `results/skinny5_paired_summary.csv`, `.json`: published aggregate counts and exploratory bootstrap intervals

Check all archived counts from repository root with `python3 verify_additions.py`.
Compile the official SKINNY known-answer tests with:

```bash
g++ -O2 -std=c++17 skinny5_single_key/source/check_cpp_vectors.cpp -o /tmp/skinny_vectors
/tmp/skinny_vectors
```

For a **new experiment** with chosen RNG seed (not an exact replay of the saved data):

```bash
g++ -O3 -std=c++17 skinny5_single_key/source/scalar_skinny5_output_paired.cpp -o /tmp/skinny5
/tmp/skinny5 100000 2 0x47f0b48f0a881233 > /tmp/skinny5_new_sample.csv
```

**Known provenance gap:** The source archive does not identify the exact two RNG
seed values used to produce `skinny5_paired_seedA.csv` and `seedB.csv`. The
example seed shown above does not recreate those particular files. Original
raw CSVs are available and SHA-256-recorded; the original simulation code compiles
and passes known-answer test vectors, but bit-for-bit reproduction of the historical
sampling batches requires the missing seed values or a verified equivalent replay.
