# Five-round SKINNY-64 single-key experiments

This directory contains the C++ implementation and archived per-key event counts for the five-round SKINNY-64/TK3 experiment.

The two candidate plaintext-pair relations are conventional XOR (`c=1`) and the selected inner-`c` relation (`c=4`). The candidates have separately specified input generation rules and fixed output targets. Both members of each pair use the same master tweakey; this experiment is distinct from the related-tweakey experiments in `related_tweakey/` and `skinny_schedule/`.

## Contents

- `source/scalar_skinny5_output_paired.cpp`: paired-input generation and 1–5-round output-event counting.
- `source/skinny_vec_base.cpp` and `source/check_cpp_vectors.cpp`: SKINNY-64-128/192 known-answer test harness.
- `source/indocrypt_skinny_audit_reference.py`: independent Python cipher reference.
- `results/skinny5_paired_seedA.csv` and `results/skinny5_paired_seedB.csv`: two 160-row experimental batches (32 sampled-key contexts in total).
- `results/skinny5_paired_summary.csv` and `.json`: aggregate event counts and reported statistical summaries.

At five rounds, the stored samples contain **550 XOR** events and **329 inner-`c`** events, from 64 million plaintext pairs per relation.

## Verify the archived records

From the repository root:

```bash
python3 verify_additions.py
g++ -O2 -std=c++17 skinny5_single_key/source/check_cpp_vectors.cpp -o /tmp/skinny_vectors
/tmp/skinny_vectors
```

## Generate an independent sample

```bash
g++ -O3 -std=c++17 skinny5_single_key/source/scalar_skinny5_output_paired.cpp -o /tmp/skinny5_pairs
/tmp/skinny5_pairs 100000 2 0x47f0b48f0a881233 > /tmp/skinny5_new_sample.csv
```

The two original random seeds used for the archived `seedA` and `seedB` sampling batches were not recorded. The example above generates an independent sample; it does not reproduce the original batches byte-for-byte. Their raw per-key results and the original experiment implementation are preserved.
