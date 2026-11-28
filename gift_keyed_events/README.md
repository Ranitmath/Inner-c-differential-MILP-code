# Five-round GIFT-64 keyed-encryption experiments

This directory contains the original per-key event counts, a C++17 reduced-round encryption generator, and an encryption test program.

## Data

The four `gift64_rounds_*.csv` files contain sixteen sampled-key contexts each. For every key and candidate relation, 1,000,000 plaintext pairs are evaluated. The candidate labels are:

- `condition=1`: conventional XOR input relation.
- `condition=2`: selected inner-`c` input relation.

Across the four files, the five-round full-output event totals are **426** for XOR and **706** for the inner-`c` candidate, with 64 million pairs per relation.

## Build and test

From the repository root, using a C++17 compiler:

```bash
g++ -O2 -std=c++17 gift_keyed_events/source/gift64_reference_keyed_pairs.cpp -o /tmp/gift64_pairs
/tmp/gift64_pairs 128 1 0x237a1b5d1 > /tmp/gift64_sample.csv
```

The second command runs a small output-format check rather than reproducing the complete experiment. `source/gift64_test_encryption.cpp` is a separate stdin-driven encryption utility, not an automated pass/fail test harness.

## Full sampling parameters

The archived key batches use seeds `0x237a1b5d1`, `0x31415926ab`, `0x7cd64a5f27`, and `0x99463b11b`. The original run specifies 1,000,000 pairs per key and 16 keys for each seed. Store regenerated files outside the tracked data directory and compare them with the archived CSVs before replacing anything.

The saved counts and the finite-sample GIFT one-hit estimates are checked by:

```bash
python3 verify_additions.py
python3 verification/reproduce_event_statistics.py
```

Both verification commands are invoked from the repository root. They read the archived data without rerunning the full encryption campaign.
