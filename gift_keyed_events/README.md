# Five-round GIFT-64 single-key output-event measurements

The four `gift64_rounds_*.csv` files are the original per-key/round samples described in the revised manuscript. They contain sixteen key contexts per seed, 1,000,000 plaintext pairs per key and per candidate, with five output-difference events tracked. The XOR candidate is labeled `condition=1` and the inner-c candidate `condition=2`.

`source/gift64_reference_keyed_pairs.cpp` is the original independently implemented reduced-round keyed encryption and event generator recovered from the 9 November archival package. `source/gift64_test_encryption.cpp` is its accompanying test implementation. These files are reproduced byte-for-byte with provenance in `SOURCE_PROVENANCE.csv`.

Requirements: g++ with C++17. Build and smoke-test:

```bash
g++ -std=c++17 -O2 gift_keyed_events/source/gift64_reference_keyed_pairs.cpp -o gift64_pairs
./gift64_pairs 128 1 0x237a1b5d1 > smoke.csv
```

For the four full experimental batches use:

```bash
for seed in 0x237a1b5d1 0x31415926ab 0x7cd64a5f27 0x99463b11b; do
  ./gift64_pairs 1000000 16 "$seed" > "gift64_rounds_${seed#0x}.csv"
done
```

Run `python3 verify_additions.py` from the repository root to independently check the saved CSV counts and the finite-sample point estimates. The complete 64-million-pair C++ campaigns can require substantial CPU time. Do not overwrite the saved original CSV files without comparing the resulting checksums.
