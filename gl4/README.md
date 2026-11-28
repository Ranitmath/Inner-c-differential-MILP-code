# Four-bit linear-map comparison

This directory contains an exhaustive comparison of invertible linear maps on four-bit words for the two-round GIFT-64 trail-search setting.

- `reference/certified/GL4_GIFT_ALL_LINEAR_MAPS.csv`: 20,160 invertible maps and associated results.
- `reference/certified/GL4_GIFT_SUMMARY.txt`: aggregate counts.
- `source/gl4_sensitivity.cpp`: original C++ implementation.
- `source/verify_gl4_independent.py`: independent Python enumeration and consistency checks.

The recorded enumeration identifies 43 matrices corresponding to field multiplications and 773 maps with a lower two-round GIFT-64 trail weight than the scalar-`c` baseline under the stated search model.

From the repository root:

```bash
python3 gl4/source/verify_gl4_independent.py
```

The verifier requires Python 3 and does not require an MILP solver. The analysis compares local two-round trail-search weights; it is not a complete cipher differential probability evaluation.
