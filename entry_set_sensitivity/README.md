# Entry-set sensitivity

This directory compares two first-layer active-output transition sets:

- **restricted:** `a != 0` and `b != 0`;
- **full active-output:** arbitrary `a` and `b != 0`.

The script evaluates the six distinct 4-bit S-boxes used in the manuscript under
all three irreducible degree-4 polynomials (`0x13`, `0x19`, `0x1f`).

Run:

```bash
cd entry_set_sensitivity
python3 scan_entry_set_sensitivity.py
```

The CSV files record the per-multiplier comparison, the per-S-box summary, and the
cases in which the zero-offset row strictly improves the restricted local maximum.
