# Scalar inner-c trail search

This directory contains the scalar-c MILP experiments reported in the manuscript.
For the first nonlinear layer, an active transition is any admissible `(a,b)` with
`b != 0`; the input offset `a` is unrestricted. The implementation uses `(0,0)`
as a sentinel for the separate inactive identity choice; this sentinel is not a
genuine IDDT transition. All subsequent nonlinear layers use the ordinary XOR DDT.

## Files

- `models/`: the 22 cipher/round MILP models used for the headline benchmark.
- `results/poly_13/`: saved solver output for the default multiplication polynomial
  `x^4+x+1` (`0x13`).
- `verification/`: independent trail verifier and verification summaries.
- `run_scalar_experiments.py`: batch driver for the model files.

## Reproduce one instance

```bash
python3 scalar/run_scalar_experiments.py --poly 0x13 --cipher rectangle --rounds 3 --overwrite
```

## Verify the saved headline results

```bash
python3 scalar/verification/verify_scalar_trails.py \
    --results scalar/results \
    --poly 0x13 \
    --out-dir scalar/verification/generated
```

The verifier does not import Gurobi. It reconstructs the saved trails from integer
IDDT/DDT multiplicities and checks the cipher linear layers independently.
