# MILP Search for Inner-c Differential Trails in SPN Block Ciphers

This repository contains the code and saved computational results accompanying the
paper on MILP search for inner-c differential trails in substitution-permutation
networks.

The model applies an inner-c difference table only at the first nonlinear layer,
where the two inputs satisfy `x' = c*x xor a`.  The resulting output XOR
difference is then propagated through the remaining rounds with the ordinary DDT.
For the first layer, the active-output transition set contains every admissible
`(a,b)` with `b != 0`; the input offset `a` may be zero. Inactivity is represented
separately by an identity choice. The implementation labels that inactive choice
with the sentinel `(0,0)`; this sentinel is not interpreted as a genuine IDDT
transition.

## Repository layout

- `scalar/` — scalar-c MILP models, saved solver outputs, and independent
  verification for the 22 headline cipher/round instances.
- `entry_set_sensitivity/` — comparison of the restricted entry set
  (`a != 0, b != 0`) with the full active-output entry set (`b != 0`, arbitrary
  `a`) under the three irreducible degree-4 polynomials.
- `local_spectra/` — active-output IDDT spectra for the six distinct 4-bit S-boxes
  used in the experiments.
- `related_tweakey/` — fixed-support SKINNY-64 related-tweakey MILP experiments
  and independent verification.
- `extended_4round/` — exact projected-boundary 4-round Midori-64 and KLEIN
  models, all-polynomial drivers, saved summaries, and summary checks.
- `paper_tables/` — compact CSV summaries corresponding to the numerical results
  reported in the manuscript.

The repository intentionally excludes exploratory computations that are not used
in the paper.

## Requirements

- Python 3
- `gurobipy`
- a working Gurobi license for the MILP searches

Install the Python dependency with

```bash
python3 -m pip install -r requirements.txt
```

The independent verification scripts do not require Gurobi unless explicitly
stated otherwise.

## Scalar benchmark

The 22 saved headline instances use the multiplication polynomial
`x^4+x+1` (`0x13`).  Each saved log contains the searches for all nonzero
multipliers `c = 1,...,15`.

To reproduce one instance:

```bash
python3 scalar/run_scalar_experiments.py \
    --poly 0x13 \
    --cipher rectangle \
    --rounds 3 \
    --overwrite
```

To independently verify all saved scalar trails:

```bash
python3 scalar/verification/verify_scalar_trails.py \
    --results scalar/results \
    --poly 0x13 \
    --out-dir scalar/verification/generated
```

For the saved headline data, the verifier reconstructs and checks all 330
multiplier-specific trails (22 instances times 15 multipliers).

## Entry-set sensitivity and local spectra

```bash
cd entry_set_sensitivity
python3 scan_entry_set_sensitivity.py
```

The generated tables compare the restricted and full active-output entry sets for
all six S-boxes and all three irreducible degree-4 polynomials.

## SKINNY-64 related-tweakey experiments

```bash
cd related_tweakey
python3 run_related_tweakey_experiments.py --threads 4 --time-limit 3600
python3 summarize_related_tweakey_results.py
python3 verify_related_tweakey_results.py
```

The saved verification summary contains all nine combinations of three
polynomials and three related-tweakey cases; all nine saved best trails verify.

## Exact 4-round Midori-64 and KLEIN extensions

The diffusion-heavy 4-round extensions use exact boundary projection, redundant
branch-number strengthening, certified partial-round lower bounds,
projected-profile grouping, and exact XOR encodings.  See `extended_4round/README.md` for the
mathematical reductions and reproduction commands.

The completed all-polynomial sweeps contain 45 `(polynomial,c)` cases per cipher.
The final global 4-round minima are:

- Midori-64: `29.10264714601374` (ordinary `c=1` weight `32`).
- KLEIN: `30.67807190511264`, attained for polynomial `0x1f` at
  `c in {0x2,0xf}` (ordinary `c=1` weight `31`).

Both sweeps were certified OPTIMAL for all 45 cases.  The complete final
summaries are included in `extended_4round/results/`; run
`extended_4round/verify_4round_summaries.py` to check their row counts,
uniqueness, solver status, and reported minima.

## Interpretation of saved weights

The MILP objective uses logarithmic transition weights.  Reported trail
probabilities in the verification summaries are reconstructed independently from
integer IDDT/DDT multiplicities.  Where raw solver output is included, it is
retained so that the solver status, objective, bound, and printed gap can be
inspected directly.
