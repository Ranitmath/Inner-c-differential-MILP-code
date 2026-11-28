# MILP search for extended differential trails in SPN block ciphers

**Research artifact for** *MILP search for extended differential trails in SPN block ciphers*
(Ranit Dutta, Bimal Mandal, Pantelimon Stănică; manuscript version 28 November 2026).

**Offline verification commands from the repository root:**
```bash
python3 verify_additions.py
python3 rectangle4_certificates/verify_rectangle4_saved.py
python3 verification/reproduce_event_statistics.py
```
The second command is a deterministic, **new** independent key-cluster
bootstrap audit, not the unrecovered historical bootstrap program. It
recomputes the GIFT-64 five-round event ratio and unbiased one-hit
probabilities, the three GIFT one-hit budget thresholds, and the SKINNY-64
five-round single-key event ratio. Run `--help` to change the bootstrap
replicate count or new bootstrap seed. The historical SKINNY-64 generator
seed values remain unknown.
These checks validate the recorded evidence hashes, RECTANGLE 4R certificates,
empirical event-count totals, the exhaustive four-bit linear-map survey, and
archived solver log status.
It is **not** a new end-to-end Gurobi or 64-million-pair computation.
For the pre-existing scalar MILP results and exact 4-round drivers, see the
commands below and `REPRODUCIBILITY.md`.

**Important:** The full original random seeds for the archived SKINNY-64
five-round *single-key* sampling batches were not retained; the raw key-level
CSV data and original generator are included. The archive also does not contain
a complete standalone bootstrap script for every reported interval.
The standard single-key experiment and the separate related-tweakey experiment
are not interchangeable. See `REPRODUCIBILITY_ADDITIONS.md` for exact scope and
`SOURCE_PROVENANCE.csv` for original and privacy-screened file digests.

This repository contains the code and saved computational results accompanying the
paper on extended differential trail searches in substitution-permutation networks.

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
- `rectangle4_certificates/` — four-round RECTANGLE SciPy/HiGHS model,
  15-multiplier certificate table (eight directly solved representative profiles),
  archived solutions, and independent saved-record verifier.
- `paper_tables/` — compact CSV summaries corresponding to the numerical results
  reported in the manuscript.
- `gl4/` — exhaustive 20,160-map four-bit linear-basis enumeration, original
  C++ source, saved CSV, and independent Python verifier.
- `gift_optimality/` — GIFT-64 five-round original optimization records, solver
  outputs, certified references and analysis code.
- `four_round_solver_logs/` — archived privacy-screened 4-round
  Midori-64 and KLEIN Gurobi logs (22 each) and summary CSVs.
- `gift_keyed_events/` — four original GIFT-64 keyed-pair batches and their C++
  event generator: 426 XOR and 706 inner-c events at round five across
  64 million pairs per relation.
- `skinny5_single_key/` — SKINNY-64 five-round *single-key* original C++
  experiment and 320 raw CSV records: 550 XOR and 329 inner-c events across
  64 million pairs per relation; original batch RNG seeds not documented.
- `skinny_schedule/` — separate SKINNY-64 *related-tweakey* model, schedule
  witnesses, source, and 32-key output-event data.
- `REPRODUCIBILITY_ADDITIONS.md`, `SOURCE_PROVENANCE.csv`, and
  `verify_additions.py` — evidence-to-paper guide, source-file digests, and
  independent offline checks.

The independent sampling datasets are grouped by model: the five-round
single-key experiment (`skinny5_single_key/`) and the separate eleven-round
related-tweakey experiment (`skinny_schedule/`) must not be conflated.

## Requirements

- Python 3
- `gurobipy`
- a working Gurobi license for the baseline Gurobi MILP searches
- optional NumPy and SciPy for rerunning the RECTANGLE HiGHS model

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

## Reproducibility scope

The first-layer affine inner-c relation is a selected trail-search input model,
not a general fixed-key differential distribution statement. Event-frequency
measurements use actual reduced-round encryption with separately specified
candidate relations and targets. Numerical trail weights are not by themselves
proven full-cipher differential probabilities.

Gurobi is required to rerun integer optimization; its license is not provided.
C++17 is needed for the original keyed-event generators. The archived
`*.gurobi.log` files retain original numerical status and are included for
auditing (not regenerated by `verify_additions.py`).

See the [manuscript-to-code evidence map](docs/PAPER_TO_CODE_MAP.md),
[supplemental evidence and limitations](REPRODUCIBILITY_ADDITIONS.md),
[original repository verification notes](REPRODUCIBILITY.md), and
[public reproducibility audit record](RELEASE_READINESS_2026-11-28.md).

The historical `UPLOAD_TO_GITHUB.md` and `GITIGNORE_SUGGESTIONS.txt`
describe the authors' 28 November upload procedure and are retained for
provenance; neither is required by reviewers. The files listed in
`MANIFEST.sha256` cover the original baseline snapshot; supplemental
files are checked against `SOURCE_PROVENANCE.csv` using
`verify_additions.py` (a single all-files manifest is not claimed).
