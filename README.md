# MILP Search for Extended Differential Trails in SPN Block Ciphers

Source code and experimental data accompanying the manuscript *MILP Search for Extended Differential Trails in SPN Block Ciphers* by Ranit Dutta, Bimal Mandal, and Pantelimon Stănică.

## Overview

The implementation searches for reduced-round differential trails in substitution–permutation networks using mixed-integer linear programming (MILP). In the first nonlinear layer, the selected input relation is $x' = cx \oplus a$, with nonzero field multiplier $c$ and cell offset (a). Subsequent nonlinear layers use the conventional XOR difference distribution table (DDT).

The search model admits first-layer transitions with nonzero output difference and arbitrary input offset. Its separate inactive-state choice is represented internally by a `(0,0)` sentinel, which is **not** an entry of the inner-$c$ difference distribution table (IDDT).

The repository includes scalar-$c$ experiments, four-round extensions, linear-map comparisons, solver output, and reduced-round keyed-encryption measurements. The optimized trail weights and the empirical event frequencies are distinct quantities.

## Repository structure

| Directory | Contents |
| --- | --- |
| [`scalar/`](scalar/) | Scalar-$c$ MILP models, 22 baseline cipher/round instances, solver output, and trail verification |
| [`extended_4round/`](extended_4round/) | Exact four-round Midori-64 and KLEIN models and three-polynomial summaries |
| [`rectangle4_certificates/`](rectangle4_certificates/) | Four-round RECTANGLE solver source, multiplier results, and saved records |
| [`related_tweakey/`](related_tweakey/) | SKINNY-64 related-tweakey MILP experiments and verification |
| [`skinny_schedule/`](skinny_schedule/) | Schedule-constrained SKINNY trail data, witnesses, and output-event measurements |
| [`gift_optimality/`](gift_optimality/) | GIFT-64 five-round optimization sources and solver records |
| [`gl4/`](gl4/) | Exhaustive four-bit invertible linear-map comparison for GIFT-64 |
| [`gift_keyed_events/`](gift_keyed_events/) | GIFT-64 keyed-encryption experiments and per-key counts |
| [`skinny5_single_key/`](skinny5_single_key/) | Five-round single-key SKINNY-64 experiments and per-key counts |
| [`entry_set_sensitivity/`](entry_set_sensitivity/) | First-layer transition-set comparisons |
| [`local_spectra/`](local_spectra/) | Four-bit S-box IDDT multiplicity spectra |
| [`four_round_solver_logs/`](four_round_solver_logs/) | Archived Midori-64 and KLEIN four-round Gurobi logs |
| [`paper_tables/`](paper_tables/) | CSV summaries corresponding to manuscript results |
| [`verification/`](verification/) | Independent statistical calculations from archived event counts |

For experiment-level correspondence with the manuscript, see [Manuscript result index](docs/PAPER_TO_CODE_MAP.md).

## Requirements

- Python 3 for the verification scripts.
- Gurobi and a valid license for the Gurobi MILP experiments (`gurobipy` is listed in [`requirements.txt`](requirements.txt)).
- NumPy and SciPy for the separate SciPy/HiGHS optimization programs.
- A C++17 compiler for the keyed-encryption generators and applicable tests.

The checks below use the Python standard library and do not require a Gurobi license. Reoptimizing the MILP instances requires the indicated solver dependencies.

## Verify archived results

From a fresh checkout:

```bash
git clone https://github.com/Ranitmath/Inner-c-differential-MILP-code.git
cd Inner-c-differential-MILP-code

python3 verify_additions.py
python3 rectangle4_certificates/verify_rectangle4_saved.py
python3 verification/reproduce_event_statistics.py
(cd extended_4round && python3 verify_4round_summaries.py)
```

The first script checks archived file digests, event-count totals, the four-bit linear-map enumeration, and selected solver-log statuses. The RECTANGLE script checks the stored four-round records. The statistical script independently computes GIFT-64 and SKINNY-64 event statistics using a fixed bootstrap seed; it is not the original sampling program.

To check the baseline file manifest, use `shasum -a 256 -c MANIFEST.sha256` on macOS or `sha256sum -c MANIFEST.sha256` on Linux.

See [Reproducibility](REPRODUCIBILITY.md) for the verification scope, cipher-specific execution commands, and dependencies.

## Reproduce optimization experiments

The baseline scalar-$c$ searches use the polynomial `0x13` ($x^4+x+1$). For example, to rerun the three-round RECTANGLE instance:

```bash
python3 -m pip install -r requirements.txt
python3 scalar/run_scalar_experiments.py --poly 0x13 --cipher rectangle --rounds 3 --overwrite
```

To verify the saved scalar trails without solving new MILPs:

```bash
python3 scalar/verification/verify_scalar_trails.py \
  --results scalar/results --poly 0x13 \
  --out-dir scalar/verification/generated
```

Additional optimization instructions are given in the relevant subdirectory READMEs. Reproducing the full experimental campaigns requires substantially more computation than checking the archived outputs.

## Data and reproducibility

Recorded empirical totals include 426 XOR and 706 inner-$c$ events for five-round GIFT-64, and 550 XOR and 329 inner-$c$ events for five-round single-key SKINNY-64, each from 64 million sampled pairs per relation. The SKINNY related-tweakey measurements are a separate experiment with different assumptions; they are not interchangeable with the single-key data.

The original RNG seeds for the two archived SKINNY-64 single-key batches were not retained. The original key-level datasets and generating program are included, but exact replay of those two sampling batches is not established. The confidence-interval script in `verification/` is an independent reconstruction rather than the original bootstrap implementation.

Saved optimization statuses describe the specified MILP models; they do not constitute independent formal proof certificates or establish complete differential-hull probabilities. The repository records the original and published digests for 141 supplemental evidence files in [`SOURCE_PROVENANCE.csv`](SOURCE_PROVENANCE.csv).

## Citation

If you use the code or data, cite the accompanying manuscript. Machine-readable citation metadata are provided in [`CITATION.cff`](CITATION.cff).

## License

No software or data redistribution license is currently specified. Public access to the repository does not by itself grant reuse rights.
