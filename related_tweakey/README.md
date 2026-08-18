# SKINNY-64 related-tweakey experiments

This directory contains the fixed-support SKINNY-64 related-tweakey experiments
reported in the manuscript. The three cases are evaluated under the irreducible
polynomials `0x13`, `0x19`, and `0x1f`.

The saved results comprise nine polynomial/case combinations. The independent
verifier checks the active support, first-layer IDDT multiplicities, later-round
DDT multiplicities, the related-tweakey recurrence, the final state, and the
reconstructed trail weight. All nine saved best trails verify successfully.

## Reproduce

```bash
cd related_tweakey
python3 run_related_tweakey_experiments.py --threads 4 --time-limit 3600
python3 summarize_related_tweakey_results.py
python3 verify_related_tweakey_results.py
```

The solver requires `gurobipy`; the independent verifier itself does not solve a
MILP.
