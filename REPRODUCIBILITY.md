# Reproducibility notes

The saved scalar solver outputs correspond to the default multiplication
polynomial `0x13`.  The independent verifier checks every printed transition and
reconstructs each trail probability from integer multiplicities.

The related-tweakey directory contains saved solver outputs for `0x13`, `0x19`,
and `0x1f`, together with an independent verifier for the nine reported cases.

The `extended_4round/` directory contains the exact reduced 4-round Midori-64 and
KLEIN models used for the diffusion-heavy extensions.  The reductions project
free first-round offsets and free final S-box outputs, omit the final invertible
linear layer, add only redundant valid branch-number inequalities/lower bounds,
and group equivalent projected first-layer profiles.  These operations preserve
the optimum of the stated trail-search problem.

The complete final all-polynomial summaries are included as

- `extended_4round/results/midori4_allpoly_summary.csv` (45/45 OPTIMAL), and
- `extended_4round/results/klein4_allpoly_summary.csv` (45/45 OPTIMAL).

Check both completed sweeps with

```bash
cd extended_4round
python3 verify_4round_summaries.py
```

The expected headline output is 45/45 unique OPTIMAL rows for each cipher, with
global minima `29.10264714601374` for Midori-64 and `30.67807190511264` for
KLEIN.

`extended_4round/merge_klein_final_summary.py` is retained as an optional
provenance utility: when the sequential-master summary and the two independently
solved projected-profile logs are available, it reconstructs the included final
45-row KLEIN summary and checks that the final profile logs have solver status 2
and zero MIP gap.

## Repository integrity

`MANIFEST.sha256` records SHA-256 digests of the tracked artifact files.  On a
Linux system, verify the checked-out artifact with

```bash
sha256sum -c MANIFEST.sha256
```

Where raw solver output is included, it is retained because it records the
optimization status, objective value, best bound, printed MIP gap, solver version,
and thread configuration.  Generated machine-specific paths are not required for
the verification commands.
