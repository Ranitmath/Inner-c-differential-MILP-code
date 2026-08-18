# Reproducibility notes

The saved scalar solver outputs correspond to the default multiplication
polynomial `0x13`.  The independent verifier checks every printed transition and
reconstructs each trail probability from integer multiplicities.

The related-tweakey directory contains saved solver outputs for `0x13`, `0x19`,
and `0x1f`, together with an independent verifier for the nine reported cases.

Raw solver output is retained intentionally because it records the optimization
status, objective value, best bound, printed MIP gap, solver version, and thread
configuration.  Generated machine-specific paths are not required for any
verification command.
