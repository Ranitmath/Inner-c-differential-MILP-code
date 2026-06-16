# Inner c-differential MILP Code

This repository contains source code and cleaned output files for the experiments in the paper:

**An Exact MILP Framework for Inner c-differential Trail Search in SPN Block Ciphers**

The scripts compute ordinary difference distribution tables (DDTs), inner `c`-difference distribution tables, inner `c`-differential uniformity spectra, and exact MILP-based inner `c`-differential trails.

## Ciphers included

* PRESENT
* GIFT-64
* GIFT-128
* RECTANGLE
* KLEIN
* Midori-64
* SKINNY-64
* AES-128 as a contrast case

## Requirements

The code is written in Python 3 and uses Gurobi for MILP solving.

```bash
pip install gurobipy
```

A valid Gurobi license is required to run the MILP scripts.

## Folder structure

```text
codes/      Clean Python scripts for the MILP experiments
spectra/    Inner c-differential uniformity spectra
results/    Cleaned output summaries used in the paper
```

## Important note

No Gurobi license file, WLS secret, personal access token, or private credential is included in this repository. Raw solver logs were not included when they contained local machine or license information.
