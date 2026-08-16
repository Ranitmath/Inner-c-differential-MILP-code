#!/usr/bin/env bash
set -euo pipefail

REPO="$PWD"
SCRIPT="codes/klein_4round_inner_c_milp.py"
POLY="0x13"

MAX_JOBS=5
GUROBI_THREADS_PER_JOB=10

mkdir -p results_klein4_poly13_allc logs_klein4_poly13_allc

for C in 0x1 0x2 0x3 0x4 0x5 0x6 0x7 0x8 0x9 0xa 0xb 0xc 0xd 0xe 0xf
do
  TAG="c${C#0x}"
  OUTDIR="results_klein4_poly13_allc/klein4_13_${TAG}"
  LOG="logs_klein4_poly13_allc/klein4_13_${TAG}.log"

  while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do
    sleep 60
  done

  echo "[start] KLEIN4 poly=$POLY c=$C -> $OUTDIR"

  (
    INNER_C_ONLY="$C" GUROBI_THREADS="$GUROBI_THREADS_PER_JOB" \
    python -u run_existing_milp_scripts_all_polys.py \
      --repo "$REPO" \
      --degree 4 \
      --scripts "$SCRIPT" \
      --polys "$POLY" \
      --out-dir "$OUTDIR"
  ) > "$LOG" 2>&1 &

done

wait
echo "[done] all KLEIN4 poly 0x13 single-c jobs finished"
