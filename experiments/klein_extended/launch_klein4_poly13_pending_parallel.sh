#!/usr/bin/env bash
set -u

REPO="$PWD"
SCRIPT="codes/klein_4round_inner_c_milp.py"
POLY="0x13"

# Safer than 5 jobs. Each job gets 24 Gurobi threads.
MAX_JOBS=2
GUROBI_THREADS_PER_JOB=24

mkdir -p results_klein4_poly13_rerun_pending logs_klein4_poly13_rerun_pending

# Rerun only unfinished c-values.
# Priority: c2 is closest to proof gap, then c5/c6, then c1/c3.
for C in 0x2 0x5 0x6 0x1 0x3
do
  TAG="c${C#0x}"
  OUTDIR="results_klein4_poly13_rerun_pending/klein4_13_${TAG}"
  LOG="logs_klein4_poly13_rerun_pending/klein4_13_${TAG}.log"

  while [ "$(jobs -rp | wc -l)" -ge "$MAX_JOBS" ]; do
    sleep 120
  done

  echo "[start] KLEIN4 poly=$POLY c=$C -> $OUTDIR"

  (
    echo "[run-start] $(date)"
    echo "[case] KLEIN4 poly=$POLY c=$C"
    env -u GUROBI_TIME_LIMIT \
      INNER_C_ONLY="$C" \
      GUROBI_THREADS="$GUROBI_THREADS_PER_JOB" \
      python -u run_existing_milp_scripts_all_polys.py \
        --repo "$REPO" \
        --degree 4 \
        --scripts "$SCRIPT" \
        --polys "$POLY" \
        --out-dir "$OUTDIR"
    rc=$?
    echo "[run-end] $(date)"
    echo "[return-code] $rc"
    exit $rc
  ) > "$LOG" 2>&1 &

done

wait
echo "[done] pending KLEIN4 poly 0x13 reruns finished"
