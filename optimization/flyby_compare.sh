#!/bin/bash

#SBATCH --job-name=flyby_compare
#SBATCH --partition=asterix-short
#SBATCH --array=1-100
#SBATCH --ntasks=1
#SBATCH --output=logs/%A_%a.out
#SBATCH --error=logs/%A_%a.err

set -euo pipefail

ROOT="$SLURM_SUBMIT_DIR"
TASK="$SLURM_ARRAY_TASK_ID"

INPUT="$ROOT/results/61655840/run_$TASK/flybys.csv"
RUN_DIR="$ROOT/results/$SLURM_ARRAY_JOB_ID/run_$TASK"

mkdir -p "$RUN_DIR"

# Original gravitational model
/usr/bin/time -f "Original: %e seconds" \
    -o "$RUN_DIR/runtime.txt" \
    "$ROOT/flyby_c" \
    -i "$INPUT" \
    -o "$RUN_DIR/history_full.csv" \
    -dt 10 \
    -duration 100000 \
    -boundary 30000

# Optimised gravitational model
/usr/bin/time -f "Optimized: %e seconds" \
    -a -o "$RUN_DIR/runtime.txt" \
    "$ROOT/flyby_optimized" \
    -i "$INPUT" \
    -o "$RUN_DIR/history.csv" \
    -dt 10 \
    -duration 100000 \
    -boundary 30000
