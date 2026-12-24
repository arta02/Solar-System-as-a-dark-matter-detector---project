#!/bin/bash

#SBATCH --job-name=flyby_100k
#SBATCH --partition=asterix-short
#SBATCH --array=1-100
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --output=logs/%A_%a.out
#SBATCH --error=logs/%A_%a.err

set -euo pipefail

ROOT="$SLURM_SUBMIT_DIR"

DURATION=100000
ARRIVAL_DT=0.25
OUTPUT_DT=10
BOUNDARY=30000

SEED=$((SLURM_ARRAY_TASK_ID + ${SEED_OFFSET:-0}))

RUN_DIR="$ROOT/results/$SLURM_ARRAY_JOB_ID/run_$SLURM_ARRAY_TASK_ID"

mkdir -p "$(dirname "$RUN_DIR")"
mkdir "$RUN_DIR"

echo "RUNNING" > "$RUN_DIR/status.txt"

trap 'rc=$?; if [ "$rc" -eq 0 ]; then
    echo "COMPLETED" > "$RUN_DIR/status.txt"
else
    echo "FAILED: $rc" > "$RUN_DIR/status.txt"
fi' EXIT

PYTHON="$ROOT/.venv/bin/python"

# Record simulation configuration
cat > "$RUN_DIR/parameters.txt" <<EOF
Job ID: $SLURM_ARRAY_JOB_ID
Array task: $SLURM_ARRAY_TASK_ID
Seed: $SEED
Duration: $DURATION
Arrival timestep: $ARRIVAL_DT
Output timestep: $OUTPUT_DT
Boundary: $BOUNDARY
Git commit: $(git -C "$ROOT" rev-parse HEAD)
EOF

# Generate independent stellar encounters
"$PYTHON" "$ROOT/generate_flybys.py" \
    "$RUN_DIR/flybys.csv" \
    --seed "$SEED" \
    --duration "$DURATION" \
    --dt "$ARRIVAL_DT" \
    --boundary "$BOUNDARY" \
    > "$RUN_DIR/generator.log"

# Run the simulation
/usr/bin/time -f "%e" -o "$RUN_DIR/runtime.txt" \
    "$ROOT/flyby_c" \
    -i "$RUN_DIR/flybys.csv" \
    -o "$RUN_DIR/history.csv" \
    -duration "$DURATION" \
    -dt "$OUTPUT_DT" \
    -boundary "$BOUNDARY" \
    > "$RUN_DIR/summary.txt" \
    2> "$RUN_DIR/progress.log"
