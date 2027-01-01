#!/bin/bash
#SBATCH --job-name=flyby_remove_100M
#SBATCH --partition=asterix-long
#SBATCH --array=1-5
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=2-00:00:00
#SBATCH --mem=8G
#SBATCH --output=logs/%A_%a.out
#SBATCH --error=logs/%A_%a.err

set -euo pipefail

ROOT="$SLURM_SUBMIT_DIR"
INPUT=$(realpath "${1:?Supply the existing flyby catalogue}")
DURATION=${2:-100000000}
OUTPUT_DT=10
ENTRY=30000
case "$SLURM_ARRAY_TASK_ID" in
    1) LABEL=reference; REMOVE=30000; RATIO=0 ;;
    2) LABEL=remove20k; REMOVE=20000; RATIO=0 ;;
    3) LABEL=remove15k; REMOVE=15000; RATIO=0 ;;
    4) LABEL=remove10k; REMOVE=10000; RATIO=0 ;;
    5) LABEL=adaptive;  REMOVE=30000; RATIO=0.001 ;;
    *) exit 2 ;;
esac
RUN_DIR="$ROOT/results/$SLURM_ARRAY_JOB_ID/run_${SLURM_ARRAY_TASK_ID}_${LABEL}"
mkdir -p "$(dirname "$RUN_DIR")"
mkdir "$RUN_DIR"
{
    echo "Catalogue: $INPUT"
    echo "Duration: $DURATION"
    echo "Output timestep: $OUTPUT_DT"
    echo "Entry: $ENTRY"
    echo "Removal: $REMOVE"
    echo "Adaptive ratio: $RATIO"
    echo "Adaptive minimum: 10000"
    echo "Adaptive per-call budget: 1e-8"
    echo "Binary: $ROOT/flyby_removal"
    sha256sum "$ROOT/flyby_removal" "$ROOT/flybys_test.c"
} > "$RUN_DIR/parameters.txt"
set +e
/usr/bin/time -f 'elapsed_seconds=%e max_rss_kb=%M exit_status=%x' \
    -o "$RUN_DIR/runtime.txt" \
    "$ROOT/flyby_removal" -i "$INPUT" -o "$RUN_DIR/history.csv" \
    -duration "$DURATION" -dt "$OUTPUT_DT" -boundary "$ENTRY" \
    -remove-boundary "$REMOVE" -adaptive-ratio "$RATIO" \
    -adaptive-min 10000 -adaptive-budget 1e-8
rc=$?
set -e
printf '%s\n' "$rc" > "$RUN_DIR/exit_status.txt"
echo "Simulation $LABEL returned $rc" >&2
exit "$rc"
