#!/bin/bash
#SBATCH --job-name=flyby_ensemble
#SBATCH --partition=asterix-long
#SBATCH --array=1-10
#SBATCH --exclude=asterix201
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem=8G
#SBATCH --time=2-00:00:00
#SBATCH --output=logs/%A_%a.out
#SBATCH --error=logs/%A_%a.err
set -euo pipefail

ROOT="$SLURM_SUBMIT_DIR"
cd "$ROOT"
PYTHON=${1:?Supply the absolute path to the working Python interpreter}
DURATION=${2:-10000000}
ARRIVAL_DT=0.25
OUTPUT_DT=10
ENTRY=30000
SEED=$((2027010100 + SLURM_ARRAY_TASK_ID))
RUN_DIR="$ROOT/results/$SLURM_ARRAY_JOB_ID/seed_${SEED}"
INPUT="$RUN_DIR/flybys.csv"

# Use the existing environment inherited from the submitting shell.
# Fail before generation if required paths are missing.
for path in "$PYTHON" "$ROOT/flyby_removal"; do
    [[ -x "$path" ]] || { echo "Missing executable: $path" >&2; exit 1; }
done
for path in "$ROOT/flybys_test.c" "$ROOT/generate_flybys.py" "$ROOT/flyby_ensemble_10.sh"; do
    [[ -f "$path" ]] || { echo "Missing file: $path" >&2; exit 1; }
done
mkdir -p "$(dirname "$RUN_DIR")"
mkdir "$RUN_DIR"
{
    printf 'seed=%s\nduration_yr=%s\narrival_dt_yr=%s\noutput_dt_yr=%s\nentry_au=%s\nnode=%s\n' \
        "$SEED" "$DURATION" "$ARRIVAL_DT" "$OUTPUT_DT" "$ENTRY" "$(hostname)"
    sha256sum "$ROOT/flyby_removal" "$ROOT/flybys_test.c" "$ROOT/generate_flybys.py" "$ROOT/flyby_ensemble_10.sh"
} > "$RUN_DIR/parameters.txt"

# Exactly one independent catalogue per seed, shared by the three methods.
"$PYTHON" "$ROOT/generate_flybys.py" "$INPUT" \
    --seed "$SEED" --duration "$DURATION" --dt "$ARRIVAL_DT" --boundary "$ENTRY" \
    > "$RUN_DIR/generator.out" 2> "$RUN_DIR/generator.err"
[[ -s "$INPUT" ]]
sha256sum "$INPUT" > "$RUN_DIR/catalogue.sha256"

run_method() {
    local label=$1 remove=$2 ratio=$3 method_dir rc
    method_dir="$RUN_DIR/$label"
    mkdir "$method_dir"
    printf 'removal_au=%s\nadaptive_ratio=%s\nadaptive_min_au=10000\nadaptive_budget=1e-8\n' \
        "$remove" "$ratio" > "$method_dir/parameters.txt"
    echo "Starting seed $SEED: $label" >&2
    if /usr/bin/time -f 'elapsed_seconds=%e max_rss_kb=%M exit_status=%x' \
        -o "$method_dir/runtime.txt" \
        "$ROOT/flyby_removal" -i "$INPUT" -o "$method_dir/history.csv" \
        -duration "$DURATION" -dt "$OUTPUT_DT" -boundary "$ENTRY" \
        -remove-boundary "$remove" -adaptive-ratio "$ratio" \
        -adaptive-min 10000 -adaptive-budget 1e-8 \
        > "$method_dir/simulation.out" 2> "$method_dir/simulation.err"; then
        rc=0
    else
        rc=$?
    fi
    printf '%s\n' "$rc" > "$method_dir/exit_status.txt"
    echo "Finished seed $SEED: $label (exit $rc)" >&2
    return "$rc"
}

# One failure should not prevent the other methods from running.
failed=0
run_method reference 30000 0 || failed=1
run_method remove10k 10000 0 || failed=1
run_method adaptive 30000 0.001 || failed=1
exit "$failed"
