#!/usr/bin/env bash
#SBATCH -A PAS0654
#SBATCH --job-name=facet_morphology
#SBATCH --mail-type=END,FAIL
#SBATCH --output=slurm/out/facet_morphology_%A_%a.out
#SBATCH --error=slurm/err/facet_morphology_%A_%a.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=48:00:00
#SBATCH --mem=16G

# One array worker: evaluate all requested facet tilts for an independent
# seeded candidate-event shard. Do not split tilts among workers: keeping all
# tilts within each task preserves event-by-event gained/lost pairing.

set -euo pipefail

CORALS_OSC_ROOT="${CORALS_OSC_ROOT:-/fs/project/PAS0654/machtay_corals}"
PROJECT_DIR="${CORALS_PROJECT_DIR:-${CORALS_OSC_ROOT}/CoRaLS.jl}"
CORALS_JULIA_DEPOT="${CORALS_JULIA_DEPOT:-${CORALS_OSC_ROOT}/julia_depot}"
export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-${CORALS_JULIA_DEPOT}:}"
MORPH_ARRAY_ROOT="${MORPH_ARRAY_ROOT:?Set MORPH_ARRAY_ROOT to the array-run output directory.}"
TASK_ID="${SLURM_ARRAY_TASK_ID:?This script must be submitted as a Slurm array.}"
MORPH_NTRIALS="${MORPH_NTRIALS:-500000}"
MORPH_TILTS="${MORPH_TILTS:-0,1,2,3,4,5,6,7,8,9,10}"
MORPH_THETA0S="${MORPH_THETA0S:--48}"
MORPH_WRITE_BATCH="${MORPH_WRITE_BATCH:-5000}"
MORPH_GZIP="${MORPH_GZIP:-false}"
MORPH_SEED_BASE="${MORPH_SEED_BASE:-20261109}"

if ! type module >/dev/null 2>&1 && [[ -f /etc/profile.d/modules.sh ]]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
if type module >/dev/null 2>&1; then
    [[ -n "${JULIA_BIN:-}" ]] || module load julia/1.11.3
    module load python/3.12
fi
JULIA_BIN="${JULIA_BIN:-julia}"

[[ -f "$PROJECT_DIR/Project.toml" ]] || {
    echo "CoRaLS project not found at $PROJECT_DIR. Set CORALS_PROJECT_DIR." >&2
    exit 2
}
command -v "$JULIA_BIN" >/dev/null 2>&1 || {
    echo "Julia executable not found: $JULIA_BIN" >&2
    exit 2
}
command -v python3 >/dev/null 2>&1 || {
    echo "python3 is not on PATH after attempting to load python/3.12." >&2
    exit 2
}
[[ "$TASK_ID" =~ ^[0-9]+$ ]] || {
    echo "SLURM_ARRAY_TASK_ID must be a non-negative integer; got '$TASK_ID'." >&2
    exit 2
}
[[ "$MORPH_SEED_BASE" =~ ^[0-9]+$ ]] || {
    echo "MORPH_SEED_BASE must be a non-negative integer; got '$MORPH_SEED_BASE'." >&2
    exit 2
}

task_dir="${MORPH_ARRAY_ROOT%/}/shards/$(printf 'task_%03d' "$TASK_ID")"
seed=$((MORPH_SEED_BASE + TASK_ID))
case "${MORPH_GZIP,,}" in
    1|true|yes) event_file="$task_dir/events.csv.gz"; gzip_arguments=(--gzip) ;;
    0|false|no) event_file="$task_dir/events.csv"; gzip_arguments=() ;;
    *)
        echo "MORPH_GZIP must be true/false (or 1/0); got '$MORPH_GZIP'." >&2
        exit 2
        ;;
esac
[[ ! -e "$event_file" ]] || {
    echo "Refusing to overwrite existing task output: $event_file" >&2
    exit 1
}
mkdir -p "$task_dir"

cd "$PROJECT_DIR"
echo "Array task: $TASK_ID; seed: $seed; candidates: $MORPH_NTRIALS"
echo "Task output: $task_dir"

bash scripts/run_fixed_facet_morphology_scan.sh \
    --ntrials "$MORPH_NTRIALS" \
    --output-dir "$task_dir" \
    --tilts "$MORPH_TILTS" \
    --theta0s "$MORPH_THETA0S" \
    --seed "$seed" \
    --julia "$JULIA_BIN" \
    --write-batch-events "$MORPH_WRITE_BATCH" \
    --skip-plots \
    "${gzip_arguments[@]}"

printf 'task_id=%s\nseed=%s\ncandidates=%s\n' "$TASK_ID" "$seed" "$MORPH_NTRIALS" \
    > "$task_dir/task_complete.txt"
