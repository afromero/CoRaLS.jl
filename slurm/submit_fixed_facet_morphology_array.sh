#!/usr/bin/env bash
# Submit a candidate-sharded morphology array and its dependent reducer.
#
# Example: eight parallel shards of one million paired candidates each:
#   MORPH_NTRIALS=1000000 bash slurm/submit_fixed_facet_morphology_array.sh --tasks 8

set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
project_dir="$(cd "$script_dir/.." && pwd)"
task_count=""

usage() {
    cat <<'EOF'
Usage: bash slurm/submit_fixed_facet_morphology_array.sh --tasks N

Each task receives MORPH_NTRIALS independent paired candidates and evaluates
the entire tilt list. A reducer job is submitted with an afterok dependency;
it makes combined plots only if every array task succeeds.
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --tasks) task_count="$2"; shift 2 ;;
        -h|--help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 2 ;;
    esac
done

[[ "$task_count" =~ ^[1-9][0-9]*$ ]] || {
    echo "--tasks must be a positive integer." >&2
    exit 2
}

export CORALS_PROJECT_DIR="${CORALS_PROJECT_DIR:-$project_dir}"
CORALS_OSC_ROOT="${CORALS_OSC_ROOT:-/fs/project/PAS0654/machtay_corals}"
export MORPH_NTRIALS="${MORPH_NTRIALS:-500000}"
export MORPH_ARRAY_TASKS="$task_count"
export MORPH_ARRAY_ROOT="${MORPH_ARRAY_ROOT:-${CORALS_OSC_ROOT}/runs/fixed_facet_0to10_1deg_$(date +%Y%m%d_%H%M%S)}"
[[ -d "$MORPH_ARRAY_ROOT" ]] && {
    echo "Refusing to reuse existing array output root: $MORPH_ARRAY_ROOT" >&2
    exit 1
}
mkdir -p "$MORPH_ARRAY_ROOT" "$CORALS_PROJECT_DIR/slurm/out" "$CORALS_PROJECT_DIR/slurm/err"
cd "$CORALS_PROJECT_DIR"

if [[ -z "${JULIA_BIN:-}" ]] && command -v julia >/dev/null 2>&1; then
    export JULIA_BIN="$(command -v julia)"
fi

array_job_id="$(sbatch --parsable --array="0-$((task_count - 1))" --export=ALL \
    "$script_dir/fixed_facet_morphology_array.sh")"
array_job_id="${array_job_id%%;*}"
reduce_job_id="$(sbatch --parsable --dependency="afterok:${array_job_id}" --export=ALL \
    "$script_dir/reduce_fixed_facet_morphology_array.sh")"
reduce_job_id="${reduce_job_id%%;*}"

cat <<EOF
Submitted fixed-facet morphology array: $array_job_id ($task_count tasks)
Submitted dependent reducer:            $reduce_job_id
Per-task candidates:                    $MORPH_NTRIALS
Total candidates:                       $((task_count * MORPH_NTRIALS))
Array output root:                      $MORPH_ARRAY_ROOT
EOF
