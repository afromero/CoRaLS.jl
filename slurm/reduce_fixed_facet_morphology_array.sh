#!/usr/bin/env bash
#SBATCH -A PAS0654
#SBATCH --job-name=facet_reduce
#SBATCH --mail-type=END,FAIL
#SBATCH --output=slurm/out/facet_reduce_%j.out
#SBATCH --error=slurm/err/facet_reduce_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=04:00:00
#SBATCH --mem=8G

# Dependent reducer for fixed_facet_morphology_array.sh. Submit this with an
# afterok dependency; it independently checks all task-completion markers.

set -euo pipefail

CORALS_OSC_ROOT="${CORALS_OSC_ROOT:-/fs/project/PAS0654/machtay_corals}"
PROJECT_DIR="${CORALS_PROJECT_DIR:-${CORALS_OSC_ROOT}/CoRaLS.jl}"
MORPH_ARRAY_ROOT="${MORPH_ARRAY_ROOT:?Set MORPH_ARRAY_ROOT to the array-run output directory.}"
MORPH_ARRAY_TASKS="${MORPH_ARRAY_TASKS:?Set MORPH_ARRAY_TASKS to the number of array tasks.}"

if ! type module >/dev/null 2>&1 && [[ -f /etc/profile.d/modules.sh ]]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
type module >/dev/null 2>&1 && module load python/3.12

[[ -f "$PROJECT_DIR/Project.toml" ]] || {
    echo "CoRaLS project not found at $PROJECT_DIR. Set CORALS_PROJECT_DIR." >&2
    exit 2
}
command -v python3 >/dev/null 2>&1 || {
    echo "python3 is not on PATH after attempting to load python/3.12." >&2
    exit 2
}

combined_dir="${MORPH_ARRAY_ROOT%/}/combined"
cd "$PROJECT_DIR"

python3 scripts/merge_fixed_facet_morphology_shards.py \
    --input-root "$MORPH_ARRAY_ROOT" \
    --output-dir "$combined_dir" \
    --expected-tasks "$MORPH_ARRAY_TASKS"

python3 scripts/plot_fixed_facet_slope_step1.py \
    --histogram-input "$combined_dir/histograms.csv" \
    --pairing-summary "$combined_dir/histograms_pairing_counts.csv" \
    --output-dir "$combined_dir/figures" \
    --pairing-output "$combined_dir/figures/pairing.png" \
    --layout grid \
    --grid-cols 3

for route in direct reflected; do
    python3 scripts/plot_fixed_facet_transitions.py \
        --input "$combined_dir/transitions_histograms.csv" \
        --output-dir "$combined_dir/figures/transitions" \
        --route "$route" \
        --normalization density
done

touch "$combined_dir/reduction_complete.txt"
echo "Combined morphology products: $combined_dir"
