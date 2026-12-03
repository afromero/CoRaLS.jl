#!/usr/bin/env bash
#SBATCH -A PAS0654
#SBATCH --job-name=facet_transition_plots
#SBATCH --mail-type=END,FAIL
#SBATCH --output=slurm/out/facet_transition_plots_%j.out
#SBATCH --error=slurm/err/facet_transition_plots_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --time=08:00:00
#SBATCH --mem=8G

# Post-process an existing fixed-facet morphology events.csv.  This is safe to
# submit separately from the simulation: it streams the raw CSV and writes only
# compact one- and two-dimensional histogram caches plus PNG figures.
#
# Required exports:
#   TRANSITION_INPUT=/absolute/path/to/events.csv
# Optional exports:
#   TRANSITION_OUTPUT_DIR=/path/for/caches-and-figures
#   TRANSITION_TILT_PAIRS=0:10          (default)
#   TRANSITION_2D_BINS=40               (default)
#   TRANSITION_FIELD_PAIRS=theta_r:theta_i,theta_r:theta_emit,theta_r:psi,theta_i:psi
#   TRANSITION_CHUNKSIZE=200000         (default)
#   TRANSITION_INDIVIDUAL=true           also write one larger figure per 1D field
#   CORALS_PROJECT_DIR=/path/to/CoRaLS.jl

set -euo pipefail

CORALS_OSC_ROOT="${CORALS_OSC_ROOT:-/fs/project/PAS0654/machtay_corals}"
PROJECT_DIR="${CORALS_PROJECT_DIR:-${CORALS_OSC_ROOT}/CoRaLS.jl}"
TRANSITION_INPUT="${TRANSITION_INPUT:?Set TRANSITION_INPUT to an existing events.csv.}"
TRANSITION_TILT_PAIRS="${TRANSITION_TILT_PAIRS:-0:10}"
TRANSITION_2D_BINS="${TRANSITION_2D_BINS:-40}"
TRANSITION_CHUNKSIZE="${TRANSITION_CHUNKSIZE:-200000}"
TRANSITION_FIELD_PAIRS="${TRANSITION_FIELD_PAIRS:-theta_r:theta_i,theta_r:theta_emit,theta_r:psi,theta_i:psi}"
TRANSITION_INDIVIDUAL="${TRANSITION_INDIVIDUAL:-false}"
transition_input_stem="${TRANSITION_INPUT%.gz}"
transition_input_stem="${transition_input_stem%.csv}"
TRANSITION_OUTPUT_DIR="${TRANSITION_OUTPUT_DIR:-${transition_input_stem}_transitions}"

if ! type module >/dev/null 2>&1 && [[ -f /etc/profile.d/modules.sh ]]; then
    # shellcheck disable=SC1091
    source /etc/profile.d/modules.sh
fi
if type module >/dev/null 2>&1; then
    module load python/3.12
fi

[[ -f "$PROJECT_DIR/Project.toml" ]] || {
    echo "CoRaLS project not found at $PROJECT_DIR. Set CORALS_PROJECT_DIR." >&2
    exit 2
}
[[ -f "$TRANSITION_INPUT" ]] || {
    echo "Raw morphology CSV not found: $TRANSITION_INPUT" >&2
    exit 2
}
command -v python3 >/dev/null 2>&1 || {
    echo "python3 is not on PATH after attempting to load python/3.12." >&2
    exit 2
}
python3 -c 'import matplotlib, numpy, pandas' || {
    echo "Python plotting packages are unavailable in this batch environment." >&2
    exit 2
}

cd "$PROJECT_DIR"
mkdir -p "$TRANSITION_OUTPUT_DIR/figures/one_d" "$TRANSITION_OUTPUT_DIR/figures/two_d"
one_d_prefix="$TRANSITION_OUTPUT_DIR/transition_1d"
two_d_cache="$TRANSITION_OUTPUT_DIR/transition_2d_histograms.csv"

echo "Input:       $TRANSITION_INPUT"
echo "Output:      $TRANSITION_OUTPUT_DIR"
echo "Tilt pairs:  $TRANSITION_TILT_PAIRS"
echo "2D fields:   $TRANSITION_FIELD_PAIRS"
echo "2D bins:     $TRANSITION_2D_BINS"

case "${TRANSITION_INDIVIDUAL,,}" in
    1|true|yes) individual_arguments=(--individual) ;;
    0|false|no) individual_arguments=() ;;
    *)
        echo "TRANSITION_INDIVIDUAL must be true/false (or 1/0); got '$TRANSITION_INDIVIDUAL'." >&2
        exit 2
        ;;
esac

python3 scripts/summarize_fixed_facet_transitions.py \
    --input "$TRANSITION_INPUT" \
    --output-prefix "$one_d_prefix" \
    --tilt-pairs "$TRANSITION_TILT_PAIRS" \
    --chunksize "$TRANSITION_CHUNKSIZE"

python3 scripts/summarize_fixed_facet_transition_2d.py \
    --input "$TRANSITION_INPUT" \
    --output "$two_d_cache" \
    --tilt-pairs "$TRANSITION_TILT_PAIRS" \
    --field-pairs "$TRANSITION_FIELD_PAIRS" \
    --bins "$TRANSITION_2D_BINS" \
    --chunksize "$TRANSITION_CHUNKSIZE"

for route in direct reflected; do
    python3 scripts/plot_fixed_facet_transitions.py \
        --input "${one_d_prefix}_histograms.csv" \
        --output-dir "$TRANSITION_OUTPUT_DIR/figures/one_d" \
        --route "$route" \
        --normalization density \
        "${individual_arguments[@]}"
    python3 scripts/plot_fixed_facet_transition_2d.py \
        --input "$two_d_cache" \
        --output-dir "$TRANSITION_OUTPUT_DIR/figures/two_d" \
        --route "$route" \
        --normalization density
done

touch "$TRANSITION_OUTPUT_DIR/transition_diagnostics_complete.txt"
echo "Wrote one- and two-dimensional transition diagnostics: $TRANSITION_OUTPUT_DIR"
