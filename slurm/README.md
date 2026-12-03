# CoRaLS Slurm rate sweeps

`generic_array.sh` submits array jobs which call `generic_acceptance.jl`.  The
shell script chooses the variable for each task, and the Julia script prints a
CSV-like rate table to the task's standard output.

Before the first submission on OSC, put this branch on the cluster, select
Julia 1.11.3 (the exact OSC module name may vary), instantiate the project, and
create the log directories from the project root:

```bash
module load julia/1.11.3
cd /fs/project/PAS0654/machtay_corals/CoRaLS.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
mkdir -p slurm/out slurm/err
```

The repository now provides the equivalent repeatable bootstrap, including the
Python 3.12 plotting module and a project-adjacent Julia depot:

```bash
bash scripts/setup_corals_osc.sh
```

For later interactive sessions, source the lightweight helper and activate the
desired worktree:

```bash
source /fs/project/PAS0654/machtay_corals/corals_osc_env.sh
corals_osc_activate main  # or a sibling worktree name, e.g. CoRaLS-osc-slope
corals_osc_cd
```

`corals_osc_julia ...` runs Julia with the CoRaLS project activated, and
`corals_osc_morphology ...` invokes the paired fixed-facet driver with the OSC
Julia executable.  The helper verifies that `numpy`, `pandas`, and
`matplotlib` are importable after `module load python/3.12`.

The `slurm/out` and `slurm/err` directories must exist before `sbatch` is
called, because Slurm opens those log paths before the job script starts. Submit
from the project root as in the commands below.

## Slope-model array

The following submits four otherwise-identical jobs.  Array task 1--4 select
the corresponding entries in `SLOPE_MODELS` in order:

```bash
cd /fs/project/PAS0654/machtay_corals/CoRaLS.jl
sbatch --array=1-4 \
  --export=ALL,CORALS_PROJECT_DIR="$PWD",VAR=SLOPE,SLOPE_MODELS=no_slope:gaussian_7p6:rayleigh_5p37:data_5m,ALT=10,ENERGY=1,ICE=5,ANT=4,TRIG=4,ANG=-90,FREQ1=300,TEXP=7 \
  slurm/generic_array.sh
```

`SLOPE_MODELS` uses colons, rather than commas, so it is safe inside Slurm's
comma-separated `--export` argument.  The canonical choices are:

- `no_slope` — perfectly smooth surface.
- `gaussian_0` — legacy smooth Gaussian model.
- `gaussian_7p6` — half-normal Gaussian polar slope with 7.6° sigma.
- `rayleigh_5p37` — Rayleigh polar slope with 5.37° scale.
- `data_5m` — empirical 5 m/pixel distribution.

`data_5m` is read from the small repository file
`data/south_polar_5m_slope_distribution.csv`; no terrain raster is loaded by
the jobs.  It represents an area-weighted distribution over valid 87--90°S
terrain in the source analysis.  It is not PSR-only and does not model spatial
correlations between events.  Each sampled slope receives an isotropic azimuth.

`ALT` retains the legacy convention in `generic_acceptance.jl`: its supplied
value is multiplied by 5 km.  Thus `ALT=10` means a 50 km trigger altitude.
The fixed spacecraft position remains the existing `FixedPlatform(-80, 0,
50km)` configuration.

## Other existing array sweeps

Set `VAR=ALT` or `VAR=ICE` to have the task ID replace that variable.  These
older sweeps still use `gaussian_0` unless a fixed `SLOPE_MODEL` is also passed
in the environment.  For example:

```bash
sbatch --array=1-20 \
  --export=ALL,CORALS_PROJECT_DIR="$PWD",VAR=ALT,ENERGY=1,ICE=5,ANT=4,TRIG=4,ANG=-90,FREQ1=300,TEXP=7,SLOPE_MODEL=data_5m \
  slurm/generic_array.sh
```

Each `generic_acceptance.jl` output row now includes the requested slope-model
name, so results from a slope sweep can be concatenated or filtered without
recovering the task-to-model mapping from submission metadata.

## Paired fixed-facet morphology scan

`fixed_facet_morphology.sh` runs the high-statistics diagnostic for asking
which *same* events are gained or lost as a prescribed exit-facet slope changes.
It is not an acceptance calculation: it conditions on candidate geometries
that are in the south-polar region, smooth-sphere visible, inward-going, and
have an Xmax above the ice.  Every candidate is evaluated at all requested
tilts, so the paired comparisons are meaningful event by event.

The default scan uses 500,000 candidates, tilts 0 through 10 degrees in
one-degree increments, and the nominal `-48` degree LPDA boresight.  It writes
its raw rows incrementally, avoiding a multi-gigabyte in-memory DataFrame.
The raw `events.csv` is still approximately 4.7 GB at the default statistics.
That size is driven by 11 tilts × two routes written for every candidate, with
the same payload/surface geometry repeated in each long-form row.  For these
diagnostics, lossless gzip is the practical default for a new large run:

```bash
sbatch --export=ALL,CORALS_PROJECT_DIR="$PWD",MORPH_NTRIALS=1000000,MORPH_GZIP=true \
  slurm/fixed_facet_morphology.sh
```

This writes `events.csv.gz`; Pandas detects the `.gz` suffix automatically, so
the existing summaries and plotters work unchanged. A 50 MB sample of the
current morphology output compressed to about 7.3 MB, suggesting a one-million
candidate run should take roughly 1.5 GB rather than 10 GB (the exact ratio
depends on the event mix). Compression trades a modest amount of single-core
CPU time for much less filesystem use.  Do not use pickle for this archive: it
is Python-version-specific, does not improve the structured/columnar access
pattern, and is less portable than compressed CSV.

First load Julia and instantiate this checkout once, then make Slurm's log
directories before submission:

```bash
module load julia/1.11.3
cd /fs/project/PAS0654/machtay_corals/CoRaLS.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
mkdir -p slurm/out slurm/err
```

For a one-million-candidate run:

```bash
sbatch --export=ALL,CORALS_PROJECT_DIR="$PWD",MORPH_NTRIALS=1000000 \
  slurm/fixed_facet_morphology.sh
```

The resulting directory includes the raw event table, compact all-tilt and
adjacent-transition caches, and the four aggregate distribution grids plus
direct/reflected gained/lost plots.  To change output location, tilt list, or
boresight without editing the job script, export `MORPH_OUTPUT_DIR`,
`MORPH_TILTS`, or `MORPH_THETA0S`, respectively.  The `#SBATCH` resource lines
are conservative starting values; request more wall time for a substantially
larger run, but more CPUs do not currently accelerate this serial diagnostic.
The wrapper loads `julia/1.11.3` and `python/3.12` itself for a batch shell;
provide `JULIA_BIN=/full/path/to/julia` only if you deliberately want a
different Julia executable.  Run `scripts/setup_corals_osc.sh` after loading
Python 3.12 once to rebuild Julia's PyCall package against that Python; this
prevents PyCall from retaining an incompatible `/usr/bin/python3` matplotlib.

If the compute job should only perform the expensive simulation and compact
CSV summaries, defer figure rendering by exporting `MORPH_SKIP_PLOTS=true`:

```bash
sbatch --export=ALL,MORPH_NTRIALS=1000000,MORPH_SKIP_PLOTS=true \
  slurm/fixed_facet_morphology.sh
```

This still saves `events.csv`, histogram/pairing summaries, and the
adjacent-transition summaries.  Later, after activating a compatible Python
environment, run the Python plotting scripts or rerun the driver with
`--skip-simulation` and no `--skip-plots`.

## Parallel high-statistics morphology array

For a high-statistics scan, do **not** assign one facet tilt to each array
task: the diagnostic requires the same candidate event to be evaluated at
every tilt. Instead, `fixed_facet_morphology_array.sh` shards independent
candidate draws. Each task evaluates the full tilt list with a distinct seed
and writes its own raw CSV plus compact summaries. The submit helper creates
an `afterok`-dependent reducer job, which verifies every completion marker,
sums the compact caches, and makes aggregate plots:

```bash
MORPH_NTRIALS=1000000 \
  bash slurm/submit_fixed_facet_morphology_array.sh --tasks 8
```

This produces eight independent one-million-candidate shards (eight million
paired candidates in total). The raw event tables remain separate under the
printed `MORPH_ARRAY_ROOT`; this avoids an unnecessary many-tens-of-GB merged
CSV and preserves each task's event IDs. The reducer writes combined
histograms, paired counts, representative examples, and figures under
`$MORPH_ARRAY_ROOT/combined/`. If any array task fails, Slurm does not run the
reducer because of its `afterok` dependency.

## Arbitrary slope-pair and two-dimensional transition plots

The default morphology products compare each *adjacent* pair of requested
tilts. To compare a wider interval such as 0° to 10°, use the already-written
`events.csv`; no Julia simulation needs to be rerun. The analysis is streaming
and retains only compact 1D/2D histogram caches. Its default 2D panels are
`theta_r` vs `theta_i`, `theta_r` vs scalar-source angle, `theta_r` vs `psi`,
and `theta_i` vs `psi`; each figure has lost events in red and gained events in
green. Coordinates are evaluated at the last passing endpoint for a loss and
the first passing endpoint for a gain.

For an interactive run after loading the Python 3.12 environment:

```bash
events=/absolute/path/to/events.csv
out=/absolute/path/to/transition_0to10

python3 scripts/summarize_fixed_facet_transitions.py \
  --input "$events" --output-prefix "$out/transition_1d" --tilt-pairs 0:10
python3 scripts/summarize_fixed_facet_transition_2d.py \
  --input "$events" --output "$out/transition_2d_histograms.csv" \
  --tilt-pairs 0:10 --bins 40

for route in direct reflected; do
  python3 scripts/plot_fixed_facet_transitions.py \
    --input "$out/transition_1d_histograms.csv" \
    --output-dir "$out/figures/one_d" --route "$route" --normalization density
  python3 scripts/plot_fixed_facet_transition_2d.py \
    --input "$out/transition_2d_histograms.csv" \
    --output-dir "$out/figures/two_d" --route "$route" --normalization density
done
```

To keep a substantial CSV scan off the login node, submit the same analysis as
a single lightweight Slurm job. Make `slurm/out` and `slurm/err` first as for
the simulation jobs:

```bash
TRANSITION_INPUT=/absolute/path/to/events.csv \
TRANSITION_OUTPUT_DIR=/absolute/path/to/transition_0to10 \
TRANSITION_TILT_PAIRS=0:10 \
sbatch --export=ALL,CORALS_PROJECT_DIR="$PWD",TRANSITION_INPUT,TRANSITION_OUTPUT_DIR,TRANSITION_TILT_PAIRS \
  slurm/fixed_facet_transition_diagnostics.sh
```

`TRANSITION_2D_BINS` (default 40), `TRANSITION_FIELD_PAIRS`, and
`TRANSITION_CHUNKSIZE` are optional environment settings.  For example,
`TRANSITION_FIELD_PAIRS=theta_r:theta_i,payload_elevation:theta_r` adds a
payload-elevation view.  The input must be one event-major raw CSV: do not
concatenate array shards, because each shard restarts its event IDs. Analyze
individual shards independently, or merge their compact binned caches in a
later reduction step.

Add `--individual` to `plot_fixed_facet_transitions.py` to retain the usual
multi-panel figure and also write one larger PNG per variable under an
`individual/` directory. The Slurm analysis job exposes this as
`TRANSITION_INDIVIDUAL=true`.

Rate sweeps intentionally do not save event payloads.  This avoids a shared
JLD2 output path being overwritten by concurrent array tasks.  If events are
needed for a deliberate single run, set `CORALS_SAVE_EVENTS=true` and provide a
unique `CORALS_SAVEFILE=/path/to/file.jld2` for that job.

For a direct, non-array invocation, the final slope-model argument is optional;
omitting it preserves the prior `gaussian_0` behavior:

```bash
julia --project=. slurm/generic_acceptance.jl 10 1 5 4 4 -90 300 7 data_5m
```
