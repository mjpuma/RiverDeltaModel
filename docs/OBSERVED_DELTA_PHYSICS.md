# Physical model in observed river-delta domains

This is an exploratory geometry-only experiment for the nine deltas already
used in the network comparison (Colville, Lena, Mossy, Niger, Red, Selenga,
Yukon, Mississippi and Wax Lake).

## Data and reproducibility

The export uses the existing Delta class and the identical rasterized
nourishment-area outline, terminal shoreline and apex. These are
network-derived boundaries, not independently delineated geomorphic delta
polygons. The observed channel centerlines are stored for comparison but are
not used as simulated paths or initial bed elevations.

Install the repository with `pip install -e ".[research,test]"` and follow
[data setup and provenance](../data/README.md). The original inputs are
kept locally under data/, not in Git. DIDNT_DIR, DONG_CSV and OUTLETS_DIR
can override the default paths.

```sh
python experiments/run_observed_deltas.py export
python experiments/run_observed_deltas.py run --delta Wax --years 0.2
python experiments/run_observed_deltas.py run --years 0.2
```

The first command exports portable NPZ geometry files to
experiments/runs/observed_geometry/. The second runs a short pilot for
Wax Lake; the third attempts all nine. Each case writes explicit success
or failure and parameter metadata to summary.json. Failed runs do not
produce a valid simulation archive. No geometry corrections or coarsening
are performed silently.

## Physical assumptions

The first pilot retains the original water discharge, sediment feed, grain
size, subsidence and downstream water depth. Grid spacing comes from the
observed raster. These are controlled idealized forcing experiments,
not calibrated reconstructions. In particular, the observed apex width is
recorded but the physical model still computes channel width from its
existing discharge and grain-size relation. Differences in grid spacing and
domain area may confound comparisons.

The default 0.2 effective flood years is a numerical smoke test, not an
adequate timescale for network formation. Once the geometry and numerical
behavior are checked, increase duration and evaluate spin-up, resolution,
forcing, initial topography and routing sensitivity. Stratigraphy is
disabled in these pilots to control memory; this does not change bed dynamics.

A run records the time-integrated residence raster over the post-spin-up
window, final bed, active channel, avulsions and path history. The accumulated
channel footprint is a time-integrated record of sequential channel paths,
not a simultaneous multi-distributary flow solution.

## Validation gates

1. Preserve legacy Fortran and irregular synthetic-domain regression tests.
2. Export all nine domains; investigate any invalid boundaries explicitly.
3. Run short physical simulations and verify all channel paths reach the
   designated shoreline without leaving the domain.
4. Establish physically defensible time horizons, parameter sets, and
   grid-resolution and routing sensitivity before generating research figures.

## Long-running experiments

The observed-domain runner reports simulation year, fraction complete, cumulative
avulsions, elapsed wall time and an approximate remaining wall time every 30
seconds by default. The first compilation may take longer than one reporting
interval; the ETA is based on simulation progress in the current invocation
and can vary substantially as avulsions and adaptive time steps change.

```sh
python experiments/run_observed_deltas.py run --delta Wax --years 1000 --spinup 200 \
  --output experiments/runs/observed_physics_1000yr_managed
# After interruption, repeat the identical command with --resume:
python experiments/run_observed_deltas.py run --delta Wax --years 1000 --spinup 200 \
  --output experiments/runs/observed_physics_1000yr_managed --resume
# Independent deltas can run on separate cores; start conservatively:
python experiments/run_observed_deltas.py run --years 10 --spinup 2 --jobs 3 \
  --output experiments/runs/observed_physics_10yr_parallel
```

Full numerical checkpoints are written atomically to the output directory's
`checkpoints/` subdirectory after the first block, every 300 wall seconds, and
on completion. The archive contains mutable solver state, including the
current channel, bed, time, stratigraphy, visits and full avulsion history.
Resume checks the exact numerical inputs and solver source; changing the
seed, target duration, initial geometry or solver source invalidates a restart.
Checkpoints are retained after completion and are not distributed. Use separate
output directories for distinct parameter sets and avoid simultaneous jobs
writing to the same directory. A pre-existing run started before this feature
cannot be checkpointed retroactively.

Use `--progress-every SECONDS` and `--checkpoint-every SECONDS` to adjust
wall-clock intervals (0 disables periodic reporting or saving respectively).
`--jobs N` runs up to N independent deltas, not N threads on one delta.
The parent process writes the summary after each completed case. More workers
consume more memory and disk bandwidth. Output archives are replaced atomically
on success; check the current summary to distinguish failed reruns from older
successful outputs.

### Batch following the Wax Lake pilot

From the repository root, run `bash experiments/run_remaining_deltas.sh` to
start or resume Colville, Lena, Mossy, Niger, Red, Selenga, Yukon, and Mississippi.
The batch uses the existing exported grids and the Wax Lake pilot settings
of 1,000 effective years, 200 effective years of spin-up, seed 2026, and
0.25 m initial roughness with the original idealized forcing. It defaults to
three worker processes. Set `DELTA_JOBS` to change the worker count or `PYTHON`
to select the Python executable.

The batch writes to `experiments/runs/observed_physics_1000yr_remaining/`.
It appends progress and errors to `progress.log`, updates `summary.json`
as cases finish, and stores a separate restart archive per delta under
`checkpoints/`. Run only one copy of this launcher at a time.
