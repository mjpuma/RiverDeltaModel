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
