# Observed-domain physical diagnostics

From the repository root, after installing the research dependencies:

```sh
python analysis/diagnose_observed_run.py experiments/runs/observed_physics_1000yr/Wax.npz
```

The adjacent summary.json supplies the spin-up and target simulation times.
Use --summary for an alternate summary and --output for another output directory.
The script reconstructs occupancy intervals from the recorded avulsion paths
and requires exact equality with the stored residence array. It checks the
summary counts and coverage before writing results. No simulation is rerun.

Outputs under diagnostics/Wax:
- diagnostics.png: observed footprint, cumulative simulated occupation,
  cumulative residence, final bed elevation, avulsion locations, coverage curve.
- metrics.json: summary metrics, input SHA-256, seed and forcing description.
- coverage.csv: sampled cumulative fraction of land occupied after spin-up.
- occupation.npz: reconstructed residence and first post-spin-up occupation
  times (infinity for unvisited cells).

Land excludes the shoreline. Residence is cumulative occupation duration
within the analysis window, not the duration of an individual visit. Coverage
at the spin-up boundary includes the channel present immediately after that
boundary. Observed overlap is a fraction of the observed footprint, not a
network-similarity score. Maps are in local grid coordinates, not a geographic
basemap. The physical model represents one active channel at a time; cumulative
occupation is not a simultaneous distributary network.

## Wax Lake pilot, December 2026

Maintainer-provided run, geometry-only idealized forcing, seed 2026, 1000
effective years with 200 effective years of spin-up, 33.61 m grid.
Input NPZ SHA-256:
48c2fe3702fefda80b60fc576c6e06f9ad3a8086bd05f9b7ee0dbc2eb1fe0585.

| Metric | Value |
|---|---:|
| Total avulsions | 5663 |
| Post-spin-up avulsions | 4412 |
| Land cells | 46947 |
| Visited land cells | 31358 |
| Land fraction visited | 0.6679447036019341 |
| Explored area (km²) | 35.4230033918 |
| Observed land footprint (km²) | 3.7921749597 |
| Observed footprint visited | 0.5856419422103069 |
| Median cumulative occupation of visited land (effective years) | 2.810161719 |
| Final active channel cells | 213 |
| Reconstructed residence maximum absolute error | 0 |

Coverage continues increasing at the end of the run; spatial convergence
has not been demonstrated. These are diagnostic results, not calibration
or validation against actual Wax Lake hydraulics. The run archive remains
local and is not included in the repository.
