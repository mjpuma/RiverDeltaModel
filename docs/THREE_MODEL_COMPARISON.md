# Three-model observed-domain comparison

Run after a completed physical simulation:

```sh
python analysis/compare_observed_models.py experiments/runs/observed_physics_1000yr/Wax.npz --readme-figure
```

The original observed geometry is reconstructed from the installed DIDNT and
Dong datasets and checked against the physical NPZ. No physical rerun is
needed. The two simpler models run in separate worker processes by default;
use --jobs 1 for a lower-memory run. Their existing growth algorithms are
unchanged. The default target is the mapped delta outlet count. If a model
cannot reach that target within its existing attempt budget, the achieved
count is reported, not silently treated as a match.

Physical extraction: clip each channel's lifetime to the post-spin-up
window, truncate its complete source-to-shoreline path at first entry to
the original near-shore termination zone, aggregate dwell time for identical
truncated paths, sort by decreasing dwell time (lexicographic tie break),
and greedily retain paths whose outlets are separated by more than one apex
width along the shoreline. This selects representative long-lived channel
routes, not a simultaneous hydraulic network. The ranking is by dwell time
of complete paths, rather than a threshold on individual grid cells.
The greedy selection is not guaranteed to find the largest possible
outlet set. It may underachieve the target.

Random-walk and Laplacian trees use the same original shoreline zone,
domain, apex and outlet target. Independent seeds are recorded.
The observed panel uses mapped centerlines. Interior density and overlap
are measured outside the shoreline zone for all four panels. The observed
outlet target from the source dataset and raster outlet clusters are
distinct quantities. Density is not matched by this procedure.
One realization is illustrative, not evidence of statistically significant
model differences. Hack scaling and spacing comparisons require additional
checks on graph construction, density and repeated realizations.

Outputs: three_model_comparison.png, comparison.json, paths.json and
network_masks.npz under comparisons/<delta>. --readme-figure also copies
the actual completed figure to assets/ and adds or replaces a marked
README section. This option updates local files only; review and commit
the README and image explicitly. It does not publish the raw input data.
