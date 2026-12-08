"""Diagnose an observed-domain physical run without rerunning the model.

Usage: python analysis/diagnose_observed_run.py path/to/Wax.npz
Outputs go to a sibling diagnostics/Wax directory unless --output is supplied.
Times are effective flood years; maps use local grid coordinates.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from deltamodel.history import occupancy_intervals


def analyze(d, start, end, samples=101):
    active = d['active'].astype(bool)
    shore = d['shoreline'].astype(bool)
    land = active & ~shore
    observed = d['observed_channel'].astype(bool) & land
    stored = d['residence']
    dx = float(d['cell_size_m'])
    if not (0 <= start < end and samples >= 2 and dx > 0 and land.any()):
        raise ValueError('Invalid time window, grid or sample count')
    for key in ('shoreline', 'observed_channel', 'residence', 'eta', 'channel'):
        if d[key].shape != active.shape:
            raise ValueError(f'Grid shape mismatch: {key}')
    av = d['avulsions']
    if av.ndim != 2 or av.shape[1] != 3 or not np.isfinite(av).all() or np.any(np.diff(av[:, 0]) < 0):
        raise ValueError('Invalid avulsion log')
    res = SimpleNamespace(avulsions=av, num_avulsions=len(av),
                          path_log=d['path_log'], avulsion_index=d['avulsion_index'], t=end)
    intervals, _ = occupancy_intervals(res, t_end=end)
    i, j = intervals[:, :2].astype(int).T
    if np.any(i < 0) or np.any(j < 0) or np.any(i >= active.shape[0]) or np.any(j >= active.shape[1]) or not active[i, j].all():
        raise ValueError('Occupation outside active grid')
    lo = np.maximum(start, intervals[:, 2])
    hi = np.minimum(end, intervals[:, 3])
    dt = np.maximum(0, hi-lo)
    residence = np.zeros_like(stored, dtype=float)
    np.add.at(residence, (i, j), dt)
    if not np.array_equal(stored, residence):
        raise ValueError(f'Reconstructed residence differs from stored array: max error {np.max(np.abs(stored-residence))}')
    first = np.full(active.shape, np.inf)
    valid = dt > 0
    np.minimum.at(first, (i[valid], j[valid]), lo[valid])
    years = np.linspace(start, end, samples)
    # At the left endpoint include the channel occupied immediately after spin-up.
    coverage = np.array([np.count_nonzero(land & (first <= t))/land.sum() for t in years])
    visited = (residence > 0) & land
    overlap = visited & observed
    count = int(((av[:, 0] > start) & (av[:, 0] <= end)).sum())
    metrics = dict(name=str(d['name']), effective_years=end, spinup_effective_years=start,
                   cell_size_m=dx, land_cells=int(land.sum()), visited_land_cells=int(visited.sum()),
                   land_fraction_visited=float(visited.sum()/land.sum()),
                   explored_land_km2=float(visited.sum()*dx**2/1e6),
                   observed_land_km2=float(observed.sum()*dx**2/1e6),
                   observed_fraction_visited=float(overlap.sum()/observed.sum()) if observed.any() else None,
                   total_avulsions=len(av), postspinup_avulsions=count,
                   avulsions_per_effective_year=count/(end-start),
                   median_visited_occupation_years=float(np.median(residence[visited])) if visited.any() else None,
                   final_channel_cells=int(np.count_nonzero(d['channel'])),
                   residence_max_abs_error=0.0)
    return metrics, years, coverage, residence, first


def plot(d, metrics, years, coverage, residence, first, target):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import LogNorm
    active = d['active'].astype(bool)
    land = active & ~d['shoreline'].astype(bool)
    dx = float(d['cell_size_m'])
    extent = (0, active.shape[0]*dx/1000, 0, active.shape[1]*dx/1000)
    fig, axes = plt.subplots(2, 3, figsize=(15, 10), constrained_layout=True)
    def image(ax, values, mask, title, cmap, **kw):
        im = ax.imshow(np.ma.masked_where(~mask, values).T, origin='lower', extent=extent, cmap=cmap, **kw)
        ax.set_title(title); ax.set_xlabel('Local grid i (km)'); ax.set_ylabel('Local grid j (km)')
        return im
    image(axes[0,0], d['observed_channel'], active, 'Observed channel footprint', 'Blues', vmin=0, vmax=1)
    image(axes[0,1], residence>0, active, 'Cumulative occupation (post-spin-up)', 'Blues', vmin=0, vmax=1)
    mask = land & (residence>0)
    if mask.any():
        vals = residence[mask]
        im = image(axes[0,2], residence, mask, 'Cumulative residence time', 'viridis', norm=LogNorm(vmin=vals.min(), vmax=max(vals.max(), vals.min()*1.001)))
        fig.colorbar(im, ax=axes[0,2], label='Effective years')
    else:
        image(axes[0,2], residence, active, 'No land occupation', 'viridis')
    im = image(axes[1,0], d['eta'], active, 'Final bed elevation', 'terrain')
    fig.colorbar(im, ax=axes[1,0], label='m')
    image(axes[1,1], np.zeros(active.shape), active, 'Avulsion locations (post-spin-up)', 'Greys', vmin=0, vmax=1)
    av = d['avulsions']; av = av[(av[:,0]>years[0]) & (av[:,0]<=years[-1])]
    axes[1,1].scatter((av[:,1]-dx/2)/1000, (av[:,2]-dx/2)/1000, s=3, alpha=.3)
    axes[1,2].plot(years, coverage*100); axes[1,2].set(xlabel='Effective year', ylabel='Land visited (%)', ylim=(0,100), title='Cumulative spatial coverage')
    fig.suptitle(f"{metrics['name']}: geometry-constrained physical experiment")
    fig.savefig(target, dpi=200); plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('run', type=Path); p.add_argument('--summary', type=Path)
    p.add_argument('--output', type=Path); p.add_argument('--samples', type=int, default=101)
    args = p.parse_args()
    summary_path = args.summary or args.run.parent/'summary.json'
    with np.load(args.run, allow_pickle=False) as f:
        d = {k: f[k] for k in f.files}
    row = json.loads(summary_path.read_text())[str(d['name'])]
    if row['status'] != 'success':
        raise ValueError('Simulation not successful')
    start = float(row['parameters']['teq']); end = float(row['parameters']['tmax'])
    metrics, years, coverage, residence, first = analyze(d, start, end, args.samples)
    if metrics['total_avulsions'] != row['avulsions'] or not np.isclose(metrics['land_fraction_visited'], row['land_fraction_visited_after_spinup']):
        raise ValueError('Summary and simulation disagree')
    metrics['input_sha256'] = hashlib.sha256(args.run.read_bytes()).hexdigest()
    metrics['forcing'] = row['forcing']; metrics['seed'] = row['seed']
    output = args.output or args.run.parent/'diagnostics'/str(d['name'])
    output.mkdir(parents=True, exist_ok=True)
    plot(d, metrics, years, coverage, residence, first, output/'diagnostics.png')
    (output/'metrics.json').write_text(json.dumps(metrics, indent=2, allow_nan=False)+'\n')
    with (output/'coverage.csv').open('w', newline='') as f:
        w = csv.writer(f); w.writerow(['effective_year','land_fraction_visited']); w.writerows(zip(years, coverage))
    np.savez_compressed(output/'occupation.npz', residence=residence, first_postspinup_occupation=first)
    print(json.dumps(metrics, indent=2))


if __name__ == '__main__':
    main()
