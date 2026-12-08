"""Compare a completed observed-domain physical run with two growth models.

Example:
 python analysis/compare_observed_models.py experiments/runs/observed_physics_1000yr/Wax.npz --readme-figure
Requires the original observed-domain datasets (see data/README.md).
"""
import argparse
from concurrent.futures import ProcessPoolExecutor
import hashlib
import json
import multiprocessing
import os
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from deltamodel.history import channel_paths
from network_models.observed_deltas import Delta, n_outlets, real_succ
from network_models.random_walk import tree_network, succ_from_paths
from network_models.laplacian_growth import laplace_network


def representative_paths(D, result, start, end, target):
    """Rank distinct, shoreline-zone-truncated paths by cumulative dwell time.

    Greedily retain paths with outlets more than one apex width apart.
    Complete paths preserve source connectivity; this is not a simultaneous
    hydraulic network, nor is it a density-matched extraction.
    """
    if not 0 <= start < end or target < 1:
        raise ValueError("Invalid analysis window or target")
    dwell = {}
    previous = None
    def accumulate(t, path, stop):
        duration = min(stop, end) - max(t, start)
        if duration <= 0:
            return
        truncated = []
        for i, j in path:
            c = (int(i)-1, int(j)-1)
            if not (0 <= c[0] < D.nx and 0 <= c[1] < D.ny and D.domain[c]):
                raise ValueError("Physical channel outside comparison domain")
            truncated.append(c)
            if D.near_shore[c]:
                break
        if not truncated or truncated[0] != tuple(D.apex) or not D.near_shore[truncated[-1]]:
            raise ValueError("Physical path does not connect apex and shoreline zone")
        key = tuple(truncated)
        dwell[key] = dwell.get(key, 0.) + duration
    for t, path in channel_paths(result):
        if previous is not None:
            accumulate(*previous, t)
        previous = (t, path)
    if previous is not None:
        accumulate(*previous, end)
    ranked = sorted(dwell, key=lambda p: (-dwell[p], p))
    endpoints = sorted({p[-1] for p in ranked})
    along = dict(zip(endpoints, D._along_of(np.asarray(endpoints)))) if endpoints else {}
    chosen, positions, weights = [], [], []
    for p in ranked:
        a = along[p[-1]]
        if not np.isfinite(a):
            raise ValueError("Unmapped physical outlet")
        if all(abs(a-b) > D.B for b in positions):
            chosen.append(list(p)); positions.append(a); weights.append(dwell[p])
            if len(chosen) >= target:
                break
    return chosen, weights


def grow(kind, D, target, seed):
    print(f"{kind}: starting, target {target} outlets", flush=True)
    rng = np.random.default_rng(seed)
    paths = (tree_network(D, rng, target) if kind == "random_walk"
             else laplace_network(D, rng, target))
    if not paths:
        raise RuntimeError(f"{kind} produced no paths")
    print(f"{kind}: completed with {len(paths)} paths", flush=True)
    return paths


def mask_from_paths(D, paths):
    mask = np.zeros(D.domain.shape, bool)
    for p in paths:
        if not p or tuple(p[0]) != tuple(D.apex) or not D.near_shore[p[-1]]:
            raise ValueError("Invalid source-to-shoreline-zone path")
        ij = np.asarray(p, dtype=int)
        if np.any(ij < 0) or np.any(ij >= np.asarray(mask.shape)) or not D.domain[tuple(ij.T)].all():
            raise ValueError("Path outside comparison domain")
        if np.any(np.max(np.abs(np.diff(ij, axis=0)), axis=1) != 1):
            raise ValueError("Nonadjacent path cells")
        mask[tuple(ij.T)] = True
    return mask


def metrics(D, mask, observed, succ, paths=None):
    interior = D.domain & ~D.near_shore
    a, b = mask & interior, observed & interior
    union = (a | b).sum()
    return dict(interior_channel_cells=int(a.sum()),
                interior_channel_fraction=float(a.sum()/interior.sum()),
                observed_interior_overlap_fraction=float((a & b).sum()/b.sum()) if b.any() else None,
                jaccard=float((a & b).sum()/union) if union else None,
                bifurcation_cells=sum(len(v) >= 2 for v in succ.values()),
                shoreline_outlet_clusters=n_outlets(D, [tuple(c) for c in np.argwhere(mask & D.near_shore)]),
                source_to_shoreline_paths=None if paths is None else len(paths))


def draw(D, masks, stats, target, years, start, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    fig, axes = plt.subplots(1, 4, figsize=(15, 4.7), constrained_layout=True)
    extent = (-.5*D.dx/1000, (D.nx-.5)*D.dx/1000,
              -.5*D.dx/1000, (D.ny-.5)*D.dx/1000)
    labels = ["Observed centerlines", "Physical path history",
              "Directed random walk", "Laplacian growth"]
    for ax, (key, mask), label in zip(axes, masks.items(), labels):
        img = np.zeros(D.domain.shape, np.uint8)
        img[D.domain] = 1
        img[D.near_shore] = 2
        img[mask & D.domain] = 3
        ax.imshow(img.T, origin="lower", extent=extent, interpolation="nearest",
                  cmap=ListedColormap(["white", "#e8e8df", "#cbdde3", "#155779"]),
                  vmin=0, vmax=3)
        ax.plot(D.apex[0]*D.dx/1000, D.apex[1]*D.dx/1000, ".", color="#b65b2b", ms=5)
        ax.set_title(label, fontsize=11)
        count = stats[key]["source_to_shoreline_paths"]
        caption = f"{stats[key]['interior_channel_cells']:,} interior cells"
        if count is not None:
            caption += f" | {count}/{target} paths"
        ax.set_xlabel(caption+"\nLocal grid (km)", fontsize=9)
        ax.set_aspect("equal")
    axes[0].set_ylabel("Local grid (km)")
    fig.suptitle(f"{D.name}: observed geometry and three model formulations\n"
                 f"Physical run: {years:g} effective years; spin-up {start:g}; outlet target {target}",
                 fontsize=13)
    fig.savefig(output, dpi=220, facecolor="white")
    plt.close(fig)


def publish_readme(D, figure, years, start, target, stats):
    import shutil
    target_path = ROOT / "assets" / f"three_model_comparison_{D.name}.png"
    shutil.copyfile(figure, target_path)
    path = ROOT / "README.md"
    text = path.read_text()
    begin = "<!-- BEGIN OBSERVED THREE-MODEL FIGURE -->"
    end = "<!-- END OBSERVED THREE-MODEL FIGURE -->"
    counts = ", ".join(f"{label}: {stats[k]['source_to_shoreline_paths']}/{target}"
                       for k, label in (("physical","physical"),("random_walk","random walk"),
                                        ("laplacian","Laplacian")))
    section = (begin + "\n\n"
               + f"![{D.name}: observed and three modeled channel networks](assets/{target_path.name})\n\n"
               + f"*{D.name} geometry-constrained pilot: observed centerlines and three model outputs. "
               + f"The physical panel represents residence-time-ranked complete paths from a {years:g}-effective-year "
               + f"simulation ({start:g}-year spin-up), not a simultaneously flowing network. "
               + f"Selected or generated paths relative to the observed outlet target: {counts}. "
               + "Network density is not matched, and hydraulic forcing is idealized. "
               + "The pale blue shoreline zone is the common termination region for model comparisons.*\n\n"
               + end + "\n\n")
    if begin in text:
        a = text.index(begin); b = text.index(end, a) + len(end)
        text = text[:a] + section.rstrip() + text[b:]
    else:
        anchor = "[Quick start](#quick-start)"
        if anchor not in text:
            raise ValueError("README navigation anchor missing")
        text = text.replace(anchor, section+anchor, 1)
    path.write_text(text)
    print(f"Updated README.md and {target_path.relative_to(ROOT)}", flush=True)


def main():
    import pandas as pd
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("--summary", type=Path)
    p.add_argument("--output", type=Path)
    p.add_argument("--seed", type=int, default=2026)
    p.add_argument("--target", type=int)
    p.add_argument("--jobs", type=int, choices=(1,2), default=2)
    p.add_argument("--readme-figure", action="store_true")
    args = p.parse_args()
    with np.load(args.run, allow_pickle=False) as f:
        d = {k: f[k] for k in f.files}
    name = str(d["name"])
    row = json.loads((args.summary or args.run.parent/"summary.json").read_text())[name]
    if row["status"] != "success":
        raise ValueError("Physical run not successful")
    start, years = float(row["parameters"]["teq"]), float(row["parameters"]["tmax"])
    if not np.isclose(row["simulated_effective_years"], years) or len(d["avulsions"]) != row["avulsions"]:
        raise ValueError("Incomplete or inconsistent physical run")
    print(f"Loading observed geometry for {name}", flush=True)
    D = Delta(name, os.environ["DIDNT_DIR"], pd.read_csv(os.environ["DONG_CSV"]), os.environ["OUTLETS_DIR"])
    if not (np.array_equal(D.domain,d["active"]) and np.array_equal(D.terminal,d["shoreline"])
            and np.array_equal(D.chan & D.domain,d["observed_channel"])
            and tuple(D.apex)==tuple(d["source"]) and np.isclose(D.dx,float(d["cell_size_m"]))
            and np.allclose([D.x0,D.y0],d["origin_xy_m"],rtol=0,atol=1e-6)
            and D.crs==str(d["crs"])):
        raise ValueError("Observed geometry does not match completed physical run")
    target = D.n_outlets if args.target is None else args.target
    if target < 1:
        p.error("target must be positive")
    r = SimpleNamespace(path_log=d["path_log"], avulsion_index=d["avulsion_index"],
                        avulsions=d["avulsions"], num_avulsions=len(d["avulsions"]), t=years)
    print("Extracting residence-time-ranked physical paths", flush=True)
    physical, weights = representative_paths(D,r,start,years,target)
    if not physical:
        raise RuntimeError("No physical paths in comparison window")
    if args.jobs==2:
        with ProcessPoolExecutor(max_workers=2,mp_context=multiprocessing.get_context("spawn")) as pool:
            a=pool.submit(grow,"random_walk",D,target,args.seed)
            b=pool.submit(grow,"laplacian",D,target,args.seed+1)
            random, laplace=a.result(),b.result()
    else:
        random=grow("random_walk",D,target,args.seed)
        laplace=grow("laplacian",D,target,args.seed+1)
    paths={"physical":physical,"random_walk":random,"laplacian":laplace}
    observed=D.chan & D.domain
    masks={"observed":observed, **{k:mask_from_paths(D,v) for k,v in paths.items()}}
    stats={"observed":metrics(D,observed,observed,real_succ(D)),
           **{k:metrics(D,masks[k],observed,succ_from_paths(v),v) for k,v in paths.items()}}
    output=args.output or args.run.parent/"comparisons"/name
    output.mkdir(parents=True,exist_ok=True)
    figure=output/"three_model_comparison.png"
    draw(D,masks,stats,target,years,start,figure)
    np.savez_compressed(output/"network_masks.npz",**masks,active=D.domain,near_shore=D.near_shore,source=D.apex)
    report=dict(name=name,physical_input_sha256=hashlib.sha256(args.run.read_bytes()).hexdigest(),
                physical_effective_years=years,spinup=start,forcing=row["forcing"],
                observed_outlet_target=D.n_outlets,comparison_target=target,
                random_seed=args.seed,laplacian_seed=args.seed+1,
                physical_selected_path_dwell_effective_years=weights,models=stats)
    (output/"comparison.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    (output/"paths.json").write_text(json.dumps({k:[[[int(i),int(j)] for i,j in p] for p in v] for k,v in paths.items()}))
    print(json.dumps(report,indent=2),flush=True)
    if args.readme_figure:
        publish_readme(D,figure,years,start,target,stats)


if __name__=="__main__":
    main()
