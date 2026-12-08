"""Export the nine observed delta domains and run the physical model.

Examples (from the repository root):
    python experiments/run_observed_deltas.py export
    python experiments/run_observed_deltas.py run --delta Wax --years 0.2
    python experiments/run_observed_deltas.py run --years 10 --spinup 2

Export uses data/ by default; DIDNT_DIR, DONG_CSV and OUTLETS_DIR override
those locations. Run accepts exported NPZ files without
requiring the original geospatial datasets. Times are effective flood years.
"""
import argparse
from dataclasses import asdict
import json
import os
from pathlib import Path
import sys
import traceback
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from deltamodel import Params, initial_bed, run
from deltamodel.history import channel_paths, occupancy_intervals
from network_models.observed_geometry import ObservedGrid

DELTAS = ("Colville", "Lena", "Mossy", "Niger", "Red", "Selenga",
          "Yukon", "Mississippi", "Wax")
DEFAULT_GRIDS = ROOT / "experiments/runs/observed_geometry"
DEFAULT_RUNS = ROOT / "experiments/runs/observed_physics"


def export_grid(name, output):
    import pandas as pd
    from network_models.observed_deltas import Delta

    delta = Delta(name, os.environ.get("DIDNT_DIR", str(ROOT / "data/DIDNT")),
                  pd.read_csv(os.environ.get("DONG_CSV", str(ROOT / "data/dong/master_text.csv"))),
                  os.environ.get("OUTLETS_DIR", str(ROOT / "data/dong/outlet_metrics")))
    obs = ObservedGrid.from_delta(delta)
    obs.save(output / (name + ".npz"))
    return {"shape": list(obs.grid.active.shape),
            "active_cells": int(obs.grid.active.sum()),
            "shoreline_cells": int(obs.grid.shoreline.sum()),
            "cell_size_m": obs.cell_size_m,
            "apex_width_m": obs.apex_width_m,
            "area_km2": float(obs.grid.active.sum() * obs.cell_size_m**2 / 1e6)}


def run_case(obs, years, spinup, seed, roughness=0.25, **execution):
    # Geometry-only baseline: retain the original physical forcing, including
    # Qw and Qs. These are NOT measured values for any named river.
    p = Params(domain="custom", a=obs.cell_size_m, tmax=years, teq=spinup)
    eta = initial_bed(p, seed=seed, roughness=roughness, grid=obs.grid)
    result = run(p, eta0=eta, grid=obs.grid, stratigraphy=False, nvis=1, **execution)
    if not np.isfinite(result.eta[obs.grid.active]).all():
        raise RuntimeError("non-finite active bed elevation")
    if np.any(result.channel[~obs.grid.active]):
        raise RuntimeError("active channel left domain")
    if result.source != obs.grid.source:
        raise RuntimeError("incorrect inlet")
    for _, path in channel_paths(result):
        ij = np.asarray(path) - 1
        i, j = ij.T
        if tuple(ij[0]) != obs.grid.source or not obs.grid.active[i, j].all():
            raise RuntimeError("invalid channel path")
        if not obs.grid.shoreline[i[-1], j[-1]] or obs.grid.shoreline[i[:-1], j[:-1]].any():
            raise RuntimeError("invalid shoreline termination")
        if not np.all(np.diff(obs.grid.distance[i, j]) < 0):
            raise RuntimeError("channel did not progress toward shoreline")
    intervals, _ = occupancy_intervals(result, t_end=years)
    residence = np.zeros(obs.grid.active.shape)
    i, j = intervals[:, :2].astype(int).T
    duration = np.maximum(0, np.minimum(years, intervals[:, 3]) -
                          np.maximum(spinup, intervals[:, 2]))
    np.add.at(residence, (i, j), duration)
    return p, result, residence


def save_case(obs, args):
    checkpoint = args.output / "checkpoints" / (obs.name + ".npz")
    def progress(info):
        eta = info["eta_seconds"]
        eta_label = "unknown" if eta is None else f"{eta / 60:.1f} min"
        print(f'{obs.name}: {info["effective_year"]:.4f}/{info["target_year"]:g} '
              f'effective years ({info["percent"]:.2f}%), '
              f'{info["avulsions"]} avulsions, '
              f'elapsed {info["elapsed_seconds"] / 60:.1f} min, ETA {eta_label}',
              flush=True)

    p, result, residence = run_case(
        obs, args.years, args.spinup, args.seed, args.roughness,
        progress=progress if args.progress_every > 0 else None,
        progress_interval=args.progress_every,
        checkpoint=checkpoint if args.checkpoint_every > 0 or args.resume else None,
        checkpoint_interval=args.checkpoint_every if args.checkpoint_every > 0 else float(1e100),
        resume=args.resume and checkpoint.exists())
    args.output.mkdir(parents=True, exist_ok=True)
    target = args.output / (obs.name + ".npz")
    temporary = target.with_name(target.stem + ".tmp.npz")
    np.savez_compressed(
        temporary, name=obs.name,
        active=obs.grid.active, shoreline=obs.grid.shoreline,
        source=obs.grid.source, cell_size_m=obs.cell_size_m,
        origin_xy_m=obs.origin_xy_m, crs=obs.crs,
        observed_channel=obs.observed_channel, eta=result.eta,
        channel=result.channel, avulsions=result.avulsions,
        residence=residence, path_log=result.path_log,
        avulsion_index=result.avulsion_index,
    )
    os.replace(temporary, target)
    land = result.land
    return {
        "status": "success", "parameters": asdict(p),
        "seed": args.seed, "initial_roughness": args.roughness,
        "simulated_effective_years": min(result.t, args.years),
        "apex_width_m_observed_not_used_for_forcing": obs.apex_width_m,
        "avulsions": int(result.num_avulsions),
        "avulsions_after_spinup": int((result.avulsions[:, 0] > p.teq).sum()),
        "land_fraction_visited_after_spinup": float((residence[land] > 0).mean()),
        "forcing": "original idealized parameters; geometry-only experiment",
    }



def process_case(name, args):
    directory = args.grids if args.action == "export" else args.output
    target = directory / (name + ".npz")
    try:
        # Avoid clobbering a previous successful output if a restart is rejected.
        if args.action == "export":
            if target.exists():
                target.unlink()
            return {"status": "success", **export_grid(name, directory)}
        checkpoint = directory / "checkpoints" / (name + ".npz")
        if checkpoint.exists() and not args.resume:
            raise FileExistsError(f"Checkpoint exists: {checkpoint}; use --resume or a new output directory")
        obs = ObservedGrid.load(args.grids / (name + ".npz"))
        if obs.name != name:
            raise ValueError("exported grid name mismatch")
        return save_case(obs, args)
    except Exception as exc:
        traceback.print_exc()
        return {"status": "failed", "error": str(exc)}


def write_summary(directory, report):
    path = directory / "summary.json"
    temporary = directory / "summary.json.tmp"
    temporary.write_text(json.dumps(report, indent=2, allow_nan=False))
    os.replace(temporary, path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action", choices=["export", "run"])
    parser.add_argument("--delta", nargs="+", choices=DELTAS, default=DELTAS)
    parser.add_argument("--grids", type=Path, default=DEFAULT_GRIDS)
    parser.add_argument("--output", type=Path, default=DEFAULT_RUNS)
    parser.add_argument("--years", type=float, default=0.2)
    parser.add_argument("--spinup", type=float, default=0.0)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--roughness", type=float, default=0.25)
    parser.add_argument("--jobs", type=int, default=1, help="Independent delta worker processes")
    parser.add_argument("--progress-every", type=float, default=30., help="Progress interval in wall seconds; 0 disables")
    parser.add_argument("--checkpoint-every", type=float, default=300., help="Checkpoint interval in wall seconds; 0 disables")
    parser.add_argument("--resume", action="store_true", help="Resume matching checkpoints, start missing cases")
    args = parser.parse_args()
    if (args.jobs < 1 or len(set(args.delta)) != len(args.delta) or
            not all(np.isfinite(v) and v >= 0 for v in
                    (args.progress_every, args.checkpoint_every, args.roughness, args.years, args.spinup))):
        parser.error("Require positive jobs, unique deltas and finite nonnegative settings")
    if args.resume and args.action != "run":
        parser.error("--resume is only valid for run")
    if not 0 <= args.spinup < args.years or args.roughness < 0:
        parser.error("require 0 <= spinup < years and roughness >= 0")
    directory = args.grids if args.action == "export" else args.output
    directory.mkdir(parents=True, exist_ok=True)
    report = {}
    def record(name, row):
        report[name] = row
        print(name, row, flush=True)
        write_summary(directory, report)

    if args.jobs == 1 or len(args.delta) == 1:
        for name in args.delta:
            record(name, process_case(name, args))
    else:
        # Spawn avoids sharing initialized Numba runtime state across forked processes.
        with ProcessPoolExecutor(max_workers=min(args.jobs, len(args.delta)),
                                 mp_context=multiprocessing.get_context("spawn")) as pool:
            futures = {pool.submit(process_case, name, args): name for name in args.delta}
            for future in as_completed(futures):
                name = futures[future]
                try:
                    row = future.result()
                except Exception as exc:
                    row = {"status": "failed", "error": str(exc)}
                record(name, row)
    return int(any(row["status"] != "success" for row in report.values()))


if __name__ == "__main__":
    sys.exit(main())
