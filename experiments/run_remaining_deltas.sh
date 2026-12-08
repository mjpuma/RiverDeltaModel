#!/usr/bin/env bash
# Run or resume the geometry-only batch that follows the Wax Lake pilot.
set -euo pipefail

cd "$(dirname "$0")/.."
batch=experiments/runs/observed_physics_1000yr_remaining
mkdir -p "$batch"

"${PYTHON:-python3}" experiments/run_observed_deltas.py run \
  --delta Colville Lena Mossy Niger Red Selenga Yukon Mississippi \
  --years 1000 --spinup 200 --seed 2026 --roughness 0.25 \
  --jobs "${DELTA_JOBS:-3}" --progress-every 30 --checkpoint-every 300 \
  --output "$batch" --resume 2>&1 | tee -a "$batch/progress.log"
