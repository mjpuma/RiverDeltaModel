"""Progress and atomic restart files for the deterministic numerical solver."""
import hashlib
import json
import os
from pathlib import Path
import time

import numpy as np

from . import physics

SCHEMA = 1
INDEX = {name: i for i, name in enumerate(physics.STATE_NAMES)}
TMAX_INDEX = 10


def fingerprint(args):
    """Bind restarts to the exact physics source, numerical inputs and initial bed."""
    h = hashlib.sha256(Path(physics.__file__).read_bytes())
    for value in args:
        a = np.ascontiguousarray(value)
        h.update(str(a.dtype).encode())
        h.update(repr(a.shape).encode())
        h.update(a.tobytes())
    return h.hexdigest()


def save_checkpoint(path, state, signature, finished):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    metadata = json.dumps({"schema": SCHEMA, "fingerprint": signature,
                           "finished": bool(finished)})
    fields = dict(zip(physics.STATE_NAMES, state))
    with tmp.open("wb") as f:
        np.savez(f, metadata=np.array(metadata), **fields)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def load_checkpoint(path, signature):
    with np.load(path, allow_pickle=False) as data:
        meta = json.loads(str(data["metadata"].item()))
        if meta.get("schema") != SCHEMA or meta.get("fingerprint") != signature:
            raise ValueError("Checkpoint does not match the current physics and inputs")
        state = tuple(data[k].item() if data[k].ndim == 0 else data[k]
                      for k in physics.STATE_NAMES)
    return bool(meta["finished"]), state


def execute(args, *, progress, progress_interval, checkpoint,
            checkpoint_interval, resume, chunk_steps):
    if (not np.isfinite(progress_interval) or progress_interval < 0 or
            not np.isfinite(checkpoint_interval) or checkpoint_interval < 0 or
            not isinstance(chunk_steps, int) or chunk_steps < 1):
        raise ValueError("Invalid progress/checkpoint interval or chunk size")
    if resume and checkpoint is None:
        raise ValueError("resume requires a checkpoint path")
    path = Path(checkpoint) if checkpoint is not None else None
    signature = fingerprint(args) if path is not None else None
    if resume:
        finished, state = load_checkpoint(path, signature)
    else:
        if path is not None and path.exists():
            raise FileExistsError(f"Checkpoint exists: {path}; use resume or a new output directory")
        state = physics._initialize(*args)
        finished = False
    target = float(args[TMAX_INDEX])
    start_t = min(float(state[INDEX["t"]]), target)
    start = time.monotonic()
    last_report = last_save = start
    managed = progress is not None or path is not None
    budget = chunk_steps if managed else 2**60
    first = True

    def report(now, done):
        current = min(float(state[INDEX["t"]]), target)
        elapsed = now - start
        advanced = current - start_t
        remaining = (elapsed * max(0., target - current) / advanced
                     if advanced > 0 and not done else (0. if done else None))
        progress({"effective_year": current, "target_year": target,
                  "percent": 100. * current / target if target > 0 else 100.,
                  "avulsions": int(state[INDEX["num_avul"]]),
                  "elapsed_seconds": elapsed, "eta_seconds": remaining,
                  "finished": bool(done)})

    if progress is not None:
        report(start, finished)
    while not finished:
        before = time.monotonic()
        finished, state = physics._advance(*args, state, budget)
        now = time.monotonic()
        if state[INDEX["status"]] != 0:
            break
        # Save before reporting: an interruption in the callback cannot lose this block.
        if path is not None and (first or finished or now - last_save >= checkpoint_interval):
            save_checkpoint(path, state, signature, finished)
            last_save = time.monotonic()
        if progress is not None and (first or finished or now - last_report >= progress_interval):
            report(time.monotonic(), finished)
            last_report = time.monotonic()
        if managed:
            duration = max(now - before, 0.001)
            # Aim for blocks of about two wall-clock seconds, with bounded changes.
            budget = max(1, min(1000000, budget * 4,
                               max(budget // 4, int(budget * 2. / duration))))
        first = False
    return physics._finalize(*args, state)
