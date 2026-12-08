"""Exact Python–Fortran comparison using a native or stored reference."""
import gzip
import os
import platform
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest

from deltamodel import Params, run

HERE = os.path.dirname(__file__)


def eta_init():
    with gzip.open(os.path.join(HERE, "data", "eta_init.txt.gz"), "rt") as f:
        return np.array([[float(x) for x in line.split()] for line in f])


@pytest.fixture(scope="module")
def reference_path(tmp_path_factory):
    mode = os.environ.get("DELTA_FORTRAN_REFERENCE", "auto")
    if mode not in ("auto", "stored", "native"):
        pytest.fail("DELTA_FORTRAN_REFERENCE must be auto, stored or native")
    if mode == "auto":
        mode = ("stored" if platform.system() == "Linux"
                and platform.machine() == "x86_64" else "native")
    if mode == "stored":
        return Path(HERE) / "data" / "fortran_30yr_dump.txt.gz"
    if shutil.which("gfortran") is None:
        pytest.skip("Native Fortran comparison requires gfortran; not validated on this platform")
    work = tmp_path_factory.mktemp("fortran_reference")
    subprocess.run(["sh", str(Path(HERE) / "make_fortran_reference.sh"), str(work)],
                   check=True)
    return work / "run" / "dump_full.txt"


@pytest.fixture(scope="module")
def pair(reference_path):
    res = run(Params(tmax=30.0, teq=5.0), eta0=eta_init())
    opener = gzip.open if reference_path.suffix == ".gz" else open
    with opener(reference_path, "rt") as f:
        lines = f.read().splitlines()
    nav = int(lines[0].split()[1])
    X = res.eta.shape[0]
    rows = lines[3:]

    def block(a, b, typ=float):
        return np.array([[typ(x) for x in r.split()] for r in rows[a:b]])

    ref = dict(
        num_avul=nav, t=float(lines[2].split()[1]),
        eta=block(0, X), levee=block(X, 2 * X), top_lay=block(2 * X, 3 * X, int),
        avul=block(3 * X, 3 * X + nav), depth_chan=block(3 * X + nav, 4 * X + nav),
        visit=block(4 * X + nav, 5 * X + nav),
    )
    return res, ref


def test_avulsions_identical(pair):
    res, ref = pair
    assert res.num_avulsions == ref["num_avul"] > 100
    assert np.array_equal(res.avulsions, ref["avul"])
    # Terminal clock alone permits 32 ULPs; all event times and arrays remain exact.
    assert abs(res.t - ref["t"]) <= 32 * np.spacing(ref["t"])


def test_final_state_identical(pair):
    res, ref = pair
    assert np.array_equal(res.eta, ref["eta"])
    assert np.array_equal(res.levee, ref["levee"])
    assert np.array_equal(res.top_layer + 1, ref["top_lay"])


def test_stratigraphy_and_visits_identical(pair):
    res, ref = pair
    assert np.array_equal(res.depth_channel, ref["depth_chan"])
    assert np.array_equal(res.visit_mean, ref["visit"])
