"""Managed execution must preserve numerical results across interruptions."""
from dataclasses import fields
import numpy as np
import pytest
from deltamodel import Params, run, initial_bed
from test_custom_domain import example_grid


def assert_same(a, b):
    for field in fields(a):
        x, y = getattr(a, field.name), getattr(b, field.name)
        if isinstance(x, np.ndarray):
            np.testing.assert_array_equal(x, y, err_msg=field.name)
        elif isinstance(x, dict):
            assert x.keys() == y.keys()
            for k in x:
                np.testing.assert_array_equal(x[k], y[k])
        else:
            assert x == y, field.name


@pytest.mark.parametrize("stratigraphy", [True, False])
def test_checkpoint_resume_equivalence(tmp_path, stratigraphy):
    grid = example_grid()
    p = Params(domain="custom", tmax=.08, teq=.01, dtprint=.005)
    eta = initial_bed(p, seed=8, roughness=.1, grid=grid)
    options = dict(eta0=eta, grid=grid, stratigraphy=stratigraphy,
                   save_snapshots=True, nvis=2)
    baseline = run(p, **options)
    path = tmp_path / "state.npz"
    messages = []
    def interrupt(info):
        messages.append(info)
        if info["effective_year"] > 0:
            raise KeyboardInterrupt()
    with pytest.raises(KeyboardInterrupt):
        run(p, **options, checkpoint=path, checkpoint_interval=0,
            progress=interrupt, progress_interval=0, chunk_steps=17)
    assert path.exists()
    assert 0 < messages[-1]["percent"] < 100
    assert messages[-1]["avulsions"] >= 0
    resumed = run(p, **options, checkpoint=path, resume=True,
                  checkpoint_interval=0, chunk_steps=13)
    assert_same(baseline, resumed)
    # A completed checkpoint must also reproduce the final result.
    assert_same(baseline, run(p, **options, checkpoint=path, resume=True))
    with pytest.raises(FileExistsError):
        run(p, **options, checkpoint=path)
    with pytest.raises(ValueError, match="does not match"):
        run(Params(domain="custom", tmax=.09, teq=.01, dtprint=.005),
            **options, checkpoint=path, resume=True)


def test_progress_only():
    grid = example_grid()
    p = Params(domain="custom", tmax=.02, teq=0.)
    messages = []
    a = run(p, seed=3, grid=grid, stratigraphy=False)
    b = run(p, seed=3, grid=grid, stratigraphy=False,
            progress=messages.append, progress_interval=0, chunk_steps=11)
    assert_same(a, b)
    assert messages[0]["effective_year"] == 0.
    assert messages[-1]["percent"] == 100.
    assert messages[-1]["finished"]
    assert messages[-1]["avulsions"] == b.num_avulsions
    assert all(x["effective_year"] <= y["effective_year"]
               for x, y in zip(messages, messages[1:]))
