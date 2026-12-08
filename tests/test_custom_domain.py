"""Irregular geometry and physical routing (experimental)."""
import numpy as np
import pytest
from deltamodel import Params, GridDomain, run, initial_bed
from deltamodel.history import channel_paths


def example_grid():
    # A bent, asymmetric domain, with an interior apex and a left-hand outlet.
    active = np.zeros((18, 17), bool)
    active[3:16, 3:15] = True
    active[3:10, 3:8] = False
    active[1:4, 9:14] = True
    shore = np.zeros_like(active)
    shore[1, 9:14] = True
    return GridDomain(active, shore, (14, 5))


def test_geometry_and_initial_bed():
    grid = example_grid()
    p = Params(domain="custom")
    eta = initial_bed(p, seed=3, grid=grid, roughness=0)
    assert eta.shape == grid.active.shape
    assert np.all(eta[grid.shoreline] == p.base_init)
    assert np.all(eta[~grid.active] == 0)
    assert eta[grid.source] > p.base_init
    assert grid.distance[grid.source] > 0


def test_invalid_geometry():
    grid = example_grid()
    with pytest.raises(ValueError):
        GridDomain(grid.active, grid.shoreline, (0, 0))
    active = grid.active.copy()
    active[0, 0] = True
    with pytest.raises(ValueError):
        GridDomain(active, grid.shoreline, grid.source)
    with pytest.raises(ValueError):
        run(Params(domain="custom"))


def test_physical_paths_and_stratigraphy_switch():
    grid = example_grid()
    p = Params(domain="custom", tmax=0.2, teq=0.02)
    eta = initial_bed(p, seed=8, roughness=0.1, grid=grid)
    a = run(p, eta0=eta, grid=grid, stratigraphy=True)
    b = run(p, eta0=eta, grid=grid, stratigraphy=False)
    assert a.source == grid.source
    assert np.array_equal(a.eta, b.eta)
    assert np.array_equal(a.avulsions, b.avulsions)
    assert np.all(np.isfinite(a.eta[grid.active]))
    assert not np.any(a.channel[~grid.active])
    assert np.all(a.eta[~grid.active] == 0)
    assert np.all(a.top_layer[~grid.active] == -1)
    assert a.qs_series.size == 0
    for _, path in channel_paths(a):
        path = np.array(path) - 1
        i, j = path.T
        assert tuple(path[0]) == grid.source
        assert grid.active[i, j].all()
        assert grid.shoreline[tuple(path[-1])]
        assert not grid.shoreline[i[:-1], j[:-1]].any()
        assert np.all(np.diff(grid.distance[i, j]) < 0)
        assert np.all(np.max(np.abs(np.diff(path, axis=0)), axis=1) == 1)
    reconstructed = np.zeros_like(a.channel)
    reconstructed[i, j] = 1
    assert np.array_equal(reconstructed, a.channel)

def test_custom_routing_uses_local_bed_slope():
    from deltamodel.physics import _slope5, _maxloc
    active = np.ones((5, 5), dtype=np.int32)
    occupied = np.zeros_like(active)
    eta = np.full((5, 5), 10.)
    rank = np.full((5, 5), 5.)
    rank[2, 2] = 3.
    rank[1, 2], rank[2, 1] = 2., 1.
    eta[1, 2], eta[2, 1], eta[3, 2] = 8., 9., 0.
    ci = np.array([0, -1, -1, 0, 1, 1, -1, 0, 1])
    cj = np.array([0, 0, 1, 1, 1, 0, -1, -1, -1])
    lengths = np.array([0., 1., 2**0.5, 1., 2**0.5, 1., 2**0.5, 1., 2**0.5])
    slopes = np.zeros(9)
    _slope5(2, 2, occupied, active, eta, lengths, slopes, ci, cj, True, rank)
    # Steepest permitted bed slope wins, not the largest distance reduction.
    assert _maxloc(slopes) == 1
    occupied[1, 2] = 1
    _slope5(2, 2, occupied, active, eta, lengths, slopes, ci, cj, True, rank)
    assert _maxloc(slopes) == 7
