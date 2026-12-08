"""Check the observed-geometry bridge without requiring external datasets."""
from types import SimpleNamespace
import numpy as np
import pytest
from network_models.observed_geometry import ObservedGrid
from experiments.run_observed_deltas import run_case


def sample():
    active = np.zeros((18, 17), bool)
    active[3:16, 3:15] = True
    active[3:10, 3:8] = False
    active[1:4, 9:14] = True
    terminal = np.zeros_like(active)
    terminal[1, 9:14] = True
    chan = np.zeros_like(active)
    chan[14, 5] = True
    return SimpleNamespace(name="synthetic", domain=active, terminal=terminal,
                           apex=(14, 5), dx=100., x0=300000., y0=5000000.,
                           B=115., chan=chan, crs="EPSG:32615")


def test_geometry_roundtrip(tmp_path):
    d = sample()
    a = ObservedGrid.from_delta(d)
    path = tmp_path / "geometry.npz"
    a.save(path)
    b = ObservedGrid.load(path)
    assert np.array_equal(b.grid.active, d.domain)
    assert np.array_equal(b.grid.shoreline, d.terminal)
    assert np.array_equal(b.observed_channel, d.chan)
    assert b.grid.source == d.apex
    assert b.cell_size_m == d.dx
    assert b.crs == d.crs
    assert b.origin_xy_m == (d.x0, d.y0)


def test_geometry_does_not_silently_repair_invalid_mask():
    d = sample()
    d.domain[0, 0] = True
    with pytest.raises(ValueError):
        ObservedGrid.from_delta(d)


def test_physics_uses_geometry_not_observed_channels():
    d = sample()
    a = ObservedGrid.from_delta(d)
    d.chan[:] = d.domain
    b = ObservedGrid.from_delta(d)
    p, ra, occ = run_case(a, .05, .01, 8)
    _, rb, _ = run_case(b, .05, .01, 8)
    assert p.a == d.dx
    assert np.array_equal(ra.eta, rb.eta)
    assert np.array_equal(ra.avulsions, rb.avulsions)
    assert np.array_equal(ra.path_log, rb.path_log)
    assert np.all(occ >= 0)
    assert np.all(occ <= .04 + 1e-10)
    assert np.all(occ[~d.domain] == 0)
