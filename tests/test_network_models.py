"""Independent model modules preserve observed-domain comparison imports."""
from types import SimpleNamespace
import numpy as np
import pytest
pytest.importorskip("scipy")
from network_models.random_walk import walk, tree_network
from network_models.laplacian_growth import _Laplace, laplace_network


def domain():
    shape = (12, 16)
    mask = np.ones(shape, bool)
    shore = np.zeros(shape, bool)
    shore[:, -1] = True
    phi = np.broadcast_to(np.linspace(0., 1., shape[1]), shape).copy()
    return SimpleNamespace(domain=mask, chan=mask.copy(), nx=shape[0],
                           ny=shape[1], near_shore=shore, phi=phi,
                           apex=(6, 0), B=1., rB=1, dx=1.,
                           _along_of=lambda cells: cells[:, 0].astype(float))


def test_laplace_solver():
    d = domain()
    solver = _Laplace(d)
    i, j = solver.cells.T
    fixed = (j == 0) | (j == d.ny - 1)
    u = solver.solve(fixed, (j == d.ny - 1).astype(float))
    np.testing.assert_allclose(u, d.phi[i, j], atol=1e-12)


def test_growth_and_shared_walk():
    d = domain()
    for grow in (tree_network, laplace_network):
        original = d.phi.copy()
        paths = grow(d, np.random.default_rng(12), 2)
        assert paths
        for path in paths:
            assert path[0] == d.apex
            assert d.near_shore[path[-1]]
            assert all(d.domain[c] for c in path)
        np.testing.assert_array_equal(d.phi, original)
    assert walk(d, d.apex, np.random.default_rng(1))


def test_compatibility_imports():
    # Optional research dependencies are needed only for the experiment driver.
    import pytest
    for package in ("pandas", "shapefile", "pyproj", "skimage"):
        pytest.importorskip(package)
    from network_models import observed_deltas
    assert observed_deltas.walk is walk
    assert observed_deltas.tree_network is tree_network
    assert observed_deltas.laplace_network is laplace_network
