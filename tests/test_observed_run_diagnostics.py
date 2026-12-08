"""Test spin-up clipping, cumulative coverage and exact residence verification."""
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis.diagnose_observed_run import analyze


def test_diagnostics():
    # Initial path (1,1)->(1,2); at year 2 it switches to (2,2).
    # Shoreline cells excluded from coverage.
    d = dict(name='synthetic', active=np.ones((2,2), bool),
             shoreline=np.array([[0,1],[0,1]], bool),
             observed_channel=np.array([[1,1],[0,0]], bool),
             eta=np.zeros((2,2)), channel=np.array([[1,0],[0,1]]),
             cell_size_m=100.,
             avulsions=np.array([[2.,100.,100.]]),
             path_log=np.array([[-1,1,1],[-1,1,2],[0,2,2]]),
             avulsion_index=np.array([1]),
             residence=np.array([[3.,1.],[0.,2.]]))
    m, years, coverage, residence, first = analyze(d, 1., 4., 4)
    assert m['postspinup_avulsions'] == 1
    assert m['land_fraction_visited'] == .5
    assert m['observed_fraction_visited'] == 1.
    assert np.array_equal(coverage, np.full(4,.5))
    assert np.array_equal(residence, d['residence'])
    d['residence'][0,0] += .01
    with pytest.raises(ValueError, match='Reconstructed residence'):
        analyze(d, 1., 4.)
