"""Check clipped path durations, outlet spacing and connectivity."""
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analysis.compare_observed_models import representative_paths, mask_from_paths


def test_representative_paths():
    D=SimpleNamespace(nx=3,ny=3,domain=np.ones((3,3),bool),
                      near_shore=np.array([[0,0,1],[0,0,1],[0,0,1]],bool),
                      apex=(1,0),B=1.,_along_of=lambda cells: cells[:,0]*2.)
    r=SimpleNamespace(num_avulsions=2,
        path_log=np.array([[-1,2,1],[-1,1,2],[-1,1,3],[0,3,2],[0,3,3],[1,1,2],[1,1,3]]),
        avulsion_index=np.array([1,1]),avulsions=np.array([[2.,0,0],[5.,0,0]]))
    paths,weights=representative_paths(D,r,1.,7.,2)
    assert weights==[3.,3.]
    assert {p[-1] for p in paths}=={(0,2),(2,2)}
    assert mask_from_paths(D,paths).sum()==5
    paths,weights=representative_paths(D,r,1.,7.,1)
    assert paths[0][-1]==(0,2)
