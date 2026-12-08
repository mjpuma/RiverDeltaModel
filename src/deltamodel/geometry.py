"""Raster geometry for the experimental irregular-domain physical model.

Arrays use zero-based (i, j) indexing, with a square cell size set by Params.a.
The shoreline is a designated absorbing subset of the active raster.
"""
from dataclasses import dataclass, field
from heapq import heappop, heappush
import numpy as np

NEIGHBORS = tuple((di, dj, float(np.hypot(di, dj)))
                  for di in (-1, 0, 1) for dj in (-1, 0, 1)
                  if di or dj)


@dataclass(frozen=True)
class GridDomain:
    active: np.ndarray
    shoreline: np.ndarray
    source: tuple
    distance: np.ndarray = field(init=False, repr=False)

    def __post_init__(self):
        active = np.array(self.active, dtype=bool, copy=True)
        shore = np.array(self.shoreline, dtype=bool, copy=True)
        if active.ndim != 2 or min(active.shape) < 2 or shore.shape != active.shape:
            raise ValueError("active and shoreline must be matching 2-D masks, at least 2x2")
        if not shore.any() or np.any(shore & ~active):
            raise ValueError("shoreline must be a nonempty subset of active")
        if len(self.source) != 2 or not all(isinstance(x, (int, np.integer)) for x in self.source):
            raise ValueError("source must be a pair of integer raster indices")
        source = tuple(int(x) for x in self.source)
        nx, ny = active.shape
        if not (0 <= source[0] < nx and 0 <= source[1] < ny):
            raise ValueError("source outside raster")
        if not active[source] or shore[source]:
            raise ValueError("source must be active land, not shoreline")

        # Multi-source Dijkstra: shortest in-domain distance to any shoreline
        # cell, in cell units. The eight-neighbour stencil permits diagonal steps.
        dist = np.full(active.shape, np.inf)
        queue = []
        for i, j in np.argwhere(shore):
            i, j = int(i), int(j)
            dist[i, j] = 0.
            heappush(queue, (0., i, j))
        while queue:
            d, i, j = heappop(queue)
            if d != dist[i, j]:
                continue
            for di, dj, step in NEIGHBORS:
                u, v = i + di, j + dj
                if 0 <= u < nx and 0 <= v < ny and active[u, v]:
                    nd = d + step
                    if nd < dist[u, v]:
                        dist[u, v] = nd
                        heappush(queue, (nd, u, v))
        if not np.isfinite(dist[active]).all():
            raise ValueError("every active cell must have a path to the shoreline")

        # Reject disconnected components, even if each has its own shoreline.
        seen = np.zeros_like(active)
        seen[source] = True
        todo = [source]
        while todo:
            i, j = todo.pop()
            for di, dj, _ in NEIGHBORS:
                u, v = i + di, j + dj
                if 0 <= u < nx and 0 <= v < ny and active[u, v] and not seen[u, v]:
                    seen[u, v] = True
                    todo.append((u, v))
        if not np.array_equal(seen, active):
            raise ValueError("active domain must be connected to the source")
        for a in (active, shore, dist):
            a.setflags(write=False)
        object.__setattr__(self, "active", active)
        object.__setattr__(self, "shoreline", shore)
        object.__setattr__(self, "source", source)
        object.__setattr__(self, "distance", dist)

    def padded(self):
        """Masks and routing distance with the legacy Fortran-style padding."""
        pads = ((1, 1), (1, 1))
        return (np.pad(self.active.astype(np.int32), pads),
                np.pad(self.shoreline.astype(np.int32), pads),
                np.pad(self.distance, pads, constant_values=np.inf))
