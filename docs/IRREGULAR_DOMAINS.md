# Experimental irregular geographical domains

The physical model can now accept an arbitrary connected raster mask, a specified
source cell and an absorbing shoreline. The historical rectangle and semicircle
continue to use their original five-direction routing and numerical formulation.

## Routing assumption

For a custom domain, calculate the shortest in-domain distance to the shoreline
using an eight-neighbour raster graph (axial length 1, diagonal length sqrt(2)).
A channel may only enter a neighbour with strictly smaller distance. Among those
not already occupied, the physical model selects the greatest local bed slope.
This guarantees a path to the shoreline and excludes loops. It is a geometrical
constraint, not a new hydraulic law: it excludes routes that temporarily move
away from the shoreline, and may bias channel spacing or branching statistics.
The effect must be tested before making scientific claims.

The initial bed slopes toward the shoreline using that distance and the model's
equilibrium slope. A user may instead supply an initial elevation raster.
Backwater hydraulics, sediment transport, bed evolution, avulsion threshold,
and stratigraphic calculations are inherited from the existing model. The
shoreline uses the existing fixed downstream flow depth; tides, waves, coastal
sediment redistribution and measured initial topography are not inferred.

## Example

```python
import numpy as np
from deltamodel import GridDomain, Params, run

active = np.ones((20, 20), dtype=bool)
active[:5, :5] = False
shore = np.zeros_like(active)
shore[:, -1] = True
grid = GridDomain(active, shore, (10, 0))
result = run(Params(domain="custom", tmax=0.2, teq=0.02),
             grid=grid, seed=3, stratigraphy=False)
```

The masks and source must share a square-cell raster; specify its cell size in
metres through Params.a. Coordinates in the result are raster indices, not a
georeferenced coordinate system. The legacy fixed-row sediment-flux probes
are disabled for irregular domains. The existing network-history utilities
remain usable.

## Validation and limitations

This is a first experimental implementation, not a calibrated simulation of
any named delta. The observed-delta dataset adapter and parameter selection
are separate next steps. Run the original regression suite and new custom
domain tests before using the extension. Test routing sensitivity (including
alternative downstream fields) before comparing against random-walk or
Laplacian models.
