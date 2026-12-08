"""Bridge the previously mapped delta geometries to the physical model.

The observed channel network is used to define the nourishment-area boundary,
not to prescribe simulated channel routes. No measured hydraulic parameters
are inferred from the mapped networks.
"""
from dataclasses import dataclass
from pathlib import Path
import numpy as np

from deltamodel import GridDomain


@dataclass
class ObservedGrid:
    name: str
    grid: GridDomain
    cell_size_m: float
    origin_xy_m: tuple
    apex_width_m: float
    observed_channel: np.ndarray
    crs: str = ""

    def __post_init__(self):
        if not np.isfinite(self.cell_size_m) or self.cell_size_m <= 0:
            raise ValueError("grid spacing must be positive")
        if self.observed_channel.shape != self.grid.active.shape:
            raise ValueError("observed channel and domain must have matching shapes")
        if not np.isfinite(self.apex_width_m) or self.apex_width_m <= 0:
            raise ValueError("apex width must be positive")

    @classmethod
    def from_delta(cls, delta):
        """Use the identical nourishment-area and shoreline raster from Delta.

        No resampling, island filling, component deletion or shoreline widening
        occurs in this adapter. Invalid geometries fail explicitly.
        """
        return cls(
            name=delta.name,
            grid=GridDomain(delta.domain, delta.terminal, tuple(delta.apex)),
            cell_size_m=float(delta.dx),
            origin_xy_m=(float(delta.x0), float(delta.y0)),
            apex_width_m=float(delta.B),
            observed_channel=np.asarray(delta.chan, dtype=bool) & delta.domain,
            crs=getattr(delta, "crs", ""),
        )

    def save(self, path):
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(
            path, name=self.name, active=self.grid.active,
            shoreline=self.grid.shoreline, source=self.grid.source,
            cell_size_m=self.cell_size_m, origin_xy_m=self.origin_xy_m,
            apex_width_m=self.apex_width_m, observed_channel=self.observed_channel,
            crs=self.crs,
        )

    @classmethod
    def load(cls, path):
        with np.load(path, allow_pickle=False) as data:
            return cls(
                str(data["name"]),
                GridDomain(data["active"], data["shoreline"], tuple(data["source"])),
                float(data["cell_size_m"]), tuple(data["origin_xy_m"]),
                float(data["apex_width_m"]), data["observed_channel"],
                str(data["crs"]),
            )
