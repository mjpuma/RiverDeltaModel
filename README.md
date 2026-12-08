<p align="center">
  <img src="assets/RiverDeltaModel_logo.webp" width="128" alt="RiverDeltaModel emblem">
</p>

# RiverDeltaModel

**Three complementary models of river-delta evolution and channel-network formation.**

[![Physical model regression tests](https://github.com/mjpuma/RiverDeltaModel/actions/workflows/physics-tests.yml/badge.svg?branch=main)](https://github.com/mjpuma/RiverDeltaModel/actions/workflows/physics-tests.yml)
[![Python 3.9+](https://img.shields.io/badge/Python-3.9%2B-blue)](https://www.python.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

RiverDeltaModel is an open research framework for investigating how physical processes, stochastic channel routing and geographical constraints shape river-delta networks and their stratigraphic record. It combines a process-based model of channel evolution with two simpler network-growth models and compares their behavior with mapped river-dominated deltas.

**Scientific question:** Which properties of observed river-delta networks require an explanation based on physical processes, and which can emerge from geometry or simpler growth mechanisms?

![Simulated bed elevation and avulsion distribution](assets/delta_710yr.png)

*Process-based simulation in the original idealized domain: final bed elevation and active channel (left), and avulsion distribution after spin-up (right). The simulation spans 710 effective flood years; it is not a reconstruction of an observed delta.*

<!-- BEGIN OBSERVED THREE-MODEL FIGURE -->

![Wax Lake observed centerlines and three modeled channel networks](assets/three_model_comparison_Wax.png)

*Wax Lake geometry-only pilot. The physical panel shows successive channel paths ranked by cumulative residence time after 200 effective years of spin-up in the 1,000-effective-year simulation. The panels show 25 selected physical paths, 28 directed random-walk paths, and 30 Laplacian-growth paths against a target of 31 mapped outlets. The observed geometry defines the common pale blue termination zone. Physical forcing is idealized, and the panels have different channel densities.*

<!-- END OBSERVED THREE-MODEL FIGURE -->

[Quick start](#quick-start) · [Three models](#three-modeling-approaches) · [Observed deltas](#observed-river-deltas) · [Validation](#validation) · [Documentation](#repository-organization-and-documentation) · [Citation](#citation)

## Three modeling approaches

| Model | Formulation | Purpose |
|---|---|---|
| **Process-based model** | Backwater hydraulics, bedload transport, bed evolution, floodplain deposition, subsidence and physically triggered avulsions | Investigate channel dynamics, stratigraphy and the networks traced by successive channel paths |
| **Directed random-walk model** | Stochastic routing subject to geographical constraints; variants match observed network density or preserve the physical model's avulsion sequence | Test which network properties can arise without evolving topography or explicit sediment transport |
| **Laplacian growth model** | Sequential channel growth in a potential field that is recomputed as the network develops; existing channels screen the field | Test whether field-guided growth and competition explain spatial organization |

The process-based model ([Python source](src/deltamodel/), [earlier Fortran implementation](fortran/)) is the foundation of the project. The random-walk and Laplacian formulations are comparison models, not alternative implementations of the same hydraulic equations.

The time-integrated physical channel footprint represents **successive active channel paths**, rather than a simultaneous hydraulic solution for multiple distributaries. The comparison networks represent accumulated network geometry.

### Current research

Preliminary results from a manuscript in development suggest that:

- Hack-like scaling can emerge from different mechanisms: the process-based model in idealized domains produces an exponent near 0.58, comparable to directed random-walk networks.
- In nine mapped river-dominated deltas, density-matched random networks and Laplacian growth networks can reproduce observed Hack-like exponents.
- Normalized channel spacing may distinguish the approaches more effectively: draft median values are 2.1 for observed networks, 1.9 for Laplacian trees and 5.3 for random networks with loops.

These are preliminary, unpublished findings. The next scientific comparison extends the physical model to the same geographical domains used by the simpler models. No calibrated nine-delta physical-model results are claimed here.

## Quick start

Python 3.9 or newer is required. The physical model uses NumPy and Numba; geospatial datasets are not required for idealized simulations.

```sh
git clone https://github.com/mjpuma/RiverDeltaModel.git
cd RiverDeltaModel
python -m pip install -e ".[examples]"
```

### Run the physical model

```python
from deltamodel import Params, run

p = Params(tmax=1.0, teq=0.0)
result = run(p, seed=1)

print("Avulsions:", result.num_avulsions)
print("Bed shape:", result.eta.shape)
```

For a longer simulation and visualization:

```sh
python examples/plot_delta.py --years 100
```

The first run may spend time compiling numerical functions with Numba. Long simulations, fine grids and stratigraphic output can require substantial time and memory.

### Geometry and outputs

Choose a rectangular or semicircular domain, or provide a custom raster:

```python
import numpy as np
from deltamodel import GridDomain, Params, run

active = np.ones((20, 20), dtype=bool)
active[:5, :5] = False
shoreline = np.zeros_like(active)
shoreline[:, -1] = True

grid = GridDomain(active, shoreline, (10, 0))
p = Params(domain="custom", a=100.0, tmax=0.2, teq=0.0)
result = run(p, grid=grid, seed=3, stratigraphy=False)
```

Use `Params(domain="rectangle")` for the original geometry or `Params(domain="semicircle", ymax=50)` for a semicircle of radius 50 grid cells. The custom-domain extension is experimental; see the [routing assumptions](docs/IRREGULAR_DOMAINS.md).

| Output | Meaning |
|---|---|
| `eta`, `levee`, `channel` | Final bed elevation, levee elevation and active channel |
| `avulsions`, `path_log` | Avulsion events and sequential channel-path history |
| `visit_mean`, `return_mean` | Channel residence and revisit statistics |
| `strat_thickness`, `strat_type`, `strat_time` | Thickness, depositional type and timing of stratigraphic layers |
| `land`, `shoreline`, `source` | Domain masks and zero-based source indices |

Lengths are in metres, discharges in cubic metres per second and simulation time in effective flood years. Divide effective years by `I_tavg` (default 0.05) to obtain equivalent calendar years. Use `stratigraphy=False` to omit stratigraphic bookkeeping without changing bed evolution.

## Observed river deltas

Nine mapped river-dominated deltas provide common geographical test cases: **Colville, Lena, Mossy, Niger, Red, Selenga, Yukon, Mississippi and Wax Lake**.

The domains are network-derived nourishment areas, with mapped apex and shoreline locations. They are not necessarily the full geomorphological delta extent.

| Development stage | Status |
|---|---|
| Directed random-walk and Laplacian comparisons in observed domains | Implemented; preliminary results available |
| Physical model with irregular raster boundaries | Implemented; synthetic-domain tests passed |
| Export and connectivity validation of nine observed domains | All nine passed |
| Short physical simulation in Wax Lake | Passed (0.2 effective years; no avulsions) |
| Short physical simulations across all nine domains | All nine passed (0.2 effective years) |
| Longer Wax Lake pilot | Passed (10 effective years; 138 avulsions) |
| 1,000-effective-year Wax Lake pilot | Completed (200 effective years of spin-up; 5,663 avulsions, including 4,412 after spin-up) |
| Long-duration, physically parameterized comparisons | Planned |

### Data setup

The observed-domain workflows use DIDNT (Hariharan et al.) and the data and code associated with Dong et al. The original source files are kept locally, not distributed with this repository.

See [data setup and source citations](data/README.md) and the [versioned provenance manifest](data/provenance.json) for exact filenames, source identifiers, checksums and licensing information.

```sh
python -m pip install -e ".[research,test]"
# After obtaining the source archives listed in data/README.md:
python scripts/setup_data.py --source ~/Downloads
python experiments/run_observed_deltas.py export
```

### Run the physical model in observed boundaries

```sh
# Short numerical pilot for Wax Lake
python experiments/run_observed_deltas.py run --delta Wax --years 0.2

# Short pilots for all nine deltas
python experiments/run_observed_deltas.py run --years 0.2
```

These are controlled geometry-only pilots with the original idealized physical parameters. They are not calibrated simulations of individual rivers. Longer experiments require assessment of discharge, sediment supply, spatial resolution, spin-up and routing sensitivity.

The runner supports periodic progress reports, full-state restart checkpoints and independent parallel delta simulations (`--jobs N`). The [eight-delta batch launcher](experiments/run_remaining_deltas.sh) uses the Wax Lake pilot settings for the remaining observed domains. See [observed-domain physical experiments](docs/OBSERVED_DELTA_PHYSICS.md) for numerical assumptions, validation gates and restart details.

### Run the comparison models

```sh
# Observed-domain random-walk comparisons (all nine)
python network_models/observed_deltas.py

# Additional comparisons including Laplacian growth (Wax Lake example)
python network_models/observed_deltas.py --extra experiments/runs/extra_nulls.json Wax
```

The directed random-walk models are implemented in [random_walk.py](network_models/random_walk.py), including both observed-domain growth and the idealized avulsion-sequence null. The field-guided model is implemented in [laplacian_growth.py](network_models/laplacian_growth.py). [observed_deltas.py](network_models/observed_deltas.py) coordinates the observed-domain experiments and measurements. These workflows do not yet share a single unified simulation API.

For completed physical runs, see the [observed-run diagnostics guide](docs/OBSERVED_RUN_DIAGNOSTICS.md) for occupancy reconstruction, plots and metrics, including the 1,000-effective-year Wax Lake pilot.

## Validation

```sh
python -m pip install -e ".[test]"
python -m pytest -v tests
```

Automated tests cover agreement with a 30-effective-year Fortran reference, stratigraphic mass balance, channel-path history, idealized domains, custom-domain routing and the observed-geometry adapter. A full 710-effective-year Python–Fortran comparison is documented in the [Model Development Guide](docs/MODEL_DEVELOPMENT.md). See [Numerical reproducibility](docs/NUMERICAL_REPRODUCIBILITY.md) for native benchmark generation and cross-platform considerations.

Passing regression tests establishes numerical consistency for the tested configurations, not empirical validation of the individual river deltas. In particular, the experimental custom routing rule restricts eligible steps to those progressing toward the shoreline; sensitivity to this constraint remains a research priority.

## Repository organization and documentation

| Directory | Contents |
|---|---|
| [src/deltamodel/](src/deltamodel/) | Process-based physics, parameters, domain geometry and channel history |
| [network_models/](network_models/) | Random walks, Laplacian growth, observed networks and geometry adapter |
| [experiments/](experiments/) | Domain comparisons, sensitivity tests and observed-domain simulations |
| [analysis/](analysis/) | Residence times, reworking, compensation and network metrics |
| [manuscripts/](manuscripts/) | Reproducible manuscript figure scripts and existing results |
| [examples/](examples/) | Simple visualization and model examples |
| [fortran/](fortran/) | Fortran implementation for numerical comparison |
| [tests/](tests/) | Automated regression and consistency tests |
| [data/](data/) | Source provenance and local data setup |
| [scripts/](scripts/) | Data preparation utilities |

Further documentation:

- [Model Development Guide](docs/MODEL_DEVELOPMENT.md): governing equations, numerical formulation, Fortran implementation and numerical methods.
- [Irregular domains](docs/IRREGULAR_DOMAINS.md): raster geometry, routing and boundary assumptions.
- [Observed-delta physics](docs/OBSERVED_DELTA_PHYSICS.md): data integration and experiment design.
- [Data provenance](data/README.md): sources, archive verification and local directory layout.

### Reproduce the existing research workflows

```sh
python -m pip install -e ".[research]"
python experiments/run_domain_comparison.py semicircle
python experiments/run_robustness.py
```

The manuscript scripts under [manuscripts/](manuscripts/) document their required simulation cases, data inputs and figure-generation commands in their module docstrings. Generated simulations are stored under `experiments/runs/` by default and excluded from Git. Existing run directories can be selected with `DELTA_RUNS` and `SIG_RUNS`.

## Citation

If you use RiverDeltaModel in your research, cite the software repository and record the commit SHA used for your analysis. Machine-readable citation metadata is in [CITATION.cff](CITATION.cff). Cite the original data providers when using observed geographical data.

## Contributing

Questions, reproducibility problems and proposed improvements are welcome through [GitHub Issues](https://github.com/mjpuma/RiverDeltaModel/issues). Include the commit SHA, Python version, simulation parameters, random seed and a minimal reproducible example where possible. Changes to physical or numerical assumptions should be documented and accompanied by regression tests.

## License

The source code is released under the [MIT License](LICENSE). Third-party input datasets retain their original licensing and attribution requirements; see [data/README.md](data/README.md).
