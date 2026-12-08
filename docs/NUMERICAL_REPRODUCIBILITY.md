# Numerical reproducibility

The 30-effective-year benchmark uses identical initial bed elevations and
parameters for Python and Fortran. All six tested arrays must agree exactly.
Only the terminal clock permits a difference of 32 floating-point ULPs.

## December 2026 diagnostic

The historical reference and Linux Python CI produced 134 avulsions.
On macOS 15.2 ARM64 (Python 3.10.5, NumPy 1.26.4, Numba 0.68.1,
llvmlite 0.50.0, GNU Fortran 13.2.0):

| Execution | Avulsions |
|---|---:|
| Python before and after checkpoint refactoring | 124 |
| Fortran -O2 | 121 |
| Fortran -O2 -ffp-contract=off | 124 |

The maintainer reported exact equality of bed and levee elevations, layer
counts, avulsion history, channel deposits and residence times with contraction
disabled. The terminal clock differed by approximately 5e-14 effective years.
This demonstrates same-platform agreement in the tested configuration.
The remaining Linux–ARM64 divergence has not been isolated; contraction is
one demonstrated contributor, not necessarily the only one.

## Running tests

```sh
python -m pytest -v tests
DELTA_FORTRAN_REFERENCE=native python -m pytest -v tests/test_fortran.py
DELTA_FORTRAN_REFERENCE=stored python -m pytest -v tests/test_fortran.py
```

By default Linux x86-64 uses the stored benchmark; other platforms generate
a native reference with GNU Fortran in a temporary directory. Without the
native compiler the comparison is explicitly skipped, not passed.
Compilation failures and numerical mismatches fail the test. The original
benchmark remains unchanged. Both Fortran build scripts disable floating-point
contraction and configure macOS SDK lookup.

Record architecture, dependency versions, compiler flags, commit SHA, initial
conditions and seed. Cross-platform statistical robustness is a separate
research question requiring ensemble comparisons.
