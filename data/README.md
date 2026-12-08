# Local research data

The original archives and extracted inputs are intentionally excluded from Git.
Only this document and provenance.json are version-controlled. The MIT code
license does not apply to third-party data.

## Install the exact archived copies

From the repository root:

```sh
python scripts/setup_data.py --source ~/Downloads
```

This verifies SHA-256 hashes before copying, keeps the source downloads intact,
retains the compressed originals in data/archives/, and extracts the network
and shoreline files. Watermask GeoTIFFs are omitted by default (they account
for most of the 3.52 GB expanded DIDNT archive); use --full-didnt to extract them.
The script verifies required inputs for all nine study deltas.

## Sources

- Hariharan et al. (2022), estimated Discharge In Distributary NeTworks (DIDNT):
  https://doi.org/10.17605/OSF.IO/U732J. Associated paper:
  https://doi.org/10.1029/2022GL097897. Redistribution license not independently
  confirmed, so keep the source files local.
- Dong, Vulis, Ma, Tejedor and Goudge, Apparent Hack's Law in River Deltas,
  Zenodo v1, September 2, 2025, https://doi.org/10.5281/zenodo.17029586.
  CC BY 4.0. Uploaded master_text.csv and outlet_metrics.zip match the
  published Zenodo MD5 checksums. Associated Science paper (2026):
  https://doi.org/10.1126/science.ady6805.
- Science supplementary data S1–S3, from the associated paper above.
  Archive supplied by the repository owner; redistribution terms unverified.

Original download dates are unknown. The local source copies were inspected
and hashed December 8, 2026. SHA-256, byte sizes and source identifiers are
in provenance.json. These are provenance records, not assertions that every
source file can be redistributed.

## Layout

```
data/
  README.md
  provenance.json
  archives/             # unchanged input archives
  DIDNT/
    NetworkNodesAndLinks/
    RawData/
  dong/
    master_text.csv
    outlet_metrics/
    supplement/
```

The physical-model export reads these locations by default. DIDNT_DIR,
DONG_CSV and OUTLETS_DIR remain optional overrides for other local copies.
Derived run outputs remain under experiments/runs/.
