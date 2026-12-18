# Software requirements

## R (4.6 or later)
terra, randomForest, sf, dplyr, tidyr, readr, ggplot2, patchwork, scales, maptiles, tidyterra, rnaturalearth, relaimpo, jsonlite, gstat, fields; cimir only to redownload weather (5b).

```r
install.packages(c("terra", "randomForest", "sf", "dplyr", "tidyr", "readr", "ggplot2",
                   "patchwork", "scales", "maptiles", "tidyterra", "rnaturalearth",
                   "relaimpo", "jsonlite", "gstat", "fields", "cimir"))
```

## Python 3
numpy, pandas, matplotlib (Figure A2 and Tables A1–A2); 6a uses the standard library only.

## Outside R and Python
- Google Earth Engine account (2a, 2b).
- ArcGIS Pro 3.5 with Geostatistical Analyst, only to rebuild the EBK surfaces (provided in `data/ebk_arcgis_surfaces/`).

## Versions used
`session_info.txt` (written by `run_all.R`) records the R and package versions of the last full run. Versions used for the very first runs of each step were not recorded.
