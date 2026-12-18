# Data

## Provided in this folder

| File or folder | What it is | Used by |
|---|---|---|
| `almond_monthly_kc.csv` | Monthly almond crop coefficients: Sanden (2007) values from FAO Irrigation and Drainage Paper 66, Table 1, for March–November; FAO-56 Table 12 initial-stage value 0.40 for December–February | 6c |
| `almond_fao_monthly_kc_reference.csv` | All almond Kc schedules listed in FAO Paper 66, Table 1, for reference | (documentation) |
| `cimis_station_metadata_2026-08-26.csv` | CIMIS station metadata for the 107 stations (name, city, county, region, dates, elevation, coordinates), as returned by the CIMIS Web API station list on 2026-08-26. CIMIS retired that endpoint with its 3.0 website in late 2026 | 1c |
| `ebk_arcgis_surfaces/` | The 12 monthly continuous station-based ETo surfaces (mm/day, EPSG:3310, 1 km) produced by Empirical Bayesian Kriging in ArcGIS Pro 3.5 from the 4b inputs; settings in its README | 4c |
| `ebk_arcgis_cross_validation/` | ArcGIS Pro cross-validation tables (one row per station) for the January, July and October EBK models | 4f |

## Not provided: obtain these yourself

Put them in `data/external/` (ignored by Git) or point to them in `.Renviron` (copy `.Renviron.example`).

| Input | Where to get it | Location expected | Used by |
|---|---|---|---|
| CIMIS daily station reports with published Penman–Monteith ETo, 2014–2024 (139 stations, one CSV per station) | https://cimis.water.ca.gov/ (California Department of Water Resources) | `CIMIS_STATEWIDE_PM_ETO_DIR` | 1a |
| CIMIS daily-report downloads for all stations, 2014–2024 (precipitation and weather; 33 downloads of a few months each) | https://cimis.water.ca.gov/ | `CIMIS_DAILY_REPORTS_DIR` (default `data/external/cimis_daily_reports/`) | 6a |
| CIMIS Web API key (free) | https://et.water.ca.gov/ | pasted in 5b (never commit it) | 5b, only if redownloading weather |
| Liu et al. (2024) trained random forest `predicted_ET0.RData` (object `train.forest`) and their July 2018 rasters (`GEE_ETo_monthly_all/`, `ETo_monthly_132/`) | The model's authors (Liu et al., 2024, *Science of the Total Environment* 947, 174480). Not redistributed here | `LIU_MODEL_DIR` | 2c–2f, 5g |
| 12 statewide monthly predictor stacks (`liu_statewide_predictors_<Mon>_2014_2024.tif`, about 1.2 GB) | Run `scripts/2_rsml_eto/2b_gee_statewide_predictors.js` in Google Earth Engine | `data/external/gee_statewide_predictors/` (or `LIU_STATEWIDE_PREDICTOR_DIR`) | 2f, 5g |
| 2024 Cropland Data Layer, California | Downloaded automatically by 6b (USDA NASS CropScape, about 1 GB) | `data/external/nass_cdl/` | 6b |
| Natural Earth Admin 1 boundaries v5.1.1 | Downloaded automatically by `map_boundaries.R` | `data/external/natural_earth_admin1_v5_1_1/` | Figures 4 and 8 |

The Earth Engine station samples (2a) are provided as an output in `outputs/2_rsml_eto/2a_gee_station_predictors/`, so 2e can run without Earth Engine.

The Esri World Imagery basemap in Figure 4 is downloaded at run time into `cache/maptiles/` and is not redistributed.
