# Continuous station-based ETo surfaces (Empirical Bayesian Kriging)

Twelve monthly surfaces of mean daily reference evapotranspiration, 2014–2024 (mm/day), interpolated from the 107 station climatologies in `outputs/4_continuous_surface_agreement/4b_interpolation_inputs/`.

## How they were made
- **Software:** ArcGIS Pro 3.5 (build 57366), Geostatistical Analyst, tool *Empirical Bayesian Kriging*.
- **Input points:** each monthly 4b table converted with *XY Table To Point* using `x_ca_albers_m` and `y_ca_albers_m` in NAD 1983 California (Teale) Albers (EPSG:3310). Value field: `PM_ETo_mm_day`.
- **Settings (identical for all 12 months):**
  - output cell size 1,000 m
  - data transformation: none
  - semivariogram model: power
  - maximum number of points in each local model: 100
  - local model overlap factor: 1
  - number of simulated semivariograms: 100
  - search neighborhood: smooth circular, radius 311,239.48 m, smoothing factor 0.7
  - output surface type: prediction
- **Extent:** ArcGIS limits the output to the rectangle around the input stations, so parts of California fall outside the surfaces (shown in grey in Figure 6).

The settings come from the geoprocessing history stored with each raster. The January surface was rebuilt in ArcGIS Pro with these settings and matched the analyzed surface exactly. The January file was exported as `cimis_ebk_eto_jan_2014_2024_test3.tif` and renamed for consistency with the other months; its band description still carries the original name.

4c resamples these native rasters to the RS-ML grid (bilinear) before any comparison.

## Cross-validation
`../ebk_arcgis_cross_validation/` holds the per-station tables from ArcGIS Pro's *Cross Validation* for the January, July and October models; 4f summarizes them for Table 1.
