# Data, outputs and figures license

## The author's work: CC BY 4.0
CC BY 4.0 (https://creativecommons.org/licenses/by/4.0/) applies to the data, outputs, figures and documentation created by Brooke Murphy for this research. Please cite this repository (`CITATION.cff`) when you reuse them.

## RS-ML outputs
The RS-ML ETo predictions, surfaces and derived results were produced by the author by applying the Liu et al. (2024) trained random forest to MODIS predictors prepared here. They are shared under CC BY 4.0 to the extent of the author's contribution. When you use them, please also cite:

Liu, D., Wang, Z., Wang, L., Chen, J., Li, C., & Shi, Y. (2024). Improved remote sensing reference evapotranspiration estimation using simple satellite data and machine learning. *Science of the Total Environment*, 947, 174480. https://doi.org/10.1016/j.scitotenv.2024.174480

The trained model and the authors' own datasets are not included and are not licensed here; request them from the authors.

## Third-party inputs keep their original terms

| Source | Terms | Used for |
|---|---|---|
| CIMIS station data (California Department of Water Resources) | Publicly available; cite DWR CIMIS | Station climatologies, screening tables, weather and precipitation summaries, EBK surfaces (derived; not official CIMIS products). Raw CIMIS files are not included |
| MODIS MOD11A1 v061 (NASA LP DAAC) | NASA open data; cite https://doi.org/10.5067/MODIS/MOD11A1.061 | RS-ML predictors and outputs |
| USDA NASS Cropland Data Layer 2024 | Public domain | Almond layers |
| Natural Earth | Public domain | Map boundaries; distance to coast |
| FAO Irrigation and Drainage Papers 56 and 66 | FAO publications (values cited) | Almond crop coefficients |
| Esri World Imagery | Esri terms; tiles not redistributed | Basemap in Figure 4 (downloaded at run time; credit printed on the figure) |
