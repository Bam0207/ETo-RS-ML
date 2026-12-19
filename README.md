# ETo-RS-ML

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25401250.svg)](https://doi.org/10.5281/zenodo.25401250)

Code and data for the thesis **"Analyzing the Spatiotemporal Transferability of a Remote-Sensing-Informed Machine Learning Model for Reference Evapotranspiration"** (Brooke Murphy, California Polytechnic State University, San Luis Obispo).

The study compares two sources of monthly reference evapotranspiration (ETo) across California for 2014–2024:

- **Station-based ETo**: published CIMIS Penman–Monteith ETo at 107 weather stations, interpolated to continuous surfaces with Empirical Bayesian Kriging (EBK).
- **RS-ML ETo**: the remote-sensing-informed random-forest model of Liu et al. (2024), driven by MODIS land-surface temperature, latitude and day of year.

Four analyses compare them: station-point agreement, continuous surface agreement, seasonal and environmental associations, and the marginal difference in almond net-irrigation requirement.

## Repository layout

Scripts are grouped by the section of the paper's Methods they implement and lettered in run order. Every script writes to its own folder under `outputs/`, named after the script.

| Folder | Paper | Scripts |
|---|---|---|
| `scripts/1_station_based_eto/` | Methods 2.2 | 1a import CIMIS daily ETo · 1b screen stations and build monthly climatologies · 1c station locations |
| `scripts/2_rsml_eto/` | Methods 2.3 | 2a, 2b Earth Engine predictor exports · 2c model metadata · 2d model check (July 2018) · 2e RS-ML at stations · 2f statewide RS-ML surfaces |
| `scripts/3_station_point_agreement/` | Methods 2.4 | 3a RS-ML surfaces sampled at stations · 3b station-month table |
| `scripts/4_continuous_surface_agreement/` | Methods 2.5 | 4a–4b interpolation inputs · 4c align EBK surfaces · 4d–4f interpolation method selection · 4g surface differences · 4h relative differences |
| `scripts/5_environmental_associations/` | Methods 2.6 | 5a matched-year differences · 5b weather climatologies · 5c distance to coast · 5d seasonal regressions and LMG · 5e diagnostics · 5f cool season without January · 5g day-of-year diagnostic |
| `scripts/6_net_irrigation_requirement/` | Methods 2.7 | 6a daily weather · 6b almond layer · 6c net-irrigation requirement · 6d check of annual totals |
| `scripts/7_figures_and_tables/` | Figures and tables | One script per paper figure or table, named by its number |
| `data/` | | Small inputs provided with the repository, and instructions for the rest |
| `outputs/` | | Results of every step; figures and tables in `outputs/7_figures_and_tables/` |

Each script begins with a header giving the paper section it supports, what it does, its inputs and its outputs.

### Figures and tables

| Paper | Script | Output |
|---|---|---|
| Figure 1 | `fig01_methods_workflow.R` | `Figure_01_methods_workflow` |
| Figures 2–4, A1 | `fig02_04_station_point_agreement.R` | `Figure_02_…`, `Figure_03_…`, `Figure_04_…`, `Figure_A1_…` |
| Figure 5 | `fig05_monthly_surface_agreement.R` | `Figure_05_monthly_surface_agreement` |
| Figure 6 | `fig06_monthly_relative_difference_maps.R` | `Figure_06_monthly_relative_difference_maps` |
| Figure 7 | `fig07_environmental_associations.R` | `Figure_07_environmental_associations` |
| Figure 8 | `fig08_almond_net_irrigation.R` | `Figure_08_almond_net_irrigation` |
| Figure A2 | `figA2_day_of_year_diagnostic.py` | `Figure_A2_day_of_year_diagnostic` |
| Table 1 | `table01_interpolation_cross_validation.R` | `Table_01_interpolation_cross_validation` |
| Table 2 | `table02_environmental_predictors.R` | `Table_02_environmental_predictors` |
| Tables A1, A2 | `tableA1_A2_appendix_tables.py` | `Table_A1_…`, `Table_A2_…` |

## Running the workflow

1. Install R (4.6 or later) and the packages in `environment/requirements.md`, and Python 3 with numpy, pandas and matplotlib.
2. Open `ETo-RS-ML.Rproj` in RStudio. Every script expects the repository root as its working directory.
3. Copy `.Renviron.example` to `.Renviron` and set the paths to the inputs you have (see [Data](#data)). Never commit `.Renviron`.
4. Run `source("run_all.R")`, or run individual scripts in the order above.

You don't need every input to run every step. Outputs of each step are included, so any step can be rerun from the provided outputs of the steps before it. For example, all figures and tables can be redrawn without the Liu et al. model or any download.

`run_all.R` has two switches:

- `run_model_steps`: TRUE reruns the steps that apply the Liu et al. model (2c–2f, 5g). They need the model file and the statewide predictor stacks, and 2f takes several hours.
- `download_weather`: TRUE redownloads CIMIS weather for 5b through the CIMIS Web API (your own free key; 30–90 minutes).

Steps outside R: 2a and 2b run in the Google Earth Engine Code Editor, and EBK was run in ArcGIS Pro 3.5 (settings in `data/ebk_arcgis_surfaces/README.md`).

## Data

See `data/README.md` for every input, where it comes from and where to put it. In short:

| Input | Source | Provided here? |
|---|---|---|
| CIMIS daily ETo reports (139 stations) and daily weather reports | California Department of Water Resources, CIMIS (public) | No: download from CIMIS |
| CIMIS station metadata (coordinates, elevation) | CIMIS Web API station list, retrieved 2026-08-26 | Yes |
| CIMIS daily weather through the Web API (5b) | CIMIS Web API (free key) | No |
| MODIS MOD11A1 v061 predictors | NASA LP DAAC, via Google Earth Engine | Station samples yes; statewide stacks no (run 2b) |
| Liu et al. (2024) trained random forest | The model's authors | **No**: request from the authors |
| EBK surfaces and cross-validation tables | ArcGIS Pro, this study | Yes |
| Almond crop coefficients | FAO Paper 66 (Sanden 2007); FAO-56 | Yes |
| 2024 Cropland Data Layer | USDA NASS (public domain) | No: 6b downloads it |
| Natural Earth boundaries | Natural Earth (public domain) | No: downloaded by `map_boundaries.R` |

The Liu et al. model and the authors' own datasets are not redistributed. The RS-ML outputs in this repository were produced by applying that model to the MODIS predictors prepared here. Please cite Liu et al. (2024) when you use them.

## Known limitations

- The weather climatologies (5b) depend on a CIMIS Web API download made in 2026. CIMIS moved to a new website (CIMIS 3.0) in late 2026, so the download in 5b may need updating to the new API, and a new download can differ slightly if records have been revised. The 5b outputs used in the paper are provided.
- The RS-ML model takes day of year as a plain number, so December and January sit at opposite ends of its range. This raises January RS-ML ETo by about 0.85 mm/day (5g, Figure A2).
- Package versions installed when the workflow was last run are in `environment/`. Versions used for the very first runs were not recorded.

## Citation and license

Please cite this repository (version 1.0.0) as:

> Murphy, B. (2026). *ETo-RS-ML: code and data for "Analyzing the Spatiotemporal Transferability of a Remote-Sensing-Informed Machine Learning Model for Reference Evapotranspiration"* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25401250

The same details are in `CITATION.cff`. Please also cite Liu et al. (2024) for the RS-ML model:

> Liu, D., Wang, Z., Wang, L., Chen, J., Li, C., & Shi, Y. (2024). Improved remote sensing reference evapotranspiration estimation using simple satellite data and machine learning. *Science of the Total Environment*, 947, 174480. https://doi.org/10.1016/j.scitotenv.2024.174480

Code: MIT License (`LICENSE`). The author's data, outputs and figures: CC BY 4.0 (`LICENSE-DATA.md`). Third-party data keep their original terms.

Contact: Brooke Murphy, brooke.murphy0207@gmail.com
