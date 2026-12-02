# Data from: Simulations illustrate the usefulness of camera trapping to estimate wolf densities using the random encounter model
Dataset DOI: [10.5281/zenodo.24279947](https://doi.org/10.5281/zenodo.24279947)

## Description of the data and file structure

This repository accompanies the manuscript **“Simulations illustrate the usefulness of camera trapping to estimate wolf densities using the random encounter model”** (Ecological Applications). The code simulates wolf movement, camera-trap encounters, and random encounter model (REM) density estimates, then evaluates estimates against known simulated density.

### Files and variables

#### File: SimulationCode.R

**Description**: Main R script. Simulates movement and camera encounters and calculates REM estimates and performance measures for the parameter values set in that script. It does not import the Excel workbook or write results to disk.  Explicitly loads `sp`, `dplyr`, `sf`, `CircStats`, `Distance`, `stringr`, and `trappingmotion`. The helper functions also call internal functions using `moveHMM:::` (`parDef()` and `moveData()`), so `moveHMM` is a dependency even though the main script does not call `library(moveHMM)`.

#### File: Wolf-and-REM.Rproj
**Description**: RStudio project settings file. Open this file to use the project folder as the working directory.

#### File: required_functions.R 
**Description**: Project-specific functions for REM estimation, movement simulation, camera placement, and effective detection-radius conversion. It is sourced by `SimulationCode.R`. 

#### File: datavailability_outputsfromsimulations.csv
**Description**: This dataset contains 25,635 data rows and 25 columns of simulation-summary results.

#### Variables

| `true_dens` | Numeric | Known simulated wolf density used as the reference value; individuals per km². The supplied script calculates this as total simulated animals divided by simulated study area. 
| `dens` | Numeric | REM estimate of wolf density; individuals per km². 
| `SE_dens` | Numeric | Standard error of `dens`; individuals per km². 
| `n_cts` | Numeric | Number of camera traps represented by the estimate. 
| `type` | Categorical text | Camera-placement design. Observed codes: `grid` (regular grid) and `random` (random placement). 
| `sur_per_days` | Numeric | Survey duration used for the estimate, days. Observed codes: 30, 60, and 90. 
| `dayrange` | Numeric | Estimated daily movement range (`DR`) used in the REM calculation. The supplied code converts speed to distance over 12 hours (`m/s × 12 h`, converted to km), 
| `SE_dayrange` | Numeric | Standard error of `dayrange`, in the same movement-distance unit as `dayrange` (as coded, km per 12-hour movement period). |
| `radius` | Numeric | Estimated effective detection radius (EDR), converted from metres to kilometres in the script; km. 
| `SE_radius` | Numeric | Standard error of `radius`; km. |
| `angle` | Numeric | Camera field-of-view sector angle; radians. The supplied script uses π/4 (approximately 0.785398 radians, or 45°). |
| `n_seq` | Numeric | Number of encounter sequences. Count; no unit. 
| `studyarea_km2` | Numeric | Area of the simulated square, km², calculated from its coordinate bounds and rounded to the nearest whole km². Observed values: 400, 800, and 4,000. |
| `groupSize` | Numeric | Number of animals per social group; individuals per group. Observed values: 2, 5, and 10. |
| `floater` | Numeric | Number of solitary floater animals included in the simulated population; individuals. This is a count, not the floater proportion. 
| `groupCohesion` | Numeric | Group-cohesion probability used by the movement simulation; unitless proportion from 0 to 1. Observed values: 0.2, 0.4, 0.6, and 0.8. |
| `n_groups` | Numeric | Number of social groups in the simulated population; groups. |
| `lcl` | Numeric | Lower confidence limit for `dens`, in individuals per km². The supplied helper calculates a log-normal confidence interval with a default nominal level of 95%. |
| `ucl` | Numeric | Upper confidence limit for `dens`, in individuals per km²; same interval method and nominal level as `lcl`. |
| `bias` | Numeric | Absolute density bias, calculated as `dens - true_dens`; individuals per km². 
| `relative_bias` | Numeric | Unitless relative bias. Values in the workbook correspond to `(dens - true_dens) / true_dens` as a fraction. 
| `coverage` | Numeric (binary code) | Whether the confidence interval includes `true_dens`: `1` = yes, `0` = no. 
| `HRsimulated` | Numeric | Simulated home-range area; km², according to the code comment. Observed values: 50 and 130. The script’s current hard-coded default is 50 km². |
| `country` | Categorical text | Labels stored in the workbook: `italy` and `spain`. Movement-parameter provenance o
| `CV` | Numeric | Coefficient of variation of the density estimate, calculated as `SE_dens / dens` |




