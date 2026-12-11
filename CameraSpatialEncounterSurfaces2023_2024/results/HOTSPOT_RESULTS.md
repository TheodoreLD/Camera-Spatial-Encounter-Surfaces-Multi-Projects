# Hotspot stability and held-out camera predictions

Common-core regions were found in 6 of seven surveys. The spatial model had lower held-out camera rate RMSE in 2 surveys and higher average held-out row log predictive density in 6. Both comparisons favored the spatial model in 2.

## Fitted-model diagnostic checks

The fitted model failed its required checks in 1 of 7 surveys.

- **Road human activity 2024**. Stated limitation: residual spatial autocorrelation (Moran's I = 0.033, p = 0.010) [Validation report](human_2024/human_2024_validation_report.txt)

## Uncertainty in the expected encounter rate

Each valid cell in the survey footprint contributes equally. The cell CV is posterior SD divided by posterior mean for the latent rate in events per 100 camera-days. A CV above 1 means the SD exceeds the estimated mean.

| Survey | Median cell CV | Valid cells with SD above mean |
|---|---:|---:|
| Road wolf 2023 | 1.526 | 91.9% |
| Forest wolf 2024 | 1.136 | 79.7% |
| Road wolf 2024 | 1.004 | 50.7% |
| Road human activity 2023 | 1.678 | 97.2% |
| Road human activity 2024 | 1.384 | 96.5% |
| Road wolf, March 2024 | 0.954 | 41.9% |
| Road human activity, March 2024 | 1.656 | 94.7% |

## Regions that persist across model settings

A core cell stays in the upper decile of expected encounter rates and clears the 0.90 probability threshold against the nonspatial baseline in every distinct prior or mesh fit. The threshold uses a one-sided 95% Wilson lower bound for Monte Carlo sampling error. Cells sharing an edge form a region. Retained area is the percentage of the reference fit's upper-decile area in the common core.

![Seven north-up survey maps showing the reference upper decile and persistent common cores](hotspot_overview.png)

Orange and blue together show the reference model's upper decile. Blue cells also qualify in every sensitivity fit. A fixed-size ring locates the largest core's centroid, which can fall outside an irregular component. Use the blue raster cells to read the extent. Each panel has its own distance scale.

| Survey | Distinct fits | Core regions | Core area (km²) | Reference area retained | Largest core / reference (km²) | Cores with ≥10% of total core area |
|---|---:|---:|---:|---:|---|---|
| Road wolf 2023 | 8 | 4 | 1.958 | 2.4% | C1/R1 (0.877) | C1/R1, C2/R4, C4/R8 |
| Forest wolf 2024 | 7 | 0 | 0.000 | 0.0% | none | none |
| Road wolf 2024 | 7 | 5 | 8.348 | 10.2% | C2/R2 (4.072) | C2/R2, C4/R4 |
| Road human activity 2023 | 7 | 7 | 0.450 | 0.5% | C7/R81 (0.112) | C7/R81, C3/R31, C5/R61, C2/R32, C4/R58, C6/R58 |
| Road human activity 2024 | 7 | 10 | 0.698 | 0.9% | C10/R129 (0.225) | C10/R129, C3/R31, C4/R32, C9/R76 |
| Road wolf, March 2024 | 8 | 9 | 5.040 | 6.1% | C1/R1 (2.002) | C1/R1, C7/R19, C6/R19 |
| Road human activity, March 2024 | 7 | 10 | 2.610 | 3.2% | C10/R13 (1.170) | C10/R13, C6/R10, C2/R1 |

C denotes a core component and R its parent reference region. The 10% display cutoff is relative to each survey's total common-core area. All components contribute to the totals and appear in the linked region tables.

## Camera support inside common cores

Each camera contributes once to the totals across all cores in its survey. A spatial win means that the spatial model predicted the observed camera rate more closely than the nonspatial model in the matched held-out fold. The IDs identify cores with at least one such camera.

| Survey | Cameras across all cores | Spatial closer | Nonspatial closer | Tied | Core IDs with a spatial win |
|---|---:|---:|---:|---:|---|
| Road wolf 2023 | 4 | 1 | 3 | 0 | C3 |
| Forest wolf 2024 | 0 | 0 | 0 | 0 | none |
| Road wolf 2024 | 6 | 4 | 2 | 0 | C1, C3, C4, C5 |
| Road human activity 2023 | 7 | 1 | 6 | 0 | C2 |
| Road human activity 2024 | 10 | 1 | 9 | 0 | C6 |
| Road wolf, March 2024 | 9 | 7 | 2 | 0 | C1, C2, C3, C4, C5, C8, C9 |
| Road human activity, March 2024 | 10 | 6 | 4 | 0 | C1, C3, C4, C5, C6, C7 |

### Largest core in each survey

A held-out camera fell inside the largest core in 6 of the 6 surveys with a surviving core. Each comparison uses the camera's recorded effort.

| Survey | Largest core / reference | Held-out cameras inside | Spatial closer | Nonspatial closer | Tied |
|---|---|---:|---:|---:|---:|
| Road wolf 2023 | C1/R1 | 1 | 0 | 1 | 0 |
| Forest wolf 2024 | No core | | | | |
| Road wolf 2024 | C2/R2 | 2 | 0 | 2 | 0 |
| Road human activity 2023 | C7/R81 | 1 | 0 | 1 | 0 |
| Road human activity 2024 | C10/R129 | 1 | 0 | 1 | 0 |
| Road wolf, March 2024 | C1/R1 | 1 | 1 | 0 | 0 |
| Road human activity, March 2024 | C10/R13 | 1 | 0 | 1 | 0 |

The full survey data determined the core boundaries, including observations from these cameras. The counts describe local agreement after selecting the regions. Independent confirmation of a hotspot would require locations or data held out of region selection. Zero cameras means that direct local agreement could not be assessed. Counts for every core appear in the survey region tables.

## Predictions at held-out cameras

Each difference is spatial minus nonspatial on the same geographic folds. A negative camera rate RMSE difference favors the spatial model (events per 100 camera-days). A positive row log predictive density difference favors the spatial model. Parentheses give the difference signs in fold order. Paired values show spatial / nonspatial.

| Survey | Δ camera rate RMSE (fold signs) | Δ mean row log density (fold signs) | Camera Spearman | Top-quarter precision | Minimum row density effective draws |
|---|---:|---:|---:|---:|---:|
| Road wolf 2023 | -0.042 (+--++) | +0.022 (++-++) | -0.07 / -0.35 | 0.13 / 0.13 | 5.68 / 131.40 |
| Forest wolf 2024 | -0.003 (-++-+) | +0.006 (+--++) | -0.27 / -0.21 | 0.07 / 0.07 | 20.81 / 25.38 |
| Road wolf 2024 | +0.022 (--+++) | +0.052 (+++--) | -0.05 / -0.12 | 0.27 / 0.13 | 4.51 / 38.36 |
| Road human activity 2023 | +6.819 (+-+--) | -0.058 (-+-++) | -0.32 / -0.27 | 0.13 / 0.20 | 1.00 / 109.80 |
| Road human activity 2024 | +7.916 (+++--) | +0.021 (+---+) | -0.27 / -0.00 | 0.00 / 0.07 | 1.86 / 120.79 |
| Road wolf, March 2024 | +1.391 (+++++) | +0.359 (++-++) | -0.23 / -0.15 | 0.13 / 0.22 | 7.21 / 125.03 |
| Road human activity, March 2024 | +5.759 (+--++) | +16.050 (+++++) | -0.25 / -0.36 | 0.20 / 0.08 | 1.29 / 1.28 |

Rank correlation and top-quarter precision compare predicted and observed rates at held-out cameras over their recorded exposure. Precision is the fraction of predicted top-quarter cameras in the observed top quarter, with fractional weight for ties. A constant predicted rank has undefined correlation. The minimum effective draw count measures concentration of a held-out row's predictive density among posterior draws. A value near one signals that the most extreme row's score depends on very few draws. The pooled log score then warrants a larger-draw tail check.

Model sensitivity and predictive skill answer different questions. A core records agreement across the fitted specifications. Held-out scores describe predictions across sampled cameras and cannot establish the true rate at each core cell. The compact CSV also gives absolute areas, the area cutoff in km², chance precision and predictive interval coverage. [Cross-survey CSV](hotspot_results_summary.csv) · [Methods](../README.md)

## Survey evidence

| Survey | Regions | Model settings | Predictive skill | Map |
|---|---|---|---|---|
| Road wolf 2023 | [Region IDs, centroids and areas](road_2023/wolf_2023_hotspot_regions.csv) | [Scenario overlap](road_2023/wolf_2023_hotspot_scenarios.csv) | [Matched scores](road_2023/wolf_2023_matched_spatial_block_cv_scores.csv) | [GIS regions](road_2023/wolf_2023_hotspot_stability.tif) |
| Forest wolf 2024 | [Region IDs, centroids and areas](forest_2024/wolf_forest_2024_hotspot_regions.csv) | [Scenario overlap](forest_2024/wolf_forest_2024_hotspot_scenarios.csv) | [Matched scores](forest_2024/wolf_forest_2024_matched_spatial_block_cv_scores.csv) | [GIS regions](forest_2024/wolf_forest_2024_hotspot_stability.tif) |
| Road wolf 2024 | [Region IDs, centroids and areas](road_2024/wolf_2024_hotspot_regions.csv) | [Scenario overlap](road_2024/wolf_2024_hotspot_scenarios.csv) | [Matched scores](road_2024/wolf_2024_matched_spatial_block_cv_scores.csv) | [GIS regions](road_2024/wolf_2024_hotspot_stability.tif) |
| Road human activity 2023 | [Region IDs, centroids and areas](human_2023/human_2023_hotspot_regions.csv) | [Scenario overlap](human_2023/human_2023_hotspot_scenarios.csv) | [Matched scores](human_2023/human_2023_matched_spatial_block_cv_scores.csv) | [GIS regions](human_2023/human_2023_hotspot_stability.tif) |
| Road human activity 2024 | [Region IDs, centroids and areas](human_2024/human_2024_hotspot_regions.csv) | [Scenario overlap](human_2024/human_2024_hotspot_scenarios.csv) | [Matched scores](human_2024/human_2024_matched_spatial_block_cv_scores.csv) | [GIS regions](human_2024/human_2024_hotspot_stability.tif) |
| Road wolf, March 2024 | [Region IDs, centroids and areas](wolf_march_2024/wolf_march_2024_hotspot_regions.csv) | [Scenario overlap](wolf_march_2024/wolf_march_2024_hotspot_scenarios.csv) | [Matched scores](wolf_march_2024/wolf_march_2024_matched_spatial_block_cv_scores.csv) | [GIS regions](wolf_march_2024/wolf_march_2024_hotspot_stability.tif) |
| Road human activity, March 2024 | [Region IDs, centroids and areas](human_march_2024/human_march_2024_hotspot_regions.csv) | [Scenario overlap](human_march_2024/human_march_2024_hotspot_scenarios.csv) | [Matched scores](human_march_2024/human_march_2024_matched_spatial_block_cv_scores.csv) | [GIS regions](human_march_2024/human_march_2024_hotspot_stability.tif) |
