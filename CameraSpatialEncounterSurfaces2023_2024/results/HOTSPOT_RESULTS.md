# Hotspot stability and held-out camera predictions

Common-core regions were found in 6 of seven surveys. The spatial model had lower held-out camera rate RMSE in 0 surveys and higher average held-out row log predictive density in 5. Both comparisons favored the spatial model in 0.

## Fitted-model diagnostic checks

The fitted model failed its required checks in 2 of 7 surveys.

- **Road human activity 2023**. Stated limitation: model-row PPC zero_fraction [Validation report](human_2023/human_2023_validation_report.txt)
- **Road human activity 2024**. Stated limitation: model-row PPC zero_fraction; residual spatial autocorrelation (Moran's I = 0.045, p = 0.008) [Validation report](human_2024/human_2024_validation_report.txt)

## Uncertainty in the expected encounter rate

Each valid cell contributes equally. Absolute width is the difference between the pointwise 97.5th and 2.5th percentiles of the expected rate per 100 camera-days. Relative width divides that difference by the cell median.

| Survey | Median relative interval width | Median absolute interval width (events/100 camera-days) |
|---|---:|---:|
| Road wolf 2023 | 8.143 | 49.83 |
| Forest wolf 2024 | 3.905 | 3.32 |
| Road wolf 2024 | 4.775 | 43.34 |
| Road human activity 2023 | 16.564 | 1009.08 |
| Road human activity 2024 | 15.774 | 1124.36 |
| Road wolf, March 2024 | 4.420 | 59.23 |
| Road human activity, March 2024 | 11.049 | 931.10 |

## Regions that persist across model settings

A core cell stays in the upper decile of posterior median encounter rates and clears the 0.90 probability threshold against the nonspatial baseline in every distinct prior or mesh fit. The threshold uses a one-sided 95% Wilson lower bound for Monte Carlo sampling error. Cells sharing an edge form a region. Retained area is the percentage of the reference fit's upper-decile area in the common core.

![Seven north-up survey maps showing the reference upper decile and persistent common cores](hotspot_overview.png)

Orange and blue together show the reference model's upper decile. Blue cells also qualify in every sensitivity fit. A fixed-size ring locates the largest core's centroid, which can fall outside an irregular component. Use the blue raster cells to read the extent. Each panel has its own distance scale.

| Survey | Distinct fits | Core regions | Core area (km²) | Reference area retained | Largest core / reference (km²) | Cores with ≥10% of total core area |
|---|---:|---:|---:|---:|---|---|
| Road wolf 2023 | 8 | 4 | 1.958 | 2.4% | C1/R1 (0.877) | C1/R1, C2/R2, C4/R4 |
| Forest wolf 2024 | 8 | 0 | 0.000 | 0.0% | none | none |
| Road wolf 2024 | 8 | 5 | 8.348 | 10.2% | C2/R2 (3.982) | C2/R2, C4/R4 |
| Road human activity 2023 | 8 | 6 | 0.225 | 0.3% | C6/R31 (0.068) | C6/R31, C1/R8, C4/R22, C2/R9, C3/R20, C5/R24 |
| Road human activity 2024 | 8 | 9 | 0.292 | 0.4% | C9/R25 (0.068) | C9/R25, C2/R10, C8/R19 |
| Road wolf, March 2024 | 8 | 9 | 4.950 | 6.0% | C1/R1 (1.958) | C1/R1, C7/R9, C6/R9 |
| Road human activity, March 2024 | 8 | 12 | 1.732 | 2.1% | C12/R14 (0.698) | C12/R14, C7/R11, C2/R5 |

C denotes a core component and R its parent reference region. The 10% display cutoff is relative to each survey's total common-core area. All components contribute to the totals and appear in the linked region tables.

## Camera support inside common cores

Each camera contributes once to the totals across all cores in its survey. A spatial win means that the spatial model predicted the observed camera rate more closely than the nonspatial model in the matched held-out fold. The IDs identify cores with at least one such camera.

| Survey | Cameras across all cores | Spatial closer | Nonspatial closer | Tied | Core IDs with a spatial win |
|---|---:|---:|---:|---:|---|
| Road wolf 2023 | 4 | 0 | 4 | 0 | none |
| Forest wolf 2024 | 0 | 0 | 0 | 0 | none |
| Road wolf 2024 | 6 | 2 | 4 | 0 | C4, C5 |
| Road human activity 2023 | 6 | 0 | 6 | 0 | none |
| Road human activity 2024 | 9 | 0 | 9 | 0 | none |
| Road wolf, March 2024 | 9 | 0 | 9 | 0 | none |
| Road human activity, March 2024 | 12 | 0 | 12 | 0 | none |

### Largest core in each survey

A held-out camera fell inside the largest core in 6 of the 6 surveys with a surviving core. Each comparison uses the camera's recorded effort.

| Survey | Largest core / reference | Held-out cameras inside | Spatial closer | Nonspatial closer | Tied |
|---|---|---:|---:|---:|---:|
| Road wolf 2023 | C1/R1 | 1 | 0 | 1 | 0 |
| Forest wolf 2024 | No core | | | | |
| Road wolf 2024 | C2/R2 | 2 | 0 | 2 | 0 |
| Road human activity 2023 | C6/R31 | 1 | 0 | 1 | 0 |
| Road human activity 2024 | C9/R25 | 1 | 0 | 1 | 0 |
| Road wolf, March 2024 | C1/R1 | 1 | 0 | 1 | 0 |
| Road human activity, March 2024 | C12/R14 | 1 | 0 | 1 | 0 |

The full survey data determined the core boundaries, including observations from these cameras. The counts describe local agreement after selecting the regions. Independent confirmation of a hotspot would require locations or data held out of region selection. Zero cameras means that direct local agreement could not be assessed. Counts for every core appear in the survey region tables.

## Hotspots selected using training cameras

Each fold selects the upper decile of its training-fit median rate over the buffered training-camera footprint. Held-out cameras inside this footprint provide the observed rates below, pooled by active camera-days. A missing rate means zero exposure in that group. The full-data sensitivity core and its camera counts above describe a separate analysis.

| Survey | Held-out cameras in training footprint / all | Cameras in training hotspot | Hotspot events/100 days | Background events/100 days |
|---|---:|---:|---:|---:|
| Road wolf 2023 | 29 / 60 | 1 | 6.60 | 11.10 |
| Forest wolf 2024 | 44 / 53 | 0 | undefined | 1.05 |
| Road wolf 2024 | 29 / 60 | 0 | undefined | 17.91 |
| Road human activity 2023 | 29 / 60 | 0 | undefined | 111.95 |
| Road human activity 2024 | 29 / 60 | 0 | undefined | 166.96 |
| Road wolf, March 2024 | 29 / 60 | 0 | undefined | 16.64 |
| Road human activity, March 2024 | 29 / 60 | 0 | undefined | 116.48 |

## Predictions at held-out cameras

Each difference is spatial minus nonspatial on the same geographic folds. A negative camera rate RMSE difference favors the spatial model (events per 100 camera-days). A positive row log predictive density difference favors the spatial model. Parentheses give the difference signs in fold order. Paired values show spatial / nonspatial.

| Survey | Δ camera rate RMSE (fold signs) | Δ mean row log density (fold signs) | Within-fold camera Spearman | Within-fold top-quarter precision | Minimum row density effective draws |
|---|---:|---:|---:|---:|---:|
| Road wolf 2023 | +0.219 (--+++) | +0.022 (++-++) | -0.01 / -0.01 | 0.25 / 0.12 | 5.68 / 131.40 |
| Forest wolf 2024 | +0.004 (-+-+-) | +0.006 (+--++) | -0.03 / 0.09 | 0.34 / 0.32 | 20.81 / 25.38 |
| Road wolf 2024 | +0.041 (-+++-) | +0.052 (+++--) | 0.01 / -0.00 | 0.25 / 0.25 | 4.51 / 38.36 |
| Road human activity 2023 | +13.115 (+++--) | -0.087 (----+) | 0.13 / -0.20 | 0.38 / 0.06 | 1.02 / 104.21 |
| Road human activity 2024 | +15.238 (+++--) | -0.040 (+-+-+) | -0.14 / 0.00 | 0.25 / 0.25 | 1.94 / 138.98 |
| Road wolf, March 2024 | +1.308 (-++++) | +0.359 (++-++) | -0.28 / undefined | 0.12 / 0.27 | 7.25 / 125.20 |
| Road human activity, March 2024 | +10.364 (+++--) | +16.476 (+++++) | -0.06 / undefined | 0.19 / 0.27 | 2.00 / 1.27 |

Rank correlation and top-quarter precision compare cameras scored by the same training fit. Spearman correlation is averaged over evaluable folds with weights proportional to camera count. Top-quarter precision combines hits across the within-fold top quarters. Precision is the fraction of predicted top-quarter cameras in the observed top quarter, with fractional weight for ties. A constant predicted rank has undefined correlation. The minimum effective draw count measures concentration of a held-out row's predictive density among posterior draws. A value near one signals that the most extreme row's score depends on very few draws. The pooled log score then warrants a larger-draw tail check.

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
