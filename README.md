# Wolf and human activity at camera traps, 2023–2024

Road cameras recorded **1,368 wolf encounters** and **16,817 human-activity events** across three surveys in 2023 and 2024. A separate forest survey recorded 45 wolf encounters. These seven maps show where a similarly placed camera would be expected to record the most activity, measured in **events per 100 active camera-days**.

[Encounter maps](#encounter-maps) · [Survey results](#survey-results) · [Methods](#methods) · [Predictive validation](#predictive-validation) · [Data and code](#data-and-code)

![Seven survey maps showing the highest predicted encounter rates in orange and persistent hotspot areas in blue. The forest wolf survey has no persistent hotspot.](CameraSpatialEncounterSurfaces2023_2024/results/hotspot_overview.png)

Orange and blue together show the highest 10% of predicted rates on each reference map. **Blue marks hotspots that persisted across all eight model settings.** The ring marks the centre of the largest persistent patch where one exists.

The **August–October 2024 road wolf survey** had the largest persistent hotspot area, with five patches covering **8.35 km²**. Across all seven analyses, only one held-out camera fell inside a hotspot selected using the training cameras. The surveys therefore provide little independent evidence for the exact hotspot locations. [Hotspot and prediction results](CameraSpatialEncounterSurfaces2023_2024/results/hotspot_results_summary.csv)

## Encounter maps

Brighter colours indicate higher posterior median encounter rates. Black circles scale with the observed rate, and white circles mark cameras with no recorded events of that type. Each panel has its own colour scale, capped at its 98th percentile. Open a map for the full-size figure or use the uncapped GeoTIFFs for quantitative comparisons.

### Road cameras, July–October 2023

| Wolf | Human activity |
| :---: | :---: |
| ![Predicted wolf encounter rates at road cameras, July–October 2023](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_final_event_frequency_median.png) | ![Predicted human and vehicle encounter rates at road cameras, July–October 2023](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_final_event_frequency_median.png) |
| [Median GeoTIFF](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_final_predicted_events_per_100_days_median.tif) · [All layers and tables](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/) | [Median GeoTIFF](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_final_predicted_events_per_100_days_median.tif) · [All layers and tables](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/) |

### Road cameras, March 2024

| Wolf | Human activity |
| :---: | :---: |
| ![Predicted wolf encounter rates at road cameras, March 2024](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_final_event_frequency_median.png) | ![Predicted human and vehicle encounter rates at road cameras, March 2024](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_final_event_frequency_median.png) |
| [Median GeoTIFF](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_final_predicted_events_per_100_days_median.tif) · [All layers and tables](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/) | [Median GeoTIFF](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_final_predicted_events_per_100_days_median.tif) · [All layers and tables](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/) |

### Road cameras, August–October 2024

| Wolf | Human activity |
| :---: | :---: |
| ![Predicted wolf encounter rates at road cameras, August–October 2024](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_final_event_frequency_median.png) | ![Predicted human and vehicle encounter rates at road cameras, August–October 2024](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_final_event_frequency_median.png) |
| [Median GeoTIFF](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_final_predicted_events_per_100_days_median.tif) · [All layers and tables](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/) | [Median GeoTIFF](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_final_predicted_events_per_100_days_median.tif) · [All layers and tables](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/) |

### Forest cameras, March–September 2024

<p align="center">
  <a href="CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_final_event_frequency_median.png"><img src="CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_final_event_frequency_median.png" width="560" alt="Forest wolf encounter rates for March to September 2024, with observed rates at 53 cameras"></a>
</p>

The forest cameras recorded 45 wolf events over 4,423 camera-days. The reference map shows local peaks, but no cell met the hotspot criteria under every model setting. [Median GeoTIFF](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_final_predicted_events_per_100_days_median.tif) · [All layers and tables](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/)

<details>
<summary><strong>Uncertainty maps and downloadable GIS layers for all seven surveys</strong></summary>

The pointwise 95% credible interval describes uncertainty in the expected rate at one cell. Its width is the upper limit minus the lower limit. Relative width divides that difference by the cell median. The stability raster includes the reference top decile, the fraction of model settings that selected each cell and the persistent regions.

| Survey | Uncertainty maps | Credible limits · GeoTIFF | Hotspots · GeoTIFF |
| --- | --- | --- | --- |
| Wolf · road 2023 | [Width](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_final_event_frequency_interval_width.png) · [Relative width](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_final_event_frequency_relative_interval_width.png) | [2.5%](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_final_predicted_events_per_100_days_q025.tif) · [97.5%](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_final_predicted_events_per_100_days_q975.tif) | [Stability](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_hotspot_stability.tif) |
| Wolf · road Mar 2024 | [Width](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_final_event_frequency_interval_width.png) · [Relative width](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_final_event_frequency_relative_interval_width.png) | [2.5%](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_final_predicted_events_per_100_days_q025.tif) · [97.5%](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_final_predicted_events_per_100_days_q975.tif) | [Stability](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_hotspot_stability.tif) |
| Wolf · road Aug–Oct 2024 | [Width](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_final_event_frequency_interval_width.png) · [Relative width](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_final_event_frequency_relative_interval_width.png) | [2.5%](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_final_predicted_events_per_100_days_q025.tif) · [97.5%](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_final_predicted_events_per_100_days_q975.tif) | [Stability](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_hotspot_stability.tif) |
| Wolf · forest 2024 | [Width](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_final_event_frequency_interval_width.png) · [Relative width](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_final_event_frequency_relative_interval_width.png) | [2.5%](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_final_predicted_events_per_100_days_q025.tif) · [97.5%](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_final_predicted_events_per_100_days_q975.tif) | [Stability](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_hotspot_stability.tif) |
| Human · road 2023 | [Width](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_final_event_frequency_interval_width.png) · [Relative width](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_final_event_frequency_relative_interval_width.png) | [2.5%](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_final_predicted_events_per_100_days_q025.tif) · [97.5%](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_final_predicted_events_per_100_days_q975.tif) | [Stability](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_hotspot_stability.tif) |
| Human · road Mar 2024 | [Width](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_final_event_frequency_interval_width.png) · [Relative width](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_final_event_frequency_relative_interval_width.png) | [2.5%](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_final_predicted_events_per_100_days_q025.tif) · [97.5%](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_final_predicted_events_per_100_days_q975.tif) | [Stability](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_hotspot_stability.tif) |
| Human · road Aug–Oct 2024 | [Width](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_final_event_frequency_interval_width.png) · [Relative width](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_final_event_frequency_relative_interval_width.png) | [2.5%](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_final_predicted_events_per_100_days_q025.tif) · [97.5%](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_final_predicted_events_per_100_days_q975.tif) | [Stability](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_hotspot_stability.tif) |

</details>

## Survey results

The observed rate is the number of events per 100 camera-days across the sampled sites. Wolf and human analyses share the same camera-days within each road survey. The last two columns give the number and combined area of persistent hotspot patches.

| Survey | Cameras | Camera-days | Events | Observed rate | Patches | Area (km²) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [Wolf · road 2023](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_month_observed_summary.csv) | 60 | 5,222.2 | 586 | 11.22 | 4 | 1.96 |
| [Wolf · road Mar 2024](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_month_observed_summary.csv) | 60 | 1,783.6 | 303 | 16.99 | 9 | 4.95 |
| [Wolf · road Aug–Oct 2024](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_month_observed_summary.csv) | 60 | 3,574.0 | 479 | 13.40 | 5 | 8.35 |
| [Wolf · forest 2024](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_month_observed_summary.csv) | 53 | 4,423.0 | 45 | 1.02 | 0 | 0.00 |
| [Human · road 2023](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_month_observed_summary.csv) | 60 | 5,222.2 | 7,738 | 148.18 | 6 | 0.23 |
| [Human · road Mar 2024](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_month_observed_summary.csv) | 60 | 1,783.6 | 2,775 | 155.59 | 12 | 1.73 |
| [Human · road Aug–Oct 2024](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_month_observed_summary.csv) | 60 | 3,574.0 | 6,304 | 176.38 | 9 | 0.29 |

**September wolf encounter rates were higher than August estimates in both road surveys.** After accounting for effort and location, the estimated September-to-August rate ratio was 1.39 in 2023 (95% credible interval 1.004–1.873) and 1.35 in 2024 (1.025–1.738). The March and forest surveys differ in season or camera placement, so their rates cannot establish an annual trend. [2023 estimates](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_month_coefficients.csv) · [2024 estimates](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_month_coefficients.csv)

## Methods

### Events and camera effort

Within each deployment, an event ID counts once per target, even when several images record the event. The human-activity index includes people, bicycles, cars and motorcycles. Excluding setup and calibration observations removed 546 setup-only events in 2023, 101 in March 2024 and 477 in August–October 2024. The rates describe encounters at cameras. Estimates of animal abundance or occupancy would require additional information about detection.

Road deployments were split at UTC month boundaries so each count had a matching exposure. Both March models used the same deployments clipped to March. Forest exposure ran from the deployment date up to the retrieval date, excluding one retrieval-day wolf event. Each forest deployment ID contributed its recorded effort, including **132 overlapping deployment-days at seven sites**. [March input preparation](CameraSpatialEncounterSurfaces2023_2024/scripts/prepare_march_2024.R) · [Forest input audit](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_input_audit.csv)

### Spatial count models

Each map comes from a separate Bayesian model fitted with R-INLA. For deployment-month observation $i$, the count component has mean

$$
\mu_i = E_i \exp\left(\beta_0 + \gamma_{m(i)} + u(s_i)\right).
$$

Here $E_i$ is the number of active camera-days, $\beta_0$ is the intercept, $\gamma_{m(i)}$ is the month effect relative to August, and $u(s_i)$ is a spatial effect at the camera location. The March models omit the month term.

- **Poisson** for both March 2024 maps.
- **Negative binomial** for road wolves in 2023, forest wolves in 2024 and both multi-month human surveys.
- **Zero-inflated negative binomial** for road wolves in August–October 2024. Each draw multiplies the count-component mean by $1-\pi$, where $\pi$ is the fitted probability of an additional zero.

A Matérn spatial field represents similarity between nearby locations on a triangular mesh. The penalised-complexity priors put the median spatial range at 5 km for road wolves, 2.5 km for human activity and 1 km for forest wolves. The model uses straight-line distances, including between roads. [Model implementation](CameraSpatialEncounterSurfaces2023_2024/scripts/wolf_encounter_surface_lib.R) · [Survey settings](CameraSpatialEncounterSurfaces2023_2024/scripts/)

<details>
<summary><strong>Likelihood comparisons and numerical checks</strong></summary>

The analysis compared Poisson, negative binomial and zero-inflated negative binomial models. For road wolves in 2023, the two negative binomial models differed by only 0.23 on the widely applicable information criterion (WAIC). The map uses the simpler model. In late 2024, adding zero inflation lowered WAIC by 3.68. [2023 comparison](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_model_comparison.csv) · [2024 comparison](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_model_comparison.csv)

In March, the Poisson fits had the lowest WAIC. INLA flagged numerical problems with the leave-one-observation-out predictive calculation for 67.2% of wolf rows and 24.1% of human rows. The geographic validation below uses separate model refits that hold out entire groups of cameras. [March wolf comparison](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_model_comparison.csv) · [March human comparison](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_model_comparison.csv)

</details>

### From model fits to maps

For each of 1,500 joint posterior draws, the analysis combined the month-specific rates using each month’s share of active camera-days. The map shows the median of those survey-period rates at each cell. Months outside the survey receive no weight. For example, August, September and October contributed 44.4%, 48.1% and 7.5% of the late-2024 road estimate. [Effort weights](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_annualization_weights.csv) · [Map calculations](CameraSpatialEncounterSurfaces2023_2024/scripts/joint_rate_maps.R)

Predictions cover the convex hull of camera locations plus a 1.5 km buffer. The grids use 150 m cells for roads and 60 m cells for forest in WGS 84 / UTM zone 34N (EPSG:32634). The distance between cameras and the fitted spatial range determine how much local detail the observations support.

### Hotspot stability

Eight fits tested sensitivity to the priors on spatial range and variability, a joint change to several priors, and finer or coarser meshes. A persistent hotspot cell had to meet two criteria in every fit.

1. Its median rate was at or above the 90th percentile of the map.
2. The probability that its rate exceeded the nonspatial baseline had a one-sided 95% lower bound of at least 0.90.

The second check paired independent draws from spatial and nonspatial models fitted to the same observations. The Wilson lower bound accounts for Monte Carlo error in the probability estimate. Cells sharing an edge form one patch. [Hotspot calculations](CameraSpatialEncounterSurfaces2023_2024/scripts/hotspot_stability.R) · [Late-2024 wolf sensitivity results](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_hotspot_scenarios.csv)

## Predictive validation

### How well did the maps predict new cameras?

Five geographic groups of cameras were held out in turn. All observations from a camera stayed together. For each group, the spatial model and a baseline without the spatial field used the same training data, likelihood, effort and calendar terms. Each model contributed 600 posterior draws per fold. Point predictions used the median expected count at the held-out camera’s recorded effort. [Cross-validation code](CameraSpatialEncounterSurfaces2023_2024/scripts/matched_spatial_cv.R)

The spatial model reduced **mean absolute error (MAE) in six of seven surveys**. **Root mean squared error (RMSE) increased in all seven.** RMSE gives more weight to large misses. In the human surveys, the three cameras with the highest observed rates accounted for 75–79% of the spatial model’s squared error.

Errors are in events per 100 camera-days. Lower values indicate closer predictions. Select a survey to see its fold scores.

| Survey | Spatial MAE | Baseline MAE | Spatial RMSE | Baseline RMSE |
| --- | ---: | ---: | ---: | ---: |
| [Wolf · road 2023](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_matched_spatial_block_cv_scores.csv) | 8.85 | 10.84 | 16.37 | 16.15 |
| [Wolf · road Mar 2024](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_matched_spatial_block_cv_scores.csv) | 12.72 | 11.95 | 17.99 | 16.68 |
| [Wolf · road Aug–Oct 2024](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_matched_spatial_block_cv_scores.csv) | 9.37 | 9.93 | 16.55 | 16.51 |
| [Wolf · forest 2024](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_matched_spatial_block_cv_scores.csv) | 1.21 | 1.23 | 1.67 | 1.66 |
| [Human · road 2023](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_matched_spatial_block_cv_scores.csv) | 123.31 | 140.71 | 259.10 | 245.98 |
| [Human · road Mar 2024](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_matched_spatial_block_cv_scores.csv) | 133.54 | 141.19 | 268.03 | 257.66 |
| [Human · road Aug–Oct 2024](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_matched_spatial_block_cv_scores.csv) | 137.51 | 159.20 | 289.06 | 273.82 |

Each training fold also defined its own top 10% of predicted rates. The training maps covered 29 of 60 held-out cameras in each road analysis and 44 of 53 in the forest analysis. The sole camera inside a training-selected hotspot recorded **6.60 wolf events per 100 camera-days** in 2023. The other 28 cameras within that survey’s training maps recorded **11.10** per 100 camera-days. [Training-only hotspot check](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_training_hotspot_validation.csv)

### Where did the models struggle?

**Five of seven models passed the diagnostic checks.** All four wolf models and the March human model reproduced event totals, zero fractions and maxima within their 95% predictive intervals at both the deployment-month and camera levels. Their residuals passed the spatial correlation test. Both multi-month human models underpredicted the share of deployment-month observations with zero events.

| Human activity | Observed zeros | Predicted median | 95% predictive interval | Residual Moran’s I test |
| --- | ---: | ---: | ---: | ---: |
| [July–October 2023](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_nb_spatial_month_posterior_predictive_check.csv) | 21.4% | 17.1% | 14.3–19.8% | p = 0.316 |
| [August–October 2024](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_nb_spatial_month_posterior_predictive_check.csv) | 22.1% | 17.4% | 14.2–20.9% | p = 0.008 |

The late-2024 human model left spatial correlation in the residuals. Both multi-month human surveys showed unusual dependence between successive observations at the same camera. The two-sided posterior predictive tail areas were 0.020 and 0.028.

Distance helps explain the difficulty of forecasting human activity at new sites. The nearest training camera was a median of 4.84 km away. The median spatial ranges estimated from the full surveys were 1.14 km in 2023 and 1.08 km in 2024. [2023 range](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_hyperparameters.csv) · [2024 range](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_hyperparameters.csv)

Nine alternative count models with camera effects were evaluated on the same geographic folds in each year. The negative binomial model with variance proportional to the mean gave the best average log score in both years, but overpredicted zeros. Adding a separate zero-inflation term changed predictions little. [Alternative model results](CameraSpatialEncounterSurfaces2023_2024/results/human_count_validation.csv)

**Returning cameras offer additional information.** At the 59 locations shared between the two multi-month surveys, using each camera’s 2023 human-activity rate to predict its 2024 rate gave an MAE of 61.15. Predicting those locations as unseen sites gave an MAE of 137.50. Only the first prediction had access to the site’s history. [Returning-site results](CameraSpatialEncounterSurfaces2023_2024/results/human_repeat_site_validation.csv) · [Validation script](CameraSpatialEncounterSurfaces2023_2024/scripts/validate_human_activity.R)

## Data and code

The public [maps and tables](CameraSpatialEncounterSurfaces2023_2024/results/) are sufficient to rebuild the seven-panel overview and summary CSV. From the repository root, run

```sh
cd CameraSpatialEncounterSurfaces2023_2024
Rscript scripts/summarize_hotspot_results.R results
```

Refitting requires the private camera records. Set `WOLF_DATA_DIR` to the input directory and `WOLF_RUN_PROFILE` to `final`, then run the relevant `scripts/run_*.R` file. [Software versions](CameraSpatialEncounterSurfaces2023_2024/results/software_versions.csv) · [Citation](CITATION.cff) · [CC BY 4.0](LICENSE)
