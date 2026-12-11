# Survey results and map files

The seven survey directories contain the camera encounter-rate maps and their supporting tables. The cross-survey report identifies contiguous high-rate regions that qualify under every tested model specification and compares spatial and nonspatial predictions at held-out cameras. The overview figure places those regions within each survey footprint. [Hotspot report](HOTSPOT_RESULTS.md) · [Overview figure](hotspot_overview.png) · [Cross-survey results CSV](hotspot_results_summary.csv) · [Study and methods](../README.md)

## Survey lookup

Each filename starts with the survey prefix. The following tables and GIS layers use that same prefix within the survey folder.

| Survey | Prefix | Held-out model comparison | Prior and mesh comparison | Regions |
| --- | --- | --- | --- | --- |
| [Road wolf 2023](road_2023/) | `wolf_2023` | [Scores](road_2023/wolf_2023_matched_spatial_block_cv_scores.csv) | [Scenarios](road_2023/wolf_2023_hotspot_scenarios.csv) | [Region table](road_2023/wolf_2023_hotspot_regions.csv) |
| [Forest wolf 2024](forest_2024/) | `wolf_forest_2024` | [Scores](forest_2024/wolf_forest_2024_matched_spatial_block_cv_scores.csv) | [Scenarios](forest_2024/wolf_forest_2024_hotspot_scenarios.csv) | [Region table](forest_2024/wolf_forest_2024_hotspot_regions.csv) |
| [Road wolf 2024](road_2024/) | `wolf_2024` | [Scores](road_2024/wolf_2024_matched_spatial_block_cv_scores.csv) | [Scenarios](road_2024/wolf_2024_hotspot_scenarios.csv) | [Region table](road_2024/wolf_2024_hotspot_regions.csv) |
| [Road human activity 2023](human_2023/) | `human_2023` | [Scores](human_2023/human_2023_matched_spatial_block_cv_scores.csv) | [Scenarios](human_2023/human_2023_hotspot_scenarios.csv) | [Region table](human_2023/human_2023_hotspot_regions.csv) |
| [Road human activity 2024](human_2024/) | `human_2024` | [Scores](human_2024/human_2024_matched_spatial_block_cv_scores.csv) | [Scenarios](human_2024/human_2024_hotspot_scenarios.csv) | [Region table](human_2024/human_2024_hotspot_regions.csv) |
| [Road wolf, March 2024](wolf_march_2024/) | `wolf_march_2024` | [Scores](wolf_march_2024/wolf_march_2024_matched_spatial_block_cv_scores.csv) | [Scenarios](wolf_march_2024/wolf_march_2024_hotspot_scenarios.csv) | [Region table](wolf_march_2024/wolf_march_2024_hotspot_regions.csv) |
| [Road human activity, March 2024](human_march_2024/) | `human_march_2024` | [Scores](human_march_2024/human_march_2024_matched_spatial_block_cv_scores.csv) | [Scenarios](human_march_2024/human_march_2024_hotspot_scenarios.csv) | [Region table](human_march_2024/human_march_2024_hotspot_regions.csv) |

## Encounter-rate and uncertainty maps

`_final_predicted_events_per_100_days_{median,interval_width,relative_interval_width,q025,q975}.tif` gives five cell-aligned GeoTIFFs. The same joint posterior draws provide the posterior median and pointwise 2.5th and 97.5th percentiles of the expected rate per 100 camera-days. Absolute interval width is the difference between those percentiles. Relative width divides that difference by the median. The two quantile maps give a pointwise 95% credible interval. A future count includes separate observation variation.

`_final_event_frequency_{median,interval_width,relative_interval_width}.png` gives previews of the posterior median and both interval widths. Camera dots show the sampling network. Each image interpolates between cells and caps colours at its own 98th percentile. A common stretch on the uncapped GeoTIFFs is needed for quantitative visual comparisons. Road grids have 150 m cells and the forest grid has 60 m cells, in EPSG:32634.

`_annualization_weights.csv` records `month`, `effort_days` and `weight`. The joint-draw maps combine month-specific rates using each month’s share of total survey effort. March-only runs have weight 1 and no estimated month effect.

## Hotspot comparison

- `_hotspot_methods.txt` records the grid size, number of distinct specifications, draw count, decision thresholds, independently fitted nonspatial rate and common-core area.
- `_hotspot_scenarios.csv` identifies the distinct fit behind each scenario name. It gives each fit's upper-decile cutoff, number of qualifying cells, overlap with the reference and rank correlation of the medians across all cells. For Jaccard overlap, 1 means identical sets, 0 means disjoint sets and an empty union is undefined.
- `_hotspot_regions.csv` has one row per reference upper-decile region and per surviving connected component. It identifies the reference parent for each component, area in km², surviving fraction and centroid in projected metres. Four-neighbour connectivity joins cells sharing an edge. A centroid summarises a region's cells and can fall outside an irregular region.
- `_hotspot_stability.tif` is the common-grid multiband raster. Open individual bands using the guide below. A zero in `common_core` is a valid result inside the surveyed map extent. Outside cells are missing.

The four camera-support columns apply to common-core regions. `heldout_cameras` counts distinct camera locations inside the region. `spatial_lower_abs_rate_error`, `nonspatial_lower_abs_rate_error` and `tied_abs_rate_error` partition those cameras by which model predicted their observed events per 100 camera-days more closely in the matched held-out fold. A zero total means there was no camera in that core. The full dataset determined the region boundaries, so these counts describe local agreement after region selection. The training-hotspot table evaluates reference-model upper-decile selections made separately inside each training fold.

| Raster band | Meaning |
| --- | --- |
| `ref_top` | 1 for reference-fit cells at or above the 90th percentile of posterior median encounter rates. |
| `ref_strong` | 1 for reference upper-decile cells meeting the baseline-exceedance probability criterion. |
| `top_fraction` | Fraction of distinct model specifications placing that cell in the upper decile. |
| `strong_fraction` | Fraction of distinct specifications meeting both the rank and the baseline-exceedance criteria. |
| `min_prob_gt_nonspatial` | Lowest estimated probability over the specifications that the local rate exceeds the independently fitted nonspatial rate. |
| `min_prob_mc_lower` | Lowest one-sided 95% Wilson Monte Carlo lower bound on that probability. |
| `common_core` | 1 when the cell is upper-decile and the lower bound is at least 0.90 in every distinct specification. |
| `reference_region` | Four-neighbour component ID of the reference upper-decile region. Missing outside these regions. |
| `common_core_region` | Four-neighbour component ID among common-core cells. Missing outside the common core. |

Every sensitivity fit uses the same geographic grid and survey-period target. Identical numerical priors or meshes share one vote. The baseline uses the same observation model without the spatial field and its full-data posterior is paired independently with each spatial posterior. This comparison and the model's held-out predictive score support different conclusions. A region can persist across sensitivity runs even when a spatial model brings little predictive gain. [Methods](../scripts/hotspot_stability.R) · [Survey-level interpretation](HOTSPOT_RESULTS.md)

## Predictive skill and model diagnostics

| File suffix | Contents |
| --- | --- |
| `_matched_spatial_block_cv_scores.csv` | Spatial and nonspatial scores on matched geographic folds, with per-fold and pooled summaries for deployment-month rows and cameras. Compare predictive density, RMSE, predictive interval coverage, width and interval score. The camera scores include within-fold rank correlation, top-quarter recovery and pairwise concordance. Check effective-draw counts when interpreting predictive densities. |
| `_training_hotspot_validation.csv` | Held-out cameras, effort and observed counts inside training-selected upper-decile cells and in the rest of the training footprint, by fold and pooled. |
| `_input_audit.csv` | Aggregate reconciliation of input and modeled event counts. The forest audit also reports overlapping deployment-days. The run manifest and monthly summary report modeled effort. |
| `_final_spatial_block_cv_summary.csv` | Selected pooled spatial-model metrics. Use the matched scores table for both models and individual geographic folds. |
| `_validation_report.txt`, `_run_manifest.csv` | Run-level sample sizes, model, diagnostic gate and profile. |
| `_model_comparison.csv`, `_model_comparison_report.txt`, `_model_choice_report.txt` | Candidate likelihoods, WAIC, DIC, CPO failure rate and the rationale for the selected family. |
| `_prior_sensitivity.csv`, `_mesh_sensitivity.csv` and corresponding `_report.txt` | Prior and mesh parameters, fitted hyperparameters and global fit statistics. Use the hotspot scenarios and region tables for spatial sensitivity. |
| `_hyperparameters.csv`, `_month_coefficients.csv` | Marginal summaries of fitted hyperparameters and of month coefficients relative to the reference, where month effects are present. |
| `_month_observed_summary.csv` | Observed effort, deployments, cameras, counts and crude encounter rates by month. |
| `_<model>_posterior_predictive_check.csv`, `_science_checks_summary.txt` | Posterior predictive checks and study diagnostic summaries. |
| `_<model>_temporal_autocorrelation_report.txt`, `_exploratory_timing_vs_northing.csv` | Temporal residual checks and the exploratory test of deployment timing versus northing. |

The full runner output also includes the prediction grid and held-out row and camera predictions. The cross-survey summary script checks all seven sets of results, including the cellwise median, credible limits and interval-width identities, region areas, centroids, common-core masks and matched folds. [Report generator](../scripts/summarize_hotspot_results.R)
