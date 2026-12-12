# Wolf and human activity at camera traps, 2023–2024

Seven surveys map the posterior median number of independent encounters per 100 active camera-days. Human activity includes people and vehicles. The GeoTIFFs include pointwise 95% credible limits and interval widths in WGS 84 / UTM zone 34N.

[Map overview](CameraSpatialEncounterSurfaces2023_2024/results/hotspot_overview.png) · [Seven-survey validation](CameraSpatialEncounterSurfaces2023_2024/results/hotspot_results_summary.csv) · [Maps and tables](CameraSpatialEncounterSurfaces2023_2024/results/) · [R scripts](CameraSpatialEncounterSurfaces2023_2024/scripts/)

| Survey | Wolf | Human activity |
| --- | --- | --- |
| Road, July–October 2023 | [Map](CameraSpatialEncounterSurfaces2023_2024/results/road_2023/wolf_2023_final_event_frequency_median.png) | [Map](CameraSpatialEncounterSurfaces2023_2024/results/human_2023/human_2023_final_event_frequency_median.png) |
| Road, March 2024 | [Map](CameraSpatialEncounterSurfaces2023_2024/results/wolf_march_2024/wolf_march_2024_final_event_frequency_median.png) | [Map](CameraSpatialEncounterSurfaces2023_2024/results/human_march_2024/human_march_2024_final_event_frequency_median.png) |
| Road, August–October 2024 | [Map](CameraSpatialEncounterSurfaces2023_2024/results/road_2024/wolf_2024_final_event_frequency_median.png) | [Map](CameraSpatialEncounterSurfaces2023_2024/results/human_2024/human_2024_final_event_frequency_median.png) |
| Forest, March–September 2024 | [Map](CameraSpatialEncounterSurfaces2023_2024/results/forest_2024/wolf_forest_2024_final_event_frequency_median.png) | — |

Five geographic folds compared each spatial model with its nonspatial baseline. Spatial predictions reduced mean absolute camera-rate error in six surveys and increased root mean squared error in all seven. One held-out camera fell in a hotspot selected from training data, leaving little direct evidence for hotspot locations. The forest survey counted each recorded deployment separately, including 132 overlapping days at seven sites.

Both multi-month human models underpredicted zero counts. Consecutive observations at the same camera showed more dependence than expected, and residuals were spatially correlated in late 2024. Separate checks evaluate [count models at unseen sites](CameraSpatialEncounterSurfaces2023_2024/results/human_count_validation.csv) and [prior-year rates at returning sites](CameraSpatialEncounterSurfaces2023_2024/results/human_repeat_site_validation.csv).

From `CameraSpatialEncounterSurfaces2023_2024`, run `Rscript scripts/summarize_hotspot_results.R results` to rebuild the overview. Refitting requires private inputs in `WOLF_DATA_DIR` and `WOLF_RUN_PROFILE=final`. [Software versions](CameraSpatialEncounterSurfaces2023_2024/results/software_versions.csv)
