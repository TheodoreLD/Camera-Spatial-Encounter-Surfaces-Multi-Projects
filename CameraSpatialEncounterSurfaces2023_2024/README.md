# Camera-trap encounter surfaces for 2023–2024

This study estimates where cameras recorded more or fewer independent wolf encounters per 100 active camera-days during each survey. The project includes three primary wolf surveys, two companion road-camera human-activity surveys, and separate March 2024 road-camera surfaces for wolves and human activity. The maps describe encounters at a camera with comparable placement and effort. Estimating abundance, occupancy, density or numbers of individual animals would require additional information about detection.

**For the hotspot findings**, start with the cross-survey report. It gives the areas that survive the prior and mesh checks, alongside predictive performance at held-out cameras. The results index explains the GIS layers and tables. [Hotspot report](results/HOTSPOT_RESULTS.md) · [Seven-survey map](results/hotspot_overview.png) · [Results index](results/README.md)

## Surveys and observations

| Survey and files | Sampled months | Count likelihood | Cameras | Deployment-month rows | Independent events | Camera-days |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| [Road wolf 2023](results/road_2023/) | July–October 2023 | Negative binomial | 60 | 490 | 586 | 5,222.2 |
| [Forest wolf 2024](results/forest_2024/) | March–September 2024 | Negative binomial | 53 | 356 | 45 | 4,423.0 |
| [Road wolf 2024](results/road_2024/) | August–October 2024 | Zero-inflated negative binomial | 60 | 344 | 479 | 3,574.0 |
| [Road human activity 2023](results/human_2023/) | July–October 2023 | Negative binomial | 60 | 490 | 7,738 | 5,222.2 |
| [Road human activity 2024](results/human_2024/) | August–October 2024 | Negative binomial | 60 | 344 | 6,304 | 3,574.0 |
| [Road wolf, March 2024](results/wolf_march_2024/) | March 2024 | Poisson | 60 | 116 | 303 | 1,783.6 |
| [Road human activity, March 2024](results/human_march_2024/) | March 2024 | Poisson | 60 | 116 | 2,775 | 1,783.6 |

The road surveys use deployment start and end times. Deployments crossing a UTC month boundary contribute one row per month, each with its own count and exposure. A camera may contribute several deployments within one month. Each deployment/event ID counts once. The human-activity index includes observations labelled *Homo sapiens*, cars, bikes or motorcycles after excluding records marked as camera setup or calibration. Both March models use the same UTC-clipped deployments from the original spring survey.

Forest exposure uses elapsed days from the start date up to the retrieval date. The same interval determines which events count. One retrieval-day wolf event falls outside that exposure. Seven sites have overlapping deployment intervals, and the total assumes that each distinct deployment ID contributes its recorded effort. The event-ID convention defines independence upstream. [Input schema, overlap audit and event definitions](data/README.md)

## Model and prediction target

Each survey fits a separate Bayesian count model in R-INLA. For deployment-month row `i` the count component has expected count `E_i × exp(β₀ + γ_month[i] + u(s_i))`. Here `E_i` is active camera-days, `γ` is a calendar-month fixed effect and `u` is a stationary Matérn spatial field represented on an SPDE mesh. The August reference has `γ = 0` in the multi-month surveys. The March-only models have an intercept and spatial field. In the zero-inflated road wolf model for 2024, the unconditional expected count also includes the probability `1 − π` of entering the count component. [Shared model code](scripts/wolf_encounter_surface_lib.R)

The intercept prior is centred on the survey's crude log daily encounter rate with SD 2.5. The month log-rate ratios have Gaussian priors with SD 1. Negative-binomial fits use a Gaussian prior with mean `log(2)` and SD 2 on log size. The zero-inflation prior is Gaussian on the logit scale, centred at a probability of 0.05 with SD 1.5 on that scale. The Matérn range and marginal SD have penalised-complexity priors. For the primary road wolf models the range prior assigns probability 0.5 below 5 km. The forest wolf model uses 1 km. Runner files specify the survey-specific priors and mesh settings. [Survey runners](scripts/)

### Survey-period maps from joint posterior draws

The mapping workflow draws the intercept, month coefficients and spatial field jointly from the observed-data fit. For the zero-inflated model it also takes the corresponding structural-zero probability from each draw. With `w_m` equal to month `m`'s share of total survey effort, draw `j` yields

```text
rate_j(s) = 100 × (1 − π_j) × Σ_m w_m × exp(β₀_j + γ_m,j + u_j(s))
```

For an ordinary Poisson or negative-binomial model `π_j = 0`. For a single-month survey there is one weight of 1 and no estimated month effect. One draw uses the same fixed effects and field across the grid. The procedure averages rates over months **within** a draw and then summarises draws **within** each cell. This carries the dependence among the fixed effects, the field and the zero-inflation parameter into the final maps. [Posterior projection](scripts/joint_rate_maps.R)

The denominator is always 100 camera-days. For example, the 2024 multi-month road map uses effort shares from August through October, whereas its March companion describes March alone. The calendar-year labels identify surveys. An annual total or a comparison standardised to the same calendar months needs a separately defined target. Each multi-month `_annualization_weights.csv` records `month`, `effort_days` and `weight`. The weight is the month’s share of total survey effort.

### Reading the maps

| Product | Interpretation at one grid cell |
| --- | --- |
| Median | Posterior median of expected independent events per 100 camera-days. |
| Interval width | Upper minus lower pointwise 95% credible limit, in events per 100 camera-days. |
| Relative interval width | The 95% interval width divided by the posterior median in the same cell. |
| `q025` and `q975` | Endpoints of the pointwise equal-tailed 95% credible interval for the expected rate. |

All five surfaces are available as uncapped GeoTIFFs in a completed joint-draw run. The PNGs display the median and the absolute and relative widths of the pointwise 95% interval. The Matérn field has an exponential prior on its standard deviation. At locations with unobserved field variation, that prior and the log link can produce divergent exact posterior rate moments. Quantiles give finite summaries there. The colour scale caps at each figure's own 98th percentile and the display interpolates between cell centres. Use the GeoTIFF values for thresholds, differences, peaks or any comparison across surveys. The PNGs mark camera locations, and the median figure sizes positive-camera symbols by the measured effort-adjusted rate. The GIS coordinate system is WGS 84 / UTM zone 34N.

These intervals quantify the latent **expected rate**, conditional on the fitted model and recorded effort. A new camera deployment can produce a wider range of counts through Poisson variation, negative-binomial overdispersion or structural zeros. The held-out count intervals in the CV tables include this observation variation. Pointwise credible intervals also answer a different question from the probability that a whole hotspot region simultaneously exceeds a threshold.

The prediction grid is the convex hull of camera locations plus a 1.5 km buffer. The road grids have 150 m cells and the forest grid has 60 m cells. Cell spacing sets the sampling resolution of the map. The spatial range, proximity to actual cameras and sampling design determine the detail supported by the data. The road model uses Euclidean distances between cameras and interpolates inside the hull, including locations between roads. Camera placement, detection and sampling period all matter when transferring estimates to another setting.

The galleries below show all seven surveys. Consult the region tables or the overview figure to locate cells that stay above the nonspatial baseline across all model settings. [Map galleries](#survey-maps-and-evidence) · [Hotspot overview](results/hotspot_overview.png)

## Testing predictive skill and hotspot stability

**Can the model predict a new group of cameras?** All rows from one camera belong to the same geographic fold. The spatial and nonspatial models use the same held-out cameras, effort, likelihood and month design. Both centre their intercept prior using training observations. The spatial mesh uses training camera locations and the code checks that the held-out locations have valid projection weights. Scores are available by fold and pooled. Compare log predictive density, count and rate RMSE, interval width and interval score alongside 90% coverage. Rank agreement and top-quarter recovery compare held-out cameras scored by the same training fit. Each fold also selects upper-decile cells using its training-fit median rates and training-camera footprint. Observations from held-out cameras are grouped by their membership in that training-defined region. The effective-draw diagnostics identify predictive density estimates dominated by a few draws. [Matched spatial cross-validation](scripts/matched_spatial_cv.R)

**Which parts of a high-rate region survive changes to the model?** The full-data comparison uses a separately fitted nonspatial model with the reference likelihood, month effects and effort mix. Each spatial scenario uses independent draws from this common nonspatial posterior to estimate the chance that its local rate exceeds the baseline rate. The two fits use the same observations. This probability describes an independent pairing of model posteriors. The held-out comparison above evaluates predictive performance.

For each distinct prior or mesh specification, candidate cells fall at or above the 90th percentile of that fit's grid of posterior median rates. A cell qualifies if its one-sided 95% Wilson lower bound on the Monte Carlo estimate of `P(spatial rate > nonspatial rate)` is at least 0.90. The **common core** contains cells meeting both criteria in every distinct specification, including the reference. Duplicate numerical specifications count once. The targeted range, standard-deviation and mesh scenarios perturb one setting group at a time. A separate historical scenario changes the field-SD, intercept and zero-inflation priors jointly. Cells sharing an edge form contiguous regions. The tables report each reference region's area, its surviving fraction and the locations of surviving components. A test can return an empty core. These are pointwise sensitivity results conditional on the scenarios, the grid and the stated thresholds. [Hotspot implementation](scripts/hotspot_stability.R) · [Cross-survey results](results/HOTSPOT_RESULTS.md)

The model-fitting diagnostics evaluate calibration and residual structure. They include posterior predictive checks on totals, zeros and maxima, a two-sided permutation test of residual Moran's I, temporal residual checks and PIT diagnostics. The project's diagnostic gate combines deployment-row and camera-level posterior predictive checks and Moran's I. Camera-total Pearson residuals use the variance of jointly drawn camera means plus the expected conditional count variance across visits. It gives no independent measurement of hotspot location or benefit over a nonspatial predictor. Model comparison tables give WAIC, DIC and INLA's numerical CPO-failure fraction for each likelihood. A high failure fraction calls for caution with that model's CPO results.

## Survey maps and evidence

### Road wolf 2023

The model uses a negative-binomial count likelihood, an effort offset and a stationary spatial field. The model-choice report documents the parsimony decision between NB and ZINB. July through October contribute according to their camera-days. [Model choice](results/road_2023/wolf_2023_model_choice_report.txt) · [Fitted parameters](results/road_2023/wolf_2023_hyperparameters.csv) · [Likelihood comparison](results/road_2023/wolf_2023_model_comparison.csv) · [Model diagnostics](results/road_2023/wolf_2023_validation_report.txt) · [Held-out comparison](results/road_2023/wolf_2023_matched_spatial_block_cv_scores.csv) · [Hotspot regions](results/road_2023/wolf_2023_hotspot_regions.csv)

| Median rate | 95% interval width | Relative interval width |
| --- | --- | --- |
| ![Road wolf 2023 median encounters per 100 camera-days](results/road_2023/wolf_2023_final_event_frequency_median.png) | ![Road wolf 2023 95% interval width for expected encounters](results/road_2023/wolf_2023_final_event_frequency_interval_width.png) | ![Road wolf 2023 relative interval width](results/road_2023/wolf_2023_final_event_frequency_relative_interval_width.png) |

### Forest wolf 2024

The 45 independent wolf events give limited information on month effects and the range of the field. The forest range prior has a 1 km median and the prediction grid has 60 m cells. Changes in the spatial range under the alternative priors can materially change how far observations inform the map. Read the prior table alongside the region and scenario comparisons. [Prior sensitivity](results/forest_2024/wolf_forest_2024_prior_sensitivity.csv) · [Fitted parameters](results/forest_2024/wolf_forest_2024_hyperparameters.csv) · [Likelihood comparison](results/forest_2024/wolf_forest_2024_model_comparison.csv) · [Model diagnostics](results/forest_2024/wolf_forest_2024_validation_report.txt) · [Held-out comparison](results/forest_2024/wolf_forest_2024_matched_spatial_block_cv_scores.csv) · [Hotspot regions](results/forest_2024/wolf_forest_2024_hotspot_regions.csv)

| Median rate | 95% interval width | Relative interval width |
| --- | --- | --- |
| ![Forest wolf 2024 median encounters per 100 camera-days](results/forest_2024/wolf_forest_2024_final_event_frequency_median.png) | ![Forest wolf 2024 95% interval width for expected encounters](results/forest_2024/wolf_forest_2024_final_event_frequency_interval_width.png) | ![Forest wolf 2024 relative interval width](results/forest_2024/wolf_forest_2024_final_event_frequency_relative_interval_width.png) |

### Road wolf 2024

The type-1 zero-inflated negative-binomial model accounts for an additional probability of zero counts. Each rate draw includes the fitted structural-zero probability from that draw. The temporal diagnostic checks whether residuals from successive visits to a camera are more strongly correlated than expected under the fitted model. The spatial validation tests prediction at held-out cameras. [Temporal residuals](results/road_2024/wolf_2024_zinb_spatial_month_temporal_autocorrelation_report.txt) · [Fitted parameters](results/road_2024/wolf_2024_hyperparameters.csv) · [Likelihood comparison](results/road_2024/wolf_2024_model_comparison.csv) · [Model diagnostics](results/road_2024/wolf_2024_validation_report.txt) · [Held-out comparison](results/road_2024/wolf_2024_matched_spatial_block_cv_scores.csv) · [Hotspot regions](results/road_2024/wolf_2024_hotspot_regions.csv)

| Median rate | 95% interval width | Relative interval width |
| --- | --- | --- |
| ![Road wolf 2024 median encounters per 100 camera-days](results/road_2024/wolf_2024_final_event_frequency_median.png) | ![Road wolf 2024 95% interval width for expected encounters](results/road_2024/wolf_2024_final_event_frequency_interval_width.png) | ![Road wolf 2024 relative interval width](results/road_2024/wolf_2024_final_event_frequency_relative_interval_width.png) |

### Road human activity 2023

The activity index combines people and vehicles at the road cameras. The negative-binomial model includes calendar month and uses a finer spatial mesh than the road wolf model. Held-out camera scores assess whether estimated activity hotspots transfer to other groups of road cameras. [Fitted parameters](results/human_2023/human_2023_hyperparameters.csv) · [Likelihood comparison](results/human_2023/human_2023_model_comparison.csv) · [Model diagnostics](results/human_2023/human_2023_validation_report.txt) · [Held-out comparison](results/human_2023/human_2023_matched_spatial_block_cv_scores.csv) · [Hotspot regions](results/human_2023/human_2023_hotspot_regions.csv)

| Median rate | 95% interval width | Relative interval width |
| --- | --- | --- |
| ![Road human activity 2023 median encounters per 100 camera-days](results/human_2023/human_2023_final_event_frequency_median.png) | ![Road human activity 2023 95% interval width for expected encounters](results/human_2023/human_2023_final_event_frequency_interval_width.png) | ![Road human activity 2023 relative interval width](results/human_2023/human_2023_final_event_frequency_relative_interval_width.png) |

### Road human activity 2024

The 2023 and 2024 surveys share 59 of their 60 road-camera locations and use the same activity labels. The residual Moran’s I check is especially relevant here because a smooth stationary field can leave fine-scale spatial structure in the data. Use the survey’s diagnostic report together with the spatial versus nonspatial comparison. [Fitted parameters](results/human_2024/human_2024_hyperparameters.csv) · [Likelihood comparison](results/human_2024/human_2024_model_comparison.csv) · [Model diagnostics](results/human_2024/human_2024_validation_report.txt) · [Held-out comparison](results/human_2024/human_2024_matched_spatial_block_cv_scores.csv) · [Hotspot regions](results/human_2024/human_2024_hotspot_regions.csv)

| Median rate | 95% interval width | Relative interval width |
| --- | --- | --- |
| ![Road human activity 2024 median encounters per 100 camera-days](results/human_2024/human_2024_final_event_frequency_median.png) | ![Road human activity 2024 95% interval width for expected encounters](results/human_2024/human_2024_final_event_frequency_interval_width.png) | ![Road human activity 2024 relative interval width](results/human_2024/human_2024_final_event_frequency_relative_interval_width.png) |

### Road wolf, March 2024

This March-only Poisson model includes an intercept and spatial field. It estimates March encounters from 116 deployment rows at 60 road cameras. Check the numerical CPO-failure fraction in the model comparison and read the March results within the surveyed period. [Fitted parameters](results/wolf_march_2024/wolf_march_2024_hyperparameters.csv) · [Likelihood comparison](results/wolf_march_2024/wolf_march_2024_model_comparison.csv) · [Model diagnostics](results/wolf_march_2024/wolf_march_2024_validation_report.txt) · [Held-out comparison](results/wolf_march_2024/wolf_march_2024_matched_spatial_block_cv_scores.csv) · [Hotspot regions](results/wolf_march_2024/wolf_march_2024_hotspot_regions.csv)

| Median rate | 95% interval width | Relative interval width |
| --- | --- | --- |
| ![Road wolf, March 2024 median encounters per 100 camera-days](results/wolf_march_2024/wolf_march_2024_final_event_frequency_median.png) | ![Road wolf, March 2024 95% interval width for expected encounters](results/wolf_march_2024/wolf_march_2024_final_event_frequency_interval_width.png) | ![Road wolf, March 2024 relative interval width](results/wolf_march_2024/wolf_march_2024_final_event_frequency_relative_interval_width.png) |

### Road human activity, March 2024

This companion to the March wolf map uses the same road deployments and a Poisson model for human and vehicle event counts. The month is fixed by design. Differences from a multi-month surface can reflect differences in seasonal coverage and sampling effort. [Fitted parameters](results/human_march_2024/human_march_2024_hyperparameters.csv) · [Likelihood comparison](results/human_march_2024/human_march_2024_model_comparison.csv) · [Model diagnostics](results/human_march_2024/human_march_2024_validation_report.txt) · [Held-out comparison](results/human_march_2024/human_march_2024_matched_spatial_block_cv_scores.csv) · [Hotspot regions](results/human_march_2024/human_march_2024_hotspot_regions.csv)

| Median rate | 95% interval width | Relative interval width |
| --- | --- | --- |
| ![Road human activity, March 2024 median encounters per 100 camera-days](results/human_march_2024/human_march_2024_final_event_frequency_median.png) | ![Road human activity, March 2024 95% interval width for expected encounters](results/human_march_2024/human_march_2024_final_event_frequency_interval_width.png) | ![Road human activity, March 2024 relative interval width](results/human_march_2024/human_march_2024_final_event_frequency_relative_interval_width.png) |

## Running the analysis

Each runner configures the survey and sources the shared spatial model library. The input data are private. Detailed file names, required columns, event definitions and path overrides are in the data guide. The results index describes which outputs are curated in this repository. [Input guide](data/README.md) · [Result file index](results/README.md)

```sh
export WOLF_RUN_PROFILE=final
Rscript scripts/run_road_2023.R
Rscript scripts/run_forest_2024.R
Rscript scripts/run_road_2024.R
Rscript scripts/run_road_2023_human.R
Rscript scripts/run_road_2024_human.R
Rscript scripts/run_road_march2024_wolf.R
Rscript scripts/run_road_march2024_human.R
```

In PowerShell, set `$env:WOLF_RUN_PROFILE = "final"` before invoking a runner. `WOLF_PROJECT_DIR`, `WOLF_DATA_DIR` and `WOLF_OUTPUT_DIR` override the default paths. Set distinct output directories when overriding paths for multiple surveys. `quick` reduces simulation work and skips spatial CV and sensitivity checks by default. `balanced` uses 750 map draws per fit and four CV folds with 300 draws per fit. The standard `final` profile uses 1,500 map draws and five folds with 600 draws per fit. For the published fits, the analysis set `INLA::inla.setOption(num.threads = "2:1")` before fitting. The held-out fits and posterior sampler use `1:1`. The process environment used `OMP_NUM_THREADS=2`, `OPENBLAS_NUM_THREADS=1` and `MKL_NUM_THREADS=1`. Each survey’s hotspot methods file records the actual draw count. INLA versions, numerical optimisation and finite posterior sampling can affect comparisons across runs. Keep the profile, draw settings, inputs and software versions with the results. [Session information](results/session_info.txt) · [Environment capture script](scripts/capture_session_info.R)

To rebuild the cross-survey report from the seven curated survey result folders, run the summarizer from the project directory. It checks the source tables, grid geometry, uncertainty and region identities for every survey before writing the report, compact CSV and overview figure.

```sh
Rscript scripts/summarize_hotspot_results.R results
```

The analysis requires R-INLA, `Matrix`, `matrixStats`, `sf`, `terra`, `readr`, `dplyr`, `tidyr`, `ggplot2`, `viridis` and `scales`. Raw survey data are private. The public results directory is sufficient to rebuild the cross-survey report.

## References

- Czado, C., Gneiting, T. & Held, L. (2009). Predictive model assessment for
  count data. *Biometrics*, 65(4), 1254-1261.
- Dormann, C. F. et al. (2007). Methods to account for spatial
  autocorrelation in the analysis of species distributional data: a review.
  *Ecography*, 30(5), 609-628.
- Fuglstad, G.-A., Simpson, D., Lindgren, F. & Rue, H. (2019). Constructing
  priors that penalize the complexity of Gaussian random fields. *Journal of
  the American Statistical Association*, 114(525), 445-452.
- Gelman, A., Meng, X.-L. & Stern, H. (1996). Posterior predictive assessment
  of model fitness via realized discrepancies. *Statistica Sinica*, 6(4),
  733-760.
- Hilbe, J. M. (2011). *Negative Binomial Regression* (2nd ed.). Cambridge
  University Press.
- Lindgren, F., Rue, H. & Lindström, J. (2011). An explicit link between
  Gaussian fields and Gaussian Markov random fields: the stochastic partial
  differential equation approach. *Journal of the Royal Statistical Society:
  Series B*, 73(4), 423-498.
- Martin, T. G. et al. (2005). Zero tolerance ecology: improving ecological
  inference by modelling the source of zero observations. *Ecology Letters*,
  8(11), 1235-1246.
- Moran, P. A. P. (1950). Notes on continuous stochastic phenomena.
  *Biometrika*, 37(1/2), 17-23.
- O'Brien, T. G. (2011). Abundance, density and relative abundance: a
  conceptual framework. In *Camera Traps in Animal Ecology* (pp. 71-96).
  Springer.
- Roberts, D. R. et al. (2017). Cross-validation strategies for data with
  temporal, spatial, hierarchical, or phylogenetic structure. *Ecography*,
  40(8), 913-929.
- Rowcliffe, J. M., Field, J., Turvey, S. T. & Carbone, C. (2008). Estimating
  animal density using camera traps without the need for individual
  recognition. *Journal of Applied Ecology*, 45(4), 1228-1236.
- Rue, H., Martino, S. & Chopin, N. (2009). Approximate Bayesian inference
  for latent Gaussian models by using integrated nested Laplace
  approximations. *Journal of the Royal Statistical Society: Series B*,
  71(2), 319-392.
- Simpson, D., Rue, H., Riebler, A., Sørbye, S. H. & Fuglstad, G.-A. (2017).
  Penalising model component complexity: a principled, practical approach to
  constructing priors. *Statistical Science*, 32(1), 1-28.
- Spiegelhalter, D. J., Best, N. G., Carlin, B. P. & van der Linde, A.
  (2002). Bayesian measures of model complexity and fit. *Journal of the
  Royal Statistical Society: Series B*, 64(4), 583-639.
- Watanabe, S. (2010). Asymptotic equivalence of Bayes cross validation and
  widely applicable information criterion in singular learning theory.
  *Journal of Machine Learning Research*, 11, 3571-3594.
