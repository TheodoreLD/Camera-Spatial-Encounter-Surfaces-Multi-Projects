#!/usr/bin/env Rscript
# From the subproject root: Rscript scripts/summarize_hotspot_results.R [results-directory]
# The optional directory has the same seven survey folders as results/.

survey_catalog <- data.frame(
  directory = c("road_2023", "forest_2024", "road_2024", "human_2023", "human_2024",
                "wolf_march_2024", "human_march_2024"),
  survey_id = c("2023", "forest_2024", "2024", "human_2023", "human_2024",
                "wolf_march_2024", "human_march_2024"),
  prefix = c("wolf_2023", "wolf_forest_2024", "wolf_2024", "human_2023", "human_2024",
             "wolf_march_2024", "human_march_2024"),
  label = c("Road wolf 2023", "Forest wolf 2024", "Road wolf 2024", "Road human activity 2023",
            "Road human activity 2024", "Road wolf, March 2024", "Road human activity, March 2024"),
  family = c("nbinomial", "nbinomial", "zeroinflatednbinomial1", "nbinomial", "nbinomial",
             "poisson", "poisson"),
  cell_m = c(150, 60, 150, 150, 150, 150, 150)
)

expect <- function(x, message) {
  if (!isTRUE(x)) stop(message, call. = FALSE)
}

read_table <- function(path) {
  utils::read.csv(path, stringsAsFactors = FALSE, check.names = FALSE,
                  na.strings = c("NA", ""), colClasses = NA)
}

region_and_map_checks <- function(file, survey, scenarios, regions) {
  keys <- c("median", "interval_width", "relative_interval_width", "q025", "q975")
  paths <- vapply(keys, function(k) file(paste0("final_predicted_events_per_100_days_", k, ".tif")),
                  character(1))
  r <- terra::rast(unname(paths))
  h <- terra::rast(file("hotspot_stability.tif"))
  expect(terra::compareGeom(r, h, stopOnError = FALSE) &&
           all(abs(terra::res(r) - survey$cell_m) < 1e-5) &&
           terra::crs(r, describe = TRUE)$code == "32634",
         "Mismatch in rate-map and hotspot grid, resolution or CRS.")
  expect(identical(names(r), paste0("posterior_", keys)), "Unexpected posterior map layers.")
  needed <- c("ref_top", "ref_strong", "top_fraction", "strong_fraction", "min_prob_gt_nonspatial",
              "min_prob_mc_lower", "common_core", "reference_region", "common_core_region")
  expect(all(needed %in% names(h)), "Incomplete hotspot raster.")
  rates <- terra::values(r, mat = TRUE)
  z <- as.data.frame(terra::values(h[[needed]], mat = TRUE))
  support <- is.finite(rates[, 1])
  expect(any(support) && all(is.finite(rates) == support) &&
           all(is.finite(as.matrix(z[, needed[1:7]])) == support),
         "Map masks differ between products.")
  expect(identical(is.finite(z$reference_region), support & z$ref_top == 1) &&
           identical(is.finite(z$common_core_region), support & z$common_core == 1),
         "Region IDs do not match the corresponding raster masks.")
  xy <- terra::xyFromCell(r, which(support))
  rates <- rates[support, , drop = FALSE]
  z <- z[support, , drop = FALSE]
  expect(all(rates[, 4] > 0 & rates[, 4] <= rates[, 1] & rates[, 1] <= rates[, 5]) &&
           all(abs(rates[, 5] - rates[, 4] - rates[, 2]) <= 2e-6 * pmax(1, rates[, 5])) &&
           all(abs(rates[, 2] / rates[, 1] - rates[, 3]) <= 2e-6 * pmax(1, rates[, 3])),
         "Invalid posterior median, credible limits or interval-width identity.")
  ref <- scenarios[scenarios$scenario == "reference", ]
  distinct <- unique(scenarios$unique_scenario)
  expect(nrow(ref) == 1L && identical(ref$unique_scenario, "reference") &&
           !anyDuplicated(scenarios$scenario) && all(distinct %in% scenarios$scenario) &&
           all(scenarios$grid_cells == nrow(z)) && length(unique(scenarios$posterior_draws)) == 1L &&
           all(scenarios$posterior_draws >= 2L) &&
           all(scenarios$strong_cells <= scenarios$top_cells & scenarios$top_cells <= nrow(z)),
         "Invalid scenario identities, grid size or draw counts.")
  expected <- c("reference", "prior_final_current", "prior_tighter_spatial_sd",
                "prior_tighter_original_like", "prior_wider_spatial_sd",
                "prior_shorter_spatial_range", "prior_wider_spatial_range",
                "mesh_current", "mesh_finer", "mesh_coarser")
  expect(setequal(expected, scenarios$scenario), "A configured prior or mesh comparison is missing.")
  unique_rows <- scenarios[match(scenarios$unique_scenario, scenarios$scenario), ]
  for (column in c("grid_cells", "rate_cut_per100", "top_cells", "strong_cells",
                   "top_jaccard_vs_reference", "strong_jaccard_vs_reference", "rate_spearman_vs_reference")) {
    expect(isTRUE(all.equal(scenarios[[column]], unique_rows[[column]])), "Aliased scenarios disagree.")
  }
  tol <- max(1, ref$rate_cut_per100) * 2e-6
  expect(all(z$ref_top %in% 0:1 & z$ref_strong %in% 0:1 & z$common_core %in% 0:1) &&
           all(z$strong_fraction <= z$top_fraction + 1e-7 & z$strong_fraction >= 0 & z$top_fraction <= 1),
         "Invalid hotspot masks or fractions.")
  expect(all(z$ref_strong <= z$ref_top & z$common_core <= z$ref_strong) &&
           all((z$strong_fraction == 1) == (z$common_core == 1)) &&
           all(z$min_prob_mc_lower[z$common_core == 1] >= 0.90 - 1e-6),
         "Core mask disagrees with all-scenario qualification.")
  expect(sum(z$ref_top) == ref$top_cells && sum(z$ref_strong) == ref$strong_cells,
         "Reference scenario counts differ from the raster.")
  expect(all(rates[z$ref_top == 1, 1] >= ref$rate_cut_per100 - tol) &&
           all(rates[z$ref_top == 0, 1] <= ref$rate_cut_per100 + tol),
         "Reference rank cutoff differs from the rate raster.")
  area <- prod(terra::res(r)) / 1e6
  expect(all(regions$type %in% c("reference_top", "common_core")) &&
           !anyDuplicated(regions[c("type", "region_id")]), "Invalid or duplicate region IDs.")
  for (kind in c("reference_top", "common_core")) {
    tab <- regions[regions$type == kind, ]
    ids <- if (kind == "reference_top") z$reference_region else z$common_core_region
    found <- sort(unique(ids[is.finite(ids)]))
    expect(setequal(found, tab$region_id), "Region table and raster contain different IDs.")
    for (i in seq_len(nrow(tab))) {
      member <- which(ids == tab$region_id[i])
      core_n <- sum(z$common_core[member])
      expect(length(member) == tab$cells[i] && core_n == tab$common_core_cells[i] &&
               all(z$reference_region[member] == tab$reference_region_id[i]) &&
               abs(tab$area_km2[i] - length(member) * area) < 1e-6 &&
               abs(tab$common_core_area_km2[i] - core_n * area) < 1e-6 &&
               abs(tab$common_core_fraction[i] - core_n / length(member)) < 1e-6 &&
               abs(tab$centroid_easting[i] - mean(xy[member, 1])) < 1e-4 &&
               abs(tab$centroid_northing[i] - mean(xy[member, 2])) < 1e-4,
             "Region area, centroid, parent ID or retained fraction differs from the raster.")
    }
  }
  list(n_grid = nrow(z), core_n = sum(z$common_core), reference_n = sum(z$ref_top),
       n_scenarios = length(distinct), draws = ref$posterior_draws, cell_area = area,
       median_relative_interval_width = stats::median(rates[, 3]),
       median_absolute_interval_width = stats::median(rates[, 2]))
}

comparison_checks <- function(scores, manifest) {
  keys <- c("model", "fold", "level", "metric")
  expect(all(c(keys, "n_rows", "n_cameras", "value") %in% names(scores)) &&
           !anyDuplicated(scores[keys]) && setequal(scores$model, c("spatial", "nonspatial")),
         "Missing or duplicate matched CV scores.")
  folds <- as.character(seq_len(switch(as.character(manifest$run_profile), final = 5L, balanced = 4L,
                                       stop("Expected a complete final or balanced spatial CV run."))))
  expect(setequal(scores$fold, c(folds, "pooled")), "Unexpected or missing held-out fold.")
  metrics <- list(model_row = c("mean_log_predictive_density", "rmse_count", "rmse_rate_per100",
                                "coverage_90", "mean_interval_width_90_count", "mean_interval_score_90_count",
                                "min_predictive_density_effective_draws", "n_predictive_density_ess_below_10"),
                  camera = c("rmse_count", "rmse_rate_per100", "mae_rate_per100", "coverage_90",
                             "mean_interval_width_90_count", "mean_interval_score_90_count",
                             "spearman_rate", "top_quarter_precision", "top_quarter_chance_precision",
                             "mean_joint_log_predictive_density", "min_joint_predictive_density_effective_draws",
                             "within_fold_concordance", "n_joint_predictive_density_ess_below_10"))
  n <- unique(scores[c("fold", "n_rows", "n_cameras")])
  expect(nrow(n) == length(folds) + 1L && all(n$n_rows >= n$n_cameras & n$n_cameras >= 1) &&
           n$n_rows[n$fold == "pooled"] == manifest$model_rows &&
           n$n_cameras[n$fold == "pooled"] == manifest$cameras &&
           sum(n$n_rows[n$fold != "pooled"]) == manifest$model_rows &&
           sum(n$n_cameras[n$fold != "pooled"]) == manifest$cameras,
         "Fold sizes disagree across models or with the survey manifest.")
  for (model in c("spatial", "nonspatial")) for (fold in c(folds, "pooled")) {
    tab <- scores[scores$model == model & scores$fold == fold, ]
    for (level in names(metrics)) {
      d <- tab[tab$level == level, ]
      expect(all(metrics[[level]] %in% d$metric) && all(is.finite(d$value[!d$metric %in% c("spearman_rate", "within_fold_concordance")])),
             "A matched model/fold metric is missing or non-finite.")
    }
  }
  score <- function(model, level, metric, fold = "pooled") {
    d <- scores[scores$model == model & scores$level == level & scores$metric == metric, ]
    d$value[match(fold, d$fold)]
  }
  diff <- function(level, metric, fold = "pooled") {
    score("spatial", level, metric, fold) - score("nonspatial", level, metric, fold)
  }
  sign_string <- function(x) paste0(ifelse(x > 0, "+", ifelse(x < 0, "-", "0")), collapse = "")
  data.frame(folds = length(folds),
    camera_rmse_rate_per100_spatial = score("spatial", "camera", "rmse_rate_per100"),
    camera_rmse_rate_per100_nonspatial = score("nonspatial", "camera", "rmse_rate_per100"),
    camera_mae_rate_per100_spatial = score("spatial", "camera", "mae_rate_per100"),
    camera_mae_rate_per100_nonspatial = score("nonspatial", "camera", "mae_rate_per100"),
    row_mean_lpd_spatial = score("spatial", "model_row", "mean_log_predictive_density"),
    row_mean_lpd_nonspatial = score("nonspatial", "model_row", "mean_log_predictive_density"),
    delta_camera_rmse_rate_per100 = diff("camera", "rmse_rate_per100"),
    fold_signs_delta_camera_rmse = sign_string(diff("camera", "rmse_rate_per100", folds)),
    delta_row_mean_lpd = diff("model_row", "mean_log_predictive_density"),
    fold_signs_delta_row_lpd = sign_string(diff("model_row", "mean_log_predictive_density", folds)),
    min_row_density_draw_ess_spatial = score("spatial", "model_row", "min_predictive_density_effective_draws"),
    min_row_density_draw_ess_nonspatial = score("nonspatial", "model_row", "min_predictive_density_effective_draws"),
    spearman_spatial = score("spatial", "camera", "spearman_rate"),
    spearman_nonspatial = score("nonspatial", "camera", "spearman_rate"),
    top_quarter_precision_spatial = score("spatial", "camera", "top_quarter_precision"),
    top_quarter_precision_nonspatial = score("nonspatial", "camera", "top_quarter_precision"),
    precision_chance = score("spatial", "camera", "top_quarter_chance_precision"),
    within_fold_concordance_spatial = score("spatial", "camera", "within_fold_concordance"),
    within_fold_concordance_nonspatial = score("nonspatial", "camera", "within_fold_concordance"),
    rows_low_ess_spatial = score("spatial", "model_row", "n_predictive_density_ess_below_10"),
    rows_low_ess_nonspatial = score("nonspatial", "model_row", "n_predictive_density_ess_below_10"),
    camera_coverage90_spatial = score("spatial", "camera", "coverage_90"),
    camera_coverage90_nonspatial = score("nonspatial", "camera", "coverage_90"))
}

diagnostic_checks <- function(manifest, ppc, temporal) {
  stats <- c("total_events", "zero_fraction", "max_count")
  rows <- ppc[ppc$level == "model_row", ]
  cameras <- ppc[ppc$level == "camera", ]
  expect(nrow(ppc) == 6L && setequal(rows$stat, stats) && setequal(cameras$stat, stats) &&
           all(ppc$pass == (ppc$observed >= ppc$sim_q025 & ppc$observed <= ppc$sim_q975)),
         "Incomplete or inconsistent posterior predictive checks.")
  expect(is.finite(manifest$moran_I) && is.finite(manifest$moran_p) &&
           manifest$moran_p >= 0 && manifest$moran_p <= 1 && manifest$moran_alpha == 0.05,
         "Invalid Moran statistic, permutation probability or test threshold.")
  moran_ok <- manifest$moran_p >= manifest$moran_alpha
  expect(identical(all(rows$pass), manifest$row_ppc_ok) &&
           identical(all(ppc$pass) && moran_ok, manifest$diagnostics_ok),
         "The diagnostic result disagrees with the row, camera or spatial checks.")
  # Lag diagnostics are reported separately from the PPC and Moran gate.
  lag1 <- temporal[temporal$lag == 1, ]
  expect(nrow(lag1) == 1L && lag1$usable_draws > 0 && lag1$usable_draws <= manifest$map_draws &&
           lag1$predictive_tail_area >= 0 && lag1$predictive_tail_area <= 1,
         "Missing or invalid lag-one posterior predictive result.")
  zeros <- rows[rows$stat == "zero_fraction", ]
  data.frame(diagnostics_ok = manifest$diagnostics_ok, row_ppc_ok = all(rows$pass),
             camera_ppc_ok = all(cameras$pass), row_zero_fraction_observed = zeros$observed,
             row_zero_fraction_predicted_median = zeros$sim_median,
             row_zero_fraction_q025 = zeros$sim_q025, row_zero_fraction_q975 = zeros$sim_q975,
             moran_I = manifest$moran_I, moran_p = manifest$moran_p, moran_ok = moran_ok,
             lag1_residual_correlation = lag1$correlation,
             lag1_predictive_tail_area = lag1$predictive_tail_area)
}

summarize_survey <- function(s, root) {
  file <- function(suffix) file.path(root, s$directory, paste0(s$prefix, "_", suffix))
  tab <- function(suffix) read_table(file(suffix))
  manifest <- tab("run_manifest.csv")
  expect(nrow(manifest) == 1L && manifest$survey == s$survey_id && manifest$prefix == s$prefix &&
           manifest$family == s$family && isTRUE(manifest$spatial_cv_run),
         "Survey manifest does not match the expected survey, prefix, family or CV run.")
  audit <- tab("input_audit.csv")
  expect(nrow(audit) == 1L && audit$modeled_events == manifest$events &&
           audit$source_events == audit$modeled_events + audit$setup_only_events_excluded +
             audit$outside_effort_events_excluded &&
           identical(manifest$diagnostic_gate, "model_row_and_camera_PPC_plus_residual_Moran"),
         "Input audit or diagnostic definition disagrees with the manifest.")
  ppc <- tab(paste0(manifest$model, "_posterior_predictive_check.csv"))
  temporal <- tab(paste0(manifest$model, "_temporal_within_camera_lag_correlation.csv"))
  diagnostics <- diagnostic_checks(manifest, ppc, temporal)
  expect(isTRUE(manifest$hotspot_sensitivity_run) && manifest$hotspot_rank_fraction == 0.10 &&
           manifest$hotspot_probability_cut == 0.90,
         "Cannot confirm the published rank and probability thresholds.")
  scenarios <- tab("hotspot_scenarios.csv")
  regions <- tab("hotspot_regions.csv")
  maps <- region_and_map_checks(file, s, scenarios, regions)
  cv <- comparison_checks(tab("matched_spatial_block_cv_scores.csv"), manifest)
  holdout <- tab("training_hotspot_validation.csv")
  folds <- holdout[holdout$fold != "pooled", ]
  total <- holdout[holdout$fold == "pooled", ]
  additive <- c("n_heldout_cameras", "n_in_training_domain", "n_in_training_hotspot",
                "n_in_training_background", "hotspot_events", "background_events",
                "hotspot_effort_days", "background_effort_days")
  expect(nrow(total) == 1L && setequal(folds$fold, as.character(seq_len(cv$folds))) &&
           !anyDuplicated(holdout$fold) && all(as.matrix(holdout[additive]) >= 0) &&
           all(abs(colSums(folds[additive]) - unlist(total[additive])) < 1e-6) &&
           total$n_heldout_cameras == manifest$cameras &&
           all(holdout$n_in_training_hotspot + holdout$n_in_training_background == holdout$n_in_training_domain) &&
           all(holdout$n_in_training_domain <= holdout$n_heldout_cameras),
         "Training-only hotspot validation disagrees with folds or survey counts.")
  core <- regions[regions$type == "common_core", ]
  core <- core[order(-core$cells, core$region_id), ]
  refs <- regions[regions$type == "reference_top", ]
  ref_tag <- function(d) paste0("C", d$region_id, "/R", d$reference_region_id)
  prominent <- if (nrow(core)) core[core$cells >= 0.10 * maps$core_n, ] else core
  support_cols <- c("heldout_cameras", "spatial_lower_abs_rate_error", "nonspatial_lower_abs_rate_error",
                    "tied_abs_rate_error")
  expect(all(support_cols %in% names(regions)), "Missing direct camera support columns.")
  expect(all(is.na(as.matrix(refs[, support_cols, drop = FALSE]))),
         "Direct camera support should be reported only for common-core regions.")
  if (nrow(core)) {
    local <- as.matrix(core[, support_cols, drop = FALSE])
    expect(is.numeric(local) && all(is.finite(local) & local >= 0 & local == floor(local)) &&
             all(local[, 1L] == rowSums(local[, -1L, drop = FALSE])) &&
             sum(local[, 1L]) <= manifest$cameras, "Invalid common-core held-out camera counts.")
  }
  won <- sort(core$region_id[core$spatial_lower_abs_rate_error > 0L])
  largest <- if (nrow(core)) core[1L, ] else NULL
  data.frame(s, n_cameras = manifest$cameras, n_model_rows = manifest$model_rows,
    events = manifest$events, effort_days = manifest$effort_days,
    setup_only_events_excluded = audit$setup_only_events_excluded,
    outside_effort_events_excluded = audit$outside_effort_events_excluded,
    diagnostics,
    heldout_in_training_domain = total$n_in_training_domain,
    heldout_in_training_hotspot = total$n_in_training_hotspot,
    heldout_hotspot_rate_per100 = total$hotspot_rate_per100,
    heldout_background_rate_per100 = total$background_rate_per100,
    grid_cells = maps$n_grid, unique_scenarios = maps$n_scenarios, posterior_draws = maps$draws,
    median_relative_interval_width = maps$median_relative_interval_width,
    median_absolute_interval_width = maps$median_absolute_interval_width,
    reference_regions = nrow(refs), reference_cells = maps$reference_n,
    reference_area_km2 = maps$reference_n * maps$cell_area,
    common_core_regions = nrow(core), common_core_cells = maps$core_n,
    common_core_area_km2 = maps$core_n * maps$cell_area,
    all_core_heldout_cameras = sum(core$heldout_cameras),
    all_core_spatial_lower_abs_rate_error = sum(core$spatial_lower_abs_rate_error),
    all_core_nonspatial_lower_abs_rate_error = sum(core$nonspatial_lower_abs_rate_error),
    all_core_tied_abs_rate_error = sum(core$tied_abs_rate_error),
    core_ids_with_spatial_win = if (length(won)) paste0("C", won, collapse = ", ") else "",
    fraction_reference_retained = maps$core_n / maps$reference_n,
    largest_core_id = if (nrow(core)) largest$region_id else NA_integer_,
    largest_reference_id = if (nrow(core)) largest$reference_region_id else NA_integer_,
    largest_core_area_km2 = if (nrow(core)) largest$area_km2 else 0,
    largest_core_heldout_cameras = if (nrow(core)) largest$heldout_cameras else NA_integer_,
    largest_core_spatial_lower_abs_rate_error = if (nrow(core)) largest$spatial_lower_abs_rate_error else NA_integer_,
    largest_core_nonspatial_lower_abs_rate_error = if (nrow(core)) largest$nonspatial_lower_abs_rate_error else NA_integer_,
    largest_core_tied_abs_rate_error = if (nrow(core)) largest$tied_abs_rate_error else NA_integer_,
    largest_centroid_easting_m = if (nrow(core)) largest$centroid_easting else NA_real_,
    largest_centroid_northing_m = if (nrow(core)) largest$centroid_northing else NA_real_,
    relative_area_cutoff_km2 = 0.10 * maps$core_n * maps$cell_area,
    cores_at_least_10pct_of_core_area = if (nrow(prominent)) paste(ref_tag(prominent), collapse = ", ") else "",
    cv)
}

# North-up raster cells in native UTM metres. Each panel has its own scale
# bar, including the forest footprint sampled at a finer resolution.
write_hotspot_overview <- function(d, root, filename) {
  colours <- c(domain = "#DCE2E5", reference = "#E69F00", core = "#0072B2")
  ink <- "#202B32"
  grDevices::png(filename, width = 3240L, height = 2010L, res = 240, bg = "white")
  on.exit(grDevices::dev.off(), add = TRUE)
  graphics::par(mfrow = c(2, 4), oma = c(0.7, 0.7, 3.7, 0.7),
                mar = c(0.3, 0.3, 2.6, 0.3), family = "sans", fg = ink,
                col = ink, xaxs = "i", yaxs = "i", cex = 1)
  panel_order <- c("road_2023", "road_2024", "wolf_march_2024", "forest_2024",
                   "human_2023", "human_2024", "human_march_2024")
  for (i in match(panel_order, d$directory)) {
    s <- d[i, ]
    h <- terra::rast(file.path(root, s$directory, paste0(s$prefix, "_hotspot_stability.tif")))
    reference <- terra::as.matrix(h[["ref_top"]], wide = TRUE)
    core <- terra::as.matrix(h[["common_core"]], wide = TRUE)
    classes <- 1L + reference + core
    pixels <- matrix(unname(colours[classes]), nrow = nrow(classes), ncol = ncol(classes))
    pixels[is.na(pixels)] <- "white"

    x <- c(terra::xmin(h), terra::xmax(h))
    y <- c(terra::ymin(h), terra::ymax(h))
    width <- diff(x)
    height <- diff(y)
    graphics::plot.new()
    graphics::plot.window(xlim = x + c(-1, 1) * width * 0.015,
                          ylim = y + c(-0.15, 0.015) * height, asp = 1)
    graphics::rasterImage(grDevices::as.raster(pixels), x[1], y[1], x[2], y[2],
                          interpolate = FALSE)
    if (s$common_core_regions > 0) {
      graphics::points(s$largest_centroid_easting_m, s$largest_centroid_northing_m,
                       pch = 1, cex = 1.1, lwd = 2.8, col = "white")
      graphics::points(s$largest_centroid_easting_m, s$largest_centroid_northing_m,
                       pch = 1, cex = 1.1, lwd = 1.1, col = ink)
    }
    # Select a round scale length below one quarter of the panel's map width.
    max_bar <- width / 4
    candidates <- c(1, 2, 5) * 10^floor(log10(max_bar))
    bar <- max(candidates[candidates <= max_bar])
    left <- x[1] + width * 0.02
    ybar <- y[1] - height * 0.11
    ends <- c(left, left + bar)
    graphics::segments(ends[1], ybar, ends[2], ybar, lwd = 1.5)
    graphics::segments(ends, ybar, ends, ybar + height * 0.013, lwd = 1.2)
    bar_label <- if (bar >= 1000) paste(bar / 1000, "km") else paste(bar, "m")
    graphics::text(mean(ends), ybar, bar_label, pos = 3, offset = 0.25, cex = 0.76)
    graphics::mtext(s$label, side = 3, line = 1.25, cex = 0.85, font = 2)
    area_label <- if (s$common_core_regions == 0) "No common core" else {
      sprintf("Common core %.3f km\u00b2", s$common_core_area_km2)
    }
    graphics::mtext(area_label, side = 3, line = 0.25, cex = 0.73, col = "#46545D")
  }
  graphics::plot.new()
  graphics::plot.window(xlim = c(0, 1), ylim = c(0, 1))
  graphics::text(0.07, 0.78, "Map key", adj = 0, cex = 1.05, font = 2)
  ypos <- c(0.63, 0.49, 0.35)
  graphics::rect(0.07, ypos - 0.03, 0.15, ypos + 0.03, col = colours, border = NA)
  graphics::text(0.19, ypos, c("Prediction domain", "Reference top decile",
                               "All-scenario common core"), adj = 0, cex = 0.82)
  graphics::points(0.11, 0.20, pch = 1, cex = 1.1, col = ink, lwd = 1.1)
  graphics::text(0.19, 0.20, "Largest core centroid", adj = 0, cex = 0.82)
  graphics::mtext("Stability of camera encounter-rate hotspots", side = 3, outer = TRUE,
                  line = 1.8, adj = 0, cex = 1.5, font = 2)
  graphics::mtext("Wolf and human activity, 2023\u20132024  |  North up  |  WGS 84 / UTM zone 34N",
                  side = 3, outer = TRUE, line = 0.35, adj = 0, cex = 0.9)
}

write_cross_survey_report <- function(root = "results") {
  # Validate all inputs for all surveys before creating or replacing deliverables.
  d <- do.call(rbind, lapply(seq_len(nrow(survey_catalog)), function(i) {
    s <- survey_catalog[i, ]
    tryCatch(summarize_survey(s, root), error = function(e) {
      stop(s$directory, " / ", conditionMessage(e), call. = FALSE)
    })
  }))
  targets <- file.path(root, c("hotspot_results_summary.csv", "hotspot_overview.png"))
  staged <- vapply(targets, function(x) tempfile(tmpdir = root), character(1))
  backups <- vapply(targets, function(x) tempfile(tmpdir = root), character(1))
  on.exit(unlink(c(staged, backups)), add = TRUE)
  utils::write.csv(d, staged[1], row.names = FALSE, na = "")
  write_hotspot_overview(d, root, staged[2])
  existed <- file.exists(targets)
  if (any(existed)) expect(all(file.copy(targets[existed], backups[existed])), "Could not back up previous summary files.")
  if (!all(file.copy(staged, targets, overwrite = TRUE))) {
    if (any(existed)) file.copy(backups[existed], targets[existed], overwrite = TRUE)
    unlink(targets[!existed])
    stop("Unable to replace both cross-survey outputs.")
  }
  invisible(d)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1L) stop("Usage: Rscript scripts/summarize_hotspot_results.R [results-directory]")
  write_cross_survey_report(if (length(args)) args[1L] else "results")
}
