# Hotspot stability on a common survey grid. All rates are expected events per
# 100 camera-days, averaged over the same observed month-effort distribution.
# Source after the workflow and joint posterior helper function definitions.

# Limit the number of latent values per conditional draw block. Larger batches
# on smaller meshes reuse a factorization across a whole integration component.
hotspot_draw_batch <- function(mesh) {
  as.integer(max(32L, min(128L, floor(2e6 / mesh$n))))
}

hotspot_baseline_draws <- function(model_dat, settings, family, nsim = 1000L,
                                   seed = 12024L) {
  model <- fit_observed_model_generic(model_dat, settings, family, spatial = FALSE,
                                      model_label = "nonspatial_hotspot_baseline",
                                      config = TRUE)
  nonspatial_rate_draws(model$fit, model_dat, settings, fit_family(family),
                        nsim = nsim, seed = seed)
}

# Aliases for the same numerical priors and mesh must vote only once. A list
# signature avoids rounding the settings when comparing configurations.
hotspot_variants <- function(settings, observed_daily_rate) {
  priors <- prior_settings_variants(settings, observed_daily_rate)
  meshes <- mesh_settings_variants(settings)
  base <- priors[["final_current"]]
  stopifnot(!is.null(base), !is.null(meshes[["current"]]))
  candidates <- list(reference = base)
  for (nm in names(priors)) candidates[[paste0("prior_", nm)]] <- priors[[nm]]
  for (nm in names(meshes)) {
    v <- base
    v$settings <- meshes[[nm]]
    candidates[[paste0("mesh_", nm)]] <- v
  }

  signatures <- list()
  rows <- list()
  unique_variants <- list()
  for (nm in names(candidates)) {
    v <- candidates[[nm]]
    signature <- v[names(v) != "note"]
    same <- which(vapply(signatures, identical, logical(1), y = signature))
    canonical <- if (length(same)) names(signatures)[same[[1]]] else nm
    if (!length(same)) {
      signatures[[nm]] <- signature
      unique_variants[[nm]] <- v
    }
    rows[[nm]] <- data.frame(scenario = nm, unique_scenario = canonical)
  }
  list(variants = unique_variants, aliases = do.call(rbind, unname(rows)))
}

# Lower one-sided Wilson Monte Carlo bound for the independently paired
# comparison. This bounds numerical sampling error, not model uncertainty.
hotspot_mc_lower <- function(p, n) {
  z <- stats::qnorm(0.95)
  (p + z^2 / (2 * n) - z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))) /
    (1 + z^2 / n)
}

hotspot_screen <- function(x, nsim, rank_fraction, probability_cut) {
  if (!all(c("median", "prob_above_nonspatial") %in% names(x))) {
    stop("Each summary must include median and prob_above_nonspatial.")
  }
  m <- x$median
  p <- x$prob_above_nonspatial
  if (!length(m) || !all(is.finite(m) & m >= 0 & is.finite(p) & p >= 0 & p <= 1)) {
    stop("Non-finite or invalid hotspot posterior summaries on the common grid.")
  }
  threshold <- unname(stats::quantile(m, 1 - rank_fraction, type = 7))
  top <- m >= threshold
  lower <- hotspot_mc_lower(p, nsim)
  list(threshold = threshold, top = top, lower = lower,
       strong = top & lower >= probability_cut)
}

# Give each edge-connected cluster an ID and keep isolated cells. A component's
# ID is ordered by its first raster cell, so output IDs are deterministic.
hotspot_regions <- function(template, grid_cells, keep) {
  id <- rep(NA_integer_, length(keep))
  if (!any(keep)) return(id)
  mask <- terra::rast(template)
  z <- rep(NA_integer_, terra::ncell(mask))
  z[grid_cells[keep]] <- 1L
  terra::values(mask) <- z
  clusters <- terra::patches(mask, directions = 4)
  tags <- terra::values(clusters, mat = FALSE)
  order_of_first_cell <- unique(tags[is.finite(tags)])
  id[keep] <- match(tags[grid_cells[keep]], order_of_first_cell)
  id
}

hotspot_area_table <- function(regions, reference_ids, core, xy, area_km2, label) {
  ids <- sort(unique(regions[!is.na(regions)]))
  template <- data.frame(type = character(), region_id = integer(),
                         reference_region_id = integer(), cells = integer(),
                         area_km2 = numeric(), common_core_cells = integer(),
                         common_core_area_km2 = numeric(), common_core_fraction = numeric(),
                         centroid_easting = numeric(), centroid_northing = numeric(),
                         decision = character())
  if (!length(ids)) return(template)
  out <- lapply(ids, function(id) {
    idx <- which(regions == id)
    n_core <- sum(core[idx])
    decision <- if (!n_core) "no common core" else if (n_core == length(idx)) {
      "all cells retained"
    } else "partial common core"
    parent <- unique(reference_ids[idx])
    stopifnot(length(parent) == 1L, !is.na(parent))
    data.frame(type = label, region_id = id, reference_region_id = parent,
               cells = length(idx), area_km2 = length(idx) * area_km2,
               common_core_cells = n_core, common_core_area_km2 = n_core * area_km2,
               common_core_fraction = n_core / length(idx),
               centroid_easting = mean(xy[idx, 1]), centroid_northing = mean(xy[idx, 2]),
               decision = decision)
  })
  do.call(rbind, out)
}

# cached_summaries is optional. Its named elements are produced by projecting
# fits made elsewhere in THIS run on the identical grid with the same baseline
# draws, nsim and spatial seed. Each element needs only median and
# prob_above_nonspatial. get_variant_summary(key) may retrieve them lazily
# from a per-run cache; missing keys return NULL. The reference may be passed
# separately. A failed fit or projector aborts the survey's final decision.
run_hotspot_stability <- function(model_dat, settings, family, pred_sf, final_fit_obj,
                                  nsim = 1000L, seed = 2024L, baseline_draws = NULL,
                                  reference_summary = NULL, cached_summaries = list(),
                                  get_variant_summary = NULL,
                                  rank_fraction = 0.1, probability_cut = 0.90) {
  family <- fit_family(family)
  if (length(nsim) != 1L || !is.finite(nsim) || nsim < 2 || nsim != floor(nsim) ||
      !is.finite(rank_fraction) || rank_fraction <= 0 || rank_fraction >= 1 ||
      !is.finite(probability_cut) || probability_cut <= 0 || probability_cut >= 1) {
    stop("Invalid simulation size or hotspot decision thresholds.")
  }
  rate <- sum(model_dat$wolf_events) / sum(model_dat$total_effort_days)
  catalog <- hotspot_variants(settings, rate)
  xy <- sf::st_coordinates(pred_sf)[, 1:2, drop = FALSE]
  n <- nrow(xy)
  if (!n || anyDuplicated(as.data.frame(xy))) stop("Need unique, nonempty prediction cells.")
  if (is.null(baseline_draws)) {
    baseline_draws <- hotspot_baseline_draws(model_dat, settings, family, nsim, seed + 10000L)
  }
  if (length(baseline_draws) != nsim || any(!is.finite(baseline_draws) | baseline_draws <= 0)) {
    stop("Invalid nonspatial comparator draws.")
  }

  ref <- NULL
  stats_rows <- list()
  top_count <- integer(n)
  strong_count <- integer(n)
  min_prob <- rep(1, n)
  for (nm in names(catalog$variants)) {
    v <- catalog$variants[[nm]]
    aliases <- catalog$aliases$scenario[catalog$aliases$unique_scenario == nm]
    provided <- intersect(aliases, names(cached_summaries))
    x <- if (nm == "reference") reference_summary else NULL
    if (is.null(x) && length(provided)) x <- cached_summaries[[provided[[1]]]]
    if (is.null(x) && !is.null(get_variant_summary)) {
      for (key in aliases) {
        x <- get_variant_summary(key)
        if (!is.null(x)) break
      }
    }
    if (is.null(x)) {
      f <- if (nm == "reference") final_fit_obj else {
        with_prior_variant(v, fit_diagnostic_model(model_dat, v$settings, family))
      }
      x <- joint_rate_map_summary(f$fit, f$spde_obj$mesh, xy, model_dat, v$settings,
                                  family, nsim = nsim, seed = seed,
                                  nonspatial_draws = baseline_draws,
                                  sample_batch = if (nm == "reference") 32L else hotspot_draw_batch(f$spde_obj$mesh))
      rm(f)
      gc(verbose = FALSE)
    }
    if (nrow(x) != n) stop("Hotspot projection grid size mismatch for ", nm)
    a <- hotspot_screen(x, nsim, rank_fraction, probability_cut)
    if (nm == "reference") ref <- list(top = a$top, strong = a$strong, median = x$median)
    min_prob <- pmin(min_prob, x$prob_above_nonspatial)
    top_count <- top_count + a$top
    strong_count <- strong_count + a$strong
    union <- sum(ref$top | a$top)
    strong_union <- sum(ref$strong | a$strong)
    rho <- if (length(unique(ref$median)) > 1 && length(unique(x$median)) > 1) {
      stats::cor(ref$median, x$median, method = "spearman")
    } else NA_real_
    stats_rows[[nm]] <- data.frame(
      unique_scenario = nm, grid_cells = n, rate_cut_per100 = a$threshold,
      top_cells = sum(a$top), strong_cells = sum(a$strong),
      top_jaccard_vs_reference = sum(ref$top & a$top) / union,
      strong_jaccard_vs_reference = if (strong_union) sum(ref$strong & a$strong) / strong_union else NA_real_,
      rate_spearman_vs_reference = rho, posterior_draws = nsim
    )
  }

  unique_stats <- do.call(rbind, unname(stats_rows))
  alias <- catalog$aliases
  scenario_table <- cbind(alias, unique_stats[match(alias$unique_scenario, unique_stats$unique_scenario),
                                               setdiff(names(unique_stats), "unique_scenario"), drop = FALSE])
  rownames(scenario_table) <- NULL
  total <- length(catalog$variants)
  core <- strong_count == total
  min_lower <- hotspot_mc_lower(min_prob, nsim)
  template <- terra::rast(data.frame(x = xy[, 1], y = xy[, 2], present = 1L),
                          type = "xyz", crs = sf::st_crs(pred_sf)$wkt)
  grid_cells <- terra::cellFromXY(template, xy)
  if (anyNA(grid_cells) || anyDuplicated(grid_cells)) stop("Prediction points do not share a regular grid.")
  ref_ids <- hotspot_regions(template, grid_cells, ref$top)
  core_ids <- hotspot_regions(template, grid_cells, core)
  area_km2 <- prod(terra::res(template)) / 1e6
  regions <- rbind(hotspot_area_table(ref_ids, ref_ids, core, xy, area_km2, "reference_top"),
                   hotspot_area_table(core_ids, ref_ids, core, xy, area_km2, "common_core"))
  layers <- data.frame(ref_top = as.integer(ref$top), ref_strong = as.integer(ref$strong),
                       top_fraction = top_count / total, strong_fraction = strong_count / total,
                       min_prob_gt_nonspatial = min_prob, min_prob_mc_lower = min_lower,
                       common_core = as.integer(core), reference_region = ref_ids,
                       common_core_region = core_ids)
  raster <- terra::rast(data.frame(x = xy[, 1], y = xy[, 2], layers),
                        type = "xyz", crs = sf::st_crs(pred_sf)$wkt)
  dest <- function(suffix) path_out(paste0(SURVEY_PREFIX, "_hotspot_", suffix))
  terra::writeRaster(raster, dest("stability.tif"), overwrite = TRUE,
                     wopt = list(gdal = "COMPRESS=DEFLATE"))
  readr::write_csv(scenario_table, dest("scenarios.csv"))
  readr::write_csv(regions, dest("regions.csv"))
  baseline <- c(mean = mean(baseline_draws),
                stats::quantile(baseline_draws, c(0.025, 0.5, 0.975), names = FALSE))
  writeLines(c(
    sprintf("Common grid: %d cells, %d distinct model specifications. Repeated settings count once.", n, total),
    sprintf("Region centroids are grid-cell-centre averages in EPSG:%s, in metres; each cell covers %.6f square km.", sf::st_crs(pred_sf)$epsg, area_km2),
    sprintf("For each fit the upper %.1f%% of grid-cell posterior median rates are candidates (ties at the cutoff included).", 100 * rank_fraction),
    "Baseline is a separately fitted full-survey intercept and observed-month model with the reference likelihood, reference priors and survey effort weights.",
    sprintf("Nonspatial rate per 100 camera-days: mean %.4f, median %.4f, 95%% credible interval %.4f to %.4f.", baseline[1], baseline[3], baseline[2], baseline[4]),
    "Probability is a descriptive product-of-posteriors comparison using independent draws from two models fitted to the same observations. Predictive skill is evaluated separately in held-out spatial blocks.",
    sprintf("Strong cells meet the rank criterion and the one-sided 95%% Wilson Monte Carlo lower bound on P(spatial rate > nonspatial rate) is at least %.3f.", probability_cut),
    sprintf("Draws per model: %d; approximate independent-draw MC standard error at the probability cutoff: %.4f. The bounds are pointwise.", nsim, sqrt(probability_cut * (1 - probability_cut) / nsim)),
    "Common core cells are strong in every distinct one-at-a-time prior or mesh variant and the reference. The stress tests do not form a full factorial design.",
    "Reference and common-core regions use four-neighbour connectivity. The region table reports the fraction of each reference region retained in the common core.",
    sprintf("Reference candidates: %d cells; common core: %d cells (%.3f square km) in %d regions.",
            sum(ref$top), sum(core), sum(core) * area_km2, length(unique(core_ids[!is.na(core_ids)]))),
    "Jaccard is the area of intersection divided by the area of union. A missing strong-set Jaccard means both sets are empty."
  ), dest("methods.txt"))
  invisible(list(scenarios = scenario_table, regions = regions, raster = raster))
}
