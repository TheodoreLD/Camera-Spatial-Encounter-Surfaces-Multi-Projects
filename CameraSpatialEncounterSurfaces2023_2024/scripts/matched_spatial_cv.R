# Paired spatial-block validation of the mapped model and its no-field baseline.
# The shared library supplies the data, model priors and likelihood helpers.

cv_top_weights <- function(x, k) {
  # Fractional membership preserves the top-k size without arbitrary tie breaks.
  cutoff <- sort(x, decreasing = TRUE)[k]
  as.numeric(x > cutoff) + (x == cutoff) * (k - sum(x > cutoff)) / sum(x == cutoff)
}

cv_top_quarter <- function(x) cv_top_weights(x, ceiling(length(x) / 4))

cv_nearest_training_distance <- function(locations, block) {
  # Distances in projected metres. Every camera in the held-out block is excluded.
  distances <- as.matrix(stats::dist(locations))
  distances[outer(block, block, "==")] <- Inf
  nearest <- matrixStats::rowMins(distances)
  if (any(!is.finite(nearest))) stop("A held-out camera has no valid training location.")
  nearest
}

cv_camera_error_scores <- function(cameras) {
  error <- abs(cameras$rate_pred - cameras$rate_obs)
  # Summarise the contribution of the three highest observed rates to squared
  # error within this scoring set. All cameras remain in the primary scores.
  top <- cv_top_weights(signif(cameras$rate_obs, 12), min(3L, nrow(cameras)))
  sse <- sum(error^2)
  scores <- c(mae_rate_per100 = mean(error),
              median_absolute_error_rate_per100 = median(error),
              rate_sse_share_top3_observed = if (sse > 0) sum(top * error^2) / sse else 0)
  # Archived camera predictions can be scored without their training coordinates.
  if (is.null(cameras$nearest_training_m)) return(scores)
  c(scores, median_nearest_training_distance_m = median(cameras$nearest_training_m),
    min_nearest_training_distance_m = min(cameras$nearest_training_m))
}

cv_rank_scores <- function(cameras) {
  # Only cameras predicted by the same fit form a ranking. The pooled scores
  # combine fold statistics, so differences between training intercepts have no vote.
  per_fold <- lapply(split(cameras, cameras$fold), function(cam) {
    observed <- signif(cam$rate_obs, 12)
    predicted <- signif(cam$rate_pred, 12)
    rank_cor <- if (length(unique(observed)) > 1L && length(unique(predicted)) > 1L) {
      cor(observed, predicted, method = "spearman")
    } else NA_real_
    top_obs <- cv_top_quarter(observed)
    top_pred <- cv_top_quarter(predicted)
    pair <- if (nrow(cam) >= 2L) utils::combn(seq_len(nrow(cam)), 2L) else matrix(integer(), 2L, 0L)
    delta_obs <- sign(observed[pair[1L, ]] - observed[pair[2L, ]])
    delta_pred <- sign(predicted[pair[1L, ]] - predicted[pair[2L, ]])
    comparable <- delta_obs != 0
    concordant <- (1 + delta_obs[comparable] * delta_pred[comparable]) / 2
    data.frame(n = nrow(cam), rho = rank_cor, top_k = sum(top_pred),
               hits = sum(top_pred * top_obs), chance_hits = sum(top_pred) * mean(top_obs),
               pairs = sum(comparable), concordant = sum(concordant))
  })
  d <- do.call(rbind, per_fold)
  ok <- is.finite(d$rho)
  c(spearman_rate = if (any(ok)) weighted.mean(d$rho[ok], d$n[ok]) else NA_real_,
    top_quarter_precision = sum(d$hits) / sum(d$top_k),
    top_quarter_chance_precision = sum(d$chance_hits) / sum(d$top_k),
    within_fold_concordance = if (sum(d$pairs)) sum(d$concordant) / sum(d$pairs) else NA_real_)
}

cv_scores <- function(rows, cameras) {
  rmse <- function(x) sqrt(mean(x^2))
  interval_score <- function(d) {
    mean((d$hi90 - d$lo90) + 20 * (pmax(d$lo90 - d$y, 0) + pmax(d$y - d$hi90, 0)))
  }
  score <- function(d) c(rmse_count = rmse(d$y - d$Ey),
                         rmse_rate_per100 = rmse(d$rate_obs - d$rate_pred),
                         coverage_90 = mean(d$covered_90),
                         mean_interval_width_90_count = mean(d$hi90 - d$lo90),
                         mean_interval_score_90_count = interval_score(d))
  row_scores <- c(mean_log_predictive_density = mean(rows$lpd), score(rows),
                  min_predictive_density_effective_draws = min(rows$lpd_ess),
                  n_predictive_density_ess_below_10 = sum(rows$lpd_ess < 10))
  camera_scores <- c(score(cameras), cv_rank_scores(cameras), cv_camera_error_scores(cameras),
                     mean_joint_log_predictive_density = mean(cameras$joint_lpd),
                     min_joint_predictive_density_effective_draws = min(cameras$lpd_ess),
                     n_joint_predictive_density_ess_below_10 = sum(cameras$lpd_ess < 10))
  data.frame(level = rep(c("model_row", "camera"), c(length(row_scores), length(camera_scores))),
             metric = c(names(row_scores), names(camera_scores)), value = unname(c(row_scores, camera_scores)))
}

cv_logpmf <- function(y, mu, p, family, size) {
  # Score in log space. Extremely unlikely counts can underflow on the probability scale.
  base <- if (is_nb(family)) dnbinom(y, mu = mu, size = size, log = TRUE) else dpois(y, mu, log = TRUE)
  if (!is_zi(family) || p == 0) return(base)
  weighted <- log1p(-p) + base
  at_zero <- y == 0
  if (any(at_zero)) {
    a <- log(p)
    b <- weighted[at_zero]
    weighted[at_zero] <- pmax(a, b) + log1p(exp(-abs(a - b)))
  }
  weighted
}

cv_density_ess <- function(loglik) {
  # Kish effective draw count of the predictive-density integrand. Near one
  # means a single draw dominates the Monte Carlo score, even when it is finite.
  weights <- exp(loglik - matrixStats::rowMaxs(loglik))
  rowSums(weights)^2 / rowSums(weights^2)
}

cv_training_mesh <- function(train_locations, row_locations, settings) {
  # Only training cameras seed either mesh. Held-out coordinates determine
  # geometry coverage if the pre-specified coarse boundary proves too small.
  build <- function(stg) {
    field <- build_spatial(train_locations, stg)
    A <- INLA::inla.spde.make.A(field$mesh, loc = row_locations)
    supported <- all(is.finite(A@x)) && all(A@x >= -1e-8) &&
      all(abs(Matrix::rowSums(A) - 1) <= 1e-6)
    list(field = field, A = A, supported = supported,
         outer_offset_m = stg$mesh_offset[2L])
  }
  result <- build(settings)
  result$expanded <- FALSE
  if (result$supported) return(result)

  # The furthest target's distance to its nearest training camera bounds its
  # distance to the training hull. Preserve the inner edge/offset and add a
  # buffer of coarse triangles before the new outer boundary.
  xy <- unique(row_locations)
  nearest <- vapply(seq_len(nrow(xy)), function(i) {
    sqrt(min((train_locations[, 1L] - xy[i, 1L])^2 +
             (train_locations[, 2L] - xy[i, 2L])^2))
  }, numeric(1L))
  settings$mesh_offset[2L] <- max(2 * result$outer_offset_m,
                                   2 * max(nearest) + 2 * max(settings$mesh_max_edge))
  rm(result)
  result <- build(settings)
  result$expanded <- TRUE
  if (!result$supported) {
    stop("Expanded training mesh still does not cover every fold location. Outer offset: ",
         result$outer_offset_m, " m. No held-out rows were dropped.")
  }
  cat(sprintf("Expanded training mesh outer offset to %.0f m for held-out coverage.\n",
              result$outer_offset_m))
  result
}

# INLA 25.10.19 preopt reconstructs all generated predictors before selecting
# held-out rows. Form their exact projection once, then request only the latent
# components with nonzero weights. Unrecognized layouts use INLA's normal path.
cv_predictor_plan <- function(fit, selection) {
  cfg <- fit$misc$configs
  tag <- names(selection)
  if (!identical(as.character(utils::packageVersion("INLA")), "25.10.19") ||
      !isTRUE(cfg$.preopt) || length(selection) != 1L || length(tag) != 1L ||
      !tag %in% c("APredictor", "Predictor")) return(NULL)
  ids <- selection[[1L]]
  if (!is.numeric(ids) || !length(ids) || any(!is.finite(ids)) ||
      any(ids < 1 | ids != floor(ids)) || anyDuplicated(ids)) return(NULL)

  ct <- cfg$contents
  if (length(dim(cfg$A)) != 2L || length(dim(cfg$pA)) != 2L ||
      ncol(cfg$pA) != nrow(cfg$A) || !length(ct$tag) || anyDuplicated(ct$tag) ||
      !identical(as.numeric(ct$start), c(1, 1 + head(cumsum(ct$length), -1L)))) return(NULL)
  prefix <- c(if (nrow(cfg$pA)) "APredictor", "Predictor")
  leading <- seq_along(prefix)
  lengths <- c(if (nrow(cfg$pA)) nrow(cfg$pA), nrow(cfg$A))
  if (!identical(ct$tag[leading], prefix) ||
      !identical(as.numeric(ct$length[leading]), as.numeric(lengths)) ||
      !tag %in% prefix || max(ids) > ct$length[match(tag, ct$tag)] ||
      !length(cfg$offsets) || !length(cfg$offsets) %in% c(1, sum(lengths))) return(NULL)
  ids <- sort(as.integer(ids))
  H <- if (tag == "APredictor") cfg$pA[ids, , drop = FALSE] %*% cfg$A else cfg$A[ids, , drop = FALSE]
  keep <- which(Matrix::colSums(abs(H)) > 0)
  first <- ct$start[match(tag, ct$tag)]
  offsets <- if (length(cfg$offsets) == 1L) cfg$offsets else cfg$offsets[first + ids - 1L]
  if (!length(keep) || any(!is.finite(offsets))) return(NULL)

  # This is INLA's own recursive preopt sampler layout: drop generated
  # predictor blocks and renumber the remaining conditional latent vector.
  ct$tag <- ct$tag[-leading]
  ct$start <- ct$start[-leading] - sum(lengths)
  ct$length <- ct$length[-leading]
  if (!length(ct$tag) || sum(ct$length) != ncol(H) || ct$start[1L] != 1L) return(NULL)
  block <- findInterval(keep, ct$start)
  local <- as.integer(keep - ct$start[block] + 1L)
  cfg$.preopt <- FALSE
  cfg$contents <- ct
  stripped_fit <- structure(list(mlik = fit$mlik, summary.hyperpar = fit$summary.hyperpar,
    internal.summary.hyperpar = fit$internal.summary.hyperpar,
    misc = list(from.theta = fit$misc$from.theta, to.theta = fit$misc$to.theta, configs = cfg)),
    class = "inla")
  list(fit = stripped_fit, selection = split(local, ct$tag[block]),
       labels = paste0(ct$tag[block], ":", local), H = H[, keep, drop = FALSE],
       offsets = offsets, predictors = paste0(tag, ":", ids))
}

cv_predictor_reader <- function(fit, nsim, seed, selection, sample_batch = 32L) {
  native_reader <- function() joint_rate_batch_reader(fit, nsim, seed, selection, sample_batch)
  plan <- tryCatch(cv_predictor_plan(fit, selection), error = function(e) NULL)
  if (is.null(plan)) return(native_reader())
  read_latent <- joint_rate_batch_reader(plan$fit, nsim, seed, plan$selection, sample_batch)
  completed <- 0L
  native <- NULL
  function() {
    if (!is.null(native)) return(native())
    result <- tryCatch({
      batch <- read_latent()
      if (is.null(batch)) return(NULL)
      pos <- match(plan$labels, rownames(batch$samples[[1L]]$latent))
      if (anyNA(pos)) stop("Missing latent component in held-out projection.")
      latent <- vapply(batch$samples, function(s) as.numeric(s$latent[pos, 1L]), numeric(length(pos)))
      dim(latent) <- c(length(pos), length(batch$samples))
      values <- as.matrix(plan$H %*% latent) + plan$offsets
      for (i in seq_along(batch$samples)) {
        batch$samples[[i]]$latent <- matrix(values[, i], ncol = 1L,
                                            dimnames = list(plan$predictors, NULL))
      }
      batch
    }, error = function(e) {
      warning("Using the native INLA predictor sampler: ", conditionMessage(e), call. = FALSE)
      native <<- native_reader()
      # Replay identical configuration assignments and seeds up to this batch.
      for (i in seq_len(completed)) native()
      native()
    })
    completed <<- completed + 1L
    result
  }
}

# Select upper-decile cells on the training cameras' buffered footprint. Held-out
# responses and coordinates enter only after the training map and cutoff are fixed.
cv_training_hotspot <- function(fit, field, train_locations, train_dat, test_sites,
                                settings, family, nsim, seed, design_months) {
  train_sf <- sf::st_as_sf(as.data.frame(train_locations), coords = 1:2, crs = EPSG_UTM)
  grid <- prediction_grid(train_sf, settings)
  xy <- sf::st_coordinates(grid)[, 1:2, drop = FALSE]
  settings$design_months <- design_months
  map <- joint_rate_map_summary(fit, field$mesh, xy, train_dat, settings, family, nsim = nsim,
                                seed = seed, sample_batch = hotspot_draw_batch(field$mesh))
  cutoff <- unname(quantile(map$median, 0.9, type = 7))
  mask <- terra::rast(data.frame(x = xy[, 1], y = xy[, 2], high = as.integer(map$median >= cutoff)),
                      type = "xyz", crs = sf::st_crs(grid)$wkt)
  test_xy <- sf::st_coordinates(camera_to_utm(test_sites))
  cell <- terra::cellFromXY(mask, test_xy)
  selected <- terra::values(mask, mat = FALSE)[cell]
  data.frame(plotID = as.character(test_sites$plotID), training_hotspot = as.logical(selected))
}

cv_hotspot_validation <- function(spatial, baseline) {
  j <- match(spatial$plotID, baseline$plotID)
  if (anyNA(j) || any(spatial$fold != baseline$fold[j])) stop("Unmatched hotspot-validation cameras.")
  spatial$baseline_expected <- baseline$Ey[j]
  pieces <- lapply(split(spatial, spatial$fold), function(cam) {
    hot <- which(cam$training_hotspot)
    bg <- which(!cam$training_hotspot)
    tab <- data.frame(fold = as.character(cam$fold[1L]), n_heldout_cameras = nrow(cam),
                      n_in_training_domain = length(hot) + length(bg),
                      n_in_training_hotspot = length(hot), n_in_training_background = length(bg),
                      hotspot_events = sum(cam$y[hot]), hotspot_effort_days = sum(cam$effort_days[hot]),
                      background_events = sum(cam$y[bg]), background_effort_days = sum(cam$effort_days[bg]),
                      hotspot_nonspatial_predicted = sum(cam$baseline_expected[hot]),
                      background_nonspatial_predicted = sum(cam$baseline_expected[bg]))
    tab
  })
  folds <- do.call(rbind, pieces)
  total <- data.frame(fold = "pooled", as.list(colSums(folds[, -1L, drop = FALSE])))
  result <- rbind(folds, total)
  rate <- function(events, effort) ifelse(effort > 0, 100 * events / effort, NA_real_)
  result$hotspot_rate_per100 <- rate(result$hotspot_events, result$hotspot_effort_days)
  result$background_rate_per100 <- rate(result$background_events, result$background_effort_days)
  result
}

cv_fit_fold <- function(dat, test, fixed, fixed_prior, family, spatial, train_locations,
                        row_locations, settings, nsim, seed) {
  y <- dat$wolf_events
  effort <- dat$total_effort_days
  observed <- y
  observed[test] <- NA_integer_
  X <- as.data.frame(dat[, fixed, drop = FALSE])
  formula_terms <- fixed
  if (spatial) {
    projected <- cv_training_mesh(train_locations, row_locations, settings)
    field <- projected$field
    A <- projected$A
    stack <- INLA::inla.stack(data = list(y = observed, e = effort), tag = "cv",
                              A = list(A, 1),
                              effects = list(spatial = field$s_index, fixed = X))
    inla_data <- INLA::inla.stack.data(stack)
    formula_terms <- c(fixed, "f(spatial, model = field$spde)")
    predictor <- list(A = INLA::inla.stack.A(stack), compute = TRUE, link = 1)
    pred_index <- INLA::inla.stack.index(stack, "cv")$data[test]
  } else {
    inla_data <- c(list(y = observed, e = effort), as.list(X))
    predictor <- list(compute = TRUE, link = 1)
  }
  formula <- reformulate(formula_terms, response = "y", intercept = FALSE)
  fit <- INLA::inla(formula, family = family, data = inla_data, E = inla_data$e,
                    control.predictor = predictor, control.compute = list(config = TRUE),
                    control.fixed = fixed_prior, control.family = make_control_family(family),
                    num.threads = "1:1", verbose = FALSE)

  if (spatial) {
    tags <- fit$misc$configs$contents$tag
    tag <- if ("APredictor" %in% tags) "APredictor" else "Predictor"
    selection <- setNames(list(pred_index), tag)
  } else {
    selection <- setNames(as.list(rep(1L, length(fixed))), fixed)
  }

  ntest <- length(test)
  means <- sim <- loglik <- matrix(NA_real_, ntest, nsim)
  fixed_test <- as.matrix(X[test, , drop = FALSE])
  # Preserve joint latent and hyperparameter draws across rows of each camera.
  restore_rng <- joint_rate_local_seed(seed + 1L)
  on.exit(restore_rng(), add = TRUE)
  read_batch <- if (spatial) cv_predictor_reader(fit, nsim, seed, selection, sample_batch = 32L) else
    joint_rate_batch_reader(fit, nsim, seed, selection, sample_batch = 32L)
  repeat {
    block <- read_batch()
    if (is.null(block)) break
    draws <- block$samples
    j <- block$ids
    labels <- rownames(draws[[1]]$latent)
    if (spatial) {
      take <- match(pred_index, as.integer(sub("^[^:]+:", "", labels)))
    } else {
      take <- match(fixed, sub(":[0-9]+$", "", labels))
    }
    if (anyNA(take)) stop("Unable to match sampled predictors to held-out rows.")
    # The reader returns natural-scale hyperparameters paired with this LP.
    # A missing parameter would change the forecast distribution, so fail here.
    p <- extract_pi_samples(fit, draws, family)
    size <- extract_size_samples(fit, draws, family)
    for (b in seq_along(draws)) {
      v <- as.numeric(draws[[b]]$latent[take, 1])
      eta <- if (spatial) v else drop(fixed_test %*% v)
      mu <- effort[test] * exp(eta)
      means[, j[b]] <- fam_mean(mu, p[b], family, size[b])
      sim[, j[b]] <- fam_sim(mu, p[b], family, size[b])
      loglik[, j[b]] <- cv_logpmf(y[test], mu, p[b], family, size[b])
    }
  }
  if (any(!is.finite(means)) || any(!is.finite(sim)) || any(!is.finite(loglik))) {
    stop("Non-finite held-out predictions in matched cross-validation.")
  }
  summarize <- function(y, effort, means, sim) {
    lo <- apply(sim, 1, quantile, probs = 0.05, type = 1, names = FALSE)
    hi <- apply(sim, 1, quantile, probs = 0.95, type = 1, names = FALSE)
    # Median of the latent expected count at the held-out exposure.
    Ey <- matrixStats::rowMedians(means)
    data.frame(y = y, Ey = Ey, effort_days = effort, rate_obs = 100 * y / effort,
               rate_pred = 100 * Ey / effort, lo90 = lo, hi90 = hi,
               covered_90 = y >= lo & y <= hi)
  }
  ids <- dat$plotID[test]
  rows <- cbind(data.frame(plotID = ids, deploymentID = dat$deploymentID[test], month = dat$month[test]),
                summarize(y[test], effort[test], means, sim),
                lpd = apply(loglik, 1, log_mean_exp), lpd_ess = cv_density_ess(loglik))
  summed <- rowsum(cbind(y[test], effort[test]), ids)
  joint_loglik <- rowsum(loglik, ids)
  cameras <- cbind(data.frame(plotID = rownames(summed)),
                   summarize(summed[, 1], summed[, 2], rowsum(means, ids), rowsum(sim, ids)),
                   joint_lpd = apply(joint_loglik, 1, log_mean_exp),
                   lpd_ess = cv_density_ess(joint_loglik))
  if (spatial) {
    # Only coordinates and identifiers are used to locate held-out cameras.
    test_sites <- dat[test, ] %>% group_by(plotID) %>%
      summarise(longitude = mean(longitude), latitude = mean(latitude), .groups = "drop")
    membership <- cv_training_hotspot(fit, field, train_locations, dat[-test, ], test_sites,
                                       settings, family, nsim, seed + 2L, sort(unique(dat$month)))
    idx <- match(cameras$plotID, membership$plotID)
    if (anyNA(idx)) stop("Missing training-map classification for a held-out camera.")
    cameras$training_hotspot <- membership$training_hotspot[idx]
  }
  list(row = rows, camera = cameras,
       mesh_outer_offset_m = if (spatial) projected$outer_offset_m else NA_real_,
       mesh_expanded = if (spatial) projected$expanded else NA)
}

matched_spatial_block_cv <- function(model_dat, settings, family, K = CV_K,
                                     nsim = CV_NSIM, seed = 1729L) {
  if (nsim < 2L) stop("Spatial cross-validation requires at least two posterior draws.")
  dat <- model_dat
  dat$intercept <- 1
  fixed <- fixed_effect_terms(dat)
  sites <- camera_summary_from_model(dat)
  locations <- sf::st_coordinates(camera_to_utm(sites))
  row_locations <- sf::st_coordinates(sf::st_transform(
    sf::st_as_sf(dat, coords = c("longitude", "latitude"), crs = 4326), EPSG_UTM))
  K <- min(K, nrow(sites) - 1L)
  if (K < 2L) stop("Spatial cross-validation requires at least three cameras.")
  standardized <- scale(locations)
  standardized <- standardized[, apply(is.finite(standardized), 2, all), drop = FALSE]
  if (!ncol(standardized) || nrow(unique(standardized)) < K) {
    stop("Too few distinct camera coordinates to assign the requested spatial folds.")
  }
  restore_rng <- joint_rate_local_seed(seed)
  on.exit(restore_rng(), add = TRUE)
  block <- kmeans(standardized, centers = K, nstart = 20)$cluster
  nearest <- cv_nearest_training_distance(locations, block)
  row_block <- block[match(dat$plotID, sites$plotID)]
  if (anyNA(row_block)) stop("Camera missing from spatial fold assignments.")

  # The no-field model keeps the likelihood, exposure and calendar terms of the map.
  models <- c("spatial", "nonspatial")
  results <- setNames(vector("list", length(models)), models)
  for (f in seq_len(K)) {
    test <- which(row_block == f)
    n_train <- sum(dat$wolf_events[-test])
    effort_train <- sum(dat$total_effort_days[-test])
    prior <- make_control_fixed(fixed)
    # A half-event continuity correction is needed only for a zero-event training fold.
    prior$mean$intercept <- log((if (n_train > 0) n_train else 0.5) / effort_train)
    for (m in seq_along(models)) {
      model <- models[m]
      cat(sprintf("[%s] spatial block %d/%d: %s\n", SURVEY_PREFIX, f, K, model))
      fold <- cv_fit_fold(dat, test, fixed, prior, family, model == "spatial",
                          locations[block != f, , drop = FALSE], row_locations,
                          settings, nsim, seed + 100000L * f + 10000L * m)
      fold$row$fold <- fold$camera$fold <- f
      results[[model]][[f]] <- fold
      gc(verbose = FALSE)
    }
  }

  scores <- list()
  for (model in models) {
    folds <- results[[model]]
    rows <- do.call(rbind, lapply(folds, "[[", "row"))
    cameras <- do.call(rbind, lapply(folds, "[[", "camera"))
    cameras$nearest_training_m <- nearest[match(cameras$plotID, sites$plotID)]
    scores[[model]] <- do.call(rbind, lapply(c(0L, seq_len(K)), function(f) {
      pick <- function(tab) if (f == 0L) tab else tab[tab$fold == f, , drop = FALSE]
      r <- pick(rows)
      cam <- pick(cameras)
      data.frame(model = model, fold = if (f == 0L) "pooled" else as.character(f),
                 n_rows = nrow(r), n_cameras = nrow(cam),
                 mesh_outer_offset_m = if (f) folds[[f]]$mesh_outer_offset_m else NA_real_,
                 mesh_expanded = if (f) folds[[f]]$mesh_expanded else NA,
                 cv_scores(r, cam))
    }))
    results[[model]] <- list(row = rows, camera = cameras)
  }
  scores <- do.call(rbind, scores)
  out <- function(x, suffix) {
    readr::write_csv(x, path_out(paste0(SURVEY_PREFIX, "_", suffix, ".csv")))
  }
  out(scores, "matched_spatial_block_cv_scores")
  hotspot_validation <- cv_hotspot_validation(results$spatial$camera, results$nonspatial$camera)
  out(hotspot_validation, "training_hotspot_validation")
  # Retain the published schema for the three original spatial CV products.
  spatial <- results$spatial
  spatial$row <- spatial$row[, c("fold", "plotID", "deploymentID", "month", "y", "Ey",
                                 "effort_days", "rate_obs", "rate_pred", "lpd",
                                 "lo90", "hi90", "covered_90")]
  spatial$camera <- spatial$camera[, c("fold", "plotID", "y", "Ey", "effort_days",
                                       "rate_obs", "rate_pred", "lo90", "hi90", "covered_90")]
  keep <- scores$model == "spatial" & scores$fold == "pooled" &
    scores$metric %in% c("mean_log_predictive_density", "rmse_count", "rmse_rate_per100", "coverage_90")
  spatial$summ <- scores[keep, c("level", "metric", "value")]
  out(spatial$row, "final_spatial_block_cv_rows")
  out(spatial$camera, "final_spatial_block_cv_camera")
  out(spatial$summ, "final_spatial_block_cv_summary")
  spatial$paired_camera_rates <- cv_pair_camera_rates(results$spatial$camera, results$nonspatial$camera)
  spatial$training_hotspot_validation <- hotspot_validation
  spatial$matched_scores <- scores
  spatial
}

# Private paired predictions stay in memory. Curated region tables contain counts only.
cv_pair_camera_rates <- function(spatial_camera, nonspatial_camera) {
  required <- c("plotID", "fold", "y", "effort_days", "rate_obs", "rate_pred")
  valid <- function(x) {
    is.data.frame(x) && all(required %in% names(x)) && nrow(x) > 0L &&
      !anyNA(x$plotID) && all(nzchar(as.character(x$plotID))) && !anyDuplicated(x$plotID) &&
      is.numeric(x$fold) && all(is.finite(x$fold) & x$fold >= 1 & x$fold == floor(x$fold)) &&
      all(vapply(x[c("y", "effort_days", "rate_obs", "rate_pred")], is.numeric, logical(1))) &&
      all(is.finite(x$y) & x$y >= 0 & x$y == floor(x$y)) && all(is.finite(x$effort_days) & x$effort_days > 0) &&
      all(is.finite(x$rate_obs) & x$rate_obs >= 0 & is.finite(x$rate_pred) & x$rate_pred >= 0) &&
      isTRUE(all.equal(x$rate_obs, 100 * x$y / x$effort_days, tolerance = 1e-10, check.attributes = FALSE))
  }
  if (!valid(spatial_camera) || !valid(nonspatial_camera)) {
    stop("Each model needs one valid out-of-fold prediction per camera, with its held-out fold, events and effort.")
  }
  s <- spatial_camera[, required]
  baseline <- nonspatial_camera[, required]
  s$plotID <- as.character(s$plotID)
  baseline$plotID <- as.character(baseline$plotID)
  if (!setequal(s$plotID, baseline$plotID)) stop("Spatial and nonspatial cameras differ.")
  baseline <- baseline[match(s$plotID, baseline$plotID), ]
  if (any(s$fold != baseline$fold) || any(s$y != baseline$y) ||
      !isTRUE(all.equal(s$effort_days, baseline$effort_days, tolerance = 1e-10, check.attributes = FALSE))) {
    stop("Held-out fold, observed outcome or effort differs between paired predictions.")
  }
  names(s)[names(s) == "rate_pred"] <- "rate_pred_spatial"
  s$rate_pred_nonspatial <- baseline$rate_pred
  rownames(s) <- NULL
  s
}

annotate_hotspot_camera_support <- function(regions_csv, stability_tif, model_dat = NULL,
                                            paired_camera_rates = NULL) {
  regions <- as.data.frame(readr::read_csv(regions_csv, show_col_types = FALSE))
  if (!all(c("type", "region_id", "cells") %in% names(regions)) || anyNA(regions$type) ||
      any(!regions$type %in% c("reference_top", "common_core")) ||
      anyDuplicated(regions[c("type", "region_id")])) stop("Invalid region table.")
  mask <- terra::rast(stability_tif)
  if (!all(c("common_core", "common_core_region") %in% names(mask))) stop("Missing common-core mask or IDs.")
  mask <- mask[[c("common_core", "common_core_region")]]
  if (!identical(as.integer(terra::crs(mask, describe = TRUE)$code), as.integer(EPSG_UTM))) {
    stop("Hotspot raster CRS differs from camera model CRS.")
  }
  z <- terra::values(mask, mat = TRUE)
  inside <- is.finite(z[, 1L]) & z[, 1L] == 1
  if (any(is.finite(z[, 1L]) & !z[, 1L] %in% 0:1) ||
      !identical(is.finite(z[, 2L]), inside)) stop("Core masks and region IDs disagree.")
  core <- which(regions$type == "common_core")
  ids <- regions$region_id[core]
  cells <- z[inside, 2L]
  if (any(!is.finite(ids) | ids <= 0 | ids != floor(ids)) || !setequal(ids, unique(cells)) ||
      any(tabulate(match(cells, ids), nbins = length(ids)) != regions$cells[core])) {
    stop("Common-core IDs or areas differ between the region table and raster.")
  }
  columns <- c("heldout_cameras", "spatial_lower_abs_rate_error", "nonspatial_lower_abs_rate_error",
               "tied_abs_rate_error")
  for (name in columns) regions[[name]] <- rep(NA_integer_, nrow(regions))
  if (length(core)) {
    if (is.null(model_dat) || !nrow(model_dat) || is.null(paired_camera_rates) || !nrow(paired_camera_rates)) {
      stop("A survey with a common core requires held-out camera pairs and model data.")
    }
    # Revalidate incoming pairs, including records assembled from private fold caches.
    cv <- as.data.frame(paired_camera_rates)
    spatial <- baseline <- cv
    spatial$rate_pred <- cv$rate_pred_spatial
    baseline$rate_pred <- cv$rate_pred_nonspatial
    cv <- cv_pair_camera_rates(spatial, baseline)
    sites <- camera_summary_from_model(model_dat)
    if (anyNA(model_dat$plotID) || !setequal(as.character(model_dat$plotID), cv$plotID) ||
        anyDuplicated(sites$plotID) || !setequal(as.character(sites$plotID), cv$plotID)) {
      stop("Every modeled camera must have exactly one matched held-out record.")
    }
    sites <- sites[match(cv$plotID, as.character(sites$plotID)), ]
    if (any(sites$wolf_events != cv$y) || !isTRUE(all.equal(as.numeric(sites$total_effort_days),
        as.numeric(cv$effort_days), tolerance = 1e-10))) stop("Paired exposures or events differ from the survey.")
    xy <- sf::st_coordinates(camera_to_utm(sites))
    index <- terra::cellFromXY(mask, xy)
    if (anyNA(index) || any(!is.finite(z[index, 1L]))) stop("Camera outside the surveyed raster support.")
    group <- match(z[index, 2L], ids)
    spatial_error <- abs(cv$rate_pred_spatial - cv$rate_obs)
    baseline_error <- abs(cv$rate_pred_nonspatial - cv$rate_obs)
    tolerance <- 8 * .Machine$double.eps * pmax(1, spatial_error, baseline_error)
    tie <- abs(spatial_error - baseline_error) <= tolerance
    count <- function(which_cameras) tabulate(group[which_cameras], nbins = length(ids))
    regions$heldout_cameras[core] <- count(rep(TRUE, nrow(cv)))
    regions$spatial_lower_abs_rate_error[core] <- count(!tie & spatial_error < baseline_error)
    regions$nonspatial_lower_abs_rate_error[core] <- count(!tie & baseline_error < spatial_error)
    regions$tied_abs_rate_error[core] <- count(tie)
    stopifnot(all(regions$heldout_cameras[core] == rowSums(regions[core, columns[-1L], drop = FALSE])))
  }
  # Stage in the same directory so a validation or write failure leaves the prior table intact.
  stage <- tempfile(tmpdir = dirname(regions_csv), fileext = ".csv")
  on.exit(unlink(stage), add = TRUE)
  readr::write_csv(regions, stage)
  if (!file.rename(stage, regions_csv)) stop("Could not replace the region table with its checked counts.")
  invisible(regions)
}
