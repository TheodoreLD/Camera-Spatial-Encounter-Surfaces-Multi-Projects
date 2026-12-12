#!/usr/bin/env Rscript
# Run with Rscript tests/test_joint_maps.R. Uses one small fitted mesh and no survey files.
library(INLA)
suppressPackageStartupMessages(library(dplyr))
inla.setOption(num.threads = "1:1")
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
root <- dirname(dirname(normalizePath(script_path)))
source(file.path(root, "scripts", "joint_rate_maps.R"))
source(file.path(root, "scripts", "matched_spatial_cv.R"))
source(file.path(root, "scripts", "hotspot_stability.R"))
# Load the actual diagnostic helpers without starting the survey analysis.
needed <- c("mesh_settings_variants", "write_month_coefficients", "temporal_month_terms", "month_from_term",
            "camera_residual_diagnostics", "month_term_name", "sample_diagnostic_predictors", "predictor_rows_in_sample", "extract_eta_matrix")
for (expr in parse(file.path(root, "scripts", "wolf_encounter_surface_lib.R"))) {
  if (is.call(expr) && identical(expr[[1L]], as.name("<-")) &&
      is.symbol(expr[[2L]]) && as.character(expr[[2L]]) %in% needed) eval(expr)
}
check_equal <- function(actual, expected) {
  stopifnot(isTRUE(all.equal(unname(actual), unname(expected), tolerance = 1e-8)))
}

# Fit an exposure-offset ZINB model. Empirical-Bayes integration keeps this
# index/projector check fast; known joint draws below exercise ZI variability.
xy <- as.matrix(expand.grid(x = 0:3, y = 0:2))
sites <- rep(seq_len(nrow(xy)), 2L)
d <- data.frame(month = rep(c("2023-07", "2023-08"), each = nrow(xy)),
                total_effort_days = rep(c(10, 30), each = nrow(xy)), intercept = 1)
d$month_2023_07 <- as.integer(d$month == "2023-07")
set.seed(818L)
d$y <- rpois(nrow(d), d$total_effort_days * exp(-2 + xy[sites, 1] / 5 + d$month_2023_07 / 3))
mesh <- fmesher::fm_mesh_2d_inla(loc = xy, max.edge = c(1.6, 3), offset = c(1, 2))
spde <- inla.spde2.pcmatern(mesh, prior.range = c(1, 0.5), prior.sigma = c(1, 0.05))
A <- inla.spde.make.A(mesh, loc = xy[sites, ])
stack <- inla.stack(tag = "obs", data = list(y = d$y, e = d$total_effort_days), A = list(A, 1),
                    effects = list(spatial = inla.spde.make.index("spatial", spde$n.spde),
                                   fixed = d[c("intercept", "month_2023_07")]))
fit <- inla(y ~ 0 + intercept + month_2023_07 + f(spatial, model = spde),
            data = inla.stack.data(stack), E = e, family = "zeroinflatednbinomial1",
            control.predictor = list(A = inla.stack.A(stack), compute = TRUE),
            control.compute = list(config = TRUE), control.inla = list(int.strategy = "eb"))

# Selected observation predictors must match full joint draws reconstructed
# through the observation projector. Include one row to check matrix orientation.
nsim <- 8L
sampled <- vector("list", nsim)
joint_rate_sample_batches(fit, nsim, 973L, callback = function(samples, draw_ids) {
  sampled[draw_ids] <<- samples
})
field_names <- paste0("spatial:", seq_len(mesh$n))
eta <- vapply(sampled, function(s) {
  v <- s$latent[, 1L]
  as.numeric(A %*% v[field_names]) + v["intercept:1"] + d$month_2023_07 * v["month_2023_07:1"]
}, numeric(nrow(d)))
obs <- inla.stack.index(stack, "obs")$data
diagnostic <- sample_diagnostic_predictors(list(fit = fit, obs_index = obs, spde_obj = list(mesh = mesh)), nsim)
check_equal(extract_eta_matrix(diagnostic, obs), eta)
check_equal(extract_eta_matrix(diagnostic, obs[2L]), eta[2L, , drop = FALSE])

# The held-out projection must preserve the native sample order, named
# predictors and natural-scale size/zero probability for the same seeds.
with_offsets <- fit
cfg <- with_offsets$misc$configs
if (isTRUE(cfg$.preopt)) {
  with_offsets$misc$configs$offsets <- seq(-0.2, 0.4, length.out = length(cfg$offsets))
}
selection <- list(APredictor = c(obs[5L], obs[1L]))
if (isTRUE(cfg$.preopt) && as.character(packageVersion("INLA")) == "25.10.19") {
  stopifnot(!is.null(cv_predictor_plan(with_offsets, selection)))
}
cv_fast <- cv_predictor_reader(with_offsets, nsim, 611L, selection, sample_batch = 4L)
cv_native <- joint_rate_batch_reader(with_offsets, nsim, 611L, selection, sample_batch = 4L)
repeat {
  candidate <- cv_fast()
  original <- cv_native()
  if (is.null(original)) {
    stopifnot(is.null(candidate))
    break
  }
  stopifnot(identical(candidate$ids, original$ids))
  for (j in seq_along(original$samples)) {
    a <- candidate$samples[[j]]
    b <- original$samples[[j]]
    stopifnot(identical(rownames(a$latent), rownames(b$latent)),
              identical(a$hyperpar, b$hyperpar), any(grepl("size.*nbinomial", names(a$hyperpar))),
              any(grepl("zero[- ]probability", names(a$hyperpar))))
    check_equal(a$latent, b$latent)
  }
}

# Known draws have positively associated intercepts, July multipliers and
# zero probabilities. Replacing any component with its average changes the answer.
grid <- rbind(c(2.5, 1.5), c(0, 0), c(1.25, 0.5))
alpha <- log(c(0.03, 0.07, 0.18, 0.30, 0.70))
july <- log(c(0.50, 1.30, 1.70, 3.80, 9.00))
pi <- c(0.05, 0.20, 0.40, 0.70, 0.90)
slope <- c(-0.2, -0.1, 0.15, 0.3, 0.55)
field <- function(coords, j) slope[j] * (coords[, 1] - 1) + 0.13 * (coords[, 2] - 0.4)
known <- lapply(seq_along(pi), function(j) {
  v <- sampled[[j]]$latent[, 1L]
  v[c("intercept:1", "month_2023_07:1")] <- c(alpha[j], july[j])
  v[field_names] <- field(mesh$loc, j)
  list(latent = as.matrix(rev(v)),
       hyperpar = c("zero-probability parameter for zero-inflated nbinomial_1" = pi[j]))
})
u <- vapply(seq_along(pi), function(j) field(grid, j), numeric(nrow(grid)))
rate <- vapply(seq_along(pi), function(j) {
  # July's 10 camera-days per site and August's 30 give weights 1/4 and 3/4.
  100 * (1 - pi[j]) * (0.25 * exp(alpha[j] + july[j] + u[, j]) +
                         0.75 * exp(alpha[j] + u[, j]))
}, numeric(nrow(grid)))
null_rate <- c(4, 8, 15, 17, 24)
mapped <- joint_rate_map_summary(fit, mesh, grid, d, list(use_month_effect = TRUE, month_reference = "2023-08"),
                                 "zeroinflatednbinomial1", nsim = length(known), samples = known,
                                 nonspatial_draws = null_rate, chunk_cells = 2L, sample_batch = 2L)
check_equal(mapped$median, apply(rate, 1L, quantile, probs = 0.5, type = 1))
check_equal(mapped$q025, apply(rate, 1L, quantile, probs = 0.025, type = 1))
check_equal(mapped$q975, apply(rate, 1L, quantile, probs = 0.975, type = 1))
check_equal(mapped$interval_width, mapped$q975 - mapped$q025)
check_equal(mapped$relative_interval_width, mapped$interval_width / mapped$median)
stopifnot(!any(c("mean", "sd", "cv") %in% names(mapped)))
screen <- hotspot_screen(mapped, length(known), 0.1, 0.9)
check_equal(screen$top, mapped$median >= quantile(mapped$median, 0.9))
check_equal(mapped$prob_above_baseline, rowMeans(u > 0))
check_equal(mapped$prob_above_nonspatial, rowMeans(sweep(rate, 2L, null_rate, ">")))
cat("Passed joint survey-rate, credible-interval and INLA predictor-projection checks.\n")

# Repeated visits share a rate draw. Aggregate their noise inside each draw,
# then include the posterior variance of the camera total.
visit <- data.frame(plotID = c("b", "a", "a"), latitude = 1, longitude = 1,
                    total_effort_days = 1, fitted_count = 2, y = 2, month = "03")
mu <- rbind(c(2, 2, 2), c(1, 2, 3), c(1, 2, 3))
totals <- camera_residual_diagnostics(visit, list(fitted = mu, fit_var = mu))
check_equal(totals$fit_var, c(4 + var(c(2, 4, 6)), 2))

# Ranking compares cameras scored by the same fit. A fold intercept cannot
# rank its cameras, even when pooled ranks from different intercepts look strong.
cameras <- data.frame(fold = rep(1:2, each = 3), rate_obs = 1:6,
                      rate_pred = rep(c(7, 1), each = 3))
r <- cv_rank_scores(cameras)
stopifnot(is.na(r[["spearman_rate"]]))
check_equal(r[["within_fold_concordance"]], 0.5)
cameras$rate_pred <- c(7:9, 1:3)
check_equal(cv_rank_scores(cameras)[["spearman_rate"]], 1)
check_equal(cv_rank_scores(cameras)[["within_fold_concordance"]], 1)

# Missing training months keep their model coefficient and carry zero map weight.
fold_design <- joint_rate_design(data.frame(month = "2024-07", total_effort_days = 4),
  list(use_month_effect = TRUE, month_reference = "2024-08", design_months = c("2024-07", "2024-08")))
check_equal(fold_design$weights, c(1, 0))

# Cameras outside a training-derived footprint contribute to the held-out
# denominator and to neither hotspot group. A group with zero effort has no rate.
held <- data.frame(plotID = letters[1:4], fold = c(1, 1, 2, 2), y = c(4, 5, 6, 8),
                   effort_days = 10, training_hotspot = c(TRUE, NA, FALSE, NA))
base <- transform(held, Ey = c(1, 2, 3, 4))
verification <- cv_hotspot_validation(held, base[4:1, ])
pooled <- verification[verification$fold == "pooled", ]
stopifnot(pooled$n_heldout_cameras == 4L, pooled$n_in_training_domain == 2L,
          pooled$hotspot_events == 4, pooled$background_events == 6,
          pooled$hotspot_nonspatial_predicted == 1, pooled$background_nonspatial_predicted == 3,
          is.na(verification$hotspot_rate_per100[verification$fold == "2"]))
cat("Passed within-fold ranking, training-month and training-hotspot validation checks.\n")

# The forest mesh uses a 75 m cutoff. Both cutoff and edge lengths must get
# smaller under refinement while both mesh domains keep the same outer offsets.
forest_mesh <- list(mesh_cutoff_m = 75, mesh_max_edge = c(150, 900),
                    mesh_offset = c(1000, 5000))
variants <- mesh_settings_variants(forest_mesh)
stopifnot(variants$finer$mesh_cutoff_m < forest_mesh$mesh_cutoff_m,
          all(variants$finer$mesh_max_edge < forest_mesh$mesh_max_edge),
          all(variants$coarser$mesh_max_edge > forest_mesh$mesh_max_edge),
          identical(variants$finer$mesh_offset, variants$coarser$mesh_offset))

# A standard-normal log-rate ratio has arithmetic mean rate ratio exp(1/2).
log_rr <- seq(-8, 8, length.out = 1501)
normal_fit <- list(summary.fixed = matrix(c(0, qnorm(0.025), qnorm(0.975)), 1L,
                     dimnames = list("month_2023_07", c("mean", "0.025quant", "0.975quant"))),
                   marginals.fixed = list(month_2023_07 = cbind(log_rr, dnorm(log_rr))))
SURVEY_PREFIX <- "test"
path_out <- function(name) file.path(tempdir(), name)
rr <- write_month_coefficients(normal_fit, d, list(month_reference = "2023-08", month_prediction = "2023-08"))
stopifnot(abs(rr$mean_rate_ratio - exp(0.5)) < 0.001)
cat("Passed mesh refinement and arithmetic month rate-ratio checks.\n")
