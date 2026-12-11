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
needed <- c("camera_residual_diagnostics", "month_term_name", "sample_diagnostic_predictors", "predictor_rows_in_sample", "extract_eta_matrix")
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
check_equal(mapped$mean, rowMeans(rate))
check_equal(mapped$sd, apply(rate, 1L, sd))
check_equal(mapped$cv, apply(rate, 1L, sd) / rowMeans(rate))
check_equal(mapped$q025, apply(rate, 1L, quantile, probs = 0.025))
check_equal(mapped$q975, apply(rate, 1L, quantile, probs = 0.975))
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
