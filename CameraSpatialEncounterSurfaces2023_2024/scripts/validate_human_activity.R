#!/usr/bin/env Rscript
# Rscript scripts/validate_human_activity.R <2023 run directory> <2024 run directory> <results>
# Inputs are the two human runners' private outputs. Only pooled scores are published.
suppressPackageStartupMessages(library(glmmTMB))

load_survey <- function(directory, year) {
  read_output <- function(suffix) {
    filename <- paste0("human_", year, "_", suffix, ".csv")
    read.csv(file.path(directory, filename), colClasses = c(plotID = "character"))
  }
  rows <- read_output("deployment_month_effort_rates")
  sites <- read_output("final_spatial_block_cv_camera")
  counts <- aggregate(cbind(wolf_events, total_effort_days) ~ plotID, rows, sum)
  stopifnot(!anyDuplicated(sites$plotID), setequal(sites$plotID, counts$plotID),
            setequal(sites$fold, 1:5), all(rows$total_effort_days > 0),
            all(substr(rows$month, 1, 4) == year), !anyNA(rows$plotID))
  counts <- counts[match(sites$plotID, counts$plotID), ]
  stopifnot(all(counts$wolf_events == sites$y),
            max(abs(counts$total_effort_days - sites$effort_days)) < 1e-6,
            max(abs(100 * sites$y / sites$effort_days - sites$rate_obs)) < 1e-6)
  rows$fold <- sites$fold[match(rows$plotID, sites$plotID)]
  rows$site_month <- interaction(rows$plotID, rows$month, drop = TRUE)
  rows$y <- rows$wolf_events
  rows$eff <- rows$total_effort_days
  locations <- unique(rows[c("plotID", "longitude", "latitude")])
  stopifnot(!anyDuplicated(locations$plotID), !anyNA(locations))
  list(year = year, rows = rows, sites = merge(sites, locations, by = "plotID"))
}

# Every alternative has an exchangeable camera intercept. The additional
# grouping term tests variation on the scale of a month or one deployment.
specifications <- data.frame(
  family = c("nbinom2", "nbinom1", "nbinom12", "nbinom2", "nbinom2",
             "nbinom2", "nbinom12", "nbinom2", "nbinom12"),
  variant = c("camera", "camera", "camera", "zero_inflation", "effort_dispersion",
              "camera_month", "camera_month", "deployment", "deployment")
)

fit_count_model <- function(train, spec) {
  model <- y ~ month + offset(log(eff)) + (1 | plotID)
  if (spec$variant == "camera_month") model <- update(model, . ~ . + (1 | site_month))
  if (spec$variant == "deployment") model <- update(model, . ~ . + (1 | deploymentID))
  family <- switch(spec$family, nbinom1 = nbinom1(), nbinom2 = nbinom2(), nbinom12 = nbinom12())
  fit <- glmmTMB(model, data = train, family = family,
                 ziformula = if (spec$variant == "zero_inflation") ~ 1 else ~ 0,
                 dispformula = if (spec$variant == "effort_dispersion") ~ log(eff) else ~ 1)
  if (fit$fit$convergence != 0 || !isTRUE(fit$sdr$pdHess)) {
    stop("Unreliable fit for ", spec$family, " / ", spec$variant)
  }
  fit
}

# Integrate the Gaussian random intercepts for a new camera. Each test row
# has a single marginal normal offset, even with multiple grouping terms.
# These are marginal row probabilities at training-set parameter estimates.
predict_rows <- function(fit, test, spec, step = 0.02) {
  z <- seq(-9, 9, by = step)
  weights <- dnorm(z) / sum(dnorm(z))
  variance <- sum(vapply(VarCorr(fit)$cond, function(m) m[1, 1], numeric(1)))
  beta <- fixef(fit)$cond
  design <- model.matrix(~ month, test)
  stopifnot(identical(colnames(design), names(beta)))
  fixed <- test$eff * exp(drop(design %*% beta))
  mu <- outer(fixed, exp(z * sqrt(variance)))
  dispersion <- fixef(fit)$disp
  phi <- exp(dispersion[1])
  if (spec$variant == "effort_dispersion") phi <- phi * test$eff^dispersion[2]
  # glmmTMB's NB12 variance is mu * (1 + phi + mu / psi).
  size <- switch(spec$family,
    nbinom1 = mu / phi,
    nbinom2 = phi,
    nbinom12 = mu / (phi + mu / exp(fit$fit$par[["psi"]])))
  pi0 <- if (spec$variant == "zero_inflation") plogis(fixef(fit)$zi[1]) else 0
  probability <- function(count) {
    density <- matrix(dnbinom(count, mu = mu, size = size), nrow(test))
    (1 - pi0) * drop(density %*% weights) + pi0 * (count == 0)
  }
  p_zero <- probability(0)
  log_score <- log(probability(test$y))
  stopifnot(all(is.finite(log_score)), all(p_zero >= 0 & p_zero <= 1))
  data.frame(fold = test$fold, zero = test$y == 0, p_zero, log_score)
}

score_models <- function(survey) {
  d <- survey$rows
  do.call(rbind, lapply(seq_len(nrow(specifications)), function(i) {
    spec <- specifications[i, ]
    estimates <- lapply(1:5, function(f) {
      train <- d[d$fold != f, ]
      test <- d[d$fold == f, ]
      stopifnot(!any(test$plotID %in% train$plotID))
      predict_rows(fit_count_model(train, spec), test, spec)
    })
    held <- do.call(rbind, estimates)
    data.frame(year = survey$year, spec, cameras = nrow(survey$sites), rows = nrow(held),
               observed_zero_fraction = mean(held$zero),
               predicted_zero_fraction = mean(held$p_zero),
               zero_brier_score = mean((held$p_zero - held$zero)^2),
               mean_row_log_predictive_density = mean(held$log_score))
  }))
}

# A prior-year rate is available only at a previously sampled location.
# Evaluate both targets on the same cameras, matched by ID and coordinates.
returning_sites <- function(first, second) {
  shared <- merge(first$sites, second$sites, by = c("plotID", "longitude", "latitude"),
                  suffixes = c("_previous", "_current"))
  stopifnot(nrow(shared) > 1, !anyDuplicated(shared$plotID))
  actual <- shared$rate_obs_current
  score <- function(target, estimate) {
    error <- estimate - actual
    data.frame(target, cameras = length(actual), mae_rate_per100 = mean(abs(error)),
               rmse_rate_per100 = sqrt(mean(error^2)))
  }
  rbind(score("returning_site_previous_survey_rate", shared$rate_obs_previous),
        score("unseen_site_spatial_block_prediction", shared$rate_pred_current))
}

main <- function(args) {
  if (length(args) != 3L) stop("Supply the 2023 and 2024 human run folders and a results folder.")
  first <- load_survey(args[1], 2023)
  second <- load_survey(args[2], 2024)
  scores <- rbind(score_models(first), score_models(second))
  matched <- returning_sites(first, second)
  if (!dir.exists(args[3])) dir.create(args[3], recursive = TRUE)
  write.csv(scores, file.path(args[3], "human_count_validation.csv"), row.names = FALSE)
  write.csv(matched, file.path(args[3], "human_repeat_site_validation.csv"), row.names = FALSE)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly = TRUE))
