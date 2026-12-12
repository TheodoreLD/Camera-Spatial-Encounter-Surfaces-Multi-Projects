# Joint posterior summaries of the survey-period expected rate per 100 camera-days.
# For draw j, rate(s,j) = 100 * (1 - pi[j]) * exp(alpha[j] + u[s,j]) *
# sum_m weight[m] * exp(beta[m,j]). The reference month has beta = 0.
# Observation noise is excluded. Grid cells are projected and summarized in tiles.

joint_rate_positive_integer <- function(x, label, minimum = 1L) {
  if (length(x) != 1L || !is.numeric(x) || !is.finite(x) ||
      x < minimum || x > .Machine$integer.max || x != floor(x)) {
    stop(label, " must be an integer >= ", minimum, ".", call. = FALSE)
  }
  as.integer(x)
}

joint_rate_design <- function(model_dat, settings) {
  if (!isTRUE(settings$use_month_effect)) {
    return(list(terms = "intercept", weights = 1, nonref = integer()))
  }
  months <- as.character(model_dat$month)
  effort <- model_dat$total_effort_days
  if (!length(effort) || length(months) != length(effort) ||
      anyNA(months) || any(!nzchar(months)) ||
      any(!is.finite(effort)) || any(effort <= 0)) {
    stop("Survey-period weighting requires valid months and positive camera-days.")
  }
  # A validation fold can lack effort in a prespecified design month. Its
  # coefficient remains in the fitted design and contributes zero survey weight.
  design_months <- if (is.null(settings$design_months)) sort(unique(months)) else settings$design_months
  if (anyDuplicated(design_months) || !all(months %in% design_months)) stop("Invalid month design.")
  totals <- tapply(effort, factor(months, levels = design_months), sum, default = 0)
  ref <- settings$month_reference
  if (is.null(ref)) ref <- names(totals)[1L]
  if (length(ref) != 1L || is.na(ref) || !ref %in% names(totals)) {
    stop("The reference month must be present in the survey-period weights.")
  }
  nonref <- which(names(totals) != ref)
  terms <- c("intercept", month_term_name(names(totals)[nonref]))
  list(terms = terms, weights = as.numeric(totals / sum(totals)), nonref = nonref)
}

# Preserve the caller's RNG stream; INLA uses both the R RNG (mixture components)
# and its own RNG (conditional Gaussian draws), so both need explicit seeds.
joint_rate_local_seed <- function(seed) {
  previous <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  set.seed(seed)
  function() {
    if (is.null(previous)) {
      if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
        rm(".Random.seed", envir = .GlobalEnv)
      }
    } else {
      assign(".Random.seed", previous, envir = .GlobalEnv)
    }
  }
}

# The installed INLA sampler first draws integration configurations with
# probabilities proportional to exp(config$log.posterior). Given a configuration
# it uses its sparse precision, improved mean, skew correction and natural-scale
# hyperparameters together. Grouping the same random configuration assignments
# across batches avoids repeatedly factoring a large Q for one or two draws.
joint_rate_batch_reader <- function(fit, nsim, seed, selection, sample_batch) {
  nsim <- joint_rate_positive_integer(nsim, "nsim")
  seed <- joint_rate_positive_integer(seed, "seed")
  sample_batch <- joint_rate_positive_integer(sample_batch, "sample_batch")
  cfg <- fit$misc$configs
  if (is.null(cfg)) stop("Posterior sampling requires an INLA fit with config = TRUE.")
  restore_rng <- joint_rate_local_seed(seed)
  on.exit(restore_rng(), add = TRUE)
  supported <- identical(as.character(utils::packageVersion("INLA")), "25.10.19")
  group_configs <- supported && nsim > sample_batch && length(cfg$nconfig) == 1L &&
    length(cfg$config) == cfg$nconfig && cfg$nconfig > 1L
  if (group_configs) {
    log_mass <- vapply(cfg$config, function(x) {
      if (length(x$log.posterior) == 1L) as.numeric(x$log.posterior) else NA_real_
    }, numeric(1L))
    group_configs <- !anyNA(log_mass) && all(log_mass < Inf) && any(is.finite(log_mass))
  }
  if (group_configs) {
    masses <- exp(log_mass - max(log_mass))
    config_id <- sample.int(length(masses), nsim, replace = TRUE, prob = masses)
    ids_by_config <- split(seq_len(nsim), config_id)
  } else {
    # Use the public full-fit sampler unchanged when its mixture layout has
    # not been verified or when a single call already factors each Q once.
    # Scramble draw IDs because INLA returns samples in configuration order.
    ids_by_config <- list(native = sample.int(nsim))
  }
  plan <- list()
  for (tag in names(ids_by_config)) {
    ids <- ids_by_config[[tag]]
    for (first in seq.int(1L, length(ids), by = sample_batch)) {
      last <- min(length(ids), first + as.double(sample_batch) - 1)
      plan[[length(plan) + 1L]] <- list(config = tag, ids = ids[first:last])
    }
  }
  seeds <- sample.int(.Machine$integer.max, length(plan))
  if (!group_configs && length(plan) == 1L) seeds[1L] <- seed
  cursor <- 0L
  function() {
    cursor <<- cursor + 1L
    if (cursor > length(plan)) return(NULL)
    task <- plan[[cursor]]
    conditional_fit <- fit
    if (group_configs) {
      # Only trim the list of mixture components. Keep the original posterior
      # normalization, constraints, transformations and all projector metadata.
      conditional_fit$misc$configs$config <- cfg$config[as.integer(task$config)]
      conditional_fit$misc$configs$nconfig <- 1L
    }
    restore_batch_rng <- joint_rate_local_seed(seeds[cursor])
    on.exit(restore_batch_rng(), add = TRUE)
    samples <- INLA::inla.posterior.sample(
      length(task$ids), conditional_fit, selection = selection, intern = FALSE,
      seed = seeds[cursor], num.threads = "1:1", parallel.configs = FALSE
    )
    if (length(samples) != length(task$ids)) stop("INLA returned an incomplete posterior draw block.")
    list(samples = samples, ids = task$ids)
  }
}

# For count validation, pass any valid INLA selection (including APredictor
# indices). The callback receives natural-scale samples and their original,
# randomly assigned output positions, with at most sample_batch draws at once.
joint_rate_sample_batches <- function(fit, nsim, seed, selection = list(),
                                      sample_batch = 32L, callback) {
  if (!is.function(callback)) stop("callback must be a function of (samples, draw_ids).")
  read_batch <- joint_rate_batch_reader(fit, nsim, seed, selection, sample_batch)
  repeat {
    batch <- read_batch()
    if (is.null(batch)) break
    callback(batch$samples, batch$ids)
    rm(batch)
  }
  invisible(NULL)
}

joint_rate_draw_components <- function(fit, model_dat, settings, family, nsim,
                                      seed, sample_batch, n_vertices = 0L,
                                      samples = NULL, node_ids = seq_len(n_vertices)) {
  nsim <- joint_rate_positive_integer(nsim, "nsim", 2L)
  seed <- joint_rate_positive_integer(seed, "seed")
  sample_batch <- joint_rate_positive_integer(sample_batch, "sample_batch")
  if (is.null(fit$misc$configs)) stop("Joint map draws require an INLA fit with config = TRUE.")
  if (!family %in% c("poisson", "nbinomial", "zeroinflatednbinomial1", "zeroinflatedpoisson1")) {
    stop("Unsupported encounter likelihood: ", family)
  }
  design <- joint_rate_design(model_dat, settings)
  if (!setequal(rownames(fit$summary.fixed), design$terms)) {
    stop("Map design terms differ from the fitted fixed effects.")
  }
  if (n_vertices) {
    # SPDE summaries may display 0-based IDs. Draw labels are always the
    # 1-based positions within INLA's field block, in mesh vertex order.
    ids <- as.numeric(fit$summary.random$spatial$ID)
    node_order <- as.numeric(seq_len(n_vertices))
    if (!identical(ids, node_order) && !identical(ids, node_order - 1)) {
      stop("The fitted spatial field and projection mesh must have the same vertex order.")
    }
  }
  zi <- family %in% c("zeroinflatednbinomial1", "zeroinflatedpoisson1")
  fixed_labels <- paste0(design$terms, ":1")
  field_labels <- if (n_vertices) paste0("spatial:", node_ids) else character()
  wanted <- c(fixed_labels, field_labels)
  tags <- c(design$terms, if (n_vertices) "spatial")
  selection <- stats::setNames(rep(list(0L), length(tags)), tags)
  if (n_vertices) selection$spatial <- node_ids
  restore_rng <- joint_rate_local_seed(seed)
  on.exit(restore_rng(), add = TRUE)
  if (!is.null(samples)) {
    if (length(samples) < nsim) stop("Insufficient supplied joint posterior samples.")
    # INLA sorts draws by configuration. A prefix can bias the mixture.
    supplied_ids <- if (length(samples) == nsim) seq_len(nsim) else sample.int(length(samples), nsim)
  } else {
    read_batch <- joint_rate_batch_reader(fit, nsim, seed, selection, sample_batch)
  }

  field <- if (n_vertices) matrix(NA_real_, length(node_ids), nsim) else NULL
  log_baseline <- numeric(nsim)
  log_weights <- log(design$weights)
  start <- 1L
  repeat {
    if (is.null(samples)) {
      block <- read_batch()
      if (is.null(block)) break
      cols <- block$ids
      batch <- block$samples
      rm(block)
    } else {
      if (start > nsim) break
      cols <- seq.int(start, min(nsim, start + as.double(sample_batch) - 1))
      batch <- samples[supplied_ids[cols]]
      start <- max(cols) + 1
    }
    labels <- rownames(batch[[1L]]$latent)
    index <- match(wanted, labels)
    if (anyNA(index) || anyDuplicated(labels)) {
      stop("Could not uniquely resolve fixed effects and numbered mesh vertices in the INLA draws.")
    }
    fixed_index <- index[seq_along(design$terms)]
    field_index <- if (n_vertices) index[length(fixed_index) + seq_along(node_ids)] else integer()
    for (i in seq_along(batch)) {
      draw <- batch[[i]]
      if (!identical(rownames(draw$latent), labels)) stop("INLA latent ordering changed within a batch.")
      beta <- as.numeric(draw$latent[fixed_index, 1L])
      if (any(!is.finite(beta))) stop("Non-finite fixed effect in joint posterior draw.")
      weighted_log_ratio <- log_weights
      weighted_log_ratio[design$nonref] <- weighted_log_ratio[design$nonref] + beta[-1L]
      peak <- max(weighted_log_ratio)
      log_season <- peak + log(sum(exp(weighted_log_ratio - peak)))
      log_nonzero <- 0
      if (zi) {
        # intern=FALSE returns the probability itself. Never replace a missing
        # draw with a point estimate or infer its scale from its numerical value.
        prob_id <- grep("^zero[- ]probability parameter for zero[- ]inflated",
                        names(draw$hyperpar), ignore.case = TRUE)
        if (length(prob_id) != 1L) stop("Could not uniquely resolve the natural-scale zero probability.")
        prob <- unname(draw$hyperpar[prob_id])
        if (!is.finite(prob) || prob < 0 || prob >= 1) stop("Invalid structural-zero probability draw.")
        log_nonzero <- log1p(-prob)
      }
      log_baseline[cols[i]] <- log(100) + log_nonzero + beta[1L] + log_season
      if (n_vertices) {
        node_values <- as.numeric(draw$latent[field_index, 1L])
        if (any(!is.finite(node_values))) stop("Non-finite spatial vertex in joint posterior draw.")
        field[, cols[i]] <- node_values
      }
    }
    rm(draw, batch)
  }
  if (any(!is.finite(log_baseline))) stop("Non-finite survey-period baseline draw.")
  list(log_baseline = log_baseline, field = field)
}

# Independent nonspatial-fit comparator, in the same units as the spatial rate.
# Randomly permute the returned draws to remove INLA's ordering by configuration
# before pairing them with draws from an independently sampled spatial fit.
nonspatial_rate_draws <- function(fit, model_dat, settings, family, nsim = 1000L,
                                  seed = 12024L, sample_batch = 32L) {
  draws <- joint_rate_draw_components(fit, model_dat, settings, family, nsim, seed, sample_batch)
  values <- exp(draws$log_baseline)
  if (any(!is.finite(values)) || any(values <= 0)) stop("Non-finite or zero nonspatial rate.")
  perm_seed <- as.integer((as.double(seed) + 1) %% .Machine$integer.max) + 1L
  restore_rng <- joint_rate_local_seed(perm_seed)
  on.exit(restore_rng(), add = TRUE)
  values[sample.int(length(values))]
}

# samples may be the original natural-scale, named inla.posterior.sample draws
# already used for PPCs, from this same fit. Supplying them avoids resampling.
# prob_above_baseline compares against the same draw with u(s) set to zero.
# prob_above_nonspatial, when requested, compares against draws from a separately
# fitted null model under an explicitly independent posterior pairing.
joint_rate_map_summary <- function(fit, mesh, pred_xy, model_dat, settings, family,
                                   nsim = 1000L, seed = 2024L, chunk_cells = 512L,
                                   sample_batch = 32L, nonspatial_draws = NULL, samples = NULL) {
  pred_xy <- as.matrix(pred_xy)
  if (!is.numeric(pred_xy) || ncol(pred_xy) != 2L || !nrow(pred_xy) || any(!is.finite(pred_xy))) {
    stop("pred_xy must contain finite projected x/y coordinates for every map cell.")
  }
  chunk_cells <- joint_rate_positive_integer(chunk_cells, "chunk_cells")
  n_vertices <- joint_rate_positive_integer(mesh$n, "number of mesh vertices")
  nsim <- joint_rate_positive_integer(nsim, "nsim", 2L)
  if (!is.null(nonspatial_draws) &&
      (length(nonspatial_draws) != nsim || any(!is.finite(nonspatial_draws)) || any(nonspatial_draws <= 0))) {
    stop("nonspatial_draws must contain one positive finite matched-unit rate per spatial draw.")
  }
  projection <- INLA::inla.spde.make.A(mesh, loc = pred_xy)
  if (ncol(projection) != n_vertices || nrow(projection) != nrow(pred_xy) ||
      any(!is.finite(projection@x)) || any(projection@x < -1e-8) ||
      any(abs(Matrix::rowSums(projection) - 1) > 1e-7)) {
    stop("Grid projector has missing or invalid interpolation weights; check prediction support.")
  }
  # Outer-mesh nodes and interior nodes unused by the grid have exactly zero
  # contribution to every mapped cell. Retain only the projected node draws.
  node_ids <- which(Matrix::colSums(abs(projection)) > 0)
  projection <- projection[, node_ids, drop = FALSE]
  draws <- joint_rate_draw_components(fit, model_dat, settings, family, nsim,
                                      seed, sample_batch, n_vertices, samples, node_ids)
  # At unsampled locations an exponential field-SD prior can give infinite rate
  # moments. Pointwise quantiles and exceedance probabilities remain defined.
  columns <- c("median", "q025", "q975", "interval_width", "relative_interval_width",
               "prob_above_baseline")
  if (!is.null(nonspatial_draws)) columns <- c(columns, "prob_above_nonspatial")
  out <- matrix(NA_real_, nrow(pred_xy), length(columns), dimnames = list(NULL, columns))
  for (start in seq.int(1L, nrow(out), by = chunk_cells)) {
    rows <- seq.int(start, min(nrow(out), start + as.double(chunk_cells) - 1))
    spatial <- as.matrix(projection[rows, , drop = FALSE] %*% draws$field)
    log_rate <- sweep(spatial, 2L, draws$log_baseline, "+")
    if (any(!is.finite(log_rate))) stop("Non-finite log-rate draw at grid cell ", start, ".")
    # Order statistics commute with exponentiation and avoid exponentiating extreme tails.
    bounds <- exp(matrixStats::rowQuantiles(log_rate, probs = c(0.025, 0.5, 0.975),
                                            type = 1L, drop = FALSE))
    if (any(!is.finite(bounds)) || any(bounds <= 0)) stop("Unrepresentable rate quantile at grid cell ", start, ".")
    out[rows, c("q025", "median", "q975")] <- bounds
    width <- bounds[, 3L] - bounds[, 1L]
    out[rows, "interval_width"] <- width
    out[rows, "relative_interval_width"] <- width / bounds[, 2L]
    out[rows, "prob_above_baseline"] <- rowMeans(spatial > 0)
    if (!is.null(nonspatial_draws)) {
      out[rows, "prob_above_nonspatial"] <- rowMeans(sweep(log_rate, 2L, log(nonspatial_draws), ">"))
    }
  }
  if (any(!is.finite(out))) stop("Non-finite joint posterior map summary.")
  as.data.frame(out)
}
