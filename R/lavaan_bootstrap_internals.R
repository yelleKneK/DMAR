# lavBootstrap() evaluates its statistic on the original fit to size the
# result, then on each converged refit. It skips that call when a refit
# fails and catches errors in the statistic. A progress callback belongs
# outside the refit so it counts those failures and can stop the caller.
.lav_boot_with_progress <- function(fit, B, statistic, progress,
                                    failure_hint = "") {
  failed <- function(e) {
    if (inherits(e, c("dmar_bootstrap_cancelled", "dmar_progress_error"))) {
      stop(e)
    }
    .dmar_refuse(
      c("The bootstrap failed: ", conditionMessage(e), failure_hint),
      "computation_failed"
    )
  }
  if (is.null(progress)) {
    return(tryCatch(suppressWarnings(
      lavaan::lavBootstrap(fit, r = as.integer(B), fun = statistic)
    ), error = failed))
  }

  # The first call to the statistic receives lavaan's checked fit,
  # including its updates to old saved objects. Complete the progress
  # loop there, while lavBootstrap() holds its verbose setting, and
  # return the draws before its own loop begins.
  tryCatch(callCC(function(finish) {
    collect <- function(original) {
      finish(.lav_boot_draws(original, B, statistic, progress))
    }
    lavaan::lavBootstrap(fit, r = 1L, verbose = FALSE, fun = collect)
  }), error = failed)
}

# Ordinary serial resampling as in lavBootstrap(). Each attempt includes
# its own seed-preserving callback after the fit or a dropped draw.
.lav_boot_draws <- function(fit, B, statistic, progress) {
  options <- fit@Options
  options$check.start <- FALSE
  options$check.post <- FALSE
  options$optim.attempts <- 1L
  options$fit.by.level <- FALSE
  options$parallel <- "no"
  options$iseed <- NULL
  options$cl <- NULL
  options$ncpus <- min(2L, max(1L, parallel::detectCores() - 2L, na.rm = TRUE))
  raw <- fit@Data
  model <- fit@Model
  if (model@fixed.x && length(lavaan::lavNames(fit, "ov.x"))) {
    model <- NULL
  }

  # lavaan resamples independently within each group. Its ordinary
  # bootstrap omits all-empty cases, or draws entire clusters and
  # assigns a fresh cluster ID to each occurrence of a sampled cluster.
  clustered <- length(raw@cluster) > 0L
  pools <- lapply(seq_len(raw@ngroups), function(g) {
    if (clustered) {
      ids <- raw@Lp[[g]][["cluster.idx"]][[2L]]
      return(split(seq_along(ids), ids))
    }
    setdiff(seq_len(NROW(raw@X[[g]])), raw@Mp[[g]][["empty.idx"]])
  })
  if (length(raw@cluster) > 1L || any(lengths(pools) < 2L)) {
    .dmar_refuse(c(
      "The bootstrap needs at least two sampling units in each group ",
      "and at most one cluster variable."
    ), "computation_failed")
  }
  if (clustered) {
    message("The bootstrap resamples whole clusters within each group.")
  }

  # The serial ordinary bootstrap draws one seed before resampling.
  # Its first uniform initializes a previously absent caller stream.
  n_values <- length(suppressWarnings(statistic(fit)))
  values <- matrix(NA_real_, nrow = B, ncol = n_values)
  if (is.null(rngtools::RNGseed())) {
    stats::runif(1L)
  }
  set.seed(stats::runif(1L, 0, 999999999))
  for (b in seq_len(B)) {
    sampled <- lapply(pools, function(pool) {
      pool[sample.int(length(pool), replace = TRUE)]
    })
    rows <- sampled
    clusters <- NULL
    if (clustered) {
      rows <- lapply(sampled, unlist, use.names = FALSE)
      clusters <- lapply(sampled, function(draw) {
        matrix(rep.int(seq_along(draw), lengths(draw)), ncol = 1L)
      })
    }
    x <- Map(function(data, i) data[i, , drop = FALSE], raw@X, rows)
    draw <- suppressWarnings(lavaan::lav_data_update(
      lavdata = raw, new_x = x, boot_idx = rows, boot_clus = clusters,
      lavoptions = options
    ))
    values[b, ] <- suppressWarnings(
      .lav_boot_statistic(fit, draw, options, model, statistic)
    )
    .boot_progress(progress, b, B)
  }
  values
}

# The same model and starting values as lavBootstrap(), with the data
# and sample statistics of this draw. For a structural-after-measurement
# (SAM) fit, obtain the resample's unrestricted moments before refitting
# its measurement blocks and structural regression.
.lav_boot_statistic <- function(fit, draw, options, model, statistic) {
  moments <- tryCatch(
    lavaan::lav_samp_from_data(draw, options), error = function(e) NULL
  )
  if (is.null(moments)) {
    return(NA_real_)
  }
  fit_model <- function(opts) {
    lavaan::lavaan(
      slot_options = opts, slot_par_table = fit@ParTable,
      slot_sample_stats = moments, slot_data = draw, slot_model = model
    )
  }
  if (is.null(fit@internal[["sam.method"]])) {
    refit <- tryCatch(fit_model(options), error = function(e) NULL)
  } else {
    # As in lavBootstrap(), failure to construct the unrestricted
    # moments is a bootstrap error. A failed SAM refit is a dropped draw.
    options$do.fit <- FALSE
    options$h1 <- TRUE
    options$se <- "none"
    options$test <- "none"
    options$baseline <- FALSE
    fit@h1 <- fit_model(options)@h1
    fit@Data <- draw
    fit@SampleStats <- moments
    refit <- tryCatch(lavaan::sam(fit, se = "none"), error = function(e) NULL)
  }
  if (is.null(refit) || !isTRUE(lavaan::lavInspect(refit, "converged"))) {
    return(NA_real_)
  }
  # AVE keeps its own per-factor flags, and FMI uses jointly finite
  # parameter estimates. Neither discards a statistic for the model-wide
  # post.check flag that lavBootstrap() attaches to its draws.
  tryCatch(as.numeric(statistic(refit)), error = function(e) NA_real_)
}
