# Pipeline configuration: compute parallelism, MCMC defaults, seeds, and paths.
#
# Main inputs:  none (reads optional env vars / machine core count).
# Main outputs: `pipeline_config()` returning a named configuration list.

pipeline_config <- function(
  mode = c("full", "smoke"),
  keep_fits = FALSE,
  run_models = TRUE,
  fit_cache_dir = path.expand("~/Library/Caches/vitamin_meta"),
  brmsnma_local_path = path.expand("~/GoogleDrive/R/brmsnma")
) {
  mode <- match.arg(mode)

  total_cores <- max(1L, parallel::detectCores(logical = TRUE) %||% 4L)

  mcmc <- switch(
    mode,
    smoke = list(
      chains = 2L,
      iter = 600L,
      warmup = 300L,
      thin = 1L,
      control = list(adapt_delta = 0.95, max_treedepth = 12L),
      refresh = 0L,
      silent = 2L,
      max_imputations = 2L
    ),
    full = list(
      chains = 4L,
      iter = 4000L,
      warmup = 3000L,
      thin = 1L,
      control = list(adapt_delta = 0.99, max_treedepth = 15L),
      refresh = 0L,
      silent = 2L,
      max_imputations = Inf
    )
  )

  # Avoid oversubscribing CPU cores across future workers x chains-per-fit.
  cores_per_fit <- min(mcmc$chains, max(1L, floor(total_cores / 2L)))
  workers <- max(1L, floor(total_cores / cores_per_fit))
  if (mode == "smoke") {
    workers <- min(workers, mcmc$max_imputations)
  }

  # Seeds carried over from R/analysis.R and R/sensitivity.R (random.org)
  seeds <- list(
    depression = c(
      primary = 994407320L,
      low_bias = 370549758L,
      some_and_low_bias = 236147528L,
      bias_adjusted = 1293696306L,
      gaussian = 994407321L,
      duration_cat = 621417488L,
      dose = 231757219L,
      no_gain_scores = 795658505L,
      no_iran = 423508420L
    ),
    anxiety = c(
      primary = 914570506L,
      low_bias = 723753096L,
      some_and_low_bias = 841640689L,
      bias_adjusted = 416662781L,
      gaussian = 914570507L,
      duration_cat = 319037944L,
      dose = 847154605L,
      no_gain_scores = 169087810L,
      no_iran = 668401534L
    )
  )

  base_out <- if (mode == "smoke") {
    here::here("outputs", "smoke")
  } else {
    here::here("outputs")
  }

  list(
    mode = mode,
    keep_fits = isTRUE(keep_fits),
    run_models = isTRUE(run_models),
    compute = list(
      total_cores = total_cores,
      workers = as.integer(workers),
      cores_per_fit = as.integer(cores_per_fit),
      backend = "cmdstanr"
    ),
    mcmc = mcmc,
    seeds = seeds,
    paths = list(
      summaries = file.path(base_out, "summaries"),
      figures = file.path(base_out, "figures_brmsnma"),
      tables = file.path(base_out, "tables_brmsnma"),
      fit_cache = file.path(fit_cache_dir, mode),
      brmsnma_local = brmsnma_local_path
    )
  )
}
