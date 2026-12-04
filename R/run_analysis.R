# Generic analysis runner: pre-flight, fit, extract, cache, and generate outputs.
#
# Main inputs:  an analysis `spec` list (from `R/analyses/*.R`) and a `config`
#               list (from `R/config.R`).
# Main outputs:
#   - `preflight_analysis(spec, config)`: empty brm_nma() check before sampling.
#   - `run_analysis(spec, config)`: fits (or loads saved extracts when
#     `config$run_models == FALSE`), writes `outputs/summaries/<name>/<outcome>.rds`,
#     optionally caches full fit outside Google Drive when `config$keep_fits == TRUE`,
#     and runs `spec$outputs(extracts, config)`.

source(here::here("R", "data_prep.R"))
source(here::here("R", "extract.R"))

summary_path_for <- function(spec, config) {
  file.path(
    config$paths$summaries,
    spec$name,
    paste0(spec$outcome, ".rds")
  )
}

fit_cache_path_for <- function(spec, config) {
  file.path(
    config$paths$fit_cache,
    spec$name,
    paste0(spec$outcome, ".rds")
  )
}

prepare_spec_data <- function(spec, config) {
  prep_args <- utils::modifyList(
    list(
      outcome = spec$outcome,
      by = if ("by" %in% names(spec)) spec$by else c("def_target", "dis"),
      study_filter = spec$study_filter,
      trt_ref = spec$trt_ref,
      max_imputations = config$mcmc$max_imputations,
      quiet = TRUE
    ),
    spec$data_args %||% list()
  )
  do.call(prep_nma_data, prep_args)
}

build_spec_formula <- function(spec, prep) {
  if (is.function(spec$formula)) {
    spec$formula(prep)
  } else {
    spec$formula
  }
}

build_spec_prior <- function(spec, prep) {
  if (is.function(spec$prior)) {
    spec$prior(prep)
  } else {
    spec$prior
  }
}

# Pre-flight an analysis spec on imputation 1 with `empty = TRUE` before
# compiling or sampling (Section 1, step 2).
preflight_analysis <- function(spec, config) {
  prep <- prepare_spec_data(spec, config)
  formula <- build_spec_formula(spec, prep)
  prior <- build_spec_prior(spec, prep)
  d1 <- prep$data[[1L]]

  old_backend <- getOption("brms.backend")
  options(brms.backend = config$compute$backend)
  on.exit(options(brms.backend = old_backend), add = TRUE)

  empty_fit <- brmsnma::brm_nma(
    formula = formula,
    data = d1,
    family = spec$family,
    prior = prior,
    empty = TRUE
  )

  list(
    prep = prep,
    formula = formula,
    empty_fit = empty_fit,
    default_prior = brms::default_prior(
      empty_fit$formula,
      data = empty_fit$data,
      family = empty_fit$family
    ),
    prior_summary = brms::prior_summary(empty_fit),
    stancode = brms::stancode(empty_fit),
    network = brmsnma::nma_network(empty_fit)
  )
}

# Run one analysis unit: spec -> fit -> extract -> per-analysis figures & tables.
run_analysis <- function(spec, config) {
  sum_path <- summary_path_for(spec, config)
  dir.create(dirname(sum_path), recursive = TRUE, showWarnings = FALSE)

  if (!isTRUE(config$run_models)) {
    if (!file.exists(sum_path)) {
      stop(
        "Saved extracts not found at ", sum_path,
        " (run with `run_models = TRUE` first)."
      )
    }
    cli::cli_inform("Loading saved extracts from {.path {sum_path}}")
    extracts <- readRDS(sum_path)
  } else {
    cli::cli_h2("Running analysis: {spec$name} ({spec$outcome}, mode = {config$mode})")
    prep <- prepare_spec_data(spec, config)
    formula <- build_spec_formula(spec, prep)
    prior <- build_spec_prior(spec, prep)

    old_backend <- getOption("brms.backend")
    options(brms.backend = config$compute$backend)
    on.exit(options(brms.backend = old_backend), add = TRUE)

    # Parallelize across imputations with future::plan() (within-chain threads
    # are not supported by brmsnma's joint Student-t contrast likelihood).
    n_workers <- min(config$compute$workers, prep$m)
    old_plan <- future::plan()
    if (n_workers > 1L) {
      future::plan(future::multisession, workers = n_workers)
    } else {
      future::plan(future::sequential)
    }
    on.exit(future::plan(old_plan), add = TRUE)

    fit_args <- list(
      formula = formula,
      data = prep$data,
      family = spec$family,
      prior = prior,
      chains = config$mcmc$chains,
      iter = config$mcmc$iter,
      warmup = config$mcmc$warmup,
      thin = config$mcmc$thin,
      cores = config$compute$cores_per_fit,
      control = config$mcmc$control,
      seed = spec$seed,
      refresh = config$mcmc$refresh,
      silent = config$mcmc$silent,
      save_pars = brms::save_pars(all = TRUE)
    )
    if (!is.null(spec$fit_args)) {
      fit_args <- utils::modifyList(fit_args, spec$fit_args)
    }

    t0 <- proc.time()
    fit <- do.call(brmsnma::brm_nma_multiple, fit_args)
    elapsed_sec <- unname((proc.time() - t0)["elapsed"])
    cli::cli_alert_success(
      "Fitted {spec$name} ({spec$outcome}, m={prep$m}) in {round(elapsed_sec, 1)}s"
    )

    if (isTRUE(config$keep_fits)) {
      cache_path <- fit_cache_path_for(spec, config)
      dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
      saveRDS(fit, cache_path)
      cli::cli_alert_info("Cached full fit to {.path {cache_path}}")
    }

    extracts <- extract_analysis(fit, prep, spec, config)
    extracts$meta$fit_elapsed_sec <- elapsed_sec

    saveRDS(extracts, sum_path)
    cli::cli_alert_success("Saved extracts to {.path {sum_path}}")
  }

  output_paths <- NULL
  if (is.function(spec$outputs)) {
    output_paths <- spec$outputs(extracts, config)
  }

  invisible(list(
    summary_path = sum_path,
    extracts = extracts,
    output_paths = output_paths
  ))
}
