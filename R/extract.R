# Extract lightweight S3 summaries, diagnostics, and provenance from brmsnma fits.
#
# Main inputs:  fitted `brmsnmafit_multiple` (or `brmsnmafit`), `prep` list from
#               `prep_nma_data()`, analysis `spec`, and `config` from `pipeline_config()`.
# Main outputs: `extract_analysis()` returning a self-contained extract list safe
#               to save to `outputs/summaries/<analysis>/<outcome>.rds`.

# Ensure a cmdstanr-backed brmsfit has a live compiled CmdStanModel attached to
# `attributes(fit$fit)$CmdStanModel` (works around a brms::recompile_model() bug
# that sets `attributes(x)$CmdStanModel` while `brms:::compiled_model()` reads
# `attributes(x$fit)$CmdStanModel`).
ensure_cmdstan_compiled <- function(fit) {
  if (!identical(fit$backend, "cmdstanr")) {
    return(fit)
  }
  mod <- attr(fit$fit, "CmdStanModel", exact = TRUE)
  exe_ok <- !is.null(mod) && tryCatch(
    isTRUE(file.exists(mod$exe_file())),
    error = function(e) FALSE
  )
  if (!exe_ok) {
    mod <- cmdstanr::cmdstan_model(
      cmdstanr::write_stan_file(brms::stancode(fit)),
      quiet = TRUE
    )
    attributes(fit$fit)$CmdStanModel <- mod
    attributes(fit)$CmdStanModel <- mod
  }
  fit
}

# Strip full fit from a `brmsnma_ume` object while keeping the minimal `nma`
# metadata stub required by `plot.brmsnma_ume()` -> `nma_effect_table(x$fit)`.
strip_ume_fit <- function(ume) {
  if (is.null(ume) || is.null(ume$fit)) {
    return(ume)
  }
  stub <- structure(
    list(
      nma = structure(
        list(
          version = ume$fit$nma$version,
          model = list(effects = ume$fit$nma$model$effects)
        ),
        class = "nma_info"
      )
    ),
    class = c("brmsnmafit", "brmsfit")
  )
  ume$fit <- stub
  ume
}

# Strip full per-comparison fits from a `brmsnma_nodesplit` object.
# Verified safe: `plot()`, `summary()`, and `print()` only read `x$rows` and
# `x$exponentiated`.
strip_nodesplit_fits <- function(ns) {
  if (is.null(ns)) {
    return(ns)
  }
  ns$fits <- NULL
  ns
}

# von Hippel (2018) imputation adequacy diagnostic, ported from R/brmsnmatest.R.
# Returns a matrix ordered by descending lambda (share of posterior variance due
# to imputations), or NULL when m < 2.
imputation_check <- function(fit, cv = 0.05) {
  chains <- fit$nma$imputations$chains
  if (is.null(chains) || length(chains) < 2L) {
    return(NULL)
  }
  m <- length(chains)
  d <- posterior::as_draws_df(fit, variable = "^(b|sd|nu)", regex = TRUE)
  imp <- rep(seq_len(m), chains)[d$.chain]
  half <- imp > (m %/% 2L)
  vars <- setdiff(names(d), c(".chain", ".iteration", ".draw"))

  out <- t(vapply(
    vars,
    function(v) {
      x <- d[[v]]
      W <- mean(tapply(x, imp, stats::var))
      B <- stats::var(tapply(x, imp, mean))
      total <- W + (1 + 1 / m) * B
      lambda <- if (is.finite(total) && total > 0) (1 + 1 / m) * B / total else NA_real_
      q <- function(h) c(mean(x[h]), stats::quantile(x[h], c(0.025, 0.975)))
      gap <- if (is.finite(total) && total > 0) {
        unname(abs(q(half) - q(!half))) / sqrt(total)
      } else {
        rep(NA_real_, 3L)
      }
      c(
        lambda = lambda,
        m_needed = 1 + 0.5 * (lambda / cv)^2,
        mean_gap = gap[1L],
        lower_gap = gap[2L],
        upper_gap = gap[3L]
      )
    },
    numeric(5L)
  ))
  out <- out[is.finite(out[, "lambda"]), , drop = FALSE]
  out[order(-out[, "lambda"]), , drop = FALSE]
}

# Per-imputation convergence diagnostics (Rhat, bulk/tail ESS, divergences,
# max treedepth hits). Slices pooled chains by `fit$nma$imputations$chains` so
# between-imputation variance is not confounded with MCMC mixing.
convergence_diagnostics <- function(fit, max_treedepth = NULL) {
  chains <- fit$nma$imputations$chains
  if (is.null(chains)) {
    chains <- posterior::nchains(fit)
  }
  m <- length(chains)

  draws_arr <- posterior::as_draws_array(
    fit,
    variable = "^(b|sd|nu)",
    regex = TRUE
  )
  np <- tryCatch(brms::nuts_params(fit), error = function(e) NULL)

  # Infer treedepth limit from fit control if not supplied
  if (is.null(max_treedepth)) {
    td_args <- tryCatch(
      attr(fit$fit@sim$samples[[1L]], "args")$control$max_treedepth,
      error = function(e) NULL
    )
    max_treedepth <- td_args %||% 10L
  }

  per_imp <- lapply(seq_len(m), function(k) {
    start_c <- if (k == 1L) 1L else sum(chains[seq_len(k - 1L)]) + 1L
    idx <- seq.int(start_c, start_c + chains[k] - 1L)

    sub_draws <- posterior::subset_draws(draws_arr, chain = idx)
    summ <- posterior::summarise_draws(
      sub_draws,
      "rhat",
      "ess_bulk",
      "ess_tail"
    )

    n_div <- NA_integer_
    n_td <- NA_integer_
    if (!is.null(np)) {
      np_k <- np[np$Chain %in% idx, , drop = FALSE]
      div_rows <- np_k[np_k$Parameter == "divergent__", , drop = FALSE]
      td_rows <- np_k[np_k$Parameter == "treedepth__", , drop = FALSE]
      n_div <- as.integer(sum(div_rows$Value > 0))
      n_td <- as.integer(sum(td_rows$Value >= max_treedepth))
    }

    rhats <- summ$rhat[is.finite(summ$rhat)]
    ess_b <- summ$ess_bulk[is.finite(summ$ess_bulk)]
    ess_t <- summ$ess_tail[is.finite(summ$ess_tail)]

    tibble::tibble(
      imputation = k,
      chains = as.integer(chains[k]),
      max_rhat = if (length(rhats)) max(rhats) else NA_real_,
      worst_rhat_var = if (length(rhats)) summ$variable[which.max(summ$rhat)] else NA_character_,
      min_ess_bulk = if (length(ess_b)) min(ess_b) else NA_real_,
      min_ess_tail = if (length(ess_t)) min(ess_t) else NA_real_,
      n_divergent = n_div,
      n_max_treedepth = n_td
    )
  })

  per_imp_tbl <- dplyr::bind_rows(per_imp)
  list(
    per_imputation = per_imp_tbl,
    summary = tibble::tibble(
      m = m,
      max_rhat = max(per_imp_tbl$max_rhat, na.rm = TRUE),
      min_ess_bulk = min(per_imp_tbl$min_ess_bulk, na.rm = TRUE),
      min_ess_tail = min(per_imp_tbl$min_ess_tail, na.rm = TRUE),
      total_divergent = sum(per_imp_tbl$n_divergent, na.rm = TRUE),
      total_max_treedepth = sum(per_imp_tbl$n_max_treedepth, na.rm = TRUE)
    )
  )
}

# Record provenance for reproducibility (Section 1, step 5).
collect_provenance <- function(config = NULL) {
  brmsnma_desc <- utils::packageDescription("brmsnma")
  local_path <- if (!is.null(config)) config$paths$brmsnma_local else NULL
  if (is.null(local_path) && identical(brmsnma_desc$RemoteType, "local")) {
    local_path <- path.expand(brmsnma_desc$RemoteUrl)
  }

  git_sha <- NA_character_
  git_dirty <- NA
  if (!is.null(local_path) && dir.exists(local_path)) {
    git_sha <- tryCatch(
      {
        out <- suppressWarnings(system2(
          "git",
          c("-C", local_path, "rev-parse", "HEAD"),
          stdout = TRUE,
          stderr = FALSE
        ))
        if (length(out) >= 1L && nzchar(out[1L])) out[1L] else NA_character_
      },
      error = function(e) NA_character_
    )
    git_dirty <- tryCatch(
      {
        out <- suppressWarnings(system2(
          "git",
          c("-C", local_path, "status", "--porcelain"),
          stdout = TRUE,
          stderr = FALSE
        ))
        length(out) > 0L
      },
      error = function(e) NA
    )
  }

  repo_sha <- tryCatch(
    {
      out <- suppressWarnings(system2(
        "git",
        c("-C", here::here(), "rev-parse", "HEAD"),
        stdout = TRUE,
        stderr = FALSE
      ))
      if (length(out) >= 1L && nzchar(out[1L])) out[1L] else NA_character_
    },
    error = function(e) NA_character_
  )

  list(
    timestamp = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
    r_version = R.version.string,
    cmdstan_version = tryCatch(cmdstanr::cmdstan_version(), error = function(e) NA_character_),
    brmsnma_version = brmsnma_desc$Version,
    brmsnma_description = brmsnma_desc,
    brmsnma_git_sha = git_sha,
    brmsnma_git_dirty = git_dirty,
    project_git_sha = repo_sha,
    session_info = utils::sessionInfo()
  )
}

# Recursively clear `posterior::rvar` `vec_proxy` caches before serialization.
# Subsetting or reordering a tibble with `rvar` columns populates `attr(x, "cache")$vec_proxy`
# with O(N^2 * ndraws) data; clearing the cache preserves draws identically while
# cutting RDS size by ~50-100x.
compact_rvars <- function(x) {
  if (inherits(x, "rvar")) {
    cache <- attr(x, "cache", exact = TRUE)
    if (is.environment(cache)) {
      rm(list = ls(cache, all.names = TRUE), envir = cache)
    }
    return(invisible(x))
  }
  if (is.list(x)) {
    for (i in seq_along(x)) {
      compact_rvars(x[[i]])
    }
  }
  invisible(x)
}

# Run all requested extractors while the fit is in memory.
extract_analysis <- function(fit, prep, spec, config) {
  wanted <- spec$extracts %||% c(
    "relative_effects_mean",
    "relative_effects_pred",
    "heterogeneity",
    "ranks",
    "study_effects",
    "league_table"
  )

  has_het <- !is.null(fit$nma$model$heterogeneity)

  out <- list(
    meta = list(
      name = spec$name,
      outcome = spec$outcome,
      mode = config$mode,
      seed = spec$seed,
      m = prep$m,
      n_studies = prep$n_studies,
      n_networks = nrow(prep$networks),
      family = if (is.null(spec$family)) "gaussian" else spec$family$family,
      prior_summary = brms::prior_summary(fit)
    ),
    network = brmsnma::nma_network(fit),
    networks = prep$networks,
    network_refs = prep$network_refs,
    refs = prep$refs,
    data = prep$data
  )

  if ("relative_effects_mean" %in% wanted) {
    out$relative_effects_mean <- brmsnma::nma_relative_effects(
      fit,
      type = "mean",
      networks = "within"
    )
  }

  if ("relative_effects_pred" %in% wanted && has_het) {
    out$relative_effects_pred <- brmsnma::nma_relative_effects(
      fit,
      type = "predictive",
      networks = "within"
    )
  }

  if ("heterogeneity" %in% wanted && has_het) {
    # Referenced internally until exported upstream in brmsnma.
    out$heterogeneity <- brmsnma:::nma_heterogeneity(fit)
  }

  if ("ranks" %in% wanted) {
    out$ranks <- brmsnma::nma_ranks(
      fit,
      better_direction = spec$better_direction %||% "lower",
      networks = "within"
    )
  }

  if ("study_effects" %in% wanted) {
    out$study_effects <- brmsnma::nma_study_effects(fit)
  }

  if ("league_table" %in% wanted) {
    out$league_table <- brmsnma::nma_league_table(
      fit,
      networks = "within"
    )
  }

  if ("epred_contrasts" %in% wanted && is.function(spec$epred_fn)) {
    out$epred_contrasts <- spec$epred_fn(fit, prep)
  }

  # Optional fit-dependent diagnostics
  diagnostics <- spec$diagnostics %||% character()

  if ("loo" %in% diagnostics) {
    fit <- ensure_cmdstan_compiled(fit)
    loo_args <- spec$loo_args %||% list(moment_match = FALSE, reloo = TRUE)
    if (identical(config$mode, "smoke")) {
      loo_args$reloo <- FALSE
    }
    out$loo <- do.call(brmsnma::loo, c(list(fit), loo_args))
  }

  if ("ume" %in% diagnostics) {
    ume_args <- spec$ume_args %||% list()
    ume_res <- do.call(brmsnma::nma_ume, c(list(fit), ume_args))
    if ("loo" %in% diagnostics || isTRUE(spec$ume_loo)) {
      ume_fit <- ensure_cmdstan_compiled(ume_res$fit)
      loo_args <- spec$loo_args %||% list(moment_match = FALSE, reloo = TRUE)
      if (identical(config$mode, "smoke")) {
        loo_args$reloo <- FALSE
      }
      out$ume_loo <- do.call(brmsnma::loo, c(list(ume_fit), loo_args))
    }
    out$ume <- strip_ume_fit(ume_res)
  }

  if ("nodesplit" %in% diagnostics) {
    comps <- brmsnma::nma_nodesplit_comparisons(fit)
    if (nrow(comps) > 0L) {
      ns_args <- spec$nodesplit_args %||% list()
      ns_res <- do.call(brmsnma::nma_nodesplit, c(list(fit), ns_args))
      out$nodesplit <- strip_nodesplit_fits(ns_res)
    } else {
      out$nodesplit <- NULL
    }
  }

  # Always record nu summary for Student-t models
  if ("nu" %in% posterior::variables(fit)) {
    out$nu <- posterior::as_draws_rvars(fit, variable = "nu")$nu
  }

  out$imputation_check <- imputation_check(fit)
  out$convergence <- convergence_diagnostics(
    fit,
    max_treedepth = config$mcmc$control$max_treedepth
  )
  out$provenance <- collect_provenance(config)

  compact_rvars(out)
}
