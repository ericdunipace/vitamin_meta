# Other (non-primary / secondary) analyses:
#   1. adverse_events        (arm-level binomial censored NMA via brmsnma)
#   2. vitamin_levels        (endline micronutrient concentration Gaussian NMA via brmsnma)
#   3. bias_meta_regression  (study-level bias/country/confounder meta-regression via brmsnma)
#   4. bias_by_year          (Bayesian categorical RoB-by-publication-year regressions via brms)
#
# Main inputs:  `config` from `R/config.R`.
# Main outputs: lightweight extract RDS files under `outputs[/smoke]/summaries/<analysis>/`,
#               plus summary tables and figures generated strictly from saved extracts.

source(here::here("R", "data_prep.R"))
source(here::here("R", "extract.R"))

# ---- 1. Adverse events (arm-level binomial censored NMA) --------------------

prep_adverse_events_data <- function(subset = c("all", "low_bias")) {
  subset <- match.arg(subset)
  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  raw <- suppressMessages(
    vit$get_vitamin_data(
      outcome = NA_character_,
      simple_analysis = TRUE,
      imputed_data = TRUE
    )
  )[[1L]]

  adv <- raw |>
    dplyr::distinct(study, intervention, .keep_all = TRUE) |>
    (\(d) if (subset == "low_bias") dplyr::filter(d, bias == "low") else d)() |>
    dplyr::mutate(
      adverse.count = ifelse(
        is.na(adverse.count) & !is.na(adverse.censor.dir),
        adverse.censor.cut,
        adverse.count
      ),
      cens = dplyr::case_when(
        is.na(adverse.censor.dir) ~ "none",
        adverse.censor.dir == ">=" ~ "right",
        adverse.censor.dir == "<=" ~ "left",
        TRUE ~ NA_character_
      ),
      trt = as.character(intervention),
      study = as.character(study)
    ) |>
    dplyr::filter(!is.na(adverse.count), !is.na(final.N), final.N > 0) |>
    dplyr::group_by(study) |>
    dplyr::filter(dplyr::n() > 1L) |>
    dplyr::ungroup()

  # Identify connected components and pick reference treatment per component
  g <- igraph::graph_from_edgelist(cbind(adv$study, adv$trt), directed = FALSE)
  comp <- igraph::components(g)$membership
  trts <- sort(unique(adv$trt))
  if ("placebo" %in% trts) trts <- c("placebo", setdiff(trts, "placebo"))
  net_id <- match(comp[trts], unique(comp[trts]))
  names(net_id) <- trts

  comp_ids <- seq_len(max(net_id))
  refs <- vapply(comp_ids, function(k) {
    cand <- trts[net_id == k]
    if ("placebo" %in% cand) return("placebo")
    if ("antidepressant" %in% cand) return("antidepressant")
    cand[1L]
  }, character(1L))
  net_names <- if (length(comp_ids) == 1L) {
    "All adverse-event trials"
  } else {
    paste0("Network ", comp_ids, " (ref: ", refs, ")")
  }
  names(refs) <- net_names

  adv$network <- factor(net_names[net_id[adv$trt]], levels = net_names)

  list(
    data = adv,
    refs = refs,
    n_networks = length(comp_ids),
    n_studies = length(unique(adv$study)),
    subset = subset
  )
}

adverse_events_outputs <- function(extracts, config) {
  subset <- extracts$meta$subset
  tbl_dir <- file.path(config$paths$tables, "adverse_events")
  fig_dir <- file.path(config$paths$figures, "adverse_events")
  dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  or_tbl <- summary(extracts$relative_effects_or) |>
    dplyr::mutate(
      or_cri = sprintf("%.2f (%.2f, %.2f)", median, q2.5, q97.5)
    )
  tbl_csv <- file.path(tbl_dir, paste0("adverse_events_", subset, ".csv"))
  tbl_rds <- file.path(tbl_dir, paste0("adverse_events_", subset, ".rds"))
  utils::write.csv(or_tbl, tbl_csv, row.names = FALSE)
  saveRDS(or_tbl, tbl_rds)

  p <- plot(extracts$relative_effects_or) +
    ggplot2::labs(
      title = paste0("Adverse events (", subset, " studies)"),
      subtitle = "Posterior odds ratios vs network reference (50% and 95% CrI)",
      x = "Odds ratio (OR)",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 10)
  fig_png <- file.path(fig_dir, paste0("adverse_events_", subset, ".png"))
  fig_pdf <- file.path(fig_dir, paste0("adverse_events_", subset, ".pdf"))
  ggplot2::ggsave(fig_png, p, width = 9, height = max(5, 2 + 0.3 * nrow(or_tbl)), dpi = 300, bg = "white")
  ggplot2::ggsave(fig_pdf, p, width = 9, height = max(5, 2 + 0.3 * nrow(or_tbl)))

  list(table_csv = tbl_csv, table_rds = tbl_rds, figure_png = fig_png, figure_pdf = fig_pdf)
}

run_adverse_events <- function(
  subset = c("all", "low_bias"),
  config = pipeline_config(),
  empty = FALSE
) {
  subset <- match.arg(subset)
  sum_path <- file.path(config$paths$summaries, "adverse_events", paste0(subset, ".rds"))
  dir.create(dirname(sum_path), recursive = TRUE, showWarnings = FALSE)

  if (!isTRUE(empty) && !isTRUE(config$run_models)) {
    extracts <- readRDS(sum_path)
    out_paths <- adverse_events_outputs(extracts, config)
    return(invisible(list(summary_path = sum_path, extracts = extracts, output_paths = out_paths)))
  }

  prep <- prep_adverse_events_data(subset)
  multi_net <- prep$n_networks > 1L

  f_adv <- if (multi_net) {
    refs_call <- as.call(c(as.name("c"), as.list(prep$refs)))
    eval(bquote(brmsnma::bf(
      adverse.count | nma_arm(study) + trials(final.N) + cens(cens) ~
        0 + study + nma_trt(trt, by = network, network_ref = .(refs_call)) +
        (1 | nma_gr(study)),
      tau ~ 1 + (1 | network)
    )))
  } else {
    ref1 <- unname(prep$refs[1L])
    eval(bquote(brmsnma::bf(
      adverse.count | nma_arm(study) + trials(final.N) + cens(cens) ~
        0 + study + nma_trt(trt, network_ref = .(ref1)) + (1 | nma_gr(study))
    )))
  }

  pr <- brmsnma::prior(normal(0, 2.5), class = "b") +
    if (multi_net) {
      brmsnma::prior(normal(0, 1), class = "Intercept", dpar = "tau") +
        brmsnma::prior(normal(0, 0.5), class = "sd", dpar = "tau")
    } else {
      brmsnma::prior(normal(0, 1), class = "tau")
    }

  seed <- switch(subset, all = 606213864L, low_bias = 669030569L)

  old_backend <- getOption("brms.backend")
  options(brms.backend = config$compute$backend)
  on.exit(options(brms.backend = old_backend), add = TRUE)

  if (isTRUE(empty)) {
    ef <- brmsnma::brm_nma(f_adv, data = prep$data, family = stats::binomial(), prior = pr, empty = TRUE)
    return(list(prep = prep, empty_fit = ef, prior_summary = brms::prior_summary(ef)))
  }

  fit <- brmsnma::brm_nma(
    f_adv,
    data = prep$data,
    family = stats::binomial(),
    prior = pr,
    chains = config$mcmc$chains,
    iter = min(config$mcmc$iter, 2000L),
    warmup = min(config$mcmc$warmup, 1000L),
    cores = config$compute$cores_per_fit,
    control = list(adapt_delta = 0.99, max_treedepth = 15L),
    seed = seed,
    refresh = config$mcmc$refresh,
    silent = config$mcmc$silent
  )

  if (isTRUE(config$keep_fits)) {
    cache_path <- file.path(config$paths$fit_cache, "adverse_events", paste0(subset, ".rds"))
    dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
    saveRDS(fit, cache_path)
  }

  extracts <- list(
    meta = list(name = "adverse_events", subset = subset, mode = config$mode, seed = seed, n_studies = prep$n_studies),
    network = brmsnma::nma_network(fit),
    relative_effects_logor = brmsnma::nma_relative_effects(fit, type = "mean", exponentiate = FALSE, networks = "within"),
    relative_effects_or = brmsnma::nma_relative_effects(fit, type = "mean", exponentiate = TRUE, networks = "within"),
    heterogeneity = brmsnma:::nma_heterogeneity(fit),
    convergence = convergence_diagnostics(fit, max_treedepth = 15L),
    data = prep$data,
    provenance = collect_provenance(config)
  )
  compact_rvars(extracts)
  saveRDS(extracts, sum_path)

  out_paths <- adverse_events_outputs(extracts, config)
  invisible(list(summary_path = sum_path, extracts = extracts, output_paths = out_paths))
}

# ---- 2. Vitamin levels (endline serum micronutrient Gaussian NMA) -----------

prep_vitamin_level_one <- function(level_data, end_col, subset) {
  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  micronut <- sub("^end\\.", "", end_col)
  sd_col <- paste0("sd.", end_col)
  if (!sd_col %in% names(level_data)) return(NULL)

  arm_df <- level_data |>
    dplyr::filter(!is.na(.data[[end_col]]), !is.na(.data[[sd_col]]), !is.na(final.N), final.N > 0) |>
    dplyr::mutate(
      raw_y = .data[[end_col]],
      raw_sd = .data[[sd_col]],
      unit = vit$vector_convert_vitamin_from_molar(micronut, raw_y)$unit,
      val = vit$vector_convert_vitamin_from_molar(micronut, raw_y)$value,
      val_sd = vit$vector_convert_vitamin_from_molar(micronut, raw_sd)$value
    ) |>
    dplyr::group_by(study) |>
    dplyr::filter(dplyr::n() > 1L) |>
    dplyr::mutate(
      idx = which.min(priority),
      y = val - val[idx],
      .se = sqrt(val_sd^2 / final.N + val_sd[idx]^2 / final.N[idx]),
      .ref_se = val_sd[idx] / sqrt(final.N[idx]),
      .ref = as.character(intervention[idx]),
      .trt = as.character(intervention),
      .study = as.character(study),
      is_ref = dplyr::row_number() == idx
    ) |>
    dplyr::ungroup()

  con_df <- arm_df |>
    dplyr::filter(!is_ref, is.finite(y), is.finite(.se), .se > 0, is.finite(.ref_se), .ref_se > 0, .trt != .ref)

  if (nrow(con_df) == 0L) return(NULL)

  # Connected components
  edges <- rbind(
    cbind(con_df$.study, con_df$.trt),
    cbind(con_df$.study, con_df$.ref)
  )
  g <- igraph::graph_from_edgelist(edges, directed = FALSE)
  comp <- igraph::components(g)$membership
  trts <- sort(unique(c(con_df$.trt, con_df$.ref)))
  pref_ref <- switch(end_col, end.B6 = "magnesium", end.C = "antidepressant", "placebo")
  if (pref_ref %in% trts) trts <- c(pref_ref, setdiff(trts, pref_ref))
  net_id <- match(comp[trts], unique(comp[trts]))
  names(net_id) <- trts

  comp_ids <- seq_len(max(net_id))
  refs <- vapply(comp_ids, function(k) {
    cand <- trts[net_id == k]
    if (pref_ref %in% cand) return(pref_ref)
    if ("placebo" %in% cand) return("placebo")
    if ("antidepressant" %in% cand) return("antidepressant")
    cand[1L]
  }, character(1L))
  net_names <- if (length(comp_ids) == 1L) micronut else paste0(micronut, " (", refs, ")")
  names(refs) <- net_names
  con_df$network <- factor(net_names[net_id[con_df$.trt]], levels = net_names)

  list(
    micronutrient = micronut,
    end_col = end_col,
    unit = con_df$unit[1L],
    data = con_df,
    refs = refs,
    n_networks = length(comp_ids),
    n_studies = length(unique(con_df$.study))
  )
}

vitamin_levels_outputs <- function(extracts, config) {
  subset <- extracts$meta$subset
  tbl_dir <- file.path(config$paths$tables, "vitamin_levels")
  dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

  rows <- lapply(names(extracts$micronutrients), function(nm) {
    item <- extracts$micronutrients[[nm]]
    s <- summary(item$relative_effects_mean)
    if (!"network" %in% names(s)) s$network <- item$micronutrient
    s$micronutrient <- item$micronutrient
    s$unit <- item$unit
    s$n_studies <- item$n_studies
    s
  })
  tbl <- dplyr::bind_rows(rows) |>
    dplyr::mutate(md_cri = sprintf("%.2f (%.2f, %.2f)", mean, q2.5, q97.5))

  tbl_csv <- file.path(tbl_dir, paste0("vitamin_levels_", subset, ".csv"))
  tbl_rds <- file.path(tbl_dir, paste0("vitamin_levels_", subset, ".rds"))
  utils::write.csv(tbl, tbl_csv, row.names = FALSE)
  saveRDS(tbl, tbl_rds)
  list(table_csv = tbl_csv, table_rds = tbl_rds)
}

run_vitamin_levels <- function(
  subset = c("all", "low_bias"),
  config = pipeline_config(),
  empty = FALSE
) {
  subset <- match.arg(subset)
  sum_path <- file.path(config$paths$summaries, "vitamin_levels", paste0(subset, ".rds"))
  dir.create(dirname(sum_path), recursive = TRUE, showWarnings = FALSE)

  if (!isTRUE(empty) && !isTRUE(config$run_models)) {
    extracts <- readRDS(sum_path)
    out_paths <- vitamin_levels_outputs(extracts, config)
    return(invisible(list(summary_path = sum_path, extracts = extracts, output_paths = out_paths)))
  }

  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  level_data <- suppressMessages(
    vit$get_vitamin_data(outcome = NA_character_, simple_analysis = TRUE, imputed_data = TRUE)
  )[[1L]] |>
    dplyr::distinct(study, intervention, .keep_all = TRUE) |>
    (\(d) if (subset == "low_bias") dplyr::filter(d, bias == "low") else d)()

  end_cols <- setdiff(
    names(level_data)[startsWith(names(level_data), "end.")],
    "end.vitamin.sd"
  )

  seed_base <- switch(subset, all = 359509057L, low_bias = 598999925L)

  old_backend <- getOption("brms.backend")
  options(brms.backend = config$compute$backend)
  on.exit(options(brms.backend = old_backend), add = TRUE)

  results <- list()
  for (idx in seq_along(end_cols)) {
    ec <- end_cols[idx]
    prep <- prep_vitamin_level_one(level_data, ec, subset)
    if (is.null(prep)) next

    multi_net <- prep$n_networks > 1L
    f_lvl <- if (multi_net) {
      refs_call <- as.call(c(as.name("c"), as.list(prep$refs)))
      eval(bquote(brmsnma::bf(
        y | nma_contrast(.study, .se, .ref_se) ~
          nma_trt(.trt, .ref, by = network, network_ref = .(refs_call)) +
          (1 | nma_gr(.study))
      )))
    } else {
      ref1 <- unname(prep$refs[1L])
      eval(bquote(brmsnma::bf(
        y | nma_contrast(.study, .se, .ref_se) ~
          nma_trt(.trt, .ref, network_ref = .(ref1)) +
          (1 | nma_gr(.study))
      )))
    }

    # Scale-appropriate weakly informative priors (matches R/analysis.R L702-735)
    is_mg <- identical(ec, "end.magnesium")
    pr <- if (is_mg) {
      brmsnma::prior(normal(0, 1), class = "b") + brmsnma::prior(normal(0, 1), class = "tau")
    } else {
      brmsnma::prior(normal(0, 100), class = "b") + brmsnma::prior(normal(0, 50), class = "tau")
    }

    if (isTRUE(empty)) {
      ef <- brmsnma::brm_nma(f_lvl, data = prep$data, family = stats::gaussian(), prior = pr, empty = TRUE)
      results[[ec]] <- list(micronutrient = prep$micronutrient, n_studies = prep$n_studies, n_networks = prep$n_networks, unit = prep$unit, empty_fit = ef)
      next
    }

    fit <- brmsnma::brm_nma(
      f_lvl,
      data = prep$data,
      family = stats::gaussian(),
      prior = pr,
      chains = config$mcmc$chains,
      iter = min(config$mcmc$iter, 3000L),
      warmup = min(config$mcmc$warmup, 2000L),
      cores = config$compute$cores_per_fit,
      control = list(adapt_delta = 0.99, max_treedepth = 15L),
      seed = seed_base + idx,
      refresh = config$mcmc$refresh,
      silent = config$mcmc$silent
    )

    results[[ec]] <- list(
      micronutrient = prep$micronutrient,
      unit = prep$unit,
      n_studies = prep$n_studies,
      n_networks = prep$n_networks,
      network = brmsnma::nma_network(fit),
      relative_effects_mean = brmsnma::nma_relative_effects(fit, type = "mean", networks = "within"),
      heterogeneity = brmsnma:::nma_heterogeneity(fit),
      convergence = convergence_diagnostics(fit, max_treedepth = 15L)
    )
  }

  if (isTRUE(empty)) return(results)

  extracts <- list(
    meta = list(name = "vitamin_levels", subset = subset, mode = config$mode, seed_base = seed_base),
    micronutrients = results,
    provenance = collect_provenance(config)
  )
  compact_rvars(extracts)
  saveRDS(extracts, sum_path)
  out_paths <- vitamin_levels_outputs(extracts, config)
  invisible(list(summary_path = sum_path, extracts = extracts, output_paths = out_paths))
}

# ---- 3. Bias meta-regression (country + SE + RoB domains + confounders) -----

prep_bias_metareg_data <- function(outcome = c("depression", "anxiety"), max_imputations = Inf) {
  outcome <- match.arg(outcome)
  prep <- prep_nma_data(
    outcome = outcome,
    by = c("def_target", "dis"),
    include_full_bias = TRUE,
    max_imputations = max_imputations,
    quiet = TRUE
  )

  # Standardize study/arm confounders; replace the few missing z-scores (<= 5/66)
  # with 0 (sample mean) so brm_nma_multiple runs cleanly without auxiliary mi().
  z_fill <- function(x) {
    v <- as.numeric(scale(x))
    v[!is.finite(v)] <- 0
    v
  }

  prep$data <- lapply(prep$data, function(d) {
    d <- d |>
      dplyr::mutate(
        dropOut = 1 - (final.N / pmax(baseline.N, 1)),
        s_se = as.numeric(scale(.se)),
        sd_se = stats::sd(.se, na.rm = TRUE),
        m_se = mean(.se, na.rm = TRUE),
        s_year = z_fill(year),
        s_duration = z_fill(duration),
        s_durationE2 = s_duration^2,
        s_dropOut = z_fill(dropOut),
        s_assignedN = z_fill(assigned.N),
        s_age = z_fill(age),
        s_male = z_fill(male),
        s_baseline_y = z_fill(baseline.y),
        s_groupBaseline = z_fill(baseline.outcome.mean),
        bias.overall = factor(bias.overall, levels = c("high", "some concerns", "low")),
        bias.sequence = factor(bias.sequence, levels = c("high", "some concerns", "low")),
        bias.concealment = factor(bias.concealment, levels = c("high", "some concerns", "low")),
        bias.blinding.participants = factor(bias.blinding.participants, levels = c("high", "some concerns", "low")),
        bias.blinding.outcome = factor(bias.blinding.outcome, levels = c("high", "some concerns", "low")),
        bias.incomplete.outcome = factor(bias.incomplete.outcome, levels = c("high", "some concerns", "low")),
        bias.selective.outcome = factor(bias.selective.outcome, levels = c("high", "some concerns", "low")),
        bias.other = factor(bias.other, levels = c("high", "some concerns", "low")),
        country = factor(country)
      )
    d
  })
  prep
}

bias_metareg_outputs <- function(extracts, config) {
  outcome <- extracts$meta$outcome
  tbl_dir <- file.path(config$paths$tables, "bias_meta_regression")
  fig_dir <- file.path(config$paths$figures, "bias_meta_regression")
  dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  fe_csv <- file.path(tbl_dir, paste0(outcome, "_confounders.csv"))
  fe_rds <- file.path(tbl_dir, paste0(outcome, "_confounders.rds"))
  utils::write.csv(extracts$confounder_effects, fe_csv, row.names = FALSE)
  saveRDS(extracts$confounder_effects, fe_rds)

  p <- extracts$country_effects |>
    ggplot2::ggplot(ggplot2::aes(x = mean, y = stats::reorder(country, mean))) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    ggplot2::geom_pointrange(ggplot2::aes(xmin = q2.5, xmax = q97.5)) +
    ggplot2::facet_wrap(~variable, scales = "free_x") +
    ggplot2::labs(
      title = paste0("Bias meta-regression country effects: ", tools::toTitleCase(outcome)),
      x = "Effect (SMD / SMD per unit SE)",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 10)
  fig_png <- file.path(fig_dir, paste0(outcome, "_country_effects.png"))
  fig_pdf <- file.path(fig_dir, paste0(outcome, "_country_effects.pdf"))
  ggplot2::ggsave(fig_png, p, width = 9, height = max(5, 1.5 + 0.3 * length(unique(extracts$country_effects$country))), dpi = 300, bg = "white")
  ggplot2::ggsave(fig_pdf, p, width = 9, height = max(5, 1.5 + 0.3 * length(unique(extracts$country_effects$country))))

  list(table_csv = fe_csv, table_rds = fe_rds, figure_png = fig_png, figure_pdf = fig_pdf)
}

run_bias_meta_regression <- function(
  outcome = c("depression", "anxiety"),
  config = pipeline_config(),
  empty = FALSE
) {
  outcome <- match.arg(outcome)
  sum_path <- file.path(config$paths$summaries, "bias_meta_regression", paste0(outcome, ".rds"))
  dir.create(dirname(sum_path), recursive = TRUE, showWarnings = FALSE)

  if (!isTRUE(empty) && !isTRUE(config$run_models)) {
    extracts <- readRDS(sum_path)
    out_paths <- bias_metareg_outputs(extracts, config)
    return(invisible(list(summary_path = sum_path, extracts = extracts, output_paths = out_paths)))
  }

  prep <- prep_bias_metareg_data(outcome, max_imputations = config$mcmc$max_imputations)
  d1 <- prep$data[[1L]]

  # Keep only bias domain covariates that have >= 2 observed levels in this outcome
  cand_bias <- c(
    "bias.overall", "bias.sequence", "bias.concealment",
    "bias.blinding.participants", "bias.blinding.outcome",
    "bias.incomplete.outcome", "bias.selective.outcome", "bias.other"
  )
  active_bias <- cand_bias[vapply(cand_bias, function(cl) length(unique(d1[[cl]])) >= 2L, logical(1L))]
  covar_terms <- c(
    "s_year", "s_se", "s_duration", "s_durationE2", "s_dropOut",
    "s_assignedN", "s_age", "s_male", "s_baseline_y", "s_groupBaseline",
    active_bias
  )

  refs_call <- as.call(c(as.name("c"), as.list(prep$refs)))
  trt_expr <- bquote(nma_trt(.trt, .ref, by = network, network_ref = .(refs_call)))
  covar_expr <- stats::reformulate(covar_terms)[[2L]]

  f_mr <- eval(bquote(brmsnma::bf(
    y | nma_contrast(.study, .se, .ref_se) ~
      .(trt_expr) + .(covar_expr) +
      (0 + .(trt_expr) || bias.overall) +
      (1 + s_se || country) +
      (1 | nma_gr(.study)),
    tau ~ 1 + (1 | network)
  )))

  pr <- brmsnma::prior(normal(0, 2.5), class = "b") +
    brmsnma::prior(student_t(5, -1.495, 1.080), class = "Intercept", dpar = "tau") +
    brmsnma::prior(normal(0, 0.5), class = "sd", dpar = "tau") +
    brmsnma::prior(gamma(2, 0.2), class = "nu", lb = 2) +
    brms::set_prior("normal(0, 0.5)", class = "sd", group = "bias.overall") +
    brms::set_prior("normal(0, 0.5)", class = "sd", group = "country")

  # Apply tighter regularizing prior normal(0, 0.5) to non-treatment confounder
  # coefficients (keeping normal(0, 2.5) on treatment effects).
  old_backend <- getOption("brms.backend")
  options(brms.backend = config$compute$backend)
  on.exit(options(brms.backend = old_backend), add = TRUE)

  ef_probe <- brmsnma::brm_nma(f_mr, data = d1, family = brms::student(), prior = pr, empty = TRUE)
  ps_probe <- brms::prior_summary(ef_probe)
  conf_coefs <- ps_probe$coef[
    ps_probe$class == "b" & ps_probe$nlpar == "eff" &
      nzchar(ps_probe$coef) & !grepl("^nma_trt", ps_probe$coef)
  ]
  if (length(conf_coefs) > 0L) {
    pr <- pr + brms::set_prior("normal(0, 0.5)", class = "b", coef = conf_coefs)
  }

  if (isTRUE(empty)) {
    ef <- brmsnma::brm_nma(f_mr, data = d1, family = brms::student(), prior = pr, empty = TRUE)
    return(list(prep = prep, empty_fit = ef, prior_summary = brms::prior_summary(ef)))
  }

  seed <- switch(outcome, depression = 297121507L, anxiety = 297121508L)

  n_workers <- min(config$compute$workers, prep$m)
  old_plan <- future::plan()
  if (n_workers > 1L) future::plan(future::multisession, workers = n_workers) else future::plan(future::sequential)
  on.exit(future::plan(old_plan), add = TRUE)

  fit <- brmsnma::brm_nma_multiple(
    f_mr,
    data = prep$data,
    family = brms::student(),
    prior = pr,
    chains = config$mcmc$chains,
    iter = min(config$mcmc$iter, 3000L),
    warmup = min(config$mcmc$warmup, 2000L),
    cores = config$compute$cores_per_fit,
    control = config$mcmc$control,
    seed = seed,
    refresh = config$mcmc$refresh,
    silent = config$mcmc$silent
  )

  if (isTRUE(config$keep_fits)) {
    cache_path <- file.path(config$paths$fit_cache, "bias_meta_regression", paste0(outcome, ".rds"))
    dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
    saveRDS(fit, cache_path)
  }

  # Extract confounder fixed effects (non-treatment `b_eff_*` coefficients)
  all_b <- grep("^b_eff_", posterior::variables(fit), value = TRUE)
  conf_vars <- all_b[!grepl("nma_trt", all_b)]
  conf_draws <- posterior::as_draws_rvars(fit, variable = conf_vars)
  conf_tbl <- posterior::summarise_draws(
    conf_draws,
    "mean", "median", "sd",
    ~ posterior::quantile2(.x, probs = c(0.025, 0.975))
  ) |>
    dplyr::mutate(parameter = sub("^b_eff_", "", variable), .before = 1L)

  # Extract country random intercepts and total SE slopes (fixed s_se + country r_country_s_se)
  re_country <- brms::ranef(fit, summary = FALSE)$country
  b_se <- posterior::as_draws_matrix(fit, variable = "b_eff_s_se")[, 1L]
  sd_se_scale <- d1$sd_se[1L]

  int_col <- grep("Intercept$", dimnames(re_country)[[3L]], value = TRUE)[1L]
  se_col <- grep("s_se$", dimnames(re_country)[[3L]], value = TRUE)[1L]

  int_mat <- re_country[, , int_col, drop = TRUE]
  se_mat <- sweep(re_country[, , se_col, drop = TRUE], 1L, b_se, FUN = "+") / sd_se_scale

  summ_country <- function(mat, label) {
    rv <- posterior::rvar(mat, nchains = posterior::nchains(fit))
    s <- posterior::summarise_draws(
      rv,
      "mean", "median", "sd",
      ~ posterior::quantile2(.x, probs = c(0.025, 0.17, 0.83, 0.975))
    )
    tibble::tibble(
      country = colnames(mat),
      variable = label,
      mean = s$mean,
      median = s$median,
      sd = s$sd,
      q2.5 = s[["q2.5"]],
      q17 = s[["q17"]],
      q83 = s[["q83"]],
      q97.5 = s[["q97.5"]]
    )
  }
  country_tbl <- dplyr::bind_rows(
    summ_country(int_mat, "Intercept"),
    summ_country(se_mat, "S.E. Coefficient")
  )

  extracts <- list(
    meta = list(name = "bias_meta_regression", outcome = outcome, mode = config$mode, seed = seed, m = prep$m, n_studies = prep$n_studies),
    network = brmsnma::nma_network(fit),
    relative_effects_mean = brmsnma::nma_relative_effects(fit, type = "mean", networks = "within"),
    heterogeneity = brmsnma:::nma_heterogeneity(fit),
    confounder_effects = conf_tbl,
    country_effects = country_tbl,
    convergence = convergence_diagnostics(fit, max_treedepth = config$mcmc$control$max_treedepth),
    imputation_check = imputation_check(fit),
    provenance = collect_provenance(config)
  )
  compact_rvars(extracts)
  saveRDS(extracts, sum_path)
  out_paths <- bias_metareg_outputs(extracts, config)
  invisible(list(summary_path = sum_path, extracts = extracts, output_paths = out_paths))
}

# ---- 4. Bias by publication year (8 Bayesian categorical regressions) -------

bias_by_year_outputs <- function(extracts, config) {
  tbl_dir <- file.path(config$paths$tables, "bias_by_year")
  fig_dir <- file.path(config$paths$figures, "bias_by_year")
  dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

  pred_rds <- file.path(tbl_dir, "bias_by_year_preds.rds")
  coef_csv <- file.path(tbl_dir, "bias_by_year_coefs.csv")
  saveRDS(extracts$predictions, pred_rds)
  utils::write.csv(extracts$coefficients, coef_csv, row.names = FALSE)

  p <- extracts$predictions |>
    ggplot2::ggplot(ggplot2::aes(x = year, y = median, colour = category, fill = category)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = low_ci, ymax = high_ci), alpha = 0.2, colour = NA) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::facet_wrap(~bias_category, ncol = 4) +
    ggplot2::labs(
      title = "Risk of bias by publication year",
      x = "Publication year",
      y = "Predicted probability",
      colour = "Risk of bias",
      fill = "Risk of bias"
    ) +
    ggplot2::theme_minimal(base_size = 9)
  fig_png <- file.path(fig_dir, "bias_by_year.png")
  fig_pdf <- file.path(fig_dir, "bias_by_year.pdf")
  ggplot2::ggsave(fig_png, p, width = 11, height = 6, dpi = 300, bg = "white")
  ggplot2::ggsave(fig_pdf, p, width = 11, height = 6)

  list(predictions_rds = pred_rds, coefficients_csv = coef_csv, figure_png = fig_png, figure_pdf = fig_pdf)
}

run_bias_by_year <- function(config = pipeline_config(), empty = FALSE) {
  sum_path <- file.path(config$paths$summaries, "bias_by_year", "overall.rds")
  dir.create(dirname(sum_path), recursive = TRUE, showWarnings = FALSE)

  if (!isTRUE(empty) && !isTRUE(config$run_models)) {
    extracts <- readRDS(sum_path)
    out_paths <- bias_by_year_outputs(extracts, config)
    return(invisible(list(summary_path = sum_path, extracts = extracts, output_paths = out_paths)))
  }

  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  raw <- suppressMessages(
    vit$get_vitamin_data(outcome = NA_character_, include_full_bias = TRUE, imputed_data = TRUE)
  )
  bdat <- (if (is.data.frame(raw)) raw else raw[[1L]]) |>
    dplyr::distinct(study, .keep_all = TRUE) |>
    dplyr::mutate(
      year_z = as.numeric(scale(year)),
      age_z = { v <- as.numeric(scale(age)); v[!is.finite(v)] <- 0; v },
      male_z = { v <- as.numeric(scale(male)); v[!is.finite(v)] <- 0; v }
    )

  bias_vars <- c(
    "bias.sequence", "bias.concealment",
    "bias.blinding.participants", "bias.blinding.outcome",
    "bias.incomplete.outcome", "bias.selective.outcome",
    "bias.other", "bias.overall"
  )
  covars <- "year_z + age_z + male_z + depressed + def + anxiety"

  if (isTRUE(empty)) {
    return(list(n_studies = nrow(bdat), bias_vars = bias_vars, year_range = range(bdat$year)))
  }

  old_backend <- getOption("brms.backend")
  options(brms.backend = config$compute$backend)
  on.exit(options(brms.backend = old_backend), add = TRUE)

  y_m <- mean(bdat$year, na.rm = TRUE)
  y_s <- stats::sd(bdat$year, na.rm = TRUE)
  year_seq <- seq(min(bdat$year, na.rm = TRUE), max(bdat$year, na.rm = TRUE), by = 1L)
  pred_base <- bdat |>
    dplyr::select("year", "year_z", "age_z", "male_z", "depressed", "def", "anxiety")
  btemp <- dplyr::bind_rows(lapply(year_seq, function(yr) {
    dplyr::mutate(pred_base, year = yr, year_z = (yr - y_m) / y_s)
  }))

  seed_base <- 136841628L
  coef_list <- list()
  pred_list <- list()
  conv_list <- list()

  for (idx in seq_along(bias_vars)) {
    b <- bias_vars[idx]
    df_b <- bdat |>
      dplyr::mutate(
        "{b}" := stats::relevel(
          forcats::fct_relevel(
            factor(as.character(.data[[b]])),
            intersect(c("low", "some concerns", "high"), unique(as.character(.data[[b]])))
          ),
          ref = "low"
        )
      )
    lvls <- setdiff(levels(df_b[[b]]), "low")
    dpar_names <- paste0("mu", gsub("[^A-Za-z0-9]", "", lvls))
    pr_b <- Reduce(`+`, lapply(dpar_names, function(dp) brms::set_prior("normal(0, 1)", class = "b", dpar = dp)))

    fit_b <- brms::brm(
      stats::as.formula(paste(b, "~", covars)),
      data = df_b,
      family = brms::categorical(refcat = "low"),
      prior = pr_b,
      chains = config$mcmc$chains,
      iter = min(config$mcmc$iter, 2000L),
      warmup = min(config$mcmc$warmup, 1000L),
      cores = config$compute$cores_per_fit,
      seed = seed_base + idx,
      refresh = config$mcmc$refresh,
      silent = config$mcmc$silent
    )

    draws <- posterior::as_draws_df(fit_b)
    beta_cols <- grep("^b_", names(draws), value = TRUE)
    coef_list[[b]] <- dplyr::bind_rows(lapply(beta_cols, function(term) {
      x <- draws[[term]]
      tibble::tibble(
        bias_var = b,
        term = term,
        estimate = stats::median(x),
        std.error = stats::sd(x),
        conf.low = unname(stats::quantile(x, 0.025)),
        conf.high = unname(stats::quantile(x, 0.975))
      )
    }))

    ep <- brms::posterior_epred(fit_b, newdata = btemp)
    d_ep <- dim(ep)
    cat_names <- dimnames(ep)[[3L]]
    n_obs <- nrow(bdat)
    n_yr <- length(year_seq)
    dim(ep) <- c(d_ep[1L], n_obs, n_yr, d_ep[3L])
    ep <- aperm(ep, c(1L, 3L, 4L, 2L))
    ep_mean <- array(
      rowMeans(matrix(ep, nrow = d_ep[1L] * n_yr * d_ep[3L], ncol = n_obs), na.rm = TRUE),
      dim = c(d_ep[1L], n_yr, d_ep[3L]),
      dimnames = list(NULL, as.character(year_seq), cat_names)
    )
    pred_list[[b]] <- expand.grid(
      year = year_seq,
      category = dimnames(ep_mean)[[3L]],
      stringsAsFactors = FALSE
    ) |>
      dplyr::mutate(
        median = as.vector(apply(ep_mean, c(2L, 3L), stats::median)),
        low_ci = as.vector(apply(ep_mean, c(2L, 3L), stats::quantile, probs = 0.025)),
        high_ci = as.vector(apply(ep_mean, c(2L, 3L), stats::quantile, probs = 0.975)),
        bias_category = b
      )
    conv_list[[b]] <- convergence_diagnostics(fit_b)$summary |>
      dplyr::mutate(bias_var = b, .before = 1L)
  }

  pred_df <- dplyr::bind_rows(pred_list) |>
    dplyr::mutate(
      category = forcats::fct_recode(factor(category), "unclear" = "some concerns")
    )

  extracts <- list(
    meta = list(name = "bias_by_year", mode = config$mode, seed_base = seed_base, n_studies = nrow(bdat)),
    coefficients = dplyr::bind_rows(coef_list),
    predictions = pred_df,
    convergence = dplyr::bind_rows(conv_list),
    provenance = collect_provenance(config)
  )
  saveRDS(extracts, sum_path)
  out_paths <- bias_by_year_outputs(extracts, config)
  invisible(list(summary_path = sum_path, extracts = extracts, output_paths = out_paths))
}
