# Cross-analysis figures, LOO comparison tables, and descriptive outputs.
#
# Main inputs:  saved extract RDS files under `config$paths$summaries` (never
#               reads full model fits) and study-level data via `vit$get_vitamin_data()`
#               and `data/quality.rds` for descriptive summaries.
# Main outputs: `run_combined(config, outcomes)` generating:
#   - primary vs sensitivity relative-effects comparison tables & figures;
#   - cross-analysis heterogeneity (tau) comparison tables & figures;
#   - LOO comparison tables (all studies & non-unique-evidence subset, per outcome);
#   - depression + anxiety multi-panel primary layout;
#   - consolidated demographics tables (distinct non-overwriting files per cohort);
#   - Risk-of-Bias domain summary plot and counts;
#   - PRISMA study-selection counts RDS and flow diagram (via Graphviz `dot`).

source(here::here("R", "outputs_common.R"))

# Load a saved extract if present; return NULL otherwise.
load_extract_if_present <- function(name, outcome, config) {
  path <- file.path(config$paths$summaries, name, paste0(outcome, ".rds"))
  if (!file.exists(path)) {
    return(NULL)
  }
  readRDS(path)
}

# ---- 1. Primary vs sensitivity comparisons ----------------------------------

combined_primary_vs_sensitivity <- function(
  outcome,
  config,
  analyses = c(
    "primary", "low_bias", "some_and_low_bias",
    "bias_adjusted", "gaussian", "no_gain_scores", "no_iran"
  )
) {
  labels <- c(
    primary = "Primary (all studies)",
    low_bias = "Low RoB only",
    some_and_low_bias = "Low + some concerns",
    bias_adjusted = "Bias-adjusted",
    gaussian = "Gaussian likelihood",
    no_gain_scores = "Endpoint scores only",
    no_iran = "Excluding Iran"
  )

  rows <- list()
  for (an in analyses) {
    ext <- load_extract_if_present(an, outcome, config)
    if (is.null(ext) || is.null(ext$relative_effects_mean)) next
    s <- summary(ext$relative_effects_mean)
    if (!"network" %in% names(s)) {
      s$network <- as.character(ext$networks$network[1L])
    }
    rows[[an]] <- s |>
      dplyr::transmute(
        analysis = an,
        analysis_label = unname(labels[an]),
        network = as.character(network),
        treatment = as.character(treatment),
        reference = as.character(reference),
        mean = mean,
        median = median,
        sd = sd,
        cri_low = q2.5,
        cri_high = q97.5,
        estimate_cri = format_est_cri(mean, q2.5, q97.5)
      )
  }

  if (length(rows) == 0L) return(NULL)
  cmp_df <- dplyr::bind_rows(rows)
  cmp_df$analysis_label <- factor(
    cmp_df$analysis_label,
    levels = unname(labels[intersect(analyses, names(rows))])
  )

  tbl_dir <- file.path(config$paths$tables, "combined")
  fig_dir <- file.path(config$paths$figures, "combined")

  tbl_paths <- save_table(
    cmp_df, tbl_dir, paste0(outcome, "_sensitivity_comparison"),
    formats = c("csv", "rds")
  )

  p <- ggplot2::ggplot(
    cmp_df,
    ggplot2::aes(
      x = mean,
      y = stats::reorder(treatment, -mean),
      xmin = cri_low,
      xmax = cri_high,
      colour = analysis_label
    )
  ) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    ggplot2::geom_pointrange(
      position = ggplot2::position_dodge(width = 0.65),
      size = 0.35,
      linewidth = 0.45
    ) +
    ggplot2::facet_wrap(~network, scales = "free_y") +
    ggplot2::labs(
      title = sprintf("Primary vs sensitivity relative effects: %s", tools::toTitleCase(outcome)),
      x = "Standardized mean difference (SMD; mean and 95% CrI)",
      y = NULL,
      colour = "Analysis"
    ) +
    ggplot2::theme_minimal(base_size = 9.5) +
    ggplot2::theme(
      strip.text = ggplot2::element_text(face = "bold"),
      legend.position = "bottom"
    )

  n_trts <- nrow(dplyr::distinct(cmp_df, network, treatment))
  fig_paths <- save_figure(
    p, fig_dir, paste0(outcome, "_sensitivity_comparison"),
    width = 12, height = max(6, min(18, 3 + 0.32 * n_trts))
  )

  list(table = tbl_paths, figure = fig_paths, data = cmp_df)
}

# ---- 2. Cross-analysis heterogeneity (tau) comparison -----------------------

combined_heterogeneity_comparison <- function(
  outcome,
  config,
  analyses = c(
    "primary", "low_bias", "some_and_low_bias",
    "bias_adjusted", "gaussian", "no_gain_scores", "no_iran"
  )
) {
  rows <- list()
  for (an in analyses) {
    ext <- load_extract_if_present(an, outcome, config)
    if (is.null(ext) || is.null(ext$heterogeneity)) next
    tau_names <- names(ext$heterogeneity)
    if (is.null(tau_names) || length(tau_names) == 0L) {
      tau_names <- as.character(ext$networks$network[1L])
    }
    s <- posterior::summarise_draws(
      ext$heterogeneity,
      "mean", "median", "sd",
      ~ posterior::quantile2(.x, probs = c(0.025, 0.975))
    )
    rows[[an]] <- tibble::tibble(
      outcome = outcome,
      analysis = an,
      network = tau_names,
      tau_mean = s$mean,
      tau_median = s$median,
      tau_sd = s$sd,
      tau_low = s[["q2.5"]],
      tau_high = s[["q97.5"]],
      tau_summary = format_est_cri(s$median, s[["q2.5"]], s[["q97.5"]])
    )
  }

  if (length(rows) == 0L) return(NULL)
  tau_df <- dplyr::bind_rows(rows)

  tbl_dir <- file.path(config$paths$tables, "combined")
  fig_dir <- file.path(config$paths$figures, "combined")
  tbl_paths <- save_table(
    tau_df, tbl_dir, paste0(outcome, "_heterogeneity_comparison"),
    formats = c("csv", "rds")
  )

  p <- ggplot2::ggplot(
    tau_df,
    ggplot2::aes(
      x = tau_median,
      y = network,
      xmin = tau_low,
      xmax = tau_high,
      colour = analysis
    )
  ) +
    ggplot2::geom_pointrange(
      position = ggplot2::position_dodge(width = 0.6),
      size = 0.4,
      linewidth = 0.45
    ) +
    ggplot2::labs(
      title = sprintf("Between-study heterogeneity (tau) comparison: %s", tools::toTitleCase(outcome)),
      subtitle = "Posterior median and 95% CrI of tau by network and analysis",
      x = expression(tau),
      y = NULL,
      colour = "Analysis"
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(legend.position = "bottom")

  fig_paths <- save_figure(
    p, fig_dir, paste0(outcome, "_heterogeneity_comparison"),
    width = 10, height = max(5, 2 + 0.5 * length(unique(tau_df$network)))
  )

  list(table = tbl_paths, figure = fig_paths, data = tau_df)
}

# ---- 3. Cross-analysis LOO comparisons (per outcome) ------------------------

# Identify studies whose omission leaves a treatment unidentified or disconnects
# its network (ported from R/brmsnmatest.R).
find_unique_evidence_studies <- function(d1, studies) {
  n_components <- function(d) {
    if (nrow(d) == 0L) return(0L)
    g <- igraph::graph_from_data_frame(d[c(".trt", ".ref")], directed = FALSE)
    igraph::components(g)$no
  }
  vapply(
    studies,
    function(s) {
      net_id <- d1$network[d1$.study == s][1L]
      net <- d1[d1$network == net_id, , drop = FALSE]
      rest <- net[net$.study != s, , drop = FALSE]
      lost <- setdiff(c(net$.trt, net$.ref), c(rest$.trt, rest$.ref))
      length(lost) > 0L || n_components(rest) > n_components(net)
    },
    logical(1L)
  )
}

# Rubin's-rules LOO subset comparison paired by imputation (from R/brmsnmatest.R).
compare_loo_subset <- function(loos, keep) {
  elpd <- lapply(loos, function(l) {
    lapply(l$imputations$pointwise, function(pw) pw[keep, "elpd_loo"])
  })
  total <- vapply(elpd, function(m) mean(vapply(m, sum, numeric(1L))), numeric(1L))
  best <- elpd[[which.max(total)]]
  out <- t(vapply(
    elpd,
    function(m) {
      d <- Map(`-`, m, best)
      est <- vapply(d, sum, numeric(1L))
      se <- vapply(d, function(x) sqrt(length(x) * stats::var(x)), numeric(1L))
      c(
        elpd_total = mean(vapply(m, sum, numeric(1L))),
        elpd_diff = mean(est),
        se_diff = sqrt(mean(se^2) + (1 + 1 / length(est)) * stats::var(est))
      )
    },
    numeric(3L)
  ))
  out <- out[order(-out[, "elpd_diff"]), , drop = FALSE]
  tibble::as_tibble(out, rownames = "model")
}

combined_loo_comparison <- function(outcome, config) {
  ext_primary <- load_extract_if_present("primary", outcome, config)
  if (is.null(ext_primary) || is.null(ext_primary$loo)) return(NULL)

  loos <- list(primary_student_t = ext_primary$loo)
  if (!is.null(ext_primary$ume_loo)) {
    loos$primary_ume <- ext_primary$ume_loo
  }
  ext_gauss <- load_extract_if_present("gaussian", outcome, config)
  if (!is.null(ext_gauss) && !is.null(ext_gauss$loo)) {
    # Only include Gaussian if fitted to the exact same study set & imputation count
    same_studies <- identical(
      rownames(ext_primary$loo$pointwise),
      rownames(ext_gauss$loo$pointwise)
    )
    same_m <- length(ext_primary$loo$imputations$pointwise) ==
      length(ext_gauss$loo$imputations$pointwise)
    if (same_studies && same_m) {
      loos$primary_gaussian <- ext_gauss$loo
    }
  }

  if (length(loos) < 2L) return(NULL)

  full_cmp <- loo::loo_compare(loos)
  full_df <- as.data.frame(full_cmp)
  full_tbl <- if ("model" %in% names(full_df)) {
    tibble::as_tibble(full_df)
  } else {
    tibble::as_tibble(full_df, rownames = "model")
  }
  full_tbl <- full_tbl |>
    dplyr::mutate(outcome = outcome, subset = "all_studies", .before = 1L)

  studies <- rownames(ext_primary$loo$pointwise)
  uniq_ev <- find_unique_evidence_studies(ext_primary$data[[1L]], studies)
  non_uniq <- studies[!uniq_ev]

  sub_tbl <- if (length(non_uniq) >= 2L) {
    compare_loo_subset(loos, non_uniq) |>
      dplyr::mutate(
        outcome = outcome,
        subset = "shared_evidence_only",
        n_studies = length(non_uniq),
        .before = 1L
      )
  } else {
    NULL
  }

  tbl_dir <- file.path(config$paths$tables, "combined")
  # Outcome-specific filenames so anxiety never overwrites depression
  full_paths <- save_table(
    full_tbl, tbl_dir, paste0(outcome, "_loo_comparison"),
    formats = c("csv", "rds")
  )
  sub_paths <- if (!is.null(sub_tbl)) {
    save_table(
      sub_tbl, tbl_dir, paste0(outcome, "_loo_comparison_shared_evidence"),
      formats = c("csv", "rds")
    )
  } else {
    NULL
  }

  list(
    all_studies = full_tbl,
    shared_evidence = sub_tbl,
    unique_evidence_studies = studies[uniq_ev],
    paths = list(all_studies = full_paths, shared_evidence = sub_paths)
  )
}

# ---- 4. Multi-panel depression + anxiety primary layout ---------------------

combined_multipanel_primary <- function(config) {
  ext_dep <- load_extract_if_present("primary", "depression", config)
  ext_anx <- load_extract_if_present("primary", "anxiety", config)
  if (is.null(ext_dep) || is.null(ext_anx)) return(NULL)

  p_dep <- plot(ext_dep$relative_effects_mean) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::labs(title = "A. Depression (all studies)", x = "SMD", y = NULL) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))

  p_anx <- plot(ext_anx$relative_effects_mean) +
    ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    ggplot2::labs(title = "B. Anxiety (all studies)", x = "SMD", y = NULL) +
    ggplot2::theme_minimal(base_size = 9) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))

  p_both <- patchwork::wrap_plots(p_dep, p_anx, ncol = 2L, widths = c(1.25, 1))
  fig_dir <- file.path(config$paths$figures, "combined")
  save_figure(p_both, fig_dir, "primary_depression_anxiety", width = 14, height = 10)
}

# ---- 5. Consolidated demographics tables (no overwritten outputs) -----------

summarize_cohort_demographics <- function(arm_df, cohort_label) {
  study_df <- arm_df |>
    dplyr::distinct(study, .keep_all = TRUE)
  arm_unique <- arm_df |>
    dplyr::distinct(study, intervention, .keep_all = TRUE)

  tibble::tibble(
    cohort = cohort_label,
    n_studies = nrow(study_df),
    n_arms = nrow(arm_unique),
    total_baseline_N = sum(arm_unique$baseline.N, na.rm = TRUE),
    total_final_N = sum(arm_unique$final.N, na.rm = TRUE),
    attrition_pct = round(
      100 * (1 - sum(arm_unique$final.N, na.rm = TRUE) / sum(arm_unique$baseline.N, na.rm = TRUE)),
      1
    ),
    year_min = min(study_df$year, na.rm = TRUE),
    year_max = max(study_df$year, na.rm = TRUE),
    duration_median_wk = stats::median(study_df$duration, na.rm = TRUE),
    duration_min_wk = min(study_df$duration, na.rm = TRUE),
    duration_max_wk = max(study_df$duration, na.rm = TRUE),
    age_weighted_mean = round(
      stats::weighted.mean(arm_unique$age, arm_unique$baseline.N, na.rm = TRUE),
      2
    ),
    male_weighted_pct = round(
      stats::weighted.mean(arm_unique$male, arm_unique$baseline.N, na.rm = TRUE),
      1
    ),
    n_low_bias = sum(study_df$bias == "low", na.rm = TRUE),
    n_some_concerns = sum(study_df$bias == "some concerns", na.rm = TRUE),
    n_high_bias = sum(study_df$bias == "high", na.rm = TRUE),
    n_countries = dplyr::n_distinct(study_df$country, na.rm = TRUE)
  )
}

combined_demographics <- function(config) {
  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  d_all <- suppressMessages(
    vit$get_vitamin_data(outcome = NA_character_, simple_analysis = TRUE, imputed_data = TRUE)
  )[[1L]]
  d_dep <- suppressMessages(
    vit$get_vitamin_data(outcome = "depression", simple_analysis = TRUE, imputed_data = TRUE)
  )[[1L]]
  d_anx <- suppressMessages(
    vit$get_vitamin_data(outcome = "anxiety", simple_analysis = TRUE, imputed_data = TRUE)
  )[[1L]]

  cohorts <- list(
    all_studies = d_all,
    low_bias = dplyr::filter(d_all, bias == "low"),
    depression_all = d_dep,
    depression_low_bias = dplyr::filter(d_dep, bias == "low"),
    anxiety_all = d_anx,
    anxiety_low_bias = dplyr::filter(d_anx, bias == "low")
  )

  tbl_dir <- file.path(config$paths$tables, "combined")
  per_cohort <- lapply(names(cohorts), function(nm) {
    tbl <- summarize_cohort_demographics(cohorts[[nm]], nm)
    save_table(tbl, tbl_dir, paste0("demographics_", nm), formats = c("csv", "rds"))
    tbl
  })
  all_tbl <- dplyr::bind_rows(per_cohort)
  all_paths <- save_table(all_tbl, tbl_dir, "demographics_summary", formats = c("csv", "rds"))

  list(summary = all_tbl, paths = all_paths)
}

# ---- 6. Risk-of-Bias domain summary plot (adapted from R/quality_plot.R) ----

combined_rob_plot <- function(config) {
  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  d_full <- suppressMessages(
    vit$get_vitamin_data(
      outcome = NA_character_,
      simple_analysis = FALSE,
      include_full_bias = TRUE,
      min_time = 0,
      max_time = Inf,
      imputed_data = TRUE
    )
  )[[1L]]

  qual <- readRDS(here::here("data", "quality.rds")) |>
    dplyr::filter(study %in% d_full$study)

  domain_levels <- c(
    "Random sequence generation",
    "Allocation concealment",
    "Blinding of participants and personnel",
    "Blinding of outcome assessment",
    "Incomplete outcome data",
    "Selective outcome reporting",
    "Other sources of bias",
    "Overall"
  )

  rob <- qual |>
    tidyr::pivot_longer(cols = -"study", names_to = "domain", values_to = "judgment") |>
    dplyr::mutate(
      judgment = as.character(judgment),
      domain = dplyr::recode(
        domain,
        "bias.sequence" = "Random sequence generation",
        "bias.concealment" = "Allocation concealment",
        "bias.blinding.participants" = "Blinding of participants and personnel",
        "bias.blinding.outcome" = "Blinding of outcome assessment",
        "bias.incomplete.outcome" = "Incomplete outcome data",
        "bias.selective.outcome" = "Selective outcome reporting",
        "bias.other" = "Other sources of bias",
        "bias.overall" = "Overall"
      )
    ) |>
    dplyr::filter(domain %in% domain_levels, judgment %in% c("high", "some concerns", "low")) |>
    dplyr::count(domain, judgment) |>
    dplyr::group_by(domain) |>
    dplyr::mutate(percent = 100 * n / sum(n)) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      sep = ifelse(domain == "Overall", "under", "over"),
      domain = forcats::fct_rev(factor(domain, levels = domain_levels)),
      judgment = factor(judgment, levels = c("high", "some concerns", "low"))
    )

  p_rob <- ggplot2::ggplot(rob, ggplot2::aes(x = domain, y = percent, fill = judgment)) +
    ggplot2::geom_bar(stat = "identity", position = "stack") +
    ggplot2::coord_flip() +
    ggplot2::scale_y_continuous(labels = function(x) paste0(x, "%")) +
    ggplot2::scale_fill_manual(
      values = c("low" = "#3A8F6A", "some concerns" = "#D9903D", "high" = "#C43C3C")
    ) +
    ggplot2::labs(x = NULL, y = "Percentage", fill = "Judgment", title = "Risk of Bias") +
    ggplot2::facet_grid(rows = ggplot2::vars(sep), scales = "free_y", space = "free_y") +
    vit$theme_vit() +
    ggplot2::theme(
      panel.border = ggplot2::element_blank(),
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      strip.text = ggplot2::element_blank(),
      strip.background = ggplot2::element_blank()
    )

  fig_dir <- file.path(config$paths$figures, "combined")
  sum_dir <- file.path(config$paths$summaries, "combined")
  dir.create(sum_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(rob, file.path(sum_dir, "rob_summary.rds"))
  fig_paths <- save_figure(p_rob, fig_dir, "rob", width = 8, height = 5)

  # Traffic-light domain-by-study plots split into two readable halves
  rob_tl <- qual |>
    tidyr::pivot_longer(cols = -study, names_to = "domain", values_to = "judgment") |>
    dplyr::mutate(
      domain = forcats::fct_recode(
        factor(domain),
        "D1: Sequence" = "bias.sequence",
        "D2: Concealment" = "bias.concealment",
        "D3: Blinding (part.)" = "bias.blinding.participants",
        "D4: Blinding (out.)" = "bias.blinding.outcome",
        "D5: Incomplete" = "bias.incomplete.outcome",
        "D6: Selective" = "bias.selective.outcome",
        "D7: Other" = "bias.other",
        "Overall" = "bias.overall"
      ),
      domain = forcats::fct_relevel(
        domain,
        "D1: Sequence", "D2: Concealment", "D3: Blinding (part.)",
        "D4: Blinding (out.)", "D5: Incomplete", "D6: Selective",
        "D7: Other", "Overall"
      ),
      judgment = forcats::fct_recode(
        factor(judgment),
        "Low" = "low",
        "Unclear" = "some concerns",
        "High" = "high"
      ),
      judgment = forcats::fct_relevel(judgment, "Low", "Unclear", "High")
    )

  all_studies_sorted <- sort(unique(rob_tl$study))
  mid <- ceiling(length(all_studies_sorted) / 2L)
  halves <- list(
    first = all_studies_sorted[seq_len(mid)],
    second = all_studies_sorted[seq.int(mid + 1L, length(all_studies_sorted))]
  )

  tl_paths <- list()
  for (nm in names(halves)) {
    sub_tl <- rob_tl |>
      dplyr::filter(study %in% halves[[nm]]) |>
      dplyr::mutate(study = factor(study, levels = rev(halves[[nm]])))
    p_tl <- ggplot2::ggplot(sub_tl, ggplot2::aes(x = domain, y = study, fill = judgment)) +
      ggplot2::geom_tile(colour = "white", linewidth = 0.4) +
      ggplot2::scale_fill_manual(
        values = c("Low" = "#3A8F6A", "Unclear" = "#D9903D", "High" = "#C43C3C")
      ) +
      ggplot2::labs(x = NULL, y = NULL, fill = "Judgment") +
      ggplot2::theme_minimal(base_size = 8.5) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 35, hjust = 1, vjust = 1),
        legend.position = "bottom",
        panel.grid = ggplot2::element_blank()
      )
    stem <- paste0("rob_", nm, "_half_traffic_light")
    tl_paths[[nm]] <- save_figure(
      p_tl, fig_dir, stem,
      width = 8.5, height = max(5, 1.5 + 0.22 * length(halves[[nm]]))
    )
  }

  list(data = rob, figure = fig_paths, traffic_light = tl_paths)
}

# ---- 6b. Dose ranges & study-level characteristics tables -------------------

combined_dose_and_study_tables <- function(config) {
  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  d_all <- suppressMessages(
    vit$get_vitamin_data(
      outcome = NA_character_,
      simple_analysis = TRUE,
      include_full_bias = TRUE,
      imputed_data = TRUE
    )
  )[[1L]]

  d_full <- suppressMessages(
    vit$get_vitamin_data(
      outcome = NA_character_,
      simple_analysis = FALSE,
      include_full_bias = TRUE,
      additive_tx = TRUE,
      min_time = 4,
      max_time = Inf,
      imputed_data = TRUE
    )
  )[[1L]]

  clean_vit <- function(col) {
    v <- sub("^d\\.", "", col)
    ifelse(v %in% c("B1", "B2", "B3", "B5", "B6", "B7", "B9", "B12", "C", "D"), paste("vitamin", v), v)
  }

  calc_dose_ranges <- function(df) {
    d_cols <- grep("^d\\.", names(df), value = TRUE)
    arm_df <- df |>
      dplyr::distinct(study, intervention, .keep_all = TRUE) |>
      dplyr::mutate(dplyr::across(dplyr::all_of(d_cols), ~ {
        v <- suppressWarnings(as.numeric(.x))
        ifelse(is.na(v) | v == 0, NA_real_, v)
      }))

    res <- list()
    for (cl in d_cols) {
      vals <- arm_df[[cl]]
      ok <- is.finite(vals)
      vn <- clean_vit(cl)
      if (!any(ok)) {
        res[[paste0("min_", cl)]] <- NA_character_
        res[[paste0("max_", cl)]] <- NA_character_
        res[[paste0("mean_", cl)]] <- NA_character_
      } else {
        res[[paste0("min_", cl)]] <- vit$convert_g_to_dose(vn, min(vals[ok]))
        res[[paste0("max_", cl)]] <- vit$convert_g_to_dose(vn, max(vals[ok]))
        res[[paste0("mean_", cl)]] <- vit$convert_g_to_dose(
          vn, stats::weighted.mean(vals[ok], arm_df$baseline.N[ok], na.rm = TRUE)
        )
      }
    }
    tibble::as_tibble(res)
  }

  tbl_dir <- file.path(config$paths$tables, "combined")
  dr_all <- calc_dose_ranges(d_all)
  dr_low <- calc_dose_ranges(dplyr::filter(d_all, bias == "low"))

  save_table(dr_all, tbl_dir, "dose_ranges_all", formats = c("csv", "rds"))
  save_table(dr_low, tbl_dir, "dose_ranges_low_bias", formats = c("csv", "rds"))

  build_study_tbl <- function(df) {
    df |>
      dplyr::group_by(study) |>
      dplyr::summarise(
        Year = dplyr::first(year),
        Country = dplyr::first(as.character(country)),
        Outcomes = paste(sort(unique(as.character(target))), collapse = ", "),
        Interventions = paste(sort(unique(as.character(intervention))), collapse = " vs "),
        `Duration (wk)` = dplyr::first(duration),
        `Baseline N` = sum(baseline.N[!duplicated(intervention)], na.rm = TRUE),
        `Mean Age` = round(stats::weighted.mean(age[!duplicated(intervention)], baseline.N[!duplicated(intervention)], na.rm = TRUE), 1),
        `% Male` = round(100 * stats::weighted.mean(male[!duplicated(intervention)], baseline.N[!duplicated(intervention)], na.rm = TRUE), 1),
        `Deficiency` = paste(unique(na.omit(as.character(def))), collapse = "/"),
        `Overall RoB` = dplyr::first(as.character(bias)),
        .groups = "drop"
      ) |>
      dplyr::arrange(study) |>
      dplyr::rename(Study = study)
  }

  sc_primary <- build_study_tbl(d_all)
  sc_full <- build_study_tbl(d_full)
  sc_low <- build_study_tbl(dplyr::filter(d_all, bias == "low"))

  save_table(sc_primary, tbl_dir, "study_characteristics_primary", formats = c("csv", "rds"))
  save_table(sc_full, tbl_dir, "study_characteristics_all", formats = c("csv", "rds"))
  save_table(sc_low, tbl_dir, "study_characteristics_low_bias", formats = c("csv", "rds"))

  list(
    dose_ranges_all = dr_all,
    dose_ranges_low_bias = dr_low,
    study_characteristics_primary = sc_primary,
    study_characteristics_all = sc_full,
    study_characteristics_low_bias = sc_low
  )
}

# ---- 7. PRISMA study selection counts & diagram -----------------------------

combined_prisma <- function(config) {
  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  d_primary <- suppressMessages(
    vit$get_vitamin_data(
      outcome = NA_character_,
      simple_analysis = TRUE,
      include_full_bias = TRUE,
      imputed_data = TRUE
    )
  )[[1L]]
  d_all_eligible <- suppressMessages(
    vit$get_vitamin_data(
      outcome = NA_character_,
      simple_analysis = FALSE,
      include_full_bias = TRUE,
      additive_tx = TRUE,
      min_time = 4,
      max_time = Inf,
      imputed_data = TRUE
    )
  )[[1L]]

  n_primary <- dplyr::n_distinct(d_primary$study)
  n_low_bias <- dplyr::n_distinct(d_primary$study[d_primary$bias == "low"])
  n_included <- dplyr::n_distinct(d_all_eligible$study)
  n_sensitivity_only <- n_included - n_primary

  prisma_data <- list(
    N_initial_studies = 5036L,
    N_exclude = 1886L,
    N_screened = 5036L - 1886L,
    N_exclude_screen = 2849L,
    N_full_text = (5036L - 1886L) - 2849L,
    N_exclude_full_text = 190L,
    N_extracted = ((5036L - 1886L) - 2849L) - 190L,
    N_included = n_included,
    N_main_analysis = n_primary,
    N_low_bias = n_low_bias,
    N_sensitivity_only = n_sensitivity_only,
    N_exclude_after_extract = (((5036L - 1886L) - 2849L) - 190L) - n_included
  )

  sum_dir <- file.path(config$paths$summaries, "combined")
  fig_dir <- file.path(config$paths$figures, "combined")
  dir.create(sum_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  prisma_rds <- file.path(sum_dir, "prisma_data.rds")
  saveRDS(prisma_data, prisma_rds)

  dot_txt <- glue::glue(
    'digraph prisma2020 {{
      graph [layout = dot, rankdir = TB, splines = ortho, nodesep = 0.7, ranksep = 0.55]
      node [shape = box, style = "rounded,filled", fillcolor = "#FFFFFF", color = "#333333", fontname = "Helvetica", fontsize = 11, margin = "0.2,0.12"]
      edge [color = "#333333", penwidth = 1.1]

      rec_id [label = "Records identified from databases\\n(n = {prisma_data$N_initial_studies})"]
      rec_removed [label = "Duplicate records removed\\n(n = {prisma_data$N_exclude})"]
      rec_screened [label = "Records screened\\n(n = {prisma_data$N_screened})"]
      rec_excluded [label = "Records excluded\\n(n = {prisma_data$N_exclude_screen})"]
      rep_assessed [label = "Reports assessed for eligibility\\n(n = {prisma_data$N_full_text})"]
      rep_excluded [label = "Reports excluded\\n(n = {prisma_data$N_exclude_full_text})"]
      rep_extracted [label = "Studies included in extraction\\n(n = {prisma_data$N_extracted})"]
      rep_ex_ext [label = "Excluded after data extraction\\n(n = {prisma_data$N_exclude_after_extract})"]
      included [label = "Studies included in analyses (n = {prisma_data$N_included})\\n- Primary all-studies analysis (n = {prisma_data$N_main_analysis})\\n- Sensitivity analyses only (n = {prisma_data$N_sensitivity_only})"]

      {{ rank = same; rec_id; rec_removed }}
      {{ rank = same; rec_screened; rec_excluded }}
      {{ rank = same; rep_assessed; rep_excluded }}
      {{ rank = same; rep_extracted; rep_ex_ext }}

      rec_id -> rec_screened -> rep_assessed -> rep_extracted -> included
      rec_id -> rec_removed
      rec_screened -> rec_excluded
      rep_assessed -> rep_excluded
      rep_extracted -> rep_ex_ext
    }}'
  )

  dot_path <- file.path(sum_dir, "prisma_flow_diagram.dot")
  writeLines(dot_txt, dot_path)

  fig_paths <- NULL
  dot_cmd <- Sys.which("dot")
  if (nzchar(dot_cmd)) {
    pdf_path <- file.path(fig_dir, "prisma_flow_diagram.pdf")
    png_path <- file.path(fig_dir, "prisma_flow_diagram.png")
    st1 <- system2(dot_cmd, c("-Tpdf", dot_path, "-o", pdf_path))
    st2 <- system2(dot_cmd, c("-Tpng", "-Gdpi=300", dot_path, "-o", png_path))
    if (identical(st1, 0L) && identical(st2, 0L)) {
      fig_paths <- c(pdf = pdf_path, png = png_path)
    }
  } else {
    cli::cli_alert_info("Graphviz `dot` not found on PATH; wrote DOT source to {.path {dot_path}}.")
  }

  list(data = prisma_data, rds = prisma_rds, dot = dot_path, figure = fig_paths)
}

# ---- Entry point: run all combined & descriptive outputs --------------------

run_combined <- function(
  config = pipeline_config(),
  outcomes = c("depression", "anxiety")
) {
  cli::cli_h2("Running combined outputs (mode = {config$mode})")
  out <- list()

  for (outcome in outcomes) {
    out[[paste0("sensitivity_cmp_", outcome)]] <- combined_primary_vs_sensitivity(outcome, config)
    out[[paste0("heterogeneity_cmp_", outcome)]] <- combined_heterogeneity_comparison(outcome, config)
    out[[paste0("loo_cmp_", outcome)]] <- combined_loo_comparison(outcome, config)
  }

  out$multipanel_primary <- combined_multipanel_primary(config)
  out$demographics <- combined_demographics(config)
  out$dose_and_studies <- combined_dose_and_study_tables(config)
  out$rob <- combined_rob_plot(config)
  out$prisma <- combined_prisma(config)

  cli::cli_alert_success("Combined outputs complete.")
  invisible(out)
}
