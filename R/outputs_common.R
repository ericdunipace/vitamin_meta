# Shared extract-only output helpers: figure/table saving and standard brmsnma plots.
#
# Main inputs:  saved extract list from `R/extract.R` and `config` from `R/config.R`.
# Main outputs:
#   - `save_figure()`, `save_table()`, `format_est_cri()`: reusable export utilities.
#   - `standard_nma_outputs(extracts, config)`: generates all per-analysis figures,
#     tables, and compact manuscript estimates strictly from saved extracts.

format_est_cri <- function(est, low, high, digits = 2L) {
  fmt <- paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)")
  sprintf(fmt, est, low, high)
}

format_interval <- function(low, high, digits = 2L) {
  fmt <- paste0("(%.", digits, "f, %.", digits, "f)")
  sprintf(fmt, low, high)
}

# Save a ggplot object to one or more formats cleanly in `dir`.
save_figure <- function(
  plot,
  dir,
  stem,
  width = 9,
  height = 6,
  formats = c("png", "pdf"),
  dpi = 300
) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  paths <- stats::setNames(character(length(formats)), formats)

  for (fmt in formats) {
    path <- file.path(dir, paste0(stem, ".", fmt))
    if (fmt %in% c("png", "jpeg", "jpg", "tiff")) {
      ggplot2::ggsave(path, plot, width = width, height = height, dpi = dpi, bg = "white")
    } else {
      ggplot2::ggsave(path, plot, width = width, height = height)
    }
    paths[[fmt]] <- path
  }
  paths
}

# Save a data frame / tibble cleanly to CSV, RDS, and optional Word (.docx)
# flextable in the target directory (never overwrites unrelated folders).
save_table <- function(
  df,
  dir,
  stem,
  formats = c("csv", "rds"),
  caption = NULL
) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  paths <- stats::setNames(character(length(formats)), formats)

  for (fmt in formats) {
    path <- file.path(dir, paste0(stem, ".", fmt))
    if (fmt == "csv") {
      utils::write.csv(df, path, row.names = FALSE)
    } else if (fmt == "rds") {
      saveRDS(df, path)
    } else if (fmt == "docx" && requireNamespace("flextable", quietly = TRUE)) {
      ft <- flextable::flextable(df) |>
        flextable::autofit()
      if (!is.null(caption)) {
        ft <- flextable::set_caption(ft, caption = caption)
      }
      flextable::save_as_docx(ft, path = path)
    }
    paths[[fmt]] <- path
  }
  paths
}

# Shared per-analysis output generator: reads ONLY `extracts` (never a fit).
standard_nma_outputs <- function(extracts, config, digits = 2L) {
  outcome <- extracts$meta$outcome
  name <- extracts$meta$name
  outcome_title <- tools::toTitleCase(outcome)
  analysis_title <- tools::toTitleCase(gsub("_", " ", name))

  fig_dir <- file.path(config$paths$figures, name)
  tbl_dir <- file.path(config$paths$tables, name)
  sum_dir <- file.path(config$paths$summaries, name)
  dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)
  dir.create(sum_dir, recursive = TRUE, showWarnings = FALSE)

  out_paths <- list()

  # 1. Network geometry figure
  if (!is.null(extracts$network)) {
    p_net <- plot(extracts$network) +
      ggplot2::labs(
        title = sprintf("%s NMA network: %s", analysis_title, outcome_title)
      )
    n_nets <- nrow(extracts$networks)
    net_h <- if (n_nets <= 2L) 5.5 else if (n_nets <= 4L) 7.5 else 10
    out_paths$network_fig <- save_figure(
      p_net, fig_dir, paste0(outcome, "_network"),
      width = 10, height = net_h
    )
  }

  # 2. Relative effects figure & summary table (+ predictive intervals)
  summary_tbl <- NULL
  if (!is.null(extracts$relative_effects_mean)) {
    p_rel <- plot(extracts$relative_effects_mean) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      ggplot2::labs(
        title = sprintf("%s NMA: %s", analysis_title, outcome_title),
        subtitle = "Within-network posterior relative effects (SMD; 50% and 95% CrI)",
        x = "Standardized mean difference (SMD)",
        y = NULL
      ) +
      ggplot2::theme_minimal(base_size = 10) +
      ggplot2::theme(strip.text = ggplot2::element_text(face = "bold"))

    n_rows <- nrow(extracts$relative_effects_mean$comparisons)
    fig_h <- max(6, min(18, 2.5 + 0.28 * n_rows))
    rel_paths <- save_figure(
      p_rel, fig_dir, paste0(outcome, "_relative_effects"),
      width = 10, height = fig_h
    )
    out_paths$figure_png <- rel_paths[["png"]]
    out_paths$figure_pdf <- rel_paths[["pdf"]]

    mean_sum <- summary(extracts$relative_effects_mean)
    if (!"network" %in% names(mean_sum)) {
      mean_sum <- tibble::add_column(
        mean_sum,
        network = as.character(extracts$networks$network[1L]),
        .before = 1L
      )
    }
    mean_sum <- mean_sum |>
      dplyr::mutate(
        pr_benefit = as.numeric(posterior::Pr(extracts$relative_effects_mean$draws < 0))
      ) |>
      dplyr::select(
        "network", "treatment", "reference",
        mean = "mean", median = "median", sd = "sd",
        cri_low = "q2.5", cri_high = "q97.5",
        "pr_benefit"
      )

    if (!is.null(extracts$relative_effects_pred)) {
      pred_sum <- summary(extracts$relative_effects_pred)
      if (!"network" %in% names(pred_sum)) {
        pred_sum <- tibble::add_column(
          pred_sum,
          network = as.character(extracts$networks$network[1L]),
          .before = 1L
        )
      }
      pred_sum <- pred_sum |>
        dplyr::select("network", "treatment", "reference", pi_low = "q2.5", pi_high = "q97.5")
      mean_sum <- mean_sum |>
        dplyr::left_join(pred_sum, by = c("network", "treatment", "reference"))
    } else {
      mean_sum$pi_low <- NA_real_
      mean_sum$pi_high <- NA_real_
    }

    net_meta_cols <- intersect(
      c("network", "def_target", "dis", "n_studies", "n_contrasts"),
      names(extracts$networks)
    )
    summary_tbl <- mean_sum |>
      dplyr::left_join(
        extracts$networks |> dplyr::select(dplyr::all_of(net_meta_cols)),
        by = "network"
      ) |>
      dplyr::mutate(
        estimate_cri = format_est_cri(mean, cri_low, cri_high, digits = digits),
        pi_95 = ifelse(
          is.finite(pi_low) & is.finite(pi_high),
          format_interval(pi_low, pi_high, digits = digits),
          NA_character_
        )
      )

    tbl_paths <- save_table(
      summary_tbl, tbl_dir, paste0(outcome, "_relative_effects"),
      formats = c("csv", "rds")
    )
    out_paths$table_csv <- tbl_paths[["csv"]]
    out_paths$table_rds <- tbl_paths[["rds"]]
  }

  # 3. Heterogeneity (tau) summary table
  tau_tbl <- NULL
  if (!is.null(extracts$heterogeneity)) {
    tau_names <- names(extracts$heterogeneity)
    if (is.null(tau_names) || length(tau_names) == 0L) {
      tau_names <- as.character(extracts$networks$network[1L])
    }
    tau_tbl <- posterior::summarise_draws(
      extracts$heterogeneity,
      "mean", "median", "sd",
      ~ posterior::quantile2(.x, probs = c(0.025, 0.975))
    ) |>
      dplyr::mutate(network = tau_names) |>
      dplyr::select(
        "network",
        tau_mean = "mean", tau_median = "median", tau_sd = "sd",
        tau_low = "q2.5", tau_high = "q97.5"
      ) |>
      dplyr::mutate(
        tau_summary = format_est_cri(tau_median, tau_low, tau_high, digits = digits)
      )
    out_paths$tau_table <- save_table(
      tau_tbl, tbl_dir, paste0(outcome, "_heterogeneity"),
      formats = c("csv", "rds")
    )
  }

  # 4. Ranks / SUCRA plots & summary table
  ranks_tbl <- NULL
  if (!is.null(extracts$ranks)) {
    ranks_tbl <- summary(extracts$ranks)
    out_paths$ranks_table <- save_table(
      ranks_tbl, tbl_dir, paste0(outcome, "_ranks"),
      formats = c("csv", "rds")
    )
    p_rank <- plot(extracts$ranks, type = "interval") +
      ggplot2::labs(
        title = sprintf("Treatment ranks (%s): %s", analysis_title, outcome_title)
      ) +
      ggplot2::theme_minimal(base_size = 10)
    out_paths$ranks_fig <- save_figure(
      p_rank, fig_dir, paste0(outcome, "_ranks_interval"),
      width = 10, height = max(6, min(16, 2.5 + 0.25 * nrow(ranks_tbl)))
    )
  }

  # 5. Study-level funnel & forest plots via brmsnma (replaces manual funnel code)
  if (!is.null(extracts$study_effects)) {
    p_funnel <- plot(extracts$study_effects, type = "funnel") +
      ggplot2::labs(
        title = sprintf("Comparison-adjusted funnel plot (%s): %s", analysis_title, outcome_title)
      ) +
      ggplot2::theme(legend.position = "none")
    out_paths$funnel_fig <- save_figure(
      p_funnel, fig_dir, paste0(outcome, "_funnel"),
      width = 10, height = max(5.5, min(12, 3 + 1.2 * ceiling(nrow(extracts$networks) / 2)))
    )
  }

  # 6. League tables (named list of tibbles per network or single tibble)
  if (!is.null(extracts$league_table)) {
    lt_rds <- file.path(tbl_dir, paste0(outcome, "_league_table.rds"))
    saveRDS(extracts$league_table, lt_rds)
    out_paths$league_table_rds <- lt_rds
  }

  # 7. UME plots & summary (from fit-stripped brmsnma_ume)
  if (!is.null(extracts$ume)) {
    ume_sum <- summary(extracts$ume)
    out_paths$ume_table <- save_table(
      ume_sum, tbl_dir, paste0(outcome, "_ume"),
      formats = c("csv", "rds")
    )
    p_ume_est <- plot(extracts$ume, type = "estimates") +
      ggplot2::labs(title = sprintf("UME vs consistency (%s): %s", analysis_title, outcome_title))
    p_ume_diff <- plot(extracts$ume, type = "difference") +
      ggplot2::labs(title = sprintf("UME minus consistency (%s): %s", analysis_title, outcome_title))
    ume_h <- max(5, min(16, 2 + 0.28 * nrow(extracts$ume$rows)))
    out_paths$ume_est_fig <- save_figure(p_ume_est, fig_dir, paste0(outcome, "_ume_estimates"), width = 9, height = ume_h)
    out_paths$ume_diff_fig <- save_figure(p_ume_diff, fig_dir, paste0(outcome, "_ume_difference"), width = 9, height = ume_h)
  }

  # 8. Node-splitting plots & summary (from fit-stripped brmsnma_nodesplit)
  if (!is.null(extracts$nodesplit)) {
    ns_sum <- summary(extracts$nodesplit)
    out_paths$nodesplit_table <- save_table(
      ns_sum, tbl_dir, paste0(outcome, "_nodesplit"),
      formats = c("csv", "rds")
    )
    p_ns_est <- plot(extracts$nodesplit, type = "estimates") +
      ggplot2::labs(title = sprintf("Node splitting (%s): %s", analysis_title, outcome_title))
    p_ns_om <- plot(extracts$nodesplit, type = "omega") +
      ggplot2::labs(title = sprintf("Node-splitting inconsistency omega (%s): %s", analysis_title, outcome_title))
    ns_h <- max(4.5, min(12, 2 + 0.55 * nrow(extracts$nodesplit$rows)))
    out_paths$nodesplit_est_fig <- save_figure(p_ns_est, fig_dir, paste0(outcome, "_nodesplit_estimates"), width = 9, height = ns_h)
    out_paths$nodesplit_omega_fig <- save_figure(p_ns_om, fig_dir, paste0(outcome, "_nodesplit_omega"), width = 9, height = ns_h)
  }

  # 9. Covariate / modifier-level contrasts (bias_adjusted, duration_cat)
  if (!is.null(extracts$epred_contrasts)) {
    mod_tbl <- extracts$epred_contrasts |>
      dplyr::select(-dplyr::any_of("draws")) |>
      dplyr::mutate(
        estimate_cri = format_est_cri(mean, cri_low, cri_high, digits = digits)
      )
    mod_paths <- save_table(
      mod_tbl, tbl_dir, paste0(outcome, "_by_level"),
      formats = c("csv", "rds")
    )
    out_paths$modifier_table_csv <- mod_paths[["csv"]]
    out_paths$modifier_table_rds <- mod_paths[["rds"]]
  }

  # 10. Compact manuscript estimates RDS (for Section 4 Quarto reporting)
  nu_tbl <- if (!is.null(extracts$nu)) {
    posterior::summarise_draws(
      extracts$nu,
      "mean", "median",
      ~ posterior::quantile2(.x, probs = c(0.025, 0.975))
    )
  } else {
    NULL
  }

  manuscript_est <- list(
    outcome = outcome,
    analysis = name,
    mode = extracts$meta$mode,
    n_studies = brmsnma::nstudies(extracts$network),
    n_networks = nrow(extracts$networks),
    m = extracts$meta$m,
    relative_effects = summary_tbl,
    heterogeneity = tau_tbl,
    ranks = ranks_tbl,
    nu = nu_tbl,
    ume = if (!is.null(extracts$ume)) summary(extracts$ume) else NULL,
    nodesplit = if (!is.null(extracts$nodesplit)) summary(extracts$nodesplit) else NULL,
    convergence_summary = extracts$convergence$summary
  )
  est_rds <- file.path(sum_dir, paste0(outcome, "_manuscript_estimates.rds"))
  saveRDS(manuscript_est, est_rds)
  out_paths$manuscript_estimates_rds <- est_rds

  out_paths
}
