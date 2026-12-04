# Lightweight extract-only helpers for Quarto manuscript & appendix rendering.
#
# Main inputs:  saved RDS extracts under `outputs/summaries/`,
#               tables under `outputs/tables_brmsnma/`,
#               figures under `outputs/figures_brmsnma/`.
# Main outputs: helper functions for inline estimates, augmentation contrasts,
#               formatted flextables, and figure inclusion (HTML + Word safe).
#
# Never reads `outputs/saved_models/` or calls `vit$summary_brms_nma()`.

`%||%` <- function(x, y) if (is.null(x)) y else x

quarto_project_root <- function() {
  rprojroot::find_root(rprojroot::has_file("vitamin_meta.Rproj"))
}

quarto_base_dirs <- function(mode = "full") {
  root <- quarto_project_root()
  if (identical(mode, "smoke")) {
    list(
      summaries = file.path(root, "outputs", "smoke", "summaries"),
      tables = file.path(root, "outputs", "smoke", "tables_brmsnma"),
      figures = file.path(root, "outputs", "smoke", "figures_brmsnma")
    )
  } else {
    list(
      summaries = file.path(root, "outputs", "summaries"),
      tables = file.path(root, "outputs", "tables_brmsnma"),
      figures = file.path(root, "outputs", "figures_brmsnma")
    )
  }
}

# ---- Data loaders (extracts & descriptive metadata only) --------------------

load_descriptive_data <- function() {
  root <- quarto_project_root()
  if (!root %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(root, getOption("box.path"))))
  }
  box::use(vit = R / vit)

  d_primary <- suppressMessages(
    vit$get_vitamin_data(
      outcome = NA_character_,
      simple_analysis = TRUE,
      include_full_bias = TRUE,
      imputed_data = TRUE
    )
  )
  if (!is.data.frame(d_primary)) d_primary <- d_primary[[1L]]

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
  )
  if (!is.data.frame(d_full)) d_full <- d_full[[1L]]

  list(data = d_primary, full_data = d_full)
}

load_manuscript_estimates <- function(analysis, outcome, mode = "full") {
  p <- file.path(
    quarto_base_dirs(mode)$summaries,
    analysis,
    paste0(outcome, "_manuscript_estimates.rds")
  )
  if (file.exists(p)) readRDS(p) else NULL
}

load_extract <- function(analysis, name, mode = "full") {
  p <- file.path(quarto_base_dirs(mode)$summaries, analysis, paste0(name, ".rds"))
  if (file.exists(p)) readRDS(p) else NULL
}

load_table_rds <- function(analysis, stem, mode = "full") {
  p <- file.path(quarto_base_dirs(mode)$tables, analysis, paste0(stem, ".rds"))
  if (file.exists(p)) readRDS(p) else NULL
}

load_combined_prisma <- function(mode = "full") {
  p <- file.path(quarto_base_dirs(mode)$summaries, "combined", "prisma_data.rds")
  if (file.exists(p)) return(readRDS(p))
  legacy <- here::here("outputs", "overall", "prisma_data.rds")
  if (file.exists(legacy)) return(readRDS(legacy))
  NULL
}

# ---- Augmentation contrasts derived directly from primary NMA posterior -----
# Computes exact posterior draws for `antidepressant, <X>` vs `antidepressant`
# within every network that includes antidepressant augmentation arms.

extract_augmentation_contrasts <- function(primary_extract, digits = 2L) {
  if (is.null(primary_extract) || is.null(primary_extract$relative_effects_mean)) {
    return(tibble::tibble())
  }
  re <- primary_extract$relative_effects_mean
  comp <- re$comparisons
  draws <- re$draws

  if (!"network" %in% names(comp)) {
    comp$network <- as.character(primary_extract$networks$network[1L])
  }

  fmt_cri <- function(est, lo, hi) {
    sprintf(
      paste0("%.", digits, "f (%.", digits, "f, %.", digits, "f)"),
      est, lo, hi
    )
  }

  nets <- unique(comp$network)
  rows <- list()

  for (net in nets) {
    idx_net <- which(comp$network == net)
    sub_c <- comp[idx_net, , drop = FALSE]
    sub_d <- draws[idx_net]

    # Case 1: network reference is already "antidepressant"
    direct_idx <- which(sub_c$reference == "antidepressant" & grepl("^antidepressant,", sub_c$treatment))
    for (k in direct_idx) {
      d_k <- sub_d[k]
      s <- posterior::summarise_draws(
        d_k, "mean", "median", "sd",
        ~ posterior::quantile2(.x, probs = c(0.025, 0.975))
      )
      rows[[length(rows) + 1L]] <- tibble::tibble(
        network = net,
        treatment = sub_c$treatment[k],
        reference = "antidepressant",
        mean = s$mean,
        median = s$median,
        sd = s$sd,
        cri_low = s[["q2.5"]],
        cri_high = s[["q97.5"]],
        pr_benefit = as.numeric(posterior::Pr(d_k < 0)),
        estimate_cri = fmt_cri(s$mean, s[["q2.5"]], s[["q97.5"]])
      )
    }

    # Case 2: network reference is placebo (or another control) and "antidepressant" is a node
    ad_idx <- which(sub_c$treatment == "antidepressant")
    aug_idx <- which(sub_c$reference != "antidepressant" & grepl("^antidepressant,", sub_c$treatment))
    if (length(ad_idx) == 1L && length(aug_idx) > 0L) {
      d_ad <- sub_d[ad_idx]
      for (k in aug_idx) {
        diff_k <- sub_d[k] - d_ad
        s <- posterior::summarise_draws(
          diff_k, "mean", "median", "sd",
          ~ posterior::quantile2(.x, probs = c(0.025, 0.975))
        )
        rows[[length(rows) + 1L]] <- tibble::tibble(
          network = net,
          treatment = sub_c$treatment[k],
          reference = "antidepressant",
          mean = s$mean,
          median = s$median,
          sd = s$sd,
          cri_low = s[["q2.5"]],
          cri_high = s[["q97.5"]],
          pr_benefit = as.numeric(posterior::Pr(diff_k < 0)),
          estimate_cri = fmt_cri(s$mean, s[["q2.5"]], s[["q97.5"]])
        )
      }
    }
  }

  if (length(rows) == 0L) return(tibble::tibble())
  dplyr::bind_rows(rows) |>
    dplyr::arrange(.data$network, .data$treatment)
}

# ---- Inline text & estimate lookup helpers ----------------------------------

to_sentence_oxford <- function(x) {
  x <- as.character(x)
  n <- length(x)
  if (n == 0L) return("")
  if (n == 1L) return(x)
  if (n == 2L) return(paste(x, collapse = " and "))
  paste0(paste(x[-n], collapse = ", "), ", and ", x[n])
}

vitamin_range_to_text <- function(r, dose_ranges) {
  if (is.null(dose_ranges) || nrow(dose_ranges) == 0L) {
    return("dose range unavailable")
  }
  min_col <- paste0("min_d.", r)
  max_col <- paste0("max_d.", r)
  if (!all(c(min_col, max_col) %in% names(dose_ranges))) {
    return("dose range unavailable")
  }
  mn <- dose_ranges[[min_col]][1L]
  mx <- dose_ranges[[max_col]][1L]
  if (is.na(mn) || is.na(mx) || identical(mn, "") || identical(mx, "")) {
    return("dose range unavailable")
  }
  if (identical(mn, mx)) {
    glue::glue("the total daily dose was {mn}")
  } else {
    glue::glue("the total daily dose ranged from {mn} to {mx}")
  }
}

vitamin_duration_to_text <- function(r, duration_df) {
  sub <- duration_df |>
    dplyr::filter(grepl(glue::glue("{r}(?![0-9])"), .data$intervention, perl = TRUE))
  if (nrow(sub) == 0L || all(is.na(sub$duration))) {
    return("and duration was not reported")
  }
  mn <- min(sub$duration, na.rm = TRUE)
  mx <- max(sub$duration, na.rm = TRUE)

  fmt_dur <- function(v) {
    if (v == 52) list(val = 1, unit = " year")
    else if (v > 52) list(val = round(v / 52, 1), unit = " years")
    else list(val = v, unit = " weeks")
  }
  d1 <- fmt_dur(mn)
  d2 <- fmt_dur(mx)
  min_unit <- if (identical(d1$unit, d2$unit)) "" else d1$unit

  if (mn == mx) {
    glue::glue("and the duration of supplementation was {d2$val}{d2$unit}")
  } else {
    glue::glue("and the duration of supplementation ranged from {d1$val}{min_unit} to {d2$val}{d2$unit}")
  }
}

lookup_est <- function(
  tbl,
  treatment,
  network = NULL,
  field = c("inline", "mean", "cri_low", "cri_high", "estimate_cri", "pi_95"),
  digits = 2L,
  fallback = "pending full run"
) {
  field <- match.arg(field)
  if (is.null(tbl) || !is.data.frame(tbl) || nrow(tbl) == 0L) return(fallback)

  sub <- tbl |> dplyr::filter(.data$treatment == !!treatment)
  if (!is.null(network) && "network" %in% names(sub)) {
    sub <- sub |> dplyr::filter(.data$network == !!network)
  }
  if (nrow(sub) == 0L) return(fallback)
  row <- sub[1L, , drop = FALSE]

  fmt <- function(v) formatC(v, format = "f", digits = digits)
  switch(
    field,
    inline = sprintf("SMD %s (95%% CrI: %s to %s)", fmt(row$mean), fmt(row$cri_low), fmt(row$cri_high)),
    mean = fmt(row$mean),
    cri_low = fmt(row$cri_low),
    cri_high = fmt(row$cri_high),
    estimate_cri = if ("estimate_cri" %in% names(row)) as.character(row$estimate_cri) else
      sprintf("%s (%s, %s)", fmt(row$mean), fmt(row$cri_low), fmt(row$cri_high)),
    pi_95 = if ("pi_95" %in% names(row) && !is.na(row$pi_95)) as.character(row$pi_95) else "NA"
  )
}

lookup_tau_range <- function(tau_tbl, digits = 2L, fallback = "pending full run") {
  if (is.null(tau_tbl) || !is.data.frame(tau_tbl) || nrow(tau_tbl) == 0L) {
    return(fallback)
  }
  fmt <- function(v) formatC(v, format = "f", digits = digits)
  lo_med <- min(tau_tbl$tau_median, na.rm = TRUE)
  hi_med <- max(tau_tbl$tau_median, na.rm = TRUE)
  if (nrow(tau_tbl) == 1L || fmt(lo_med) == fmt(hi_med)) {
    sprintf(
      "%s (95%% CrI: %s to %s)",
      fmt(tau_tbl$tau_median[1L]),
      fmt(tau_tbl$tau_low[1L]),
      fmt(tau_tbl$tau_high[1L])
    )
  } else {
    sprintf("%s to %s", fmt(lo_med), fmt(hi_med))
  }
}

lookup_tau_network <- function(tau_tbl, network, digits = 2L, fallback = "pending full run") {
  if (is.null(tau_tbl) || !is.data.frame(tau_tbl) || nrow(tau_tbl) == 0L) {
    return(fallback)
  }
  sub <- tau_tbl |> dplyr::filter(.data$network == !!network)
  if (nrow(sub) == 0L) return(fallback)
  fmt <- function(v) formatC(v, format = "f", digits = digits)
  sprintf("%s (95%% CrI: %s to %s)", fmt(sub$tau_median[1L]), fmt(sub$tau_low[1L]), fmt(sub$tau_high[1L]))
}

# ---- Flextable & figure rendering helpers (HTML + Word compatible) ----------

make_flextable <- function(
  df,
  max_width = 6.5,
  font_size = 9,
  merge_cols = NULL,
  empty_msg = "Pending full model run (run `Rscript main.R --mode=full`)."
) {
  if (is.null(df) || !is.data.frame(df) || nrow(df) == 0L) {
    ft <- flextable::flextable(tibble::tibble(Status = empty_msg)) |>
      flextable::autofit() |>
      flextable::set_table_properties(layout = "fixed") |>
      flextable::fit_to_width(max_width = max_width)
    return(ft)
  }

  ft <- flextable::flextable(df)
  if (!is.null(merge_cols)) {
    mc <- intersect(merge_cols, names(df))
    if (length(mc) > 0L) {
      ft <- flextable::merge_v(ft, j = mc)
    }
  }
  ft |>
    flextable::fontsize(size = font_size, part = "all") |>
    flextable::hline(
      border = officer::fp_border(color = "gray70", width = 0.5),
      part = "body"
    ) |>
    flextable::autofit() |>
    flextable::set_table_properties(layout = "fixed") |>
    flextable::fit_to_width(max_width = max_width)
}

render_table_or_placeholder <- function(
  df,
  max_width = 6.5,
  font_size = 9,
  merge_cols = NULL,
  empty_msg = "Pending full model run (run `Rscript main.R --mode=full`)."
) {
  knitr::knit_print(
    make_flextable(
      df = df,
      max_width = max_width,
      font_size = font_size,
      merge_cols = merge_cols,
      empty_msg = empty_msg
    )
  )
}

# Resolve a generated figure under `outputs/figures_brmsnma/<analysis>/<stem>`.
# Uses 300-dpi PNG for HTML and Word (reliably embedded without PDF converters)
# and PDF for LaTeX output. Returns NULL if not yet generated.
resolve_brmsnma_fig <- function(analysis, stem, mode = "full") {
  fig_dir <- file.path(quarto_base_dirs(mode)$figures, analysis)
  prefer_pdf <- knitr::is_latex_output()
  exts <- if (prefer_pdf) c("pdf", "png") else c("png", "pdf")
  in_docs <- basename(normalizePath(getwd(), mustWork = FALSE)) == "documents"
  for (ext in exts) {
    abs_p <- file.path(fig_dir, paste0(stem, ".", ext))
    if (file.exists(abs_p)) {
      if (in_docs) {
        # Copy into project-local `figures/` so Quarto bundles images into `_book/`
        local_rel <- file.path("figures", analysis, paste0(stem, ".", ext))
        dir.create(dirname(local_rel), recursive = TRUE, showWarnings = FALSE)
        if (!file.exists(local_rel) || file.info(abs_p)$mtime > file.info(local_rel)$mtime) {
          file.copy(abs_p, local_rel, overwrite = TRUE)
        }
        return(local_rel)
      }
      return(abs_p)
    }
  }
  NULL
}

include_fig_or_note <- function(
  analysis,
  stem,
  mode = "full",
  missing_note = NULL
) {
  p <- resolve_brmsnma_fig(analysis, stem, mode = mode)
  if (!is.null(p)) {
    return(knitr::include_graphics(p))
  }
  msg <- missing_note %||% sprintf(
    "*Figure pending full model run (`%s/%s`; run `Rscript main.R --mode=full`).*",
    analysis, stem
  )
  knitr::asis_output(paste0("\n\n", msg, "\n\n"))
}

format_rel_effects_table <- function(tbl) {
  if (is.null(tbl) || !is.data.frame(tbl) || nrow(tbl) == 0L) return(NULL)
  out <- tbl |>
    dplyr::mutate(
      pr_benefit_pct = if ("pr_benefit" %in% names(tbl)) {
        sprintf("%.1f%%", 100 * .data$pr_benefit)
      } else {
        NA_character_
      }
    )
  cols <- list(
    Network = if ("network" %in% names(out)) out$network else NULL,
    Intervention = out$treatment,
    Reference = out$reference,
    `SMD (95% CrI)` = out$estimate_cri,
    `95% PI` = if ("pi_95" %in% names(out)) out$pi_95 else NULL,
    `Pr(SMD < 0)` = if ("pr_benefit" %in% names(out)) out$pr_benefit_pct else NULL
  )
  cols <- cols[!vapply(cols, is.null, logical(1L))]
  tibble::as_tibble(cols)
}

format_modifier_table <- function(tbl, modifier_col = NULL, modifier_label = "Level") {
  if (is.null(tbl) || !is.data.frame(tbl) || nrow(tbl) == 0L) return(NULL)
  if (is.null(modifier_col)) {
    cand <- setdiff(
      names(tbl),
      c("network", "treatment", "reference", "mean", "median", "sd", "cri_low", "cri_high", "estimate_cri")
    )
    modifier_col <- if (length(cand) > 0L) cand[1L] else NULL
  }
  out <- tibble::tibble(
    Network = tbl$network,
    Intervention = tbl$treatment,
    Reference = tbl$reference
  )
  if (!is.null(modifier_col) && modifier_col %in% names(tbl)) {
    out[[modifier_label]] <- as.character(tbl[[modifier_col]])
  }
  out[["SMD (95% CrI)"]] <- tbl$estimate_cri
  out
}

format_loo_table <- function(tbl) {
  if (is.null(tbl) || !is.data.frame(tbl) || nrow(tbl) == 0L) return(NULL)
  fmt <- function(x) formatC(as.numeric(x), format = "f", digits = 2L)
  cols <- list(
    Model = as.character(tbl$model),
    `ELPD diff` = if ("elpd_diff" %in% names(tbl)) fmt(tbl$elpd_diff) else NULL,
    `SE diff` = if ("se_diff" %in% names(tbl)) fmt(tbl$se_diff) else NULL,
    `ELPD` = if ("elpd_loo" %in% names(tbl)) {
      fmt(tbl$elpd_loo)
    } else if ("elpd_total" %in% names(tbl)) {
      fmt(tbl$elpd_total)
    } else {
      NULL
    },
    `SE ELPD` = if ("se_elpd_loo" %in% names(tbl)) fmt(tbl$se_elpd_loo) else NULL,
    `p_loo` = if ("p_loo" %in% names(tbl)) fmt(tbl$p_loo) else NULL,
    `Studies` = if ("n_studies" %in% names(tbl)) as.character(tbl$n_studies) else NULL
  )
  cols <- cols[!vapply(cols, is.null, logical(1L))]
  tibble::as_tibble(cols)
}
