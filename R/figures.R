library(dplyr)
library(ggplot2)
library(patchwork)
library(glue)
library(here)
source(here("R", "data.R"))

# Run R/tables.R first; PRISMA, sensitivity/tau comparisons, country effects,
# and bias-by-year figures read the summary tables in outputs/tables/.
fig_dir <- here("outputs", "figures")
tbl_dir <- here("outputs", "tables")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

save_fig <- function(plot, stem, width = 10, height = 6) {
  ggsave(here(fig_dir, paste0(stem, ".pdf")), plot, width = width, height = height)
  ggsave(here(fig_dir, paste0(stem, ".png")), plot, width = width, height = height, dpi = 300, bg = "white")
}

# Polish brmsnma::plot(re) with canonical network facet titles and compact treatment y-labels
plot_forest_clean <- function(re, outcome, ncol = 2, by_network = TRUE, title = NULL, subtitle = NULL, xlab = "Standardized mean difference (SMD)", base_size = 10) {
  p <- suppressMessages(plot(re)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    labs(title = title, subtitle = subtitle, x = xlab, y = NULL) +
    theme_minimal(base_size = base_size) +
    theme(strip.text = element_text(face = "bold", size = base_size - 1))

  if (by_network) {
    net_lbls <- label_network(re$rows$network, re$rows$reference, outcome)
    net_map <- setNames(factor(net_lbls, levels = unique(net_lbls)), names(re$draws))
    p <- suppressMessages(
      p +
        scale_y_discrete(limits = rev, labels = \(s) sub(" vs .*$", "", sub("^[^:]+:", "", s))) +
        facet_wrap(vars(net_map[as.character(.data$parameter)]), ncol = ncol, scales = "free_y")
    )
  }
  p
}

# ---- 1. Risk of bias (summary bar chart + traffic-light halves) ----
source(here("R", "quality_plot.R"))

# ---- 2. PRISMA flow diagram ----
cli::cli_inform("Making PRISMA flow diagram")
prisma <- readRDS(here(tbl_dir, "prisma_counts.rds"))
dot_txt <- glue(
  'digraph prisma2020 {{
    graph [layout = dot, rankdir = TB, splines = ortho, nodesep = 0.7, ranksep = 0.55]
    node [shape = box, style = "rounded,filled", fillcolor = "#FFFFFF", color = "#333333", fontname = "Helvetica", fontsize = 11, margin = "0.2,0.12"]
    edge [color = "#333333", penwidth = 1.1]

    rec_id [label = "Records identified from databases\\n(n = {prisma$N_initial_studies})"]
    rec_removed [label = "Duplicate records removed\\n(n = {prisma$N_exclude})"]
    rec_screened [label = "Records screened\\n(n = {prisma$N_screened})"]
    rec_excluded [label = "Records excluded\\n(n = {prisma$N_exclude_screen})"]
    rep_assessed [label = "Reports assessed for eligibility\\n(n = {prisma$N_full_text})"]
    rep_excluded [label = "Reports excluded\\n(n = {prisma$N_exclude_full_text})"]
    rep_extracted [label = "Studies included in extraction\\n(n = {prisma$N_extracted})"]
    rep_ex_ext [label = "Excluded after data extraction\\n(n = {prisma$N_exclude_after_extract})"]
    included [label = "Studies included in analyses (n = {prisma$N_included})\\n- Primary all-studies analysis (n = {prisma$N_main_analysis})\\n- Sensitivity analyses only (n = {prisma$N_sensitivity_only})"]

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
dot_path <- here(fig_dir, "prisma_flow_diagram.dot")
writeLines(dot_txt, dot_path)
system2("dot", c("-Tpdf", dot_path, "-o", here(fig_dir, "prisma_flow_diagram.pdf")))
system2("dot", c("-Tpng", "-Gdpi=300", dot_path, "-o", here(fig_dir, "prisma_flow_diagram.png")))

# ---- 3. Primary and sensitivity NMA figures ----
primary_panels <- list()

for (outcome in c("depression", "anxiety")) {
  cli::cli_inform("Making NMA figures: outcome = {outcome}")
  mod_dir <- here("outputs", "saved_models", outcome)
  title_out <- tools::toTitleCase(outcome)

  fit <- readRDS(here(mod_dir, "primary.rds"))
  n_nets <- length(nma_reference(fit))
  net_h <- if (n_nets <= 2) 5.5 else if (n_nets <= 4) 7.5 else 10

  # Primary network geometry
  p_net <- plot(nma_network(fit)) +
    labs(title = paste0("Primary NMA network: ", title_out))
  save_fig(p_net, paste0(outcome, "_primary_network"), width = 11, height = net_h)

  # Low-bias sensitivity network geometry
  fit_low <- readRDS(here(mod_dir, "low_bias.rds"))
  n_nets_low <- length(nma_reference(fit_low))
  p_net_low <- plot(nma_network(fit_low)) +
    labs(title = paste0("Low risk-of-bias NMA network: ", title_out))
  save_fig(
    p_net_low, paste0(outcome, "_low_bias_network"),
    width = 11, height = if (n_nets_low <= 2) 5.5 else if (n_nets_low <= 4) 7.5 else 10
  )

  # Primary relative effects forest plot
  re <- nma_relative_effects(fit, type = "mean", networks = "within")
  p_rel <- plot_forest_clean(
    re, outcome, ncol = 2,
    title = paste0("Primary NMA: ", title_out),
    subtitle = "Within-network posterior relative effects vs placebo or named reference (50% and 95% CrI)"
  )
  save_fig(
    p_rel, paste0(outcome, "_primary_relative_effects"),
    width = 12, height = max(6.5, min(14, 2.5 + 0.25 * nrow(re$rows)))
  )

  # Panel for the combined main manuscript figure (2-column layout)
  primary_panels[[outcome]] <- plot_forest_clean(
    re, outcome, ncol = 2,
    title = if (outcome == "depression") "A. Depression (all studies)" else "B. Anxiety (all studies)",
    xlab = "SMD", base_size = 9.5
  )

  # Ranks (interval plot)
  rk <- nma_ranks(fit, better_direction = "lower", networks = "within")
  p_rank <- suppressMessages(
    plot(rk, type = "interval") +
      scale_y_discrete(labels = \(s) sub("^[^:]+:", "", s)) +
      scale_x_continuous(breaks = \(lim) unique(round(pretty(lim, n = 5)))) +
      labs(title = paste0("Treatment ranks (primary): ", title_out)) +
      theme_minimal(base_size = 10) +
      theme(strip.text = element_text(face = "bold"))
  )
  save_fig(
    p_rank, paste0(outcome, "_primary_ranks"),
    width = 11, height = max(6, min(15, 2.5 + 0.22 * nrow(summary(rk))))
  )

  # Comparison-adjusted funnel plot
  p_funnel <- plot(nma_study_effects(fit), type = "funnel") +
    labs(title = paste0("Comparison-adjusted funnel plot: ", title_out)) +
    theme(legend.position = "none")
  save_fig(
    p_funnel, paste0(outcome, "_primary_funnel"),
    width = 10, height = max(5.5, min(12, 3 + 1.2 * ceiling(n_nets / 2)))
  )

  # UME inconsistency plots
  ume <- readRDS(here(mod_dir, "primary_ume.rds"))
  ume_h <- max(5, min(16, 2 + 0.28 * nrow(ume$rows)))
  save_fig(
    plot(ume, type = "estimates") + labs(title = paste0("UME vs consistency: ", title_out)),
    paste0(outcome, "_primary_ume_estimates"), width = 9.5, height = ume_h
  )
  save_fig(
    plot(ume, type = "difference") + labs(title = paste0("UME minus consistency: ", title_out)),
    paste0(outcome, "_primary_ume_difference"), width = 9.5, height = ume_h
  )

  # Node-splitting plots
  ns <- readRDS(here(mod_dir, "primary_nodesplit.rds"))
  ns_h <- max(4.5, min(12, 2 + 0.55 * nrow(ns$rows)))
  save_fig(
    plot(ns, type = "estimates") + labs(title = paste0("Node splitting: ", title_out)),
    paste0(outcome, "_primary_nodesplit_estimates"), width = 9.5, height = ns_h
  )
  save_fig(
    plot(ns, type = "omega") + labs(title = paste0("Node-splitting inconsistency (omega): ", title_out)),
    paste0(outcome, "_primary_nodesplit_omega"), width = 9.5, height = ns_h
  )

  # Individual sensitivity relative-effects figures (endpoint-only, dose, duration)
  cli::cli_inform("Making sensitivity figures: outcome = {outcome}")
  sens_figs <- c(
    no_gain_scores = "Endpoint scores only",
    dose = "Dose-response",
    duration_cat = "Follow-up duration"
  )
  for (sn in names(sens_figs)) {
    f_s <- readRDS(here(mod_dir, paste0(sn, ".rds")))
    re_s <- nma_relative_effects(f_s, type = "mean", networks = "within")
    p_s <- plot_forest_clean(
      re_s, outcome,
      ncol = if (sn == "dose") 1 else 2,
      by_network = !(outcome == "depression" && sn == "dose"),
      title = paste0(sens_figs[[sn]], " NMA: ", title_out),
      subtitle = "Within-network posterior relative effects vs placebo or named reference (50% and 95% CrI)"
    )
    save_fig(
      p_s, paste0(outcome, "_", sn, "_relative_effects"),
      width = if (sn == "dose") 10 else 12,
      height = max(6, min(16, 2.5 + 0.25 * nrow(re_s$rows)))
    )
  }

  # Cross-analysis sensitivity comparison (primary vs 6 sensitivity models)
  cmp_df <- readRDS(here(tbl_dir, paste0(outcome, "_sensitivity_comparison.rds")))
  cmp_df$analysis_label <- factor(cmp_df$analysis_label, levels = unique(cmp_df$analysis_label))
  p_cmp <- ggplot(
    cmp_df,
    aes(x = mean, y = reorder(treatment, -mean), xmin = cri_low, xmax = cri_high, colour = analysis_label)
  ) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_pointrange(position = position_dodge(width = 0.65), size = 0.35, linewidth = 0.45) +
    facet_wrap(~network_label, scales = "free_y", labeller = label_wrap_gen(30)) +
    labs(
      title = paste0("Primary vs sensitivity relative effects: ", title_out),
      x = "Standardized mean difference (SMD; mean and 95% CrI)",
      y = NULL, colour = "Analysis"
    ) +
    theme_minimal(base_size = 9.5) +
    theme(strip.text = element_text(face = "bold", size = 8.5), legend.position = "bottom")
  n_trts <- nrow(distinct(cmp_df, network_label, treatment))
  save_fig(
    p_cmp, paste0(outcome, "_sensitivity_comparison"),
    width = 12, height = max(6, min(18, 3 + 0.32 * n_trts))
  )

  # Cross-analysis heterogeneity (tau) comparison
  tau_df <- readRDS(here(tbl_dir, paste0(outcome, "_heterogeneity_comparison.rds")))
  tau_df$analysis_label <- factor(tau_df$analysis_label, levels = unique(tau_df$analysis_label))
  p_tau <- ggplot(
    tau_df,
    aes(x = tau_median, y = network_label, xmin = tau_low, xmax = tau_high, colour = analysis_label)
  ) +
    geom_pointrange(position = position_dodge(width = 0.6), size = 0.4, linewidth = 0.45) +
    labs(
      title = paste0("Between-study heterogeneity (tau) comparison: ", title_out),
      subtitle = "Posterior median and 95% CrI of tau by network and analysis",
      x = expression(tau), y = NULL, colour = "Analysis"
    ) +
    theme_minimal(base_size = 10) +
    theme(legend.position = "bottom")
  save_fig(
    p_tau, paste0(outcome, "_heterogeneity_comparison"),
    width = 10, height = max(5, 2 + 0.5 * n_distinct(tau_df$network_label))
  )
}

# Two-panel primary figure for main manuscript (Depression above Anxiety)
cli::cli_inform("Making combined primary figure")
p_both <- wrap_plots(primary_panels$depression, primary_panels$anxiety, ncol = 1, heights = c(1.85, 1))
save_fig(p_both, "primary_depression_anxiety", width = 12, height = 16)

# ---- 4. Secondary analysis figures ----
sec_dir <- here("outputs", "saved_models", "secondary")

# Adverse events (all studies and low-bias subset)
cli::cli_inform("Making adverse events figures")
adv_titles <- c(
  adverse_events = "Adverse events (all studies)",
  adverse_events_low_bias = "Adverse events (low risk of bias)"
)
for (stem in names(adv_titles)) {
  fit_ae <- readRDS(here(sec_dir, paste0(stem, ".rds")))
  re_ae <- nma_relative_effects(fit_ae, type = "mean", exponentiate = TRUE, networks = "within")
  p_ae <- plot(re_ae) +
    labs(
      title = adv_titles[[stem]],
      subtitle = "Posterior odds ratios vs placebo (50% and 95% CrI)",
      x = "Odds ratio (OR)", y = NULL
    ) +
    theme_minimal(base_size = 10)
  save_fig(p_ae, stem, width = 9, height = max(5, 2 + 0.3 * nrow(re_ae$rows)))
}

# Vitamin levels (one forest plot per nutrient for all studies and low-bias subset)
cli::cli_inform("Making vitamin level figures")
vl_sets <- c(
  vitamin_levels = "all studies",
  vitamin_levels_low_bias = "low risk of bias"
)
for (stem in names(vl_sets)) {
  fits <- readRDS(here(sec_dir, paste0(stem, ".rds")))
  for (nutrient in names(fits)) {
    f_v <- fits[[nutrient]]$fit
    unit <- fits[[nutrient]]$unit
    re_v <- nma_relative_effects(f_v, type = "mean", networks = "within")
    p_v <- plot(re_v) +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      labs(
        title = paste0("Endline ", nutrient, " levels (", vl_sets[[stem]], ")"),
        subtitle = paste0("Posterior mean difference (", unit, "; 50% and 95% CrI)"),
        x = paste0("Mean difference (", unit, ")"), y = NULL
      ) +
      theme_minimal(base_size = 10)
    save_fig(
      p_v, paste0(stem, "_", nutrient),
      width = 8.5, height = max(3.5, 1.8 + 0.45 * nrow(re_v$rows))
    )
  }
}

# Joint bias meta-regression: country random intercepts and total SE slopes
cli::cli_inform("Making bias meta-regression figure")
country_df <- readRDS(here(tbl_dir, "bias_meta_regression_country.rds"))
p_country <- ggplot(country_df, aes(x = mean, y = reorder(country, mean))) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(xmin = q2.5, xmax = q97.5)) +
  facet_wrap(~variable, scales = "free_x") +
  labs(
    title = "Joint bias meta-regression: country effects",
    subtitle = "Posterior mean and 95% CrI (depression and anxiety stacked, outcome_cor = 0.5)",
    x = "Effect (SMD / SMD per unit SE)", y = NULL
  ) +
  theme_minimal(base_size = 10)
save_fig(
  p_country, "bias_meta_regression_country",
  width = 9.5, height = max(5, 1.5 + 0.3 * n_distinct(country_df$country))
)

# Risk of bias by publication year (8 Cochrane RoB domains)
cli::cli_inform("Making bias by publication year figure")
domain_titles <- c(
  bias.sequence = "Sequence generation",
  bias.concealment = "Allocation concealment",
  bias.blinding.participants = "Blinding (participants)",
  bias.blinding.outcome = "Blinding (outcome)",
  bias.incomplete.outcome = "Incomplete outcome",
  bias.selective.outcome = "Selective reporting",
  bias.other = "Other bias",
  bias.overall = "Overall risk of bias"
)
bias_preds <- readRDS(here(tbl_dir, "bias_by_year_preds.rds")) |>
  mutate(
    domain_label = factor(domain_titles[bias_domain], levels = unname(domain_titles)),
    category = factor(category, levels = c("low", "unclear", "high"), labels = c("Low", "Unclear", "High"))
  )

p_year <- ggplot(bias_preds, aes(x = year, y = median, colour = category, fill = category)) +
  geom_ribbon(aes(ymin = low_ci, ymax = high_ci), alpha = 0.2, colour = NA) +
  geom_line(linewidth = 0.8) +
  scale_colour_manual(values = c("Low" = "#3A8F6A", "Unclear" = "#D9903D", "High" = "#C43C3C")) +
  scale_fill_manual(values = c("Low" = "#3A8F6A", "Unclear" = "#D9903D", "High" = "#C43C3C")) +
  facet_wrap(~domain_label, ncol = 4) +
  labs(
    title = "Predicted risk of bias by publication year",
    x = "Publication year", y = "Predicted probability",
    colour = "Risk of bias", fill = "Risk of bias"
  ) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "bottom")
save_fig(p_year, "bias_by_year", width = 11, height = 6)
