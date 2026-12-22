library(dplyr)
library(ggplot2)
library(ggridges)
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

# Clean intervention strings for display across figures:
# - drop " (N/A)" dose tag
# - replace alphabetical 8-vitamin string with human-readable B-complex label
# - replace standalone "none" with "no intervention"
clean_tx_label <- function(x) {
  x <- as.character(x)
  x <- gsub(" \\(N/A\\)", "", x)
  x <- gsub(
    "B1 \\(10 - 100 mg\\) \\+ B12 \\(< 250 [\u00b5\u03bc]g\\) \\+ B2 \\(> 25 mg\\) \\+ B3 \\(50 - 500 mg\\) \\+ B5 \\(10 - 100 mg\\) \\+ B6 \\(> 50 mg\\) \\+ B7 \\(30 - 300 [\u00b5\u03bc]g\\) \\+ B9 \\(< 0\\.5 mg\\)",
    "B-complex (B1 10\u2013100 mg, B2 >25 mg, B3 50\u2013500 mg, B5 10\u2013100 mg,\nB6 >50 mg, B7 30\u2013300 \u00b5g, B9 <0.5 mg, B12 <250 \u00b5g)",
    x,
    perl = TRUE
  )
  x <- gsub(
    "B1, B12, B2, B3, B5, B6, B7, B9",
    "B-complex (B1\u2013B3, B5\u2013B7, B9, B12)",
    x,
    fixed = TRUE
  )
  x <- gsub("\\bnone\\b", "no intervention", x, perl = TRUE)
  x
}

clean_unit <- function(x) {
  x <- gsub("ug/", "\u00b5g/", x, fixed = TRUE)
  gsub("umol/", "\u00b5mol/", x, fixed = TRUE)
}

# Polish brmsnma::plot(re) with canonical network facet titles and compact treatment y-labels
plot_forest_clean <- function(re, outcome, ncol = 2, by_network = TRUE, title = NULL, subtitle = NULL, xlab = "Standardized mean difference (SMD)", base_size = 10) {
  p <- suppressMessages(plot(re, prob_outer = 0.95)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
    labs(title = title, subtitle = subtitle, x = xlab, y = NULL) +
    theme_minimal(base_size = base_size) +
    theme(
      plot.title.position = "plot",
      strip.text = element_text(face = "bold", size = base_size - 1)
    )

  if (!by_network) {
    p <- suppressMessages(p + scale_y_discrete(limits = rev, labels = \(s) clean_tx_label(sub(" vs .*$", "", s))))
  }

  if (by_network) {
    net_lbls <- paste0(
      label_network(re$rows$network, "placebo", outcome),
      "\nvs ", clean_tx_label(re$rows$reference)
    )
    net_map <- setNames(factor(net_lbls, levels = unique(net_lbls)), names(re$draws))
    p <- suppressMessages(
      p +
        scale_y_discrete(limits = rev, labels = \(s) clean_tx_label(sub(" vs .*$", "", sub("^[^:]+:", "", s)))) +
        facet_wrap(vars(net_map[as.character(.data$parameter)]), ncol = ncol, scales = "free_y")
    )
  }
  p
}

# Network plot with readable labels: repelled node labels and descriptive facet titles
plot_network_clean <- function(fit, outcome, title) {
  p <- plot(nma_network(fit))
  refs <- nma_reference(fit)
  facet_lbls <- setNames(
    paste0(label_network(names(refs), "placebo", outcome), "\nreference: ", clean_tx_label(refs)),
    names(refs)
  )
  # Anchor labels on the nodes and nudge them outward with outward alignment so
  # large reference circles (e.g. placebo) never collide with their text labels.
  txt <- which(sapply(p$layers, \(l) inherits(l$geom, "GeomText")))
  nodes <- p$layers[[txt]]$data
  nodes$treatment <- clean_tx_label(nodes$treatment)
  r_len <- sqrt(nodes$x^2 + nodes$y^2)
  ux <- ifelse(r_len > 0, nodes$x / r_len, 1)
  uy <- ifelse(r_len > 0, nodes$y / r_len, 0)
  nudge_r <- 0.24 + 0.04 * sqrt(pmax(nodes$size, 1))
  nodes$label_hjust <- ifelse(ux > 0.7, 0, ifelse(ux < -0.7, 1, 0.5))
  p$layers[[txt]] <- ggrepel::geom_text_repel(
    data = nodes,
    aes(
      x = x, y = y, label = treatment,
      fontface = ifelse(reference, "bold", "plain"),
      hjust = label_hjust
    ),
    position = ggrepel::position_nudge_repel(x = nudge_r * ux, y = nudge_r * uy),
    colour = "grey20", size = 3.2, segment.colour = "grey60", segment.size = 0.3,
    point.padding = 0.65, box.padding = 0.4, force = 1.5, max.iter = 20000,
    min.segment.length = 0.2, xlim = c(-Inf, Inf), ylim = c(-Inf, Inf),
    max.overlaps = Inf, seed = 1
  )
  suppressMessages(
    p +
      coord_fixed(xlim = c(-2.15, 2.15), ylim = c(-1.5, 1.5), clip = "off") +
      facet_wrap(~network, ncol = 2, labeller = as_labeller(facet_lbls)) +
      labs(title = title) +
      theme(
        plot.title = element_text(size = 13, face = "bold", margin = margin(t = 2, b = 10)),
        plot.title.position = "plot",
        strip.text = element_text(face = "bold", size = 10, margin = margin(t = 4, b = 4)),
        panel.spacing = unit(0.8, "lines"),
        plot.margin = margin(8, 18, 8, 12)
      )
  )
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
    included [label = "Studies included in review (n = {prisma$N_included})\\n- Primary analysis (n = {prisma$N_main_analysis})\\n- Sensitivity analyses only (n = {prisma$N_sensitivity_only})\\n- Not in any network meta-analysis (n = {prisma$N_no_nma})"]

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
  net_h <- 1.2 + 2.9 * ceiling(n_nets / 2)

  # Primary network geometry
  p_net <- plot_network_clean(fit, outcome, paste0("Primary network: ", title_out))
  save_fig(p_net, paste0(outcome, "_primary_network"), width = if (outcome == "depression") 11 else 10, height = net_h)

  # Low-bias sensitivity network geometry
  fit_low <- readRDS(here(mod_dir, "low_bias.rds"))
  n_nets_low <- length(nma_reference(fit_low))
  p_net_low <- plot_network_clean(fit_low, outcome, paste0("Low risk-of-bias network: ", title_out))
  save_fig(
    p_net_low, paste0(outcome, "_low_bias_network"),
    width = 10, height = 1.2 + 2.9 * ceiling(n_nets_low / 2)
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
    title = if (outcome == "depression") "A. Depression" else "B. Anxiety",
    xlab = "SMD", base_size = 9.5
  )

  # Ranks (interval plot)
  refs <- nma_reference(fit)
  rk <- nma_ranks(fit, better_direction = "lower", networks = "within")
  rank_net_lbls <- setNames(
    factor(
      paste0(label_network(names(refs), "placebo", outcome), "\nreference: ", clean_tx_label(unname(refs))),
      levels = paste0(label_network(names(refs), "placebo", outcome), "\nreference: ", clean_tx_label(unname(refs)))
    ),
    names(refs)
  )
  p_rank <- suppressMessages(
    plot(rk, type = "interval") +
      scale_y_discrete(labels = \(s) clean_tx_label(sub("^[^:]+:", "", s))) +
      scale_x_continuous(breaks = \(lim) unique(round(pretty(lim, n = 5)))) +
      facet_wrap(vars(rank_net_lbls[sub(":.*$", "", as.character(.data$parameter))]), ncol = 2, scales = "free_y") +
      labs(title = paste0("Treatment ranks (primary): ", title_out)) +
      theme_minimal(base_size = 10) +
      theme(
        plot.title.position = "plot",
        strip.text = element_text(face = "bold", size = 9.5)
      )
  )
  save_fig(
    p_rank, paste0(outcome, "_primary_ranks"),
    width = 11.5, height = max(6, min(15, 2.5 + 0.24 * nrow(summary(rk))))
  )

  # Comparison-adjusted funnel plot
  # One point colour: colouring by comparison gives dozens of unreadable legend
  # keys. The legend shows the contour shading (p-value regions) instead.
  funnel_lbls <- setNames(
    paste0(label_network(names(refs), "placebo", outcome), "\nreference: ", clean_tx_label(refs)),
    names(refs)
  )
  p_funnel <- plot(nma_study_effects(fit), type = "funnel") +
    scale_colour_manual(values = rep("grey15", 1000), guide = "none") +
    facet_wrap(~network, labeller = as_labeller(funnel_lbls)) +
    labs(title = paste0("Comparison-adjusted funnel plot: ", title_out)) +
    theme(
      plot.title.position = "plot",
      legend.position = "bottom",
      strip.text = element_text(face = "bold", size = 9)
    )
  save_fig(
    p_funnel, paste0(outcome, "_primary_funnel"),
    width = 10, height = max(5.5, min(12, 3 + 1.2 * ceiling(n_nets / 2)))
  )

  # Labels arrive as "network:trt vs ref"; move the network code to a readable
  # subgroup line, e.g. "zinc vs D\nUnselected for deficiency | Depressed"
  cmp_labels <- function(s) {
    net <- sub(":.*$", "", s)
    rest <- sub("^[^:]+:", "", s)
    comparison <- clean_tx_label(sub("\n.*$", "", rest))
    pval <- ifelse(grepl("\n", rest), sub("^[^\n]*", "", rest), "")
    paste0(comparison, "\n", label_network(net, "placebo", outcome), pval)
  }

  # UME inconsistency plots
  ume <- readRDS(here(mod_dir, "primary_ume.rds"))
  ume_h <- max(5, min(20, 2 + 0.42 * nrow(ume$rows)))
  save_fig(
    suppressMessages(plot(ume, type = "estimates") + scale_y_discrete(labels = cmp_labels)) +
      labs(title = paste0("UME vs consistency: ", title_out)),
    paste0(outcome, "_primary_ume_estimates"), width = 9.5, height = ume_h
  )
  save_fig(
    suppressMessages(plot(ume, type = "difference") + scale_y_discrete(labels = cmp_labels)) +
      labs(title = paste0("UME minus consistency: ", title_out)),
    paste0(outcome, "_primary_ume_difference"), width = 9.5, height = ume_h
  )

  # Node-splitting plots
  ns <- readRDS(here(mod_dir, "primary_nodesplit.rds"))
  ns_h <- max(4.5, min(12, 2 + 0.75 * nrow(ns$rows)))
  save_fig(
    suppressMessages(plot(ns, type = "estimates") + scale_y_discrete(labels = cmp_labels)) +
      labs(title = paste0("Node splitting: direct vs indirect evidence: ", title_out)),
    paste0(outcome, "_primary_nodesplit_estimates"), width = 9.5, height = ns_h
  )
  save_fig(
    suppressMessages(plot(ns, type = "omega") + scale_y_discrete(labels = cmp_labels)) +
      labs(title = paste0("Node-splitting inconsistency (direct minus indirect): ", title_out)),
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
      width = if (sn == "dose") 11.5 else 12,
      height = max(6, min(16, 2.5 + 0.25 * nrow(re_s$rows)))
    )
  }

  # Cross-analysis sensitivity comparison (primary vs 5 sensitivity models): posterior densities
  cmp_draws <- readRDS(here(tbl_dir, paste0(outcome, "_sensitivity_comparison_draws.rds"))) |>
    mutate(
      treatment = clean_tx_label(treatment),
      network_label = clean_tx_label(network_label)
    )
  cmp_draws$analysis_label <- factor(cmp_draws$analysis_label, levels = unique(cmp_draws$analysis_label))
  trt_order <- cmp_draws |>
    filter(analysis == "primary") |>
    group_by(treatment) |>
    summarise(m = mean(smd)) |>
    arrange(desc(m))
  cmp_draws$treatment <- factor(cmp_draws$treatment, levels = union(trt_order$treatment, unique(cmp_draws$treatment)))
  p_cmp <- ggplot(cmp_draws, aes(x = smd, y = treatment, colour = analysis_label, fill = analysis_label)) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_density_ridges(scale = 0.95, rel_min_height = 0.01, alpha = 0.12, linewidth = 0.4) +
    facet_wrap(~network_label, scales = "free_y", labeller = label_wrap_gen(30)) +
    coord_cartesian(xlim = quantile(cmp_draws$smd, c(0.0025, 0.9975))) +
    labs(
      title = paste0("Primary vs sensitivity relative effects: ", title_out),
      subtitle = "Posterior density of within-network relative effects vs placebo or named reference",
      x = "Standardized mean difference (SMD)",
      y = NULL, colour = "Analysis", fill = "Analysis"
    ) +
    theme_minimal(base_size = 9.5) +
    theme(
      plot.title.position = "plot",
      strip.text = element_text(face = "bold", size = 8.5),
      legend.position = "bottom"
    )
  n_trts <- nrow(distinct(cmp_draws, network_label, treatment))
  save_fig(
    p_cmp, paste0(outcome, "_sensitivity_comparison"),
    width = 12, height = max(6, min(18, 3 + 0.45 * n_trts))
  )

  # Cross-analysis heterogeneity (tau) comparison: posterior densities by network and analysis
  tau_draws <- readRDS(here(tbl_dir, paste0(outcome, "_heterogeneity_comparison_draws.rds"))) |>
    mutate(network_label = clean_tx_label(network_label))
  tau_draws$analysis_label <- factor(tau_draws$analysis_label, levels = rev(unique(tau_draws$analysis_label)))
  p_tau <- ggplot(tau_draws, aes(x = tau, y = analysis_label, fill = analysis_label)) +
    geom_density_ridges(
      quantile_lines = TRUE, quantiles = 2, scale = 1.6,
      rel_min_height = 0.005, alpha = 0.7, colour = "grey30", linewidth = 0.3
    ) +
    facet_wrap(~network_label, ncol = 2, labeller = label_wrap_gen(40)) +
    coord_cartesian(xlim = c(0, quantile(tau_draws$tau, 0.995))) +
    guides(fill = "none") +
    labs(
      title = paste0("Between-study heterogeneity (tau) comparison: ", title_out),
      subtitle = "Posterior density of tau by network and analysis (line = posterior median)",
      x = expression(tau), y = NULL
    ) +
    theme_ridges(font_size = 9, grid = TRUE, center_axis_labels = TRUE) +
    theme(
      plot.title.position = "plot",
      strip.text = element_text(face = "bold", size = 8.5),
      strip.background = element_blank()
    )
  n_net <- n_distinct(tau_draws$network_label)
  save_fig(
    p_tau, paste0(outcome, "_heterogeneity_comparison"),
    width = 10, height = max(4, 1 + 2.4 * ceiling(n_net / 2))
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
  p_ae <- plot(re_ae, prob_outer = 0.95)
  y_limits <- p_ae$scales$scales[[1]]$limits
  p_ae <- suppressMessages(
    p_ae +
      geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
      scale_x_continuous(
        breaks = log(c(0.01, 0.1, 1, 10, 100)),
        labels = c("0.01", "0.1", "1", "10", "100")
      ) +
      scale_y_discrete(limits = y_limits, labels = clean_tx_label) +
      labs(
        title = adv_titles[[stem]],
        subtitle = "Posterior odds ratios vs placebo (50% and 95% CrI)",
        x = "Odds ratio (OR)", y = NULL
      ) +
      theme_minimal(base_size = 10) +
      theme(plot.title.position = "plot")
  )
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
    unit <- clean_unit(fits[[nutrient]]$unit)
    re_v <- nma_relative_effects(f_v, type = "mean", networks = "within")
    p_v <- plot(re_v, prob_outer = 0.95)
    y_limits <- p_v$scales$scales[[1]]$limits
    p_v <- suppressMessages(
      p_v +
        geom_vline(xintercept = 0, linetype = "dashed", colour = "grey50") +
        scale_y_discrete(limits = y_limits, labels = clean_tx_label) +
        labs(
          title = paste0("Endline ", nutrient, " levels (", vl_sets[[stem]], ")"),
          subtitle = paste0("Posterior mean difference (", unit, "; 50% and 95% CrI)"),
          x = paste0("Mean difference (", unit, ")"), y = NULL
        ) +
        theme_minimal(base_size = 10) +
        theme(plot.title.position = "plot")
    )
    save_fig(
      p_v, paste0(stem, "_", nutrient),
      width = 8.5, height = max(3.5, 1.8 + 0.45 * nrow(re_v$rows))
    )
  }
}

# Bias meta-regressions (one per outcome): country random intercepts and total SE slopes
cli::cli_inform("Making bias meta-regression figure")
country_df <- readRDS(here(tbl_dir, "bias_meta_regression_country.rds")) |>
  mutate(outcome = factor(outcome, c("depression", "anxiety"), c("Depression", "Anxiety")))
p_country <- ggplot(country_df, aes(x = mean, y = reorder(country, mean))) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(xmin = q2.5, xmax = q97.5)) +
  # Each outcome row shows only the countries in that outcome's regression
  facet_grid(outcome ~ variable, scales = "free", space = "free_y") +
  labs(
    title = "Bias meta-regression: country effects",
    subtitle = "Posterior mean and 95% CrI (separate regressions for depression and anxiety)",
    x = "Effect (SMD / SMD per unit SE)", y = NULL
  ) +
  theme_minimal(base_size = 10)
save_fig(
  p_country, "bias_meta_regression_country",
  width = 9.5, height = max(6, 2 + 0.3 * nrow(distinct(country_df, outcome, country)))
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
