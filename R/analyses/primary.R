# Primary analysis specification: all studies, subgrouped by deficiency x symptom
# network, contrast-level Student-t likelihood with partially pooled log(tau).
#
# Main inputs:  `outcome` ("depression" or "anxiety"), `config` from `R/config.R`.
# Main outputs: `primary_spec()` list consumed by `run_analysis()`, producing:
#   - saved extracts (`outputs[/smoke]/summaries/primary/<outcome>.rds`),
#   - relative-effects figure (`<figures>/primary/<outcome>_relative_effects.{png,pdf}`),
#   - summary table (`<tables>/primary/<outcome>_relative_effects.{csv,rds}`),
#   - manuscript estimates (`<summaries>/primary/<outcome>_manuscript_estimates.rds`).

source(here::here("R", "outputs_common.R"))

# Helper to build the `nma_trt(..., by = network, network_ref = c(...))` formula
# dynamically from `prep$refs` so each connected network gets its own reference.
build_primary_formula <- function(prep) {
  refs_call <- as.call(c(as.name("c"), as.list(prep$refs)))
  # Omit `n`/`n_ref` in `nma_contrast()` because brms strips unused columns from
  # `fit$data`, which breaks `update()` / `nma_ume()` / `nma_nodesplit()`.
  f_re <- eval(bquote(
    y | nma_contrast(.study, .se, .ref_se) ~
      nma_trt(.trt, .ref, by = network, network_ref = .(refs_call)) +
      (1 | nma_gr(.study))
  ))
  brmsnma::bf(f_re, tau ~ 1 + (1 | network))
}

# Build primary outputs strictly from saved extracts via shared helper.
primary_outputs <- function(extracts, config) {
  standard_nma_outputs(extracts, config)
}

# Primary analysis spec constructor.
# Priors match legacy R/vit.r for treatment effects and log-tau hierarchy:
#   - b ~ normal(0, 2.5)
#   - log(tau) Intercept ~ student_t(5, -1.495, 1.080)  [Rhodes et al. 2015]
#   - log(tau) between-network SD ~ normal(0, 0.5)
#   - nu ~ gamma(2, 0.2), lb = 2  [brmsnma variance-matched Student-t contrast likelihood]
primary_spec <- function(
  outcome = c("depression", "anxiety"),
  config = NULL,
  seed = NULL,
  prior = NULL,
  name = "primary"
) {
  outcome <- match.arg(outcome)

  if (is.null(seed)) {
    seed <- if (!is.null(config)) {
      config$seeds[[outcome]][["primary"]]
    } else {
      switch(outcome, depression = 994407320L, anxiety = 914570506L)
    }
  }

  if (is.null(prior)) {
    prior <- brmsnma::prior(normal(0, 2.5), class = "b") +
      brmsnma::prior(student_t(5, -1.495, 1.080), class = "Intercept", dpar = "tau") +
      brmsnma::prior(normal(0, 0.5), class = "sd", dpar = "tau") +
      brmsnma::prior(gamma(2, 0.2), class = "nu", lb = 2)
  }

  list(
    name = name,
    outcome = outcome,
    by = c("def_target", "dis"),
    study_filter = NULL,
    formula = build_primary_formula,
    family = brms::student(),
    prior = prior,
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean",
      "relative_effects_pred",
      "heterogeneity",
      "ranks",
      "study_effects",
      "league_table"
    ),
    diagnostics = c("loo", "ume", "nodesplit"),
    ume_args = list(seed = seed + 1L),
    nodesplit_args = list(
      seed = seed + 10L,
      prior = brmsnma::prior(normal(0, 2.5), class = "omega")
    ),
    loo_args = list(moment_match = FALSE, reloo = TRUE),
    outputs = primary_outputs
  )
}
