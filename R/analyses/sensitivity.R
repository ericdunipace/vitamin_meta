# Sensitivity analysis specifications:
#   Risk-of-bias: low_bias, some_and_low_bias, bias_adjusted
#   Other:        gaussian, duration_cat, dose, no_gain_scores, no_iran
#
# Main inputs:  `outcome` ("depression" or "anxiety"), `config` from `R/config.R`.
# Main outputs: individual spec constructors plus `sensitivity_specs(outcome, config)`
#               returning the full named list of sensitivity specs.

source(here::here("R", "analyses", "primary.R"))

# Build contrast-level NMA formula adapting cleanly to 1 vs >= 2 connected networks,
# optional effect-modifier random slope `(0 + nma_trt(...) || <mod>)`, and
# optional treatment classes (`class = .trt_class, class_ref = .ref_class`).
build_sensitivity_formula <- function(
  prep,
  modifier = NULL,
  use_classes = FALSE
) {
  multi_net <- nrow(prep$networks) > 1L

  trt_call <- if (multi_net) {
    refs_call <- as.call(c(as.name("c"), as.list(prep$refs)))
    if (isTRUE(use_classes)) {
      bquote(nma_trt(
        .trt, .ref,
        by = network,
        network_ref = .(refs_call),
        class = .trt_class,
        class_ref = .ref_class
      ))
    } else {
      bquote(nma_trt(.trt, .ref, by = network, network_ref = .(refs_call)))
    }
  } else {
    ref1 <- unname(prep$refs[1L])
    if (isTRUE(use_classes)) {
      bquote(nma_trt(
        .trt, .ref,
        network_ref = .(ref1),
        class = .trt_class,
        class_ref = .ref_class
      ))
    } else {
      bquote(nma_trt(.trt, .ref, network_ref = .(ref1)))
    }
  }

  rhs <- if (!is.null(modifier)) {
    mod_sym <- as.name(modifier)
    bquote(.(trt_call) + (0 + .(trt_call) || .(mod_sym)) + (1 | nma_gr(.study)))
  } else {
    bquote(.(trt_call) + (1 | nma_gr(.study)))
  }

  f_re <- eval(bquote(
    y | nma_contrast(.study, .se, .ref_se) ~ .(rhs)
  ))

  if (multi_net) {
    brmsnma::bf(f_re, tau ~ 1 + (1 | network))
  } else {
    brmsnma::bf(f_re, tau ~ 1)
  }
}

# Build matching priors (Rhodes et al. 2015 log-tau intercept + Student-t / Gaussian).
build_sensitivity_prior <- function(
  prep,
  family = "student",
  modifier = NULL,
  use_classes = FALSE
) {
  multi_net <- nrow(prep$networks) > 1L

  if (multi_net) {
    pr <- brmsnma::prior(normal(0, 2.5), class = "b") +
      brmsnma::prior(student_t(5, -1.495, 1.080), class = "Intercept", dpar = "tau") +
      brmsnma::prior(normal(0, 0.5), class = "sd", dpar = "tau")
  } else {
    # Single connected network: tau ~ 1 models tau on its natural scale.
    # Rhodes et al. (2015) mental-health prior on tau: lognormal(-1.495, 1.080).
    pr <- brmsnma::prior(normal(0, 2.5), class = "b") +
      brmsnma::prior(lognormal(-1.495, 1.080), class = "tau")
  }
  if (identical(family, "student")) {
    pr <- pr + brmsnma::prior(gamma(2, 0.2), class = "nu", lb = 2)
  }
  if (!is.null(modifier)) {
    pr <- pr + brms::set_prior("normal(0, 0.5)", class = "sd", group = modifier)
  }
  if (isTRUE(use_classes)) {
    pr <- pr + brmsnma::prior(normal(0, 0.25), class = "class_sd")
  }
  pr
}

# Extract modifier-level relative effects via posterior_linpred(..., nlpar = "eff")
# so study-level heterogeneity (nlpar = "dev") is excluded while the modifier
# random effect (e.g. bias or time_cat) is included.
make_modifier_epred_fn <- function(modifier) {
  function(fit, prep) {
    d1 <- prep$data[[1L]]
    levels_mod <- if (is.factor(d1[[modifier]])) {
      levels(droplevels(d1[[modifier]]))
    } else {
      sort(unique(as.character(d1[[modifier]])))
    }

    # Build one prediction row per (network, non-reference treatment, modifier level)
    grid_rows <- prep$network_refs |>
      dplyr::filter(treatment != reference) |>
      dplyr::select("network", .trt = "treatment", .ref = "reference") |>
      dplyr::distinct()

    mod_tbl <- tibble::as_tibble(stats::setNames(list(levels_mod), modifier))
    grid <- tidyr::crossing(grid_rows, mod_tbl) |>
      dplyr::mutate(
        network = factor(network, levels = levels(d1$network)),
        .study = d1$.study[1L],
        .se = d1$.se[1L],
        .ref_se = d1$.ref_se[1L]
      )
    if (is.factor(d1[[modifier]])) {
      grid[[modifier]] <- factor(grid[[modifier]], levels = levels(d1[[modifier]]))
    }

    draws_mat <- brms::posterior_linpred(
      fit,
      nlpar = "eff",
      newdata = grid,
      re_formula = NULL,
      allow_new_levels = TRUE
    )
    rv <- posterior::rvar(draws_mat, nchains = posterior::nchains(fit))
    summ <- posterior::summarise_draws(
      rv,
      "mean", "median", "sd",
      ~ posterior::quantile2(.x, probs = c(0.025, 0.975))
    )

    tibble::tibble(
      network = as.character(grid$network),
      treatment = grid$.trt,
      reference = grid$.ref,
      level = as.character(grid[[modifier]]),
      mean = summ$mean,
      median = summ$median,
      sd = summ$sd,
      cri_low = summ[["q2.5"]],
      cri_high = summ[["q97.5"]],
      pr_benefit = as.numeric(posterior::Pr(rv < 0)),
      draws = rv
    )
  }
}

# Shared outputs for sensitivity analyses via R/outputs_common.R.
sensitivity_outputs <- function(extracts, config) {
  standard_nma_outputs(extracts, config)
}

# Helper to look up seed from config with safe fallback
lookup_seed <- function(config, outcome, name, fallback) {
  if (!is.null(config) && name %in% names(config$seeds[[outcome]])) {
    config$seeds[[outcome]][[name]]
  } else {
    fallback
  }
}

# ---- Risk-of-bias sensitivity specs -----------------------------------------

low_bias_spec <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  seed <- lookup_seed(
    config, outcome, "low_bias",
    switch(outcome, depression = 370549758L, anxiety = 723753096L)
  )
  list(
    name = "low_bias",
    outcome = outcome,
    by = c("def_target", "dis"),
    study_filter = function(d) dplyr::filter(d, bias == "low"),
    formula = function(prep) build_sensitivity_formula(prep),
    family = brms::student(),
    prior = function(prep) build_sensitivity_prior(prep, family = "student"),
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean", "relative_effects_pred",
      "heterogeneity", "ranks", "study_effects", "league_table"
    ),
    diagnostics = character(),
    outputs = sensitivity_outputs
  )
}

some_and_low_bias_spec <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  seed <- lookup_seed(
    config, outcome, "some_and_low_bias",
    switch(outcome, depression = 236147528L, anxiety = 841640689L)
  )
  list(
    name = "some_and_low_bias",
    outcome = outcome,
    by = c("def_target", "dis"),
    study_filter = function(d) dplyr::filter(d, bias != "high"),
    formula = function(prep) build_sensitivity_formula(prep),
    family = brms::student(),
    prior = function(prep) build_sensitivity_prior(prep, family = "student"),
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean", "relative_effects_pred",
      "heterogeneity", "ranks", "study_effects", "league_table"
    ),
    diagnostics = character(),
    outputs = sensitivity_outputs
  )
}

bias_adjusted_spec <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  seed <- lookup_seed(
    config, outcome, "bias_adjusted",
    switch(outcome, depression = 1293696306L, anxiety = 416662781L)
  )
  list(
    name = "bias_adjusted",
    outcome = outcome,
    by = c("def_target", "dis"),
    study_filter = NULL,
    formula = function(prep) build_sensitivity_formula(prep, modifier = "bias"),
    family = brms::student(),
    prior = function(prep) build_sensitivity_prior(prep, family = "student", modifier = "bias"),
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean", "relative_effects_pred",
      "heterogeneity", "epred_contrasts"
    ),
    epred_fn = make_modifier_epred_fn("bias"),
    diagnostics = character(),
    outputs = sensitivity_outputs
  )
}

# ---- Other sensitivity specs ------------------------------------------------

gaussian_spec <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  seed <- lookup_seed(
    config, outcome, "gaussian",
    switch(outcome, depression = 994407321L, anxiety = 914570507L)
  )
  list(
    name = "gaussian",
    outcome = outcome,
    by = c("def_target", "dis"),
    study_filter = NULL,
    formula = function(prep) build_sensitivity_formula(prep),
    family = stats::gaussian(),
    prior = function(prep) build_sensitivity_prior(prep, family = "gaussian"),
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean", "relative_effects_pred",
      "heterogeneity"
    ),
    diagnostics = c("loo"),
    loo_args = list(moment_match = FALSE, reloo = TRUE),
    outputs = sensitivity_outputs
  )
}

duration_cat_spec <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  seed <- lookup_seed(
    config, outcome, "duration_cat",
    switch(outcome, depression = 621417488L, anxiety = 319037944L)
  )
  list(
    name = "duration_cat",
    outcome = outcome,
    by = c("def_target", "dis"),
    # Include follow-up durations > 12 weeks so 12-26w and 26+w categories are populated
    data_args = list(min_time = 4, max_time = Inf),
    study_filter = function(d) {
      dplyr::mutate(
        d,
        time_cat = cut(
          duration,
          breaks = c(-Inf, 8, 12, 26, Inf),
          labels = c("4-8 weeks", "8-12 weeks", "12-26 weeks", "26+ weeks")
        )
      )
    },
    formula = function(prep) build_sensitivity_formula(prep, modifier = "time_cat"),
    family = brms::student(),
    prior = function(prep) build_sensitivity_prior(prep, family = "student", modifier = "time_cat"),
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean", "relative_effects_pred",
      "heterogeneity", "epred_contrasts"
    ),
    epred_fn = make_modifier_epred_fn("time_cat"),
    diagnostics = character(),
    outputs = sensitivity_outputs
  )
}

dose_spec <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  seed <- lookup_seed(
    config, outcome, "dose",
    switch(outcome, depression = 231757219L, anxiety = 847154605L)
  )
  list(
    name = "dose",
    outcome = outcome,
    by = NULL,
    data_args = list(
      simple_analysis = FALSE,
      trt_col = "tdd.cat",
      class_col = "intervention",
      drop_same_trt_ref = TRUE
    ),
    # Replace commas in dose/class labels so posterior::as_draws_rvars() does
    # not misparse commas inside brms `r_mm...[level,Intercept]` bracket indices.
    study_filter = function(d) {
      dplyr::mutate(
        d,
        tdd.cat = gsub(",[[:space:]]*", " + ", as.character(tdd.cat)),
        intervention = gsub(",[[:space:]]*", " + ", as.character(intervention))
      )
    },
    formula = function(prep) build_sensitivity_formula(prep, use_classes = TRUE),
    family = brms::student(),
    prior = function(prep) build_sensitivity_prior(prep, family = "student", use_classes = TRUE),
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean", "relative_effects_pred",
      "heterogeneity"
    ),
    diagnostics = character(),
    outputs = sensitivity_outputs
  )
}

no_gain_scores_spec <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  seed <- lookup_seed(
    config, outcome, "no_gain_scores",
    switch(outcome, depression = 795658505L, anxiety = 169087810L)
  )
  list(
    name = "no_gain_scores",
    outcome = outcome,
    by = c("def_target", "dis"),
    data_args = list(no_gain_scores = TRUE),
    study_filter = NULL,
    formula = function(prep) build_sensitivity_formula(prep),
    family = brms::student(),
    prior = function(prep) build_sensitivity_prior(prep, family = "student"),
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean", "relative_effects_pred",
      "heterogeneity"
    ),
    diagnostics = character(),
    outputs = sensitivity_outputs
  )
}

no_iran_spec <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  seed <- lookup_seed(
    config, outcome, "no_iran",
    switch(outcome, depression = 423508420L, anxiety = 668401534L)
  )
  list(
    name = "no_iran",
    outcome = outcome,
    by = c("def_target", "dis"),
    study_filter = function(d) dplyr::filter(d, country != "Iran"),
    formula = function(prep) build_sensitivity_formula(prep),
    family = brms::student(),
    prior = function(prep) build_sensitivity_prior(prep, family = "student"),
    seed = seed,
    better_direction = "lower",
    extracts = c(
      "relative_effects_mean", "relative_effects_pred",
      "heterogeneity", "ranks"
    ),
    diagnostics = character(),
    outputs = sensitivity_outputs
  )
}

# Return all sensitivity specs for a given outcome.
sensitivity_specs <- function(outcome = c("depression", "anxiety"), config = NULL) {
  outcome <- match.arg(outcome)
  list(
    low_bias = low_bias_spec(outcome, config),
    some_and_low_bias = some_and_low_bias_spec(outcome, config),
    bias_adjusted = bias_adjusted_spec(outcome, config),
    gaussian = gaussian_spec(outcome, config),
    duration_cat = duration_cat_spec(outcome, config),
    dose = dose_spec(outcome, config),
    no_gain_scores = no_gain_scores_spec(outcome, config),
    no_iran = no_iran_spec(outcome, config)
  )
}
