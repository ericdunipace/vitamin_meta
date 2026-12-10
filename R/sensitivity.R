library(dplyr)
library(brms)
options(brms.backend = "cmdstanr", box.path = here::here())
box::use(vit = R / vit)
library(future)
library(here)

# load data
source(here("R", "data.R"))

# Primary model specification (must match R/analysis.R); each section below
# modifies one aspect of this model.
nma_formula <- bf(
  y | nma_contrast(study, se, ref_se) ~
    nma_trt(trt, ref, by = network) + (1 | nma_gr(study)),
  tau ~ 1 + (1 | network),
  nu = 4
)

# Heterogeneity prior: Rhodes et al. (2015), on the log scale
nma_prior <- prior(normal(0, 2.5), class = b) +
  prior(student_t(5, -1.495, 1.08), class = Intercept, dpar = tau) +
  prior(normal(0, 0.5), class = sd, dpar = tau)

# Dose-level contrasts: treatment is dose category, class is the nutrient.
# Commas are replaced with " + " so posterior::as_draws_rvars() parses brms names.
make_dose_contrasts <- function(arms) {
  contrasts <- arms |>
    mutate(
      trt = gsub(",[[:space:]]*", " + ", as.character(tdd.cat)),
      trt_class = gsub(",[[:space:]]*", " + ", as.character(intervention)),
      se = sd.y
    ) |>
    group_by(study) |>
    mutate(
      ref = trt[is.na(y)],
      ref_class = trt_class[is.na(y)],
      ref_se = se[is.na(y)]
    ) |>
    ungroup() |>
    filter(!is.na(y), trt != ref)

  trts <- sort(unique(c(contrasts$trt, contrasts$ref)))
  trts <- union(
    intersect(c("placebo (N/A)", "antidepressant (various)", "none (N/A)"), trts),
    trts
  )

  contrasts |>
    mutate(
      piece = igraph::components(
        igraph::graph_from_data_frame(data.frame(trt, ref), directed = FALSE)
      )$membership[trt],
      network = paste0("net_", piece),
      trt = factor(trt, trts),
      ref = factor(ref, trts)
    )
}

plan(multisession, workers = 5)

for (outcome in c("depression", "anxiety")) {
  cli::cli_inform("Running outcome: {outcome}")
  out_dir <- here("outputs", "saved_models", outcome)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  arms <- vit$get_vitamin_data(outcome, imputed_data = TRUE)
  contrasts <- lapply(arms, make_contrasts, outcome)

  # ---- Low risk of bias only ----
  cli::cli_inform("Fitting low risk of bias model: outcome = {outcome}")
  low_bias <- arms |>
    lapply(\(d) filter(d, bias == "low")) |>
    lapply(make_contrasts, outcome)

  fit <- brm_nma_multiple(
    formula = nma_formula, data = low_bias,
    family = student(), prior = nma_prior,
    chains = 4, cores = 1, iter = 4000, warmup = 3000,
    seed = c(depression = 370549758, anxiety = 723753096)[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    save_pars = save_pars(all = TRUE), refresh = 0
  )
  saveRDS(fit, here(out_dir, "low_bias.rds"))

  # ---- Low and some concerns risk of bias ----
  cli::cli_inform("Fitting low and some concerns risk of bias model: outcome = {outcome}")
  some_and_low <- arms |>
    lapply(\(d) filter(d, bias != "high")) |>
    lapply(make_contrasts, outcome)

  fit <- brm_nma_multiple(
    formula = nma_formula, data = some_and_low,
    family = student(), prior = nma_prior,
    chains = 4, cores = 1, iter = 4000, warmup = 3000,
    seed = c(depression = 236147528, anxiety = 841640689)[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    save_pars = save_pars(all = TRUE), refresh = 0
  )
  saveRDS(fit, here(out_dir, "some_and_low_bias.rds"))

  # ---- Adjusted for risk of bias ----
  cli::cli_inform("Fitting bias-adjusted model: outcome = {outcome}")
  bias_formula <- bf(
    y | nma_contrast(study, se, ref_se) ~
      nma_trt(trt, ref, by = network) +
      (0 + nma_trt(trt, ref, by = network) || bias) + (1 | nma_gr(study)),
    tau ~ 1 + (1 | network),
    nu = 4
  )
  bias_prior <- nma_prior + prior(normal(0, 0.5), class = sd, group = bias)

  fit <- brm_nma_multiple(
    bias_formula, contrasts,
    family = student(), prior = bias_prior,
    chains = 4, cores = 1, iter = 4000, warmup = 3000,
    seed = c(depression = 1293696306, anxiety = 416662781)[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    save_pars = save_pars(all = TRUE), refresh = 0
  )
  saveRDS(fit, here(out_dir, "bias_adjusted.rds"))

  # ---- Gaussian likelihood (compared with primary Student-t by LOO) ----
  cli::cli_inform("Fitting Gaussian likelihood model: outcome = {outcome}")
  gaussian_formula <- bf(
    y | nma_contrast(study, se, ref_se) ~
      nma_trt(trt, ref, by = network) + (1 | nma_gr(study)),
    tau ~ 1 + (1 | network)
  )
  fit <- brm_nma_multiple(
    gaussian_formula, contrasts,
    family = gaussian(), prior = nma_prior,
    chains = 4, cores = 1, iter = 4000, warmup = 3000,
    seed = c(depression = 994407321, anxiety = 914570507)[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    save_pars = save_pars(all = TRUE), refresh = 0
  )
  saveRDS(fit, here(out_dir, "gaussian.rds"))

  cli::cli_inform("Running LOO for Gaussian model: outcome = {outcome}")
  gaussian_loo <- loo(fit, reloo = TRUE)
  saveRDS(gaussian_loo, here(out_dir, "gaussian_loo.rds"))

  # ---- Follow-up duration ----
  cli::cli_inform("Fitting follow-up duration model: outcome = {outcome}")
  # Include trials beyond 12 weeks so the 12-26w and 26+w categories are populated.
  duration_contrasts <- vit$get_vitamin_data(outcome, max_time = Inf, imputed_data = TRUE) |>
    lapply(\(d) mutate(
      d,
      time_cat = cut(
        duration,
        breaks = c(-Inf, 8, 12, 26, Inf),
        labels = c("4-8 weeks", "8-12 weeks", "12-26 weeks", "26+ weeks")
      )
    )) |>
    lapply(make_contrasts, outcome)

  duration_formula <- bf(
    y | nma_contrast(study, se, ref_se) ~
      nma_trt(trt, ref, by = network) +
      (0 + nma_trt(trt, ref, by = network) || time_cat) + (1 | nma_gr(study)),
    tau ~ 1 + (1 | network),
    nu = 4
  )
  duration_prior <- nma_prior + prior(normal(0, 0.5), class = sd, group = time_cat)

  fit <- brm_nma_multiple(
    duration_formula, duration_contrasts,
    family = student(), prior = duration_prior,
    chains = 4, cores = 1, iter = 4000, warmup = 3000,
    seed = c(depression = 621417488, anxiety = 319037944)[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    save_pars = save_pars(all = TRUE), refresh = 0
  )
  saveRDS(fit, here(out_dir, "duration_cat.rds"))

  # ---- Endpoint scores only ----
  cli::cli_inform("Fitting endpoint scores only model: outcome = {outcome}")
  endpoint_contrasts <- vit$get_vitamin_data(outcome, no_gain_scores = TRUE, imputed_data = TRUE) |>
    lapply(make_contrasts, outcome)

  fit <- brm_nma_multiple(
    nma_formula, endpoint_contrasts,
    family = student(), prior = nma_prior,
    chains = 4, cores = 1, iter = 4000, warmup = 3000,
    seed = c(depression = 795658505, anxiety = 169087810)[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    save_pars = save_pars(all = TRUE), refresh = 0
  )
  saveRDS(fit, here(out_dir, "no_gain_scores.rds"))

  # ---- Excluding Iranian studies ----
  cli::cli_inform("Fitting model excluding Iranian studies: outcome = {outcome}")
  no_iran <- arms |>
    lapply(\(d) filter(d, country != "Iran")) |>
    lapply(make_contrasts, outcome)

  fit <- brm_nma_multiple(
    nma_formula, no_iran,
    family = student(), prior = nma_prior,
    chains = 4, cores = 1, iter = 4000, warmup = 3000,
    seed = c(depression = 423508420, anxiety = 668401534)[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    save_pars = save_pars(all = TRUE), refresh = 0
  )
  saveRDS(fit, here(out_dir, "no_iran.rds"))
}

# ---- Dose (pooled within nutrient class; no risk-of-bias effects) ----
# Depression forms one connected dose network (single log-tau, Rhodes prior);
# anxiety splits into two components (partially pooled log-tau).
cli::cli_inform("Running dose models for depression outcomes")
dose_dep <- vit$get_vitamin_data("depression", simple_analysis = FALSE, imputed_data = TRUE) |>
  lapply(make_dose_contrasts)

dose_dep_formula <- bf(
  y | nma_contrast(study, se, ref_se) ~
    nma_trt(trt, ref, class = trt_class, class_ref = ref_class) + (1 | nma_gr(study)),
  tau ~ 1,
  nu = 4
)
dose_dep_prior <- prior(normal(0, 2.5), class = b) +
  prior(student_t(5, -1.495, 1.08), class = Intercept, dpar = tau) +
  prior(normal(0, 0.25), class = class_sd)

fit <- brm_nma_multiple(
  dose_dep_formula, dose_dep,
  family = student(), prior = dose_dep_prior,
  chains = 4, cores = 1, iter = 4000, warmup = 3000,
  seed = 231757219,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  save_pars = save_pars(all = TRUE), refresh = 0
)
saveRDS(fit, here("outputs", "saved_models", "depression", "dose.rds"))

cli::cli_inform("Running dose models for anxiety outcomes")
dose_anx <- vit$get_vitamin_data("anxiety", simple_analysis = FALSE, imputed_data = TRUE) |>
  lapply(make_dose_contrasts)

dose_anx_formula <- bf(
  y | nma_contrast(study, se, ref_se) ~
    nma_trt(trt, ref, by = network, class = trt_class, class_ref = ref_class) +
    (1 | nma_gr(study)),
  tau ~ 1 + (1 | network),
  nu = 4
)
dose_anx_prior <- nma_prior + prior(normal(0, 0.25), class = class_sd)

fit <- brm_nma_multiple(
  dose_anx_formula, dose_anx,
  family = student(), prior = dose_anx_prior,
  chains = 4, cores = 1, iter = 4000, warmup = 3000,
  seed = 847154605,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  save_pars = save_pars(all = TRUE), refresh = 0
)
saveRDS(fit, here("outputs", "saved_models", "anxiety", "dose.rds"))

plan(sequential)
