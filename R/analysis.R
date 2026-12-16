library(dplyr)
library(brms)
options(brms.backend = "cmdstanr", box.path = here::here())
box::use(vit = R / vit)
library(future)
library(here)

# load data
source(here("R", "data.R"))

# Each network has its own treatment effects; log(tau) is partially pooled.
# Fixed nu = 4 gives heavy tails to down-weight outliers without estimating df from sparse networks.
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

if (!exists("RUN_LOO")) RUN_LOO <- TRUE

seeds <- c(depression = 994407320, anxiety = 914570506)
plan(multisession, workers = 5)

for (outcome in c("depression", "anxiety")) {
  cli::cli_inform("Running primary models: outcome = {outcome}")
  contrasts <- vit$get_vitamin_data(outcome, imputed_data = TRUE) |>
    # need lapply due to having multiply imputed data
    lapply(make_contrasts, outcome)
  
  cli::cli_inform("Fitting main analysis: outcome = {outcome}")
  fit <- brm_nma_multiple(
    formula = nma_formula, data = contrasts,
    family = student(), prior = nma_prior,
    chains = 4, cores = 2, iter = 4000, warmup = 3000, seed = seeds[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    save_pars = save_pars(all = TRUE), refresh = 0
  )

  out_dir <- here("outputs", "saved_models", outcome)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  saveRDS(fit, here(out_dir, "primary.rds"))

  if (isTRUE(RUN_LOO)) {
    cli::cli_inform("Running LOO on primary model for outcome = {outcome}")
    fit_loo <- suppressMessages(loo(fit, reloo = TRUE))
    saveRDS(fit_loo, here(out_dir, "primary_loo.rds"))
  }

  # Global inconsistency: unrelated mean effects (UME) vs consistency model
  cli::cli_inform("Running UME for outcome = {outcome}")
  ume <- nma_ume(fit, seed = seeds[[outcome]] + 1)
  saveRDS(ume, here(out_dir, "primary_ume.rds"))

  if (isTRUE(RUN_LOO)) {
    cli::cli_inform("Running LOO on UME for outcome = {outcome}")
    ume_loo <- suppressMessages(loo(ume$fit, reloo = TRUE))
    saveRDS(ume_loo, here(out_dir, "primary_ume_loo.rds"))
  }

  # Local inconsistency in closed loops; omega inherits the class b prior
  cli::cli_inform("Running nodesplit model for outcome = {outcome}")
  nodesplit <- nma_nodesplit(fit, seed = seeds[[outcome]] + 10)
  saveRDS(nodesplit, here(out_dir, "primary_nodesplit.rds"))
}

plan(sequential)
