# Gaussian check against multinma on the largest network for each outcome
# (imputation 1). Checks contrast data, multi-arm covariances and random effects.
source(here::here("R", "data.R"))

for (outcome in c("depression", "anxiety")) {
  arms <- vit$get_vitamin_data(outcome, imputed_data = TRUE)[[1]]
  contrasts <- make_contrasts(arms, outcome)
  largest <- contrasts |>
    filter(network == names(which.max(table(network)))) |>
    mutate(trt = as.character(trt), ref = as.character(ref))

  fit_brmsnma <- brm_nma(
    y | nma_contrast(study, se, ref_se) ~
      nma_trt(trt, ref, network_ref = "placebo") + (1 | nma_gr(study)),
    data = largest, family = gaussian(),
    prior = prior(normal(0, 2.5), class = b) + prior(normal(0, 0.5), class = tau),
    chains = 4, cores = 4, iter = 6000, warmup = 2000, seed = 1,
    control = list(adapt_delta = 0.99)
  )

  fit_multinma <- arms |>
    filter(study %in% largest$study) |>
    mutate(intervention = as.character(intervention)) |>
    multinma::set_agd_contrast(
      study = study, trt = intervention, y = y, se = sd.y,
      sample_size = final.N, trt_ref = "placebo"
    ) |>
    multinma::nma(
      trt_effects = "random",
      prior_trt = multinma::normal(0, 2.5), prior_het = multinma::half_normal(0.5),
      chains = 4, cores = 4, iter = 6000, warmup = 2000, seed = 1,
      control = list(adapt_delta = 0.99)
    )

  cat("\n===", outcome, "===\n")
  print(summary(nma_relative_effects(fit_brmsnma)))
  print(summary(fit_brmsnma))
  print(fit_multinma, pars = c("d", "tau"))
}
