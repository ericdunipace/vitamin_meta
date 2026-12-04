# Multiple imputation of missing arm-level outcome SDs.
#
# Run from the repository root after data-raw/final_clean.R:
#   Rscript data-raw/build_imputation_bank.R
#
# Fits the two SD models described in R/impute.r, fills missing baseline and
# endpoint SDs with m posterior predictive draws, and recomputes the contrasts
# for each completed dataset with the same vit$arms_to_contrasts() used for the
# observed data. brms caches the fits in data/imputation/ and only refits when
# the data, formula or priors change.

library(brms)
library(dplyr)
options(brms.backend = "cmdstanr")

options(box.path = here::here())
box::use(vit = R / vit, impute = R / impute)

m <- 5
seed <- 20260921
out_dir <- here::here("data", "imputation")
dir.create(out_dir, showWarnings = FALSE)

arms <- readRDS(here::here("data", "vitamins_full.rds"))
train <- impute$training_sets(arms)

#### Models ####
# Student-t on the log scale so a few unusual SDs don't drive the fit. New
# studies/scales at prediction time get draws from the fitted random effects.
fit_baseline <- brm(
  log_sd ~ target + (1 | scale) + (1 | study),
  data = train$baseline,
  family = student(),
  prior = c(
    prior(normal(0, 2), class = Intercept),
    prior(normal(0, 0.75), class = b),
    prior(exponential(1), class = sd),
    prior(exponential(1), class = sigma)
  ),
  chains = 4,
  cores = 4,
  control = list(adapt_delta = 0.95),
  seed = seed + 1,
  refresh = 0,
  file = file.path(out_dir, "fit_baseline"),
  file_refit = "on_change"
)

# ratio centered at 1 (log ratio 0): SDs rarely change much over follow-up
fit_ratio <- brm(
  log_ratio ~ target + duration_z + (1 | scale) + (1 | study),
  data = train$ratio,
  family = student(),
  prior = c(
    prior(normal(0, 0.5), class = Intercept),
    prior(normal(0, 0.5), class = b),
    prior(exponential(1), class = sd),
    prior(exponential(1), class = sigma)
  ),
  chains = 4,
  cores = 4,
  control = list(adapt_delta = 0.95),
  seed = seed + 2,
  refresh = 0,
  file = file.path(out_dir, "fit_ratio"),
  file_refit = "on_change"
)

# pre-post correlation on the Fisher z scale, from gain-score arms reporting
# baseline, endpoint and gain SDs; the intercept prior is centered near
# rho = 0.6
fit_rho <- brm(
  z_rho ~ target + duration_z + (1 | scale) + (1 | study),
  data = train$rho,
  family = student(),
  prior = c(
    prior(normal(0.7, 0.5), class = Intercept),
    prior(normal(0, 0.5), class = b),
    prior(exponential(1), class = sd),
    prior(exponential(1), class = sigma)
  ),
  chains = 4,
  cores = 4,
  control = list(adapt_delta = 0.95),
  seed = seed + 3,
  refresh = 0,
  file = file.path(out_dir, "fit_rho"),
  file_refit = "on_change"
)

summary(fit_baseline)
summary(fit_ratio)
summary(fit_rho)
if (interactive()) {
  pp_check(fit_baseline, ndraws = 100)
  pp_check(fit_ratio, ndraws = 100)
  pp_check(fit_rho, ndraws = 100)
}

#### Complete the arm data ####
bank <- impute$complete_arms(
  arms,
  fit_baseline,
  fit_ratio,
  fit_rho,
  m = m,
  seed = seed
)
# gain-score arms whose SDs were resampled to agree with their reported gain
# SD; a small ess means few candidates were consistent with it
print(attr(bank, "conditioned"), n = Inf)

# reported SDs are untouched and every SD we set out to fill is now usable
for (b in bank) {
  stopifnot(
    identical(
      b$baseline.outcome.sd[!b$imputed.baseline.sd],
      arms$baseline.outcome.sd[!b$imputed.baseline.sd]
    ),
    identical(
      b$final.outcome.sd[!b$imputed.final.sd],
      arms$final.outcome.sd[!b$imputed.final.sd]
    ),
    all(b$baseline.outcome.sd[b$imputed.baseline.sd] > 0),
    all(b$final.outcome.sd[b$imputed.final.sd] > 0)
  )
}
message(
  sum(bank[[1]]$imputed.baseline.sd),
  " baseline and ",
  sum(bank[[1]]$imputed.final.sd),
  " endpoint SDs imputed in each of ",
  m,
  " datasets"
)

#### Contrasts for each completed dataset ####
contrasts <- lapply(bank, vit$arms_to_contrasts)
for (i in seq_along(contrasts)) {
  contrasts[[i]]$.imp <- i
}

observed <- readRDS(here::here("data", "vitamins.rds"))
message(
  "contrasts with a variance: ",
  sum(!is.na(observed$sd.y)),
  " observed, ",
  sum(!is.na(contrasts[[1]]$sd.y)),
  " after imputation"
)

saveRDS(bank, file.path(out_dir, "vitamin_arm_imp.rds"))
saveRDS(contrasts, file.path(out_dir, "vitamin_imputed.rds"))
