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

#### Covariates for the meta-regressions ####
# One row per study arm: % male and age don't depend on the outcome.
arm_covs <- distinct(arms, study, intervention, .keep_all = TRUE) |>
  mutate(n_male = round(male * baseline.N))

# Binomial with a study effect: arms of a study differ by sampling noise.
# Copes with single-sex trials (male = 0 or 1).
fit_male <- brm(
  n_male | trials(baseline.N) ~ 1 + (1 | study),
  data = filter(arm_covs, !is.na(n_male)), family = binomial(),
  prior = prior(normal(0, 1.5), class = Intercept) + prior(exponential(0.5), class = sd),
  chains = 4, cores = 4, iter = 8000, warmup = 4000,
  control = list(adapt_delta = 0.95, max_treedepth = 12), seed = seed + 4, refresh = 0,
  file = file.path(out_dir, "fit_male"), file_refit = "on_change"
)

# Years; arms of a study differ by about a year or two
fit_age <- brm(
  age ~ 1 + (1 | study),
  data = filter(arm_covs, !is.na(age)),
  prior = prior(normal(50, 20), class = Intercept) + prior(exponential(0.1), class = sd) +
    prior(exponential(0.5), class = sigma),
  chains = 4, cores = 4, iter = 8000, warmup = 4000,
  control = list(adapt_delta = 0.95, max_treedepth = 12), seed = seed + 5, refresh = 0,
  file = file.path(out_dir, "fit_age"), file_refit = "on_change"
)

# Baseline score on the log1p scale so between-study and arm-to-arm variation
# scale proportionally with instrument range and back-transformed draws stay >= 0.
# Gaussian (not Student-t) keeps expm1() predictive tails finite.
# Excludes reversed-sign SF-12/SF-36 rows (dropped in arms_to_contrasts()).
# A study's depression and anxiety baselines use different instruments, so the
# study effect is per study and outcome.
fit_baseline_mean <- brm(
  log1p_mean ~ 1 + (1 | scale) + (1 | study:target),
  data = arms |>
    filter(!is.na(baseline.outcome.mean), baseline.outcome.mean >= 0) |>
    mutate(log1p_mean = log1p(baseline.outcome.mean)),
  family = gaussian(),
  prior = prior(normal(2.5, 1.5), class = Intercept) + prior(exponential(1), class = sd) +
    prior(exponential(2), class = sigma),
  chains = 4, cores = 4, iter = 4000, warmup = 2000,
  control = list(adapt_delta = 0.95, max_treedepth = 12), seed = seed + 6, refresh = 0,
  file = file.path(out_dir, "fit_baseline_mean"), file_refit = "on_change"
)

summary(fit_male)
summary(fit_age)
summary(fit_baseline_mean)
if (interactive()) {
  pp_check(fit_male, ndraws = 100)
  pp_check(fit_age, ndraws = 100)
  pp_check(fit_baseline_mean, ndraws = 100)
}

set.seed(seed)
miss_male <- filter(arm_covs, is.na(male))
draws_male <- posterior_predict(
  fit_male, newdata = miss_male, ndraws = m,
  allow_new_levels = TRUE, sample_new_levels = "gaussian"
)

miss_age <- filter(arm_covs, is.na(age))
draws_age <- posterior_predict(
  fit_age, newdata = miss_age, ndraws = m,
  allow_new_levels = TRUE, sample_new_levels = "gaussian"
)

miss_base_idx <- which(is.na(arms$baseline.outcome.mean))
draws_base <- expm1(posterior_predict(
  fit_baseline_mean, newdata = arms[miss_base_idx, ], ndraws = m,
  allow_new_levels = TRUE, sample_new_levels = "gaussian"
))
draws_base[draws_base < 0] <- 0

for (k in seq_len(m)) {
  male_fill <- tibble(
    study = miss_male$study,
    intervention = miss_male$intervention,
    .draw_male = draws_male[k, ] / miss_male$baseline.N
  )
  age_fill <- tibble(
    study = miss_age$study,
    intervention = miss_age$intervention,
    .draw_age = draws_age[k, ]
  )
  imp_base <- bank[[k]]$baseline.outcome.mean
  imp_base[miss_base_idx] <- draws_base[k, ]

  bank[[k]] <- bank[[k]] |>
    left_join(male_fill, by = c("study", "intervention")) |>
    left_join(age_fill, by = c("study", "intervention")) |>
    mutate(
      imp_male = coalesce(male, .draw_male),
      imp_age = coalesce(age, .draw_age),
      imp_baseline_mean = imp_base
    ) |>
    select(-.draw_male, -.draw_age)
}

for (b in bank) {
  stopifnot(
    identical(b$male, arms$male),
    identical(b$age, arms$age),
    identical(b$baseline.outcome.mean, arms$baseline.outcome.mean),
    identical(b$imp_male[!is.na(arms$male)], arms$male[!is.na(arms$male)]),
    identical(b$imp_age[!is.na(arms$age)], arms$age[!is.na(arms$age)]),
    identical(
      b$imp_baseline_mean[!is.na(arms$baseline.outcome.mean)],
      arms$baseline.outcome.mean[!is.na(arms$baseline.outcome.mean)]
    ),
    !anyNA(b$imp_male),
    !anyNA(b$imp_age),
    !anyNA(b$imp_baseline_mean)
  )
}

#### Contrasts for each completed dataset ####
contrasts <- lapply(bank, vit$arms_to_contrasts)
for (i in seq_along(contrasts)) {
  contrasts[[i]]$.imp <- i
}

old_contrasts <- readRDS(file.path(out_dir, "vitamin_imputed.rds"))
for (i in seq_along(contrasts)) {
  stopifnot(
    identical(contrasts[[i]]$y, old_contrasts[[i]]$y),
    identical(contrasts[[i]]$sd.y, old_contrasts[[i]]$sd.y)
  )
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
