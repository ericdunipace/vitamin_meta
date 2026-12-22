library(future)
library(here)
source(here("R", "data.R"))

out_dir <- here("outputs", "saved_models", "secondary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Adverse events ----
# Arm-level binomial NMA with left/right censoring where trials report bounds.
# The low-bias subset excludes antidepressant-controlled trials because no
# low-bias trial bridges antidepressants to placebo.
raw_all <- vit$get_vitamin_data(
  outcome = NA_character_,
  simple_analysis = TRUE,
  imputed_data = TRUE
)[[1]]

prep_adverse <- function(arms) {
  arms |>
    distinct(study, intervention, .keep_all = TRUE) |>
    mutate(
      adverse.count = if_else(
        is.na(adverse.count) & !is.na(adverse.censor.dir),
        adverse.censor.cut,
        adverse.count
      ),
      cens = case_when(
        is.na(adverse.censor.dir) ~ "none",
        adverse.censor.dir == ">=" ~ "right",
        adverse.censor.dir == "<=" ~ "left"
      ),
      trt = as.character(intervention),
      study = as.character(study)
    ) |>
    filter(!is.na(adverse.count), !is.na(final.N), final.N > 0) |>
    group_by(study) |>
    filter(n() > 1) |>
    ungroup()
}

# Hierarchical study baselines (1 + (1 | study)) learn the low overall adverse-event
# rate across trials; fixed study intercepts centered at logit 0 shrink double-zero
# trials toward 50% baseline risk and pull active treatment ORs artificially below 1.
adv_formula <- bf(
  adverse.count | nma_arm(study) + trials(final.N) + cens(cens) ~
    1 + (1 | study) + nma_trt(trt, network_ref = "placebo") + (1 | nma_gr(study))
)
adv_prior <- prior(student_t(3, 0, 2.5), class = Intercept) +
  prior(normal(0, 2.5), class = b) +
  prior(normal(0, 2.5), class = sd, group = study) +
  prior(normal(0, 1), class = tau)

cli::cli_inform("Fitting adverse events model: all studies")
adv_all <- prep_adverse(raw_all)
fit <- brm_nma(
  adv_formula, data = adv_all,
  family = binomial(), prior = adv_prior,
  chains = 4, cores = 4, iter = 3000, warmup = 2000, seed = 606213864,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  refresh = 0
)
saveRDS(fit, here(out_dir, "adverse_events.rds"))

cli::cli_inform("Fitting adverse events model: low risk of bias")
adv_low <- prep_adverse(filter(raw_all, bias == "low", control != "z.antidepressant"))
fit <- brm_nma(
  adv_formula, data = adv_low,
  family = binomial(), prior = adv_prior,
  chains = 4, cores = 4, iter = 3000, warmup = 2000, seed = 669030569,
  control = list(adapt_delta = 0.99, max_treedepth = 15),
  refresh = 0
)
saveRDS(fit, here(out_dir, "adverse_events_low_bias.rds"))

# ---- Vitamin levels ----
# Endline serum/plasma concentrations (converted from molar units).
# Antidepressant-controlled trials are excluded so each nutrient network stays
# connected to placebo.
make_level_contrasts <- function(arms, nutrient) {
  end_col <- paste0("end.", nutrient)
  sd_col <- paste0("sd.", end_col)

  d <- arms |>
    filter(!is.na(.data[[end_col]]), !is.na(.data[[sd_col]]), !is.na(final.N), final.N > 0) |>
    mutate(
      unit = vit$vector_convert_vitamin_from_molar(nutrient, .data[[end_col]])$unit,
      val = vit$vector_convert_vitamin_from_molar(nutrient, .data[[end_col]])$value,
      val_sd = vit$vector_convert_vitamin_from_molar(nutrient, .data[[sd_col]])$value
    ) |>
    group_by(study) |>
    filter(n() > 1) |>
    mutate(
      idx = which.min(priority),
      y = val - val[idx],
      se = sqrt(val_sd^2 / final.N + val_sd[idx]^2 / final.N[idx]),
      ref_se = val_sd[idx] / sqrt(final.N[idx]),
      ref = as.character(intervention[idx]),
      trt = as.character(intervention),
      is_ref = row_number() == idx
    ) |>
    ungroup() |>
    mutate(typical_sd = median(val_sd)) |>
    filter(!is_ref, trt != ref)

  trts <- sort(unique(c(d$trt, d$ref)))
  trts <- union(intersect(c("placebo", "magnesium", "antidepressant"), trts), trts)
  mutate(d, trt = factor(trt, trts), ref = factor(ref, trts))
}

# With one or two studies the data cannot inform tau, so those networks use
# fixed effects (with one study this is that study's own mean difference).
# Networks with more studies use random effects.
level_formula_fixed <- bf(
  y | nma_contrast(study, se, ref_se) ~ nma_trt(trt, ref)
)
level_formula_random <- bf(
  y | nma_contrast(study, se, ref_se) ~ nma_trt(trt, ref) + (1 | nma_gr(study))
)

# Nutrients are in different units (mg/dL, ng/mL, ug/dL, pg/mL, nmol/L), so
# prior scales are set from the nutrient's median within-arm SD (s):
# effects ~ normal(0, 2s), tau ~ half-normal(0, s).
fit_level <- function(arms, nutrient, seed) {
  d <- make_level_contrasts(arms, nutrient)
  s <- d$typical_sd[1]
  if (n_distinct(d$study) <= 2) {
    formula <- level_formula_fixed
    pr <- prior_string(paste0("normal(0, ", 2 * s, ")"), class = "b")
  } else {
    formula <- level_formula_random
    pr <- prior_string(paste0("normal(0, ", 2 * s, ")"), class = "b") +
      prior_string(paste0("normal(0, ", s, ")"), class = "tau")
  }
  fit <- brm_nma(
    formula, data = d,
    family = gaussian(), prior = pr,
    chains = 4, cores = 4, iter = 3000, warmup = 2000, seed = seed,
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    refresh = 0
  )
  list(fit = fit, unit = d$unit[1])
}

level_arms <- raw_all |>
  distinct(study, intervention, .keep_all = TRUE) |>
  filter(control != "z.antidepressant")

all_seeds <- c(
  zinc = 359509058, B12 = 359509059, B6 = 359509060,
  D = 359509061, magnesium = 359509062, selenium = 359509063
)
levels_all <- list()
for (nutrient in names(all_seeds)) {
  cli::cli_inform("Fitting vitamin level model (all studies): nutrient = {nutrient}")
  levels_all[[nutrient]] <- fit_level(level_arms, nutrient, all_seeds[[nutrient]])
}
saveRDS(levels_all, here(out_dir, "vitamin_levels.rds"))

low_arms <- filter(level_arms, bias == "low")
low_seeds <- c(
  zinc = 598999926, D = 598999927, magnesium = 598999928, selenium = 598999929
)
levels_low <- list()
for (nutrient in names(low_seeds)) {
  cli::cli_inform("Fitting vitamin level model (low risk of bias): nutrient = {nutrient}")
  levels_low[[nutrient]] <- fit_level(low_arms, nutrient, low_seeds[[nutrient]])
}
saveRDS(levels_low, here(out_dir, "vitamin_levels_low_bias.rds"))

# ---- Bias meta-regression (separate for depression and anxiety) ----
# One meta-regression per outcome, each with the same covariates, fit across
# the 5 imputed datasets from the imputation bank (where SDs, % male, age and
# baseline means are already completed).
cli::cli_inform("Preparing data for bias meta-regression")
dep_full <- vit$get_vitamin_data("depression", include_full_bias = TRUE, imputed_data = TRUE)
anx_full <- vit$get_vitamin_data("anxiety", include_full_bias = TRUE, imputed_data = TRUE)

make_mr_data <- function(arms, outcome_name) {
  symptom_col <- if (outcome_name == "depression") "depressed" else "anxiety"
  d <- arms |>
    mutate(drop_out = 1 - final.N / assigned.N) |>
    group_by(study) |>
    mutate(
      group_age = mean(imp_age),
      group_male = mean(imp_male),
      group_baseline = mean(imp_baseline_mean),
      ref = as.character(intervention)[is.na(y)],
      ref_se = sd.y[is.na(y)],
      # Raw treatment-minus-reference differences; standardized below
      d_age = imp_age - imp_age[is.na(y)],
      d_male = imp_male - imp_male[is.na(y)],
      baseline_y = (imp_baseline_mean - imp_baseline_mean[is.na(y)]) / pool.sd * J
    ) |>
    ungroup() |>
    filter(!is.na(y)) |>
    mutate(
      trt = as.character(intervention),
      se = sd.y,
      def = def_or_insuff,
      symptoms = .data[[symptom_col]]
    )
  trts <- sort(unique(c(d$trt, d$ref)))
  trts <- union(intersect(c("placebo", "antidepressant", "none"), trts), trts)
  d |>
    mutate(
      trt = factor(trt, trts),
      ref = factor(ref, trts),
      s_year = as.numeric(scale(year)),
      s_se = as.numeric(scale(se)),
      s_duration = as.numeric(scale(duration)),
      s_durationE2 = s_duration^2,
      s_dropOut = as.numeric(scale(drop_out)),
      s_assignedN = as.numeric(scale(assigned.N)),
      d_age = as.numeric(scale(d_age)),
      d_male = as.numeric(scale(d_male)),
      s_groupAge = as.numeric(scale(group_age)),
      s_groupMale = as.numeric(scale(group_male)),
      s_baseline_y = as.numeric(scale(baseline_y)),
      s_groupBaseline = as.numeric(scale(group_baseline)),
      across(
        starts_with("bias."),
        ~ factor(as.character(.x), c("low", "some concerns", "high"))
      )
    )
}

mr_data <- list(
  depression = lapply(dep_full, make_mr_data, outcome_name = "depression"),
  anxiety = lapply(anx_full, make_mr_data, outcome_name = "anxiety")
)

# Tighter regularizing prior on non-treatment confounders (keeping normal(0, 2.5)
# on treatment effects and interactions). bias.overalllow is the intercept.
conf_coefs <- c(
  "s_year", "s_se", "s_duration", "s_durationE2", "s_dropOut", "s_assignedN",
  "d_age", "d_male", "s_groupAge", "s_groupMale", "s_baseline_y", "s_groupBaseline",
  "bias.overalllow", "bias.overallsomeconcerns", "bias.overallhigh",
  "bias.sequencesomeconcerns", "bias.sequencehigh",
  "bias.concealmentsomeconcerns", "bias.concealmenthigh",
  "bias.blinding.participantssomeconcerns", "bias.blinding.participantshigh",
  "bias.blinding.outcomesomeconcerns", "bias.blinding.outcomehigh",
  "bias.incomplete.outcomesomeconcerns", "bias.incomplete.outcomehigh",
  "bias.selective.outcomesomeconcerns", "bias.selective.outcomehigh",
  "bias.othersomeconcerns", "bias.otherhigh"
)

mr_prior_base <- prior(normal(0, 2.5), class = b) +
  prior(lognormal(-1.495, 1.08), class = tau) +
  prior(normal(0, 0.5), class = sd, group = bias.overall) +
  prior(normal(0, 0.5), class = sd, group = country) +
  prior(normal(0, 0.5), class = sd, group = scale)

mr_formula <- bf(
  y | nma_contrast(study, se, ref_se) ~
    nma_trt(trt, ref) +
    nma_trt(trt, ref):def +
    nma_trt(trt, ref):symptoms +
    nma_trt(trt, ref):def:symptoms +
    (0 + nma_trt(trt, ref) || bias.overall) +
    s_year + s_se + s_duration + s_durationE2 + s_dropOut + s_assignedN +
    d_age + d_male + s_groupAge + s_groupMale + s_baseline_y + s_groupBaseline +
    bias.overall + bias.sequence + bias.concealment +
    bias.blinding.participants + bias.blinding.outcome +
    bias.incomplete.outcome + bias.selective.outcome + bias.other +
    (1 + s_se || country) + (1 + s_groupBaseline || scale) +
    (1 | nma_gr(study)),
  nu = 4
)

plan(multisession, workers = 5)

mr_seeds <- c(depression = 297121507, anxiety = 297121508)

for (outcome in c("depression", "anxiety")) {
  cli::cli_inform("Fitting bias meta-regression: {outcome}")
  # Only set the confounder prior on coefficients this outcome's model has
  # (e.g. no anxiety trial is rated high risk for allocation concealment)
  fit0 <- brm_nma(mr_formula, mr_data[[outcome]][[1]], family = student(), empty = TRUE)
  b_coefs <- default_prior(fit0)$coef
  mr_prior <- mr_prior_base +
    set_prior("normal(0, 0.25)", class = "b", coef = intersect(conf_coefs, b_coefs))

  fit <- brm_nma_multiple(
    mr_formula, mr_data[[outcome]],
    family = student(), prior = mr_prior,
    chains = 4, cores = 2, iter = 3000, warmup = 2000,
    seed = mr_seeds[[outcome]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    refresh = 0
  )
  saveRDS(fit, here(out_dir, paste0("bias_meta_regression_", outcome, ".rds")))
}

# ---- Bias by publication year ----
# One categorical regression per Cochrane RoB domain across unique studies,
# pooling across the 5 imputed datasets from the imputation bank.
bdat_imp <- vit$get_vitamin_data(
  outcome = NA_character_,
  include_full_bias = TRUE,
  imputed_data = TRUE
) |>
  lapply(function(d) {
    d |>
      group_by(study) |>
      mutate(
        study_age = mean(imp_age),
        study_male = mean(imp_male)
      ) |>
      distinct(study, .keep_all = TRUE) |>
      ungroup() |>
      mutate(
        def = def_or_insuff,
        year_z = as.numeric(scale(year)),
        age_z = as.numeric(scale(study_age)),
        male_z = as.numeric(scale(study_male))
      )
  })

bias_seeds <- c(
  bias.sequence = 136841629,
  bias.concealment = 136841630,
  bias.blinding.participants = 136841631,
  bias.blinding.outcome = 136841632,
  bias.incomplete.outcome = 136841633,
  bias.selective.outcome = 136841634,
  bias.other = 136841635,
  bias.overall = 136841636
)

bias_year_formula <- bf(
  y_bias ~ year_z + age_z + male_z + depressed + def + anxiety
)
bias_year_prior <- prior(normal(0, 1), class = b, dpar = muhigh) +
  prior(normal(0, 1), class = b, dpar = musomeconcerns)

bias_year_fits <- list()
for (b in names(bias_seeds)) {
  cli::cli_inform("Fitting bias by publication year model: domain = {b}")
  dat_b <- lapply(bdat_imp, \(d) mutate(
    d,
    y_bias = factor(as.character(.data[[b]]), c("low", "some concerns", "high"))
  ))

  bias_year_fits[[b]] <- brm_multiple(
    bias_year_formula, data = dat_b,
    family = categorical(refcat = "low"), prior = bias_year_prior,
    chains = 4, cores = 2, iter = 2000, warmup = 1000, seed = bias_seeds[[b]],
    control = list(adapt_delta = 0.99, max_treedepth = 15),
    refresh = 0
  )
}
saveRDS(bias_year_fits, here(out_dir, "bias_by_year.rds"))

plan(sequential)
