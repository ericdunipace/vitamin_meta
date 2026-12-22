# R/impute.r (a box module)
#
# Multiple imputation of missing arm-level outcome SDs.
#
# Three models are fit on the arms that report their SDs:
#   baseline SD:              log(sd_baseline) ~ target + (1 | scale) + (1 | study)
#   endpoint / baseline SD:   log(sd_end / sd_baseline) ~ target + duration +
#                                                         (1 | scale) + (1 | study)
#   pre-post correlation:     atanh(rho) ~ target + duration +
#                                          (1 | scale) + (1 | study)
# where rho = (sd_baseline^2 + sd_end^2 - sd_gain^2) / (2 sd_baseline sd_end)
# comes from gain-score arms that report all three SDs.
#
# A missing baseline SD is filled from the endpoint SD and a ratio draw when the
# endpoint SD is known, otherwise from the baseline model. A missing endpoint SD
# is baseline SD x ratio draw. Only SDs that feed a contrast are filled: arms
# with a mean, and every arm in a study/scale with an OLS or LMM estimate, since
# those are standardized by the study's pooled endpoint SD. An arm with neither
# is left alone so it can't change its study's pooled SD. Reported values are
# never changed.
#
# Gain-score arms that report their gain SD carry information the first two
# models ignore: the baseline, endpoint and gain SDs must agree through rho. For
# those arms the SD models supply many candidate (baseline, endpoint) pairs,
# each is weighted by the likelihood of the reported gain SD,
#   p(sd_gain | sd_b, sd_e) = p_rho(rho) * sd_gain / (sd_b * sd_e),
# (zero when |rho| >= 1), and the m imputations are resampled from them.
#
# The models themselves are fit in data-raw/build_imputation_bank.R.

box::use(dplyr[mutate, filter, transmute, if_else, group_by, pull, tibble])
box::use(brms)

ok_sd <- function(x) is.finite(x) & x > 0

#' Covariates for the imputation models, one row per arm
model_data <- function(arms) {
  log_duration <- log(arms$duration)
  transmute(
    arms,
    study = as.character(study),
    scale = as.character(scale),
    target = as.character(target),
    duration_z = (log_duration - mean(log_duration)) / stats::sd(log_duration),
    baseline_sd = baseline.outcome.sd,
    final_sd = final.outcome.sd,
    # other flags store a pooled outcome SD or a model SE here, not a change SD
    gain_sd = if_else(flag %in% "gain scores", gain.score.sd, NA_real_)
  )
}

#' Pre-post correlation implied by the three SDs
implied_rho <- function(sd_b, sd_e, sd_gain) {
  (sd_b^2 + sd_e^2 - sd_gain^2) / (2 * sd_b * sd_e)
}

#' Arms that report the SDs each model needs, with the model's response
training_sets <- function(arms) {
  x <- model_data(arms)
  list(
    baseline = x |>
      filter(ok_sd(baseline_sd)) |>
      mutate(log_sd = log(baseline_sd)),
    ratio = x |>
      filter(ok_sd(baseline_sd), ok_sd(final_sd)) |>
      mutate(log_ratio = log(final_sd / baseline_sd)),
    # |rho| >= 1 is impossible and marks an extraction error, not a value
    rho = x |>
      filter(ok_sd(baseline_sd), ok_sd(final_sd), ok_sd(gain_sd)) |>
      mutate(rho = implied_rho(baseline_sd, final_sd, gain_sd)) |>
      filter(abs(rho) < 1) |>
      mutate(z_rho = atanh(rho))
  )
}

#' Fill missing SDs with `m` posterior predictive draws
#'
#' Returns a list of `m` copies of `arms` with `baseline.outcome.sd` and
#' `final.outcome.sd` completed, plus `imputed.baseline.sd`,
#' `imputed.final.sd` flags and the imputation number in `.imp`. Arms whose
#' imputations are conditioned on a reported gain SD are listed, with the
#' effective number of candidates behind them, in the "conditioned" attribute.
complete_arms <- function(
  arms,
  fit_baseline,
  fit_ratio,
  fit_rho,
  m = 20,
  seed = 1,
  n_cand = 4000
) {
  newdata <- model_data(arms)
  set.seed(seed)
  draw <- function(fit) {
    ids <- sample(brms$ndraws(fit), n_cand, replace = n_cand > brms$ndraws(fit))
    exp(brms$posterior_predict(
      fit,
      newdata = newdata,
      draw_ids = ids,
      allow_new_levels = TRUE,
      sample_new_levels = "gaussian"
    ))
  }
  baseline_draw <- draw(fit_baseline) # n_cand x arms
  ratio_draw <- draw(fit_ratio)

  sd_base <- arms$baseline.outcome.sd
  sd_end <- arms$final.outcome.sd
  gain_mean <- arms$flag %in% "gain scores" & !is.na(arms$gain.score.mean)
  model_estimate <- arms |>
    group_by(study, target, scale) |>
    mutate(any_model = any(flag %in% c("OLS", "LMM"))) |>
    pull(any_model)
  need_base <- !ok_sd(sd_base) & !is.na(arms$baseline.outcome.mean)
  need_end <- !ok_sd(sd_end) &
    (!is.na(arms$final.outcome.mean) | gain_mean | model_estimate)

  # candidate (baseline, endpoint) pairs, reported values held fixed
  n_arms <- nrow(arms)
  base_known <- ok_sd(sd_base)
  end_known <- ok_sd(sd_end)
  base_c <- baseline_draw
  base_c[, end_known] <- rep(sd_end[end_known], each = n_cand) /
    ratio_draw[, end_known]
  base_c[, base_known] <- rep(sd_base[base_known], each = n_cand)
  end_c <- base_c * ratio_draw
  end_c[, end_known] <- rep(sd_end[end_known], each = n_cand)

  # unconditioned arms take the first m candidates (already random draws)
  pick <- matrix(seq_len(m), m, n_arms)

  sd_gain <- newdata$gain_sd
  conditioned <- which((need_base | need_end) & ok_sd(sd_gain))
  ess <- numeric(length(conditioned))
  if (length(conditioned)) {
    # predictive density of atanh(rho) for each conditioned arm: a mixture of
    # Student-t over the posterior, with new studies/scales drawn from their
    # random effects
    mu <- brms$posterior_linpred(
      fit_rho,
      newdata = newdata[conditioned, ],
      allow_new_levels = TRUE,
      sample_new_levels = "gaussian"
    )
    par <- brms$as_draws_matrix(fit_rho, variable = c("sigma", "nu"))
    for (k in seq_along(conditioned)) {
      j <- conditioned[k]
      b <- base_c[, j]
      e <- end_c[, j]
      rho <- implied_rho(b, e, sd_gain[j])
      feasible <- abs(rho) < 1
      dens_z <- vapply(
        atanh(rho[feasible]),
        function(z) {
          mean(brms$dstudent_t(z, par[, "nu"], mu[, k], par[, "sigma"]))
        },
        numeric(1)
      )
      w <- numeric(n_cand)
      w[feasible] <- dens_z /
        (1 - rho[feasible]^2) *
        sd_gain[j] /
        (b[feasible] * e[feasible])
      if (!any(w > 0)) {
        stop(
          "no candidate SDs agree with the gain SD for ",
          arms$study[j],
          " / ",
          arms$scale[j]
        )
      }
      ess[k] <- sum(w)^2 / sum(w^2)
      pick[, j] <- sample.int(n_cand, m, replace = TRUE, prob = w)
    }
  }

  out <- lapply(seq_len(m), function(i) {
    idx <- cbind(pick[i, ], seq_len(n_arms))
    mutate(
      arms,
      baseline.outcome.sd = if_else(need_base, base_c[idx], baseline.outcome.sd),
      final.outcome.sd = if_else(need_end, end_c[idx], final.outcome.sd),
      imputed.baseline.sd = need_base,
      imputed.final.sd = need_end,
      .imp = i
    )
  })
  attr(out, "conditioned") <- tibble(
    study = arms$study[conditioned],
    scale = arms$scale[conditioned],
    intervention = arms$intervention[conditioned],
    ess = ess
  )
  out
}
