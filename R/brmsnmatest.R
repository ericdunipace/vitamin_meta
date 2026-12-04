# Fixed effect vs shared, separate and partially pooled tau for several
# small, disconnected SMD networks, compared by leave-one-study-out LOO.
#
# Assumes the networks are independent: no trial contributes to more than one.
# renv::install("~/GoogleDrive/R/brmsnma", prompt = FALSE) #renv::install("ericdunipace/brmsnma")
# unloadNamespace("brmsnma")
library(brms)
library(brmsnma)
library(dplyr)
library(future)
box::use(vit = R / vit)
options(brms.backend = "cmdstanr")

# ---- Data -------------------------------------------------------------------
# One row per contrast: network, study, trt, ref, y (SMD), se, ref_se.
set.seed(1)
outcome <- "depression"
outcome_label <- switch(
  outcome,
  depression = "depressed",
  anxiety = "anxiety"
)

update_data <- function(d) {
  d |>
    mutate(
      def_target = ifelse(
        def_or_insuff == 1,
        as.character(vit.def.target),
        "none"
      ),
      dis = .data[[outcome_label]]
    )
}
orig_data <- vit$get_vitamin_data(outcome = outcome, imputed_data = TRUE) |>
  lapply(update_data)
# prep_brms_nma() splits the treatments into nodes by deficiency target and
# depression status ("<treatment>_<def_target>_<dis>"), and `.network` is the
# connected piece each node falls in. Only its data are used here.
prep <- orig_data |>
  vit$prep_brms_nma(
    family = "student-t",
    confounders = confounders ~ 0,
    main = main ~ 0 + .trt,
    by = c("def_target", "dis"),
    tau_form = tau ~ 1 + (1 | .network)
  )

# each network's reference treatment, named by network
refs_data <- prep$network_refs |>
  select(network, reference) |>
  distinct()
refs <- stats::setNames(refs_data$reference, refs_data$network)

# each study's reference arm
ref <- orig_data |>
  lapply(function(x) {
    x |>
      filter(is.na(y)) |>
      transmute(
        .study = study,
        .ref = paste0(intervention, "_", def_target, "_", dis)
      )
  })

data <- Map(
  function(d, r) {
    d |>
      left_join(r, by = ".study") |>
      mutate(network = .network, .ref_se = sqrt(.cov))
  },
  prep$data,
  ref
)

# ---- Models -----------------------------------------------------------------
# `by = network` gives each network its own treatment effects and reference,
# so nothing is tied across networks by accident and no coefficients need
# pinning. The tau formula sets how heterogeneity varies across networks.
refs_call <- as.call(c(as.name("c"), as.list(refs)))
f_fe <- eval(bquote(
  y | nma_contrast(.study, .se, .ref_se) ~
    nma_trt(.trt, .ref, by = network, network_ref = .(refs_call))
))
f_re <- eval(bquote(
  y | nma_contrast(.study, .se, .ref_se) ~
    nma_trt(.trt, .ref, by = network, network_ref = .(refs_call)) +
    (1 | nma_gr(.study))
))
f_shared <- bf(f_re) # same as tau ~ 1
f_sep <- bf(f_re, tau ~ 0 + network)
f_pooled <- bf(f_re, tau ~ 1 + (1 | network))

# Proper, so leaving out a network's only study leaves its effects to this
# prior; with a flat prior, reloo() would stop.
b_prior <- prior(normal(0, 10), class = b)
tau_prior <- prior(lognormal(-1.495, 1.08), class = "tau") # replace with an informative SMD prior
# The pooled model is on the log-tau scale: mu_logtau ~ normal(-1.495, 1.08),
# matching tau_prior, and sd_logtau ~ half-normal(0, 0.5), the spread of
# log(tau) between networks.
pooled_prior <- b_prior +
  prior(normal(-1.495, 1.08), class = "Intercept", dpar = "tau") +
  prior(normal(0, 0.5), class = "sd", dpar = "tau")

fit_args <- list(
  chains = 4,
  iter = 2000,
  save_pars = save_pars(all = TRUE),
  refresh = 0,
  seed = 1,
  cores = 4L
)
small_groups <- list(control = list(adapt_delta = 0.99))

plan(multisession, workers = 5)
fit_fe <- do.call(
  brm_nma_multiple,
  c(list(f_fe, data, prior = b_prior), fit_args)
)
fit_shared <- do.call(
  brm_nma_multiple,
  c(list(f_shared, data, prior = b_prior + tau_prior), fit_args)
)
fit_sep <- do.call(
  brm_nma_multiple,
  c(list(f_sep, data, prior = b_prior + tau_prior), fit_args, small_groups)
)
fit_pooled <- do.call(
  brm_nma_multiple,
  c(list(f_pooled, data, prior = pooled_prior), fit_args, small_groups)
)
fits <- list(
  fe = fit_fe,
  shared = fit_shared,
  separate = fit_sep,
  pooled = fit_pooled
)

# nma_heterogeneity(fit_sep)
# nma_heterogeneity(fit_pooled)

# ---- How many imputations? ------------------------------------------------------
# Each imputation keeps its own chains, so the pooled draws split by imputation
# without refitting. Per coefficient and tau: lambda, the share of posterior
# variance due to the imputations; m_needed, the m that keeps the Monte Carlo CV
# of the posterior SD under `cv` (von Hippel 2018); and how far imputations
# 1-10 and 11-20 disagree on the mean and 95% limits, in posterior SDs. The
# between-imputation variance includes MCMC error, so lambda is a little high.
imputation_check <- function(fit, cv = 0.05) {
  chains <- fit$nma$imputations$chains
  m <- length(chains)
  d <- as_draws_df(fit, variable = "^(b|sd)_", regex = TRUE)
  imp <- rep(seq_len(m), chains)[d$.chain]
  half <- imp > m %/% 2
  vars <- setdiff(names(d), c(".chain", ".iteration", ".draw"))
  out <- t(vapply(
    vars,
    function(v) {
      x <- d[[v]]
      W <- mean(tapply(x, imp, var))
      B <- var(tapply(x, imp, mean))
      total <- W + (1 + 1 / m) * B
      lambda <- (1 + 1 / m) * B / total
      q <- function(h) c(mean(x[h]), quantile(x[h], c(0.025, 0.975)))
      gap <- unname(abs(q(half) - q(!half))) / sqrt(total)
      c(
        lambda = lambda,
        m_needed = 1 + 0.5 * (lambda / cv)^2,
        mean_gap = gap[1],
        lower_gap = gap[2],
        upper_gap = gap[3]
      )
    },
    numeric(5)
  ))
  out <- out[is.finite(out[, "lambda"]), , drop = FALSE]
  out[order(-out[, "lambda"]), , drop = FALSE]
}

imp_check <- lapply(fits, imputation_check)
lapply(imp_check, function(x) round(head(x, 10), 3))

# ---- LOO -----------------------------------------------------------------------
# One observation per study. Random-effects fits usually have high Pareto k on
# the study-conditional likelihood; reloo() refits those studies exactly. When
# a network's only study is left out, the refit keeps that network's tau, from
# its prior (separate) or the pooling distribution (pooled), so every model is
# scored on every study.
loos <- lapply(fits, loo, moment_match = FALSE, reloo = TRUE)
plan(sequential)

# Differences paired by imputation, with Rubin's-rules standard errors.
print(loo_compare(loos))

# Studies whose omission leaves a treatment unidentified in its network: their
# LOO predictions come mostly from the prior on b.
n_components <- function(d) {
  g <- igraph::graph_from_data_frame(d[c(".trt", ".ref")], directed = FALSE)
  igraph::components(g)$no
}
d1 <- data[[1]] # the imputations share the network structure
studies <- rownames(loos$fe$pointwise)
unique_evidence <- vapply(
  studies,
  function(s) {
    net <- d1[d1$network == d1$network[d1$.study == s][1], ]
    rest <- net[net$.study != s, ]
    lost <- setdiff(c(net$.trt, net$.ref), c(rest$.trt, rest$.ref))
    length(lost) > 0 || n_components(rest) > n_components(net)
  },
  logical(1)
)

# The same comparison on a subset of studies, from each imputation's pointwise
# elpd, pooled by Rubin's rules as loo_compare() does above.
compare_subset <- function(loos, keep) {
  elpd <- lapply(loos, function(l) {
    lapply(l$imputations$pointwise, function(pw) pw[keep, "elpd_loo"])
  })
  total <- vapply(elpd, function(m) mean(vapply(m, sum, 1)), 1)
  best <- elpd[[which.max(total)]]
  out <- t(vapply(
    elpd,
    function(m) {
      d <- Map(`-`, m, best)
      est <- vapply(d, sum, 1)
      se <- vapply(d, function(x) sqrt(length(x) * stats::var(x)), 1)
      c(
        elpd_diff = mean(est),
        se_diff = sqrt(mean(se^2) + (1 + 1 / length(est)) * stats::var(est))
      )
    },
    numeric(2)
  ))
  out[order(-out[, "elpd_diff"]), , drop = FALSE]
}
print(compare_subset(loos, studies[!unique_evidence])) # studies with other evidence
