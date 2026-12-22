library(dplyr)
library(tidyr)
library(tibble)
library(posterior)
library(here)
source(here("R", "data.R"))

set.seed(2026)

tbl_dir <- here("outputs", "tables")
dir.create(tbl_dir, recursive = TRUE, showWarnings = FALSE)

save_tbl <- function(df, stem) {
  write.csv(df, here(tbl_dir, paste0(stem, ".csv")), row.names = FALSE)
  saveRDS(df, here(tbl_dir, paste0(stem, ".rds")))
}

fmt_num <- function(x, digits = 2) {
  out <- sprintf(paste0("%.", digits, "f"), x)
  sub("^-0(\\.0+)?$", "0\\1", out)
}

fmt_cri <- function(est, lo, hi, digits = 2) {
  sprintf("%s (%s, %s)", fmt_num(est, digits), fmt_num(lo, digits), fmt_num(hi, digits))
}

fmt_ci <- function(lo, hi, digits = 2) {
  sprintf("(%s, %s)", fmt_num(lo, digits), fmt_num(hi, digits))
}

# Extract relative effects (mean + 95% PI + Pr(benefit)) and heterogeneity from a multi-network fit
summarise_nma_fit <- function(fit, outcome) {
  re_mean <- nma_relative_effects(fit, type = "mean", networks = "within")
  re_pred <- nma_relative_effects(fit, type = "predictive", networks = "within")

  s_mean <- summary(re_mean)
  s_pred <- summary(re_pred)

  rel <- s_mean |>
    mutate(pr_benefit = as.numeric(Pr(re_mean$draws < 0))) |>
    select(
      network, treatment, reference,
      mean, median, sd, cri_low = q2.5, cri_high = q97.5, pr_benefit
    ) |>
    left_join(
      select(s_pred, network, treatment, reference, pi_low = q2.5, pi_high = q97.5),
      by = c("network", "treatment", "reference")
    ) |>
    mutate(
      network_label = label_network(network, reference, outcome),
      estimate_cri = fmt_cri(mean, cri_low, cri_high),
      pi_95 = fmt_ci(pi_low, pi_high)
    )

  het <- nma_heterogeneity(fit)
  net_codes <- names(het)
  refs <- nma_reference(fit)

  tau <- summarise_draws(
    het, "mean", "median", "sd",
    ~ quantile2(.x, probs = c(0.025, 0.975))
  ) |>
    mutate(
      network = net_codes,
      reference = unname(refs[net_codes]),
      network_label = label_network(network, reference, outcome),
      tau_summary = fmt_cri(median, q2.5, q97.5)
    ) |>
    select(
      network, network_label,
      tau_mean = mean, tau_median = median, tau_sd = sd,
      tau_low = q2.5, tau_high = q97.5, tau_summary
    )

  # Posterior draws of tau (long format) for ridgeline figures
  tau_mat <- posterior::draws_of(het)
  colnames(tau_mat) <- net_codes
  tau_draws <- tibble(
    network = rep(net_codes, each = nrow(tau_mat)),
    tau = as.vector(tau_mat)
  ) |>
    left_join(select(tau, network, network_label), by = "network")

  # Posterior draws of relative effects (long format, thinned to every 5th draw) for ridgeline figures
  re_mat <- posterior::draws_of(re_mean$draws)
  re_mat <- re_mat[seq(1, nrow(re_mat), by = 5), , drop = FALSE]
  rel_draws <- tibble(
    network = rep(re_mean$rows$network, each = nrow(re_mat)),
    treatment = rep(re_mean$rows$treatment, each = nrow(re_mat)),
    reference = rep(re_mean$rows$reference, each = nrow(re_mat)),
    smd = as.vector(re_mat)
  ) |>
    mutate(network_label = label_network(network, reference, outcome))

  list(relative_effects = rel, heterogeneity = tau, tau_draws = tau_draws, rel_draws = rel_draws, re_mean = re_mean)
}

# Exact posterior augmentation contrasts (`antidepressant, <X>` vs `antidepressant`)
summarise_augmentation <- function(re_mean, outcome) {
  comp <- re_mean$rows
  draws <- re_mean$draws
  rows <- list()

  for (net in unique(comp$network)) {
    idx <- which(comp$network == net)
    sub_c <- comp[idx, , drop = FALSE]
    sub_d <- draws[idx]
    net_lbl <- label_network(net, sub_c$reference[1], outcome)

    # Case 1: network reference is already "antidepressant"
    direct <- which(sub_c$reference == "antidepressant" & grepl("^antidepressant,", sub_c$treatment))
    for (k in direct) {
      d_k <- sub_d[k]
      s <- summarise_draws(d_k, "mean", "median", "sd", ~ quantile2(.x, probs = c(0.025, 0.975)))
      rows[[length(rows) + 1]] <- tibble(
        network = net, network_label = net_lbl,
        treatment = sub_c$treatment[k], reference = "antidepressant",
        mean = s$mean, median = s$median, sd = s$sd,
        cri_low = s$q2.5, cri_high = s$q97.5,
        pr_benefit = as.numeric(Pr(d_k < 0)),
        estimate_cri = fmt_cri(s$mean, s$q2.5, s$q97.5)
      )
    }

    # Case 2: network reference is placebo (or another control) and "antidepressant" is a node
    ad <- which(sub_c$treatment == "antidepressant")
    aug <- which(sub_c$reference != "antidepressant" & grepl("^antidepressant,", sub_c$treatment))
    if (length(ad) == 1 && length(aug) > 0) {
      for (k in aug) {
        d_k <- sub_d[k] - sub_d[ad]
        s <- summarise_draws(d_k, "mean", "median", "sd", ~ quantile2(.x, probs = c(0.025, 0.975)))
        rows[[length(rows) + 1]] <- tibble(
          network = net, network_label = net_lbl,
          treatment = sub_c$treatment[k], reference = "antidepressant",
          mean = s$mean, median = s$median, sd = s$sd,
          cri_low = s$q2.5, cri_high = s$q97.5,
          pr_benefit = as.numeric(Pr(d_k < 0)),
          estimate_cri = fmt_cri(s$mean, s$q2.5, s$q97.5)
        )
      }
    }
  }

  bind_rows(rows) |> arrange(network_label, treatment)
}

# Per-level contrasts for modifier models (bias_adjusted, duration_cat).
# nlpar = "eff" evaluates treatment and modifier effects while excluding
# study-level heterogeneity (nlpar = "dev").
summarise_modifier_levels <- function(fit, modifier, outcome) {
  d1 <- fit$data
  re0 <- summary(nma_relative_effects(fit, networks = "within"))
  lvls <- levels(d1[[modifier]])

  grid <- re0 |>
    select(network, trt = treatment, ref = reference) |>
    crossing(level = lvls) |>
    mutate(
      study = paste0("pred_", row_number()),
      se = 0.1,
      ref_se = 0.1,
      trt = factor(trt, levels(d1$trt)),
      ref = factor(ref, levels(d1$ref))
    )
  grid[[modifier]] <- factor(grid$level, levels = lvls)

  lp <- posterior_linpred(
    fit, nlpar = "eff", newdata = grid,
    re_formula = NULL, allow_new_levels = TRUE
  )
  rv <- rvar(lp, nchains = nchains(fit))
  s <- summarise_draws(rv, "mean", "median", "sd", ~ quantile2(.x, probs = c(0.025, 0.975)))

  tibble(
    network = as.character(grid$network),
    network_label = label_network(grid$network, grid$ref, outcome),
    treatment = as.character(grid$trt),
    reference = as.character(grid$ref),
    level = grid$level,
    mean = s$mean,
    median = s$median,
    sd = s$sd,
    cri_low = s$q2.5,
    cri_high = s$q97.5,
    pr_benefit = as.numeric(Pr(rv < 0)),
    estimate_cri = fmt_cri(s$mean, s$q2.5, s$q97.5)
  )
}

# Merge a study's repeated contrast rows before computing contribution weights.
# Mozaffari-Khosravi 2013 has two vitamin D dose arms, which both count as "D" outside the
# dose analysis, so it gives two identical D-vs-control rows. nmacontrib::pairwise_weights(),
# which brmsnma::contrib() calls, accepts only one row per treatment pair. Repeated rows
# become one row with covariance (K' V^-1 K)^-1, where K maps merged rows back to the
# originals. This is exact for the fitted model: the repeated rows share one random effect,
# so adding tau^2 after merging gives the same weights.
pairwise_weights_orig <- nmacontrib::pairwise_weights
pairwise_weights_merged <- function(X, V, study, tau = 0) {
  key <- paste(study, apply(X, 1, paste, collapse = " "))
  if (!anyDuplicated(key)) {
    return(pairwise_weights_orig(X, V, study, tau))
  }
  first <- !duplicated(key)
  K <- outer(key, key[first], "==") * 1
  V_merged <- solve(t(K) %*% solve(V) %*% K)
  pairwise_weights_orig(X[first, , drop = FALSE], V_merged, study[first], tau)
}

# Per-network study and prior contribution matrices with 95% intervals via brmsnma::contrib(),
# with pairwise_weights_merged() swapped in for this call only (see above)
summarise_contributions <- function(fit, rel_tbl, outcome, study_bias) {
  assignInNamespace("pairwise_weights", pairwise_weights_merged, "nmacontrib")
  on.exit(assignInNamespace("pairwise_weights", pairwise_weights_orig, "nmacontrib"))
  cc <- contrib(fit, by = "study", interval = TRUE)
  rows <- list()

  for (net in names(cc)) {
    sub_re <- filter(rel_tbl, network == net)
    ref_map <- sub_re |>
      transmute(
        comparison = paste0(reference, ":", treatment),
        network, network_label, treatment, reference
      )

    rows[[net]] <- as_tibble(cc[[net]]) |>
      inner_join(ref_map, by = "comparison") |>
      mutate(
        source = if_else(source == "Putranto/2025/Indonesia", "Putranto/2024/Indonesia", source),
        is_prior = startsWith(source, "prior[")
      ) |>
      left_join(study_bias, by = c("source" = "study")) |>
      mutate(
        bias = if_else(is_prior, "Prior", as.character(bias)),
        pct_interval = if_else(
          upper < 0.0005,
          ".",
          sprintf("%.1f (%.1f, %.1f)", 100 * estimate, 100 * lower, 100 * upper)
        )
      ) |>
      select(
        network, network_label, treatment, reference, comparison,
        source, is_prior, bias, estimate, lower, upper, pct_interval
      )
    stopifnot(!anyNA(rows[[net]]$bias))
  }

  bind_rows(rows)
}

# CINeMA certainty-of-evidence ratings (Nikolakopoulou et al. 2020; MCID = 0.5 SMD).
# Within-study bias averages study RoB weighted by study contributions (excluding
# prior pseudo-observations, whose weights are renormalized over empirical studies).
# Correlated domain pairs (imprecision/heterogeneity, indirectness/incoherence,
# within-study/reporting bias) each contribute their maximum penalty to the downgrade sum.
summarise_cinema <- function(fit, rel_tbl, contrib_tbl, mcid = 0.5,
                             reporting_bias = "Some concerns",
                             indirectness = "Low risk",
                             incoherence = "No concerns") {
  rob_map <- c("low" = 0, "some concerns" = 1, "high" = 2)
  penalty_map <- c(
    "No concerns" = 0L, "Low risk" = 0L,
    "Some concerns" = 1L,
    "Major concerns" = 2L, "High risk" = 2L
  )

  grade_imprecision <- function(lo, hi) {
    case_when(
      lo > mcid | hi < -mcid ~ "No concerns",
      lo > 0 & hi > 0 ~ "No concerns",
      lo < 0 & hi < 0 ~ "No concerns",
      lo > -mcid & hi < mcid ~ "No concerns",
      lo < -mcid & hi > mcid ~ "Major concerns",
      TRUE ~ "Some concerns"
    )
  }

  grade_heterogeneity <- function(ci_lo, ci_hi, pi_lo, pi_hi) {
    ci_g <- grade_imprecision(ci_lo, ci_hi)
    pi_g <- grade_imprecision(pi_lo, pi_hi)
    case_when(
      ci_g == "No concerns" & pi_g == "Major concerns" ~ "Major concerns",
      (ci_g == "No concerns" & pi_g == "Some concerns") |
        (ci_g == "Some concerns" & pi_g == "Major concerns") ~ "Some concerns",
      TRUE ~ "No concerns"
    )
  }

  # Count direct studies per (network, treatment, reference)
  d_fit <- as_tibble(fit$data) |>
    mutate(
      network = as.character(network),
      trt = as.character(trt),
      ref = as.character(ref)
    )
  direct_pairs <- bind_rows(
    transmute(d_fit, network, treatment = trt, reference = ref, study),
    transmute(d_fit, network, treatment = ref, reference = trt, study)
  ) |>
    distinct(network, treatment, reference, study) |>
    count(network, treatment, reference, name = "n_study")

  # Contribution-weighted mean RoB per comparison (renormalized over empirical studies)
  wsb <- contrib_tbl |>
    filter(!is_prior) |>
    mutate(rob_score = unname(rob_map[bias])) |>
    group_by(network, treatment, reference) |>
    summarise(
      weighted_rob = sum(estimate * rob_score) / sum(estimate),
      .groups = "drop"
    ) |>
    mutate(
      within_study_bias = case_when(
        weighted_rob < 0.5 ~ "No concerns",
        weighted_rob < 1.5 ~ "Some concerns",
        TRUE ~ "Major concerns"
      )
    )
  stopifnot(!anyNA(wsb$weighted_rob))

  tbl <- rel_tbl |>
    left_join(direct_pairs, by = c("network", "treatment", "reference")) |>
    left_join(wsb, by = c("network", "treatment", "reference")) |>
    mutate(
      n_study = replace_na(n_study, 0L),
      evidence = if_else(n_study > 0L, "Mixed Estimates", "Indirect Estimates"),
      comparison = paste0(treatment, " vs. ", reference),
      reporting_bias = reporting_bias,
      indirectness = indirectness,
      imprecision = grade_imprecision(cri_low, cri_high),
      heterogeneity = grade_heterogeneity(cri_low, cri_high, pi_low, pi_high),
      incoherence = incoherence
    )

  p_wib <- unname(penalty_map[tbl$within_study_bias])
  p_rep <- unname(penalty_map[tbl$reporting_bias])
  p_ind <- unname(penalty_map[tbl$indirectness])
  p_imp <- unname(penalty_map[tbl$imprecision])
  p_het <- unname(penalty_map[tbl$heterogeneity])
  p_inc <- unname(penalty_map[tbl$incoherence])

  total_pen <- pmax(p_imp, p_het) + pmax(p_ind, p_inc) + pmax(p_wib, p_rep)
  domain_names <- c("Indirectness", "Incoherence", "Imprecision", "Heterogeneity",
                    "Within-study bias", "Reporting bias")
  pen_mat <- cbind(p_ind, p_inc, p_imp, p_het, p_wib, p_rep)
  reasons <- vapply(seq_len(nrow(tbl)), function(i) {
    if (total_pen[i] <= 0L) return("")
    paste(domain_names[pen_mat[i, ] > 0L], collapse = "; ")
  }, character(1))

  tbl |>
    mutate(
      overall_confidence = case_when(
        total_pen <= 0L ~ "High",
        total_pen == 1L ~ "Moderate",
        total_pen == 2L ~ "Low",
        TRUE ~ "Very low"
      ),
      reasons = reasons
    ) |>
    select(
      network, network_label, evidence, comparison, treatment, reference,
      n_study, estimate_cri, pi_95, weighted_rob,
      within_study_bias, reporting_bias, indirectness,
      imprecision, heterogeneity, incoherence,
      overall_confidence, reasons
    ) |>
    arrange(network_label, desc(n_study > 0L), treatment)
}

# Identify studies whose removal drops a treatment or disconnects a network
find_unique_evidence <- function(d1, studies) {
  n_comp <- function(d) {
    if (nrow(d) == 0) return(0L)
    igraph::components(
      igraph::graph_from_data_frame(data.frame(d$trt, d$ref), directed = FALSE)
    )$no
  }
  vapply(studies, function(st) {
    net_id <- d1$network[d1$study == st][1]
    net <- d1[d1$network == net_id, , drop = FALSE]
    rest <- net[net$study != st, , drop = FALSE]
    lost <- setdiff(c(as.character(net$trt), as.character(net$ref)),
                    c(as.character(rest$trt), as.character(rest$ref)))
    length(lost) > 0 || n_comp(rest) > n_comp(net)
  }, logical(1))
}

# Rubin's-rules LOO subset comparison paired across the 5 imputations
compare_loo_subset <- function(loos, keep) {
  norm_rn <- function(pw) {
    rn <- rownames(pw)
    rownames(pw) <- ifelse(rn == "Putranto/2025/Indonesia", "Putranto/2024/Indonesia", rn)
    pw
  }
  elpd <- lapply(loos, \(l) lapply(l$imputations$pointwise, \(pw) norm_rn(pw)[keep, "elpd_loo"]))
  totals <- vapply(elpd, \(m) mean(vapply(m, sum, numeric(1))), numeric(1))
  best <- elpd[[which.max(totals)]]
  out <- t(vapply(elpd, function(m) {
    d <- Map(`-`, m, best)
    est <- vapply(d, sum, numeric(1))
    se <- vapply(d, \(x) sqrt(length(x) * var(x)), numeric(1))
    c(
      elpd_total = mean(vapply(m, sum, numeric(1))),
      elpd_diff = mean(est),
      se_diff = sqrt(mean(se^2) + (1 + 1 / length(est)) * var(est))
    )
  }, numeric(3)))
  as_tibble(out[order(-out[, "elpd_diff"]), , drop = FALSE], rownames = "model")
}

# ---- 1. Descriptive tables (PRISMA, demographics, dose ranges, study table) ----
cli::cli_inform("Building descriptive tables")
d_primary <- vit$get_vitamin_data(
  outcome = NA_character_, simple_analysis = TRUE, include_full_bias = TRUE, imputed_data = TRUE
)[[1]]
d_all_elig <- vit$get_vitamin_data(
  outcome = NA_character_, simple_analysis = FALSE, include_full_bias = TRUE,
  additive_tx = TRUE, min_time = 4, max_time = Inf, imputed_data = TRUE
)[[1]]
d_dep <- vit$get_vitamin_data("depression", simple_analysis = TRUE, imputed_data = TRUE)[[1]]
d_anx <- vit$get_vitamin_data("anxiety", simple_analysis = TRUE, imputed_data = TRUE)[[1]]

n_primary <- n_distinct(d_primary$study)
n_low_bias <- n_distinct(d_primary$study[d_primary$bias == "low"])
n_included <- n_distinct(d_all_elig$study)

# Eligible trials that contribute no contrast to any network meta-analysis: not in
# the duration data (all durations, doses pooled; includes the primary trials) and
# without two different dose categories in the dose data (4-12 weeks)
d_duration <- bind_rows(
  vit$get_vitamin_data("depression", max_time = Inf, imputed_data = TRUE)[[1]],
  vit$get_vitamin_data("anxiety", max_time = Inf, imputed_data = TRUE)[[1]]
)
d_dose <- bind_rows(
  vit$get_vitamin_data("depression", simple_analysis = FALSE, imputed_data = TRUE)[[1]],
  vit$get_vitamin_data("anxiety", simple_analysis = FALSE, imputed_data = TRUE)[[1]]
) |>
  group_by(study, target) |>
  filter(n_distinct(tdd.cat) > 1) |>
  ungroup()

no_nma_studies <- d_all_elig |>
  filter(!study %in% c(d_duration$study, d_dose$study)) |>
  group_by(study) |>
  summarise(
    weeks = first(duration),
    doses_only = n_distinct(intervention) == 1,
    intervention = first(as.character(intervention))
  ) |>
  mutate(reason = case_when(
    doses_only & weeks > 12 ~ "doses only, over 12 weeks",
    doses_only ~ "doses only, same category",
    TRUE ~ "other"
  ))
n_no_nma <- nrow(no_nma_studies)
saveRDS(no_nma_studies, here(tbl_dir, "no_nma_studies.rds"))

# Counts from Covidence (screening, full text, extraction panels)
n_imported <- 3755L
n_duplicates <- 257L # 250 by Covidence + 7 manual
n_screened <- 3498L
n_exclude_screen <- 3182L
n_exclude_full_text <- 200L
n_extracted <- n_screened - n_exclude_screen - n_exclude_full_text
n_exclude_after_extract <- nrow(attr(d_all_elig, "dropped_studies"))
stopifnot(n_imported - n_duplicates == n_screened, n_extracted == 116L, n_extracted - n_exclude_after_extract == n_included)

prisma_counts <- list(
  N_initial_studies = n_imported,
  N_exclude = n_duplicates,
  N_screened = n_screened,
  N_exclude_screen = n_exclude_screen,
  N_full_text = n_screened - n_exclude_screen,
  N_exclude_full_text = n_exclude_full_text,
  N_extracted = n_extracted,
  N_included = n_included,
  N_main_analysis = n_primary,
  N_low_bias = n_low_bias,
  N_sensitivity_only = n_included - n_primary - n_no_nma,
  N_no_nma = n_no_nma,
  N_exclude_after_extract = n_exclude_after_extract
)
saveRDS(prisma_counts, here(tbl_dir, "prisma_counts.rds"))

# Deduplicate arm-level rows across outcomes (keeping one outcome per study,
# preferring depression) so multi-dose arms of the same nutrient are retained.
dedup_arms <- function(df) {
  df |>
    group_by(study) |>
    filter(
      target == if ("depression" %in% as.character(target)) "depression" else first(as.character(target))
    ) |>
    ungroup()
}

summarise_cohort <- function(df, label) {
  st <- distinct(df, study, .keep_all = TRUE)
  arms <- dedup_arms(df)
  tibble(
    cohort = label,
    n_studies = nrow(st),
    n_arms = nrow(arms),
    total_baseline_N = sum(arms$assigned.N, na.rm = TRUE),
    total_final_N = sum(arms$final.N, na.rm = TRUE),
    attrition_pct = round(100 * (1 - sum(arms$final.N, na.rm = TRUE) / sum(arms$assigned.N, na.rm = TRUE)), 1),
    year_min = min(st$year, na.rm = TRUE),
    year_max = max(st$year, na.rm = TRUE),
    duration_median_wk = median(st$duration, na.rm = TRUE),
    duration_min_wk = min(st$duration, na.rm = TRUE),
    duration_max_wk = max(st$duration, na.rm = TRUE),
    age_weighted_mean = round(weighted.mean(arms$age, arms$baseline.N, na.rm = TRUE), 2),
    male_weighted_pct = round(100 * weighted.mean(arms$male, arms$baseline.N, na.rm = TRUE), 1),
    n_low_bias = sum(st$bias == "low", na.rm = TRUE),
    n_some_concerns = sum(st$bias == "some concerns", na.rm = TRUE),
    n_high_bias = sum(st$bias == "high", na.rm = TRUE),
    n_countries = n_distinct(st$country, na.rm = TRUE)
  )
}

cohorts <- list(
  all_studies = d_primary,
  low_bias = filter(d_primary, bias == "low"),
  depression_all = d_dep,
  depression_low_bias = filter(d_dep, bias == "low"),
  anxiety_all = d_anx,
  anxiety_low_bias = filter(d_anx, bias == "low")
)
demo_rows <- list()
for (nm in names(cohorts)) {
  tbl <- summarise_cohort(cohorts[[nm]], nm)
  save_tbl(tbl, paste0("demographics_", nm))
  demo_rows[[nm]] <- tbl
}
save_tbl(bind_rows(demo_rows), "demographics_summary")

calc_dose_ranges <- function(df) {
  d_cols <- grep("^d\\.", names(df), value = TRUE)
  arms <- dedup_arms(df)
  res <- list()
  for (cl in d_cols) {
    vals <- suppressWarnings(as.numeric(arms[[cl]]))
    vals[vals == 0] <- NA_real_
    ok <- is.finite(vals)
    v <- sub("^d\\.", "", cl)
    vn <- if (v %in% c("B1", "B2", "B3", "B5", "B6", "B7", "B9", "B12", "C", "D")) paste("vitamin", v) else v
    res[[paste0("min_", cl)]] <- if (any(ok)) vit$convert_g_to_dose(vn, min(vals[ok])) else NA_character_
    res[[paste0("max_", cl)]] <- if (any(ok)) vit$convert_g_to_dose(vn, max(vals[ok])) else NA_character_
    res[[paste0("mean_", cl)]] <- if (any(ok)) {
      vit$convert_g_to_dose(vn, weighted.mean(vals[ok], arms$baseline.N[ok], na.rm = TRUE))
    } else {
      NA_character_
    }
  }
  as_tibble(res)
}
save_tbl(calc_dose_ranges(d_primary), "dose_ranges_all")
save_tbl(calc_dose_ranges(filter(d_primary, bias == "low")), "dose_ranges_low_bias")

build_study_table <- function(df) {
  arm_stats <- dedup_arms(df) |>
    group_by(study) |>
    summarise(
      `Enrolled N` = sum(assigned.N, na.rm = TRUE),
      `Mean Age` = round(weighted.mean(age, baseline.N, na.rm = TRUE), 1),
      `% Male` = round(100 * weighted.mean(male, baseline.N, na.rm = TRUE), 1),
      .groups = "drop"
    )
  df |>
    group_by(study) |>
    summarise(
      Year = first(year),
      Country = first(as.character(country)),
      Outcomes = paste(sort(unique(as.character(target))), collapse = ", "),
      Interventions = paste(sort(unique(as.character(intervention))), collapse = " vs "),
      `Duration (wk)` = first(duration),
      Deficiency = paste(unique(na.omit(as.character(vit.def.target[def_or_insuff == 1]))), collapse = ", "),
      `Overall RoB` = first(as.character(bias)),
      .groups = "drop"
    ) |>
    left_join(arm_stats, by = "study") |>
    mutate(Deficiency = if_else(Deficiency == "", "None", Deficiency)) |>
    select(
      Study = study, Year, Country, Outcomes, Interventions, `Duration (wk)`,
      `Enrolled N`, `Mean Age`, `% Male`, Deficiency, `Overall RoB`
    ) |>
    arrange(Study)
}
save_tbl(build_study_table(d_primary), "study_characteristics_primary")
save_tbl(build_study_table(d_all_elig), "study_characteristics_all")
save_tbl(build_study_table(filter(d_primary, bias == "low")), "study_characteristics_low_bias")

study_bias <- distinct(d_primary, study, bias)

# ---- 2. Primary and sensitivity NMA tables (depression and anxiety) ----
sens_labels <- c(
  primary = "Primary (all studies)",
  low_bias = "Low RoB only",
  some_and_low_bias = "Low + unclear RoB",
  bias_adjusted = "Bias-adjusted",
  gaussian = "Gaussian likelihood",
  no_gain_scores = "Endpoint scores only"
)

for (outcome in c("depression", "anxiety")) {
  cli::cli_inform("Building NMA tables: outcome = {outcome}")
  mod_dir <- here("outputs", "saved_models", outcome)

  # Primary model, ranks, league table, augmentation contrasts, UME, node-splitting, LOO
  fit_primary <- readRDS(here(mod_dir, "primary.rds"))
  prim <- summarise_nma_fit(fit_primary, outcome)
  save_tbl(prim$relative_effects, paste0(outcome, "_primary_relative_effects"))
  save_tbl(prim$heterogeneity, paste0(outcome, "_primary_heterogeneity"))
  save_tbl(summarise_augmentation(prim$re_mean, outcome), paste0(outcome, "_primary_augmentation"))

  rk <- summary(nma_ranks(fit_primary, better_direction = "lower", networks = "within"))
  refs <- nma_reference(fit_primary)
  rk <- mutate(rk, network_label = label_network(network, unname(refs[network]), outcome))
  save_tbl(rk, paste0(outcome, "_primary_ranks"))

  lt <- nma_league_table(fit_primary, networks = "within")
  saveRDS(lt, here(tbl_dir, paste0(outcome, "_primary_league_table.rds")))

  # Study/prior contribution matrices with 95% intervals and CINeMA ratings
  contrib_primary <- summarise_contributions(fit_primary, prim$relative_effects, outcome, study_bias)
  save_tbl(contrib_primary, paste0(outcome, "_primary_contributions"))
  save_tbl(
    summarise_cinema(fit_primary, prim$relative_effects, contrib_primary),
    paste0(outcome, "_primary_cinema")
  )

  ume <- readRDS(here(mod_dir, "primary_ume.rds"))
  save_tbl(summary(ume), paste0(outcome, "_primary_ume"))

  ns <- readRDS(here(mod_dir, "primary_nodesplit.rds"))
  save_tbl(summary(ns), paste0(outcome, "_primary_nodesplit"))

  loos <- list(
    primary_student_t = readRDS(here(mod_dir, "primary_loo.rds")),
    primary_ume = readRDS(here(mod_dir, "primary_ume_loo.rds")),
    primary_gaussian = readRDS(here(mod_dir, "gaussian_loo.rds"))
  )
  loo_all <- as_tibble(loo::loo_compare(loos)) |>
    mutate(outcome = outcome, subset = "all_studies", .before = 1)
  save_tbl(loo_all, paste0(outcome, "_loo_comparison"))

  studies <- rownames(loos$primary_student_t$pointwise)
  studies_norm <- ifelse(studies == "Putranto/2025/Indonesia", "Putranto/2024/Indonesia", studies)
  uniq_ev <- find_unique_evidence(fit_primary$data, studies_norm)
  loo_shared <- compare_loo_subset(loos, studies_norm[!uniq_ev]) |>
    mutate(
      outcome = outcome,
      subset = "shared_evidence_only",
      n_studies = sum(!uniq_ev),
      .before = 1
    )
  save_tbl(loo_shared, paste0(outcome, "_loo_comparison_shared_evidence"))

  # Multi-network sensitivity fits (and collect rows for cross-analysis comparison tables)
  cli::cli_inform("Building sensitivity tables: outcome = {outcome}")
  cmp_rel <- list(primary = mutate(prim$relative_effects, analysis = "primary", analysis_label = sens_labels[["primary"]]))
  cmp_tau <- list(primary = mutate(prim$heterogeneity, analysis = "primary", analysis_label = sens_labels[["primary"]]))
  cmp_rel_draws <- list(primary = mutate(prim$rel_draws, analysis = "primary", analysis_label = sens_labels[["primary"]]))
  cmp_tau_draws <- list(primary = mutate(prim$tau_draws, analysis = "primary", analysis_label = sens_labels[["primary"]]))

  for (name in c("low_bias", "some_and_low_bias", "bias_adjusted", "gaussian", "no_gain_scores", "duration_cat")) {
    fit <- readRDS(here(mod_dir, paste0(name, ".rds")))
    res <- summarise_nma_fit(fit, outcome)
    save_tbl(res$relative_effects, paste0(outcome, "_", name, "_relative_effects"))
    save_tbl(res$heterogeneity, paste0(outcome, "_", name, "_heterogeneity"))

    if (name %in% names(sens_labels)) {
      cmp_rel[[name]] <- mutate(res$relative_effects, analysis = name, analysis_label = sens_labels[[name]])
      cmp_tau[[name]] <- mutate(res$heterogeneity, analysis = name, analysis_label = sens_labels[[name]])
      cmp_rel_draws[[name]] <- mutate(res$rel_draws, analysis = name, analysis_label = sens_labels[[name]])
      cmp_tau_draws[[name]] <- mutate(res$tau_draws, analysis = name, analysis_label = sens_labels[[name]])
    }
    if (name == "low_bias") {
      contrib_low <- summarise_contributions(fit, res$relative_effects, outcome, study_bias)
      save_tbl(contrib_low, paste0(outcome, "_low_bias_contributions"))
      save_tbl(
        summarise_cinema(fit, res$relative_effects, contrib_low),
        paste0(outcome, "_low_bias_cinema")
      )
    }
    if (name == "bias_adjusted") {
      save_tbl(summarise_modifier_levels(fit, "bias", outcome), paste0(outcome, "_bias_adjusted_by_level"))
    }
    if (name == "duration_cat") {
      save_tbl(summarise_modifier_levels(fit, "time_cat", outcome), paste0(outcome, "_duration_cat_by_level"))
    }
  }

  save_tbl(bind_rows(cmp_rel), paste0(outcome, "_sensitivity_comparison"))
  save_tbl(bind_rows(cmp_tau), paste0(outcome, "_heterogeneity_comparison"))
  saveRDS(bind_rows(cmp_rel_draws), here(tbl_dir, paste0(outcome, "_sensitivity_comparison_draws.rds")))
  saveRDS(bind_rows(cmp_tau_draws), here(tbl_dir, paste0(outcome, "_heterogeneity_comparison_draws.rds")))
}

# Dose models: depression is one connected network; anxiety splits into two.
cli::cli_inform("Building dose model tables")
fit_dose_dep <- readRDS(here("outputs", "saved_models", "depression", "dose.rds"))
re_dose_dep <- nma_relative_effects(fit_dose_dep, type = "mean")
re_dose_dep_pred <- nma_relative_effects(fit_dose_dep, type = "predictive")
dose_dep_rel <- summary(re_dose_dep) |>
  mutate(pr_benefit = as.numeric(Pr(re_dose_dep$draws < 0))) |>
  select(treatment, reference, mean, median, sd, cri_low = q2.5, cri_high = q97.5, pr_benefit) |>
  left_join(
    select(summary(re_dose_dep_pred), treatment, reference, pi_low = q2.5, pi_high = q97.5),
    by = c("treatment", "reference")
  ) |>
  mutate(
    network = "all",
    network_label = "All studies",
    estimate_cri = fmt_cri(mean, cri_low, cri_high),
    pi_95 = fmt_ci(pi_low, pi_high),
    .before = 1
  )
dose_dep_rel <- mutate(dose_dep_rel, across(c(treatment, reference), \(x) gsub(" \\(N/A\\)", "", x)))
save_tbl(dose_dep_rel, "depression_dose_relative_effects")

dose_dep_tau <- summarise_draws(
  nma_heterogeneity(fit_dose_dep), "mean", "median", "sd",
  ~ quantile2(.x, probs = c(0.025, 0.975))
) |>
  transmute(
    network = "all", network_label = "All studies",
    tau_mean = mean, tau_median = median, tau_sd = sd,
    tau_low = q2.5, tau_high = q97.5,
    tau_summary = fmt_cri(median, q2.5, q97.5)
  )
save_tbl(dose_dep_tau, "depression_dose_heterogeneity")

fit_dose_anx <- readRDS(here("outputs", "saved_models", "anxiety", "dose.rds"))
dose_anx <- summarise_nma_fit(fit_dose_anx, "anxiety")
dose_anx$relative_effects <- mutate(dose_anx$relative_effects, across(c(treatment, reference), \(x) gsub(" \\(N/A\\)", "", x)))
save_tbl(dose_anx$relative_effects, "anxiety_dose_relative_effects")
save_tbl(dose_anx$heterogeneity, "anxiety_dose_heterogeneity")

# ---- 3. Secondary analysis tables ----
sec_dir <- here("outputs", "saved_models", "secondary")

# Adverse events (odds ratios)
cli::cli_inform("Building adverse events tables")
for (stem in c("adverse_events", "adverse_events_low_bias")) {
  fit <- readRDS(here(sec_dir, paste0(stem, ".rds")))
  or_tbl <- summary(nma_relative_effects(fit, type = "mean", exponentiate = TRUE, networks = "within")) |>
    mutate(or_cri = fmt_cri(median, q2.5, q97.5))
  save_tbl(or_tbl, stem)
}

# Vitamin levels (mean differences in converted clinical units)
cli::cli_inform("Building vitamin level tables")
for (stem in c("vitamin_levels", "vitamin_levels_low_bias")) {
  fits <- readRDS(here(sec_dir, paste0(stem, ".rds")))
  rows <- list()
  for (nutrient in names(fits)) {
    f <- fits[[nutrient]]$fit
    unit <- fits[[nutrient]]$unit
    s <- summary(nma_relative_effects(f, type = "mean", networks = "within"))
    rows[[nutrient]] <- s |>
      mutate(
        nutrient = nutrient,
        unit = unit,
        n_studies = n_distinct(f$data$study),
        model = if (length(f$ranef) > 0 && nrow(f$ranef) > 0) "RE" else "FE",
        md_cri = fmt_cri(mean, q2.5, q97.5)
      ) |>
      select(nutrient, unit, n_studies, model, treatment, reference,
             mean, median, sd, cri_low = q2.5, cri_high = q97.5, md_cri)
  }
  save_tbl(bind_rows(rows), stem)
}

# Bias meta-regressions, one per outcome (confounders + country effects)
cli::cli_inform("Building bias meta-regression tables")
summ_country <- function(mat, fit, outcome, label) {
  s <- summarise_draws(
    rvar(mat, nchains = nchains(fit)),
    "mean", "median", "sd", ~ quantile2(.x, probs = c(0.025, 0.17, 0.83, 0.975))
  )
  tibble(
    country = colnames(mat),
    outcome = outcome,
    variable = label,
    mean = s$mean, median = s$median, sd = s$sd,
    q2.5 = s$q2.5, q17 = s$q17, q83 = s$q83, q97.5 = s$q97.5,
    estimate_cri = fmt_cri(s$mean, s$q2.5, s$q97.5)
  )
}
mr_conf_list <- list()
country_list <- list()
for (outcome in c("depression", "anxiety")) {
  fit <- readRDS(here(sec_dir, paste0("bias_meta_regression_", outcome, ".rds")))
  all_b <- grep("^b_", variables(fit), value = TRUE)
  conf_vars <- all_b[!grepl("nma_trt", all_b)]
  mr_conf_list[[outcome]] <- summarise_draws(
    as_draws_rvars(fit, variable = conf_vars),
    "mean", "median", "sd", ~ quantile2(.x, probs = c(0.025, 0.975))
  ) |>
    mutate(
      outcome = outcome,
      parameter = sub("^b_", "", variable),
      estimate_cri = fmt_cri(mean, q2.5, q97.5),
      .before = 1
    ) |>
    select(outcome, parameter, mean, median, sd, cri_low = q2.5, cri_high = q97.5, estimate_cri)

  # Country random intercepts and total SE slopes (rescaled from standardized s_se to raw SE)
  re_country <- ranef(fit, summary = FALSE)$country
  b_se <- as_draws_matrix(fit, variable = "b_s_se")[, 1]
  sd_se <- sd(fit$data$se)
  int_mat <- re_country[, , "Intercept", drop = TRUE]
  se_mat <- sweep(re_country[, , "s_se", drop = TRUE], 1, b_se, FUN = "+") / sd_se
  country_list[[outcome]] <- bind_rows(
    summ_country(int_mat, fit, outcome, "Intercept"),
    summ_country(se_mat, fit, outcome, "S.E. Coefficient")
  )
}
save_tbl(bind_rows(mr_conf_list), "bias_meta_regression_confounders")
save_tbl(bind_rows(country_list), "bias_meta_regression_country")

# Bias by publication year (8 categorical regressions: coefficients + marginalized predictions)
cli::cli_inform("Building bias by publication year tables")
bias_year_fits <- readRDS(here(sec_dir, "bias_by_year.rds"))

bdat1 <- vit$get_vitamin_data(
  outcome = NA_character_, include_full_bias = TRUE, imputed_data = TRUE
)[[1]] |>
  group_by(study) |>
  mutate(study_age = mean(imp_age), study_male = mean(imp_male)) |>
  distinct(study, .keep_all = TRUE) |>
  ungroup() |>
  mutate(
    def = def_or_insuff,
    year_z = as.numeric(scale(year)),
    age_z = as.numeric(scale(study_age)),
    male_z = as.numeric(scale(study_male))
  )

y_mean <- mean(bdat1$year)
y_sd <- sd(bdat1$year)
year_seq <- seq(min(bdat1$year), max(bdat1$year), by = 1)
pred_grid <- bind_rows(lapply(year_seq, function(yr) {
  bdat1 |>
    select(age_z, male_z, depressed, def, anxiety) |>
    mutate(year = yr, year_z = (yr - y_mean) / y_sd)
}))

coef_list <- list()
pred_list <- list()
for (b in names(bias_year_fits)) {
  fit_b <- bias_year_fits[[b]]
  beta_vars <- grep("^b_", variables(fit_b), value = TRUE)
  coef_list[[b]] <- summarise_draws(
    as_draws_rvars(fit_b, variable = beta_vars),
    "median", "sd", ~ quantile2(.x, probs = c(0.025, 0.975))
  ) |>
    transmute(
      bias_domain = b,
      term = variable,
      estimate = median,
      std_error = sd,
      cri_low = q2.5,
      cri_high = q97.5,
      estimate_cri = fmt_cri(median, q2.5, q97.5)
    )

  # Marginalize predicted category probabilities across the empirical study distribution
  set.seed(1)
  ep <- posterior_epred(fit_b, newdata = pred_grid, ndraws = 2000)
  d_ep <- dim(ep)
  cat_names <- dimnames(ep)[[3]]
  n_st <- nrow(bdat1)
  n_yr <- length(year_seq)
  dim(ep) <- c(d_ep[1], n_st, n_yr, d_ep[3])
  ep_avg <- apply(ep, c(1, 3, 4), mean)

  pred_list[[b]] <- expand.grid(
    year = year_seq,
    category = cat_names,
    stringsAsFactors = FALSE
  ) |>
    mutate(
      median = as.vector(apply(ep_avg, c(2, 3), median)),
      low_ci = as.vector(apply(ep_avg, c(2, 3), quantile, probs = 0.025)),
      high_ci = as.vector(apply(ep_avg, c(2, 3), quantile, probs = 0.975)),
      bias_domain = b
    )
}
save_tbl(bind_rows(coef_list), "bias_by_year_coefs")

bias_preds <- bind_rows(pred_list) |>
  mutate(category = if_else(category == "some concerns", "unclear", category))
saveRDS(bias_preds, here(tbl_dir, "bias_by_year_preds.rds"))
