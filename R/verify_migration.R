# Migration verification checks for the brmsnma refactor.
#
# Main inputs:  `R/data_prep.R`, legacy `vit$prep_brms_nma()`, and (for posterior
#               equivalence) saved legacy fits vs new brmsnma fits/extracts.
# Main outputs: structured pass/fail diagnostic summaries for:
#   (a) pre-sampling data, network, reference, and multi-arm covariance checks;
#   (b) posterior treatment-effect and heterogeneity equivalence checks.

# Build study-level K_s x K_s sampling covariance matrix from contrast rows.
study_cov_matrix <- function(se, off_diag_var) {
  k <- length(se)
  V <- diag(se^2, nrow = k, ncol = k)
  if (k > 1L) {
    V[row(V) != col(V)] <- off_diag_var[1L]
  }
  V
}

# (a) Pre-sampling check: verify R/data_prep.R reproduces vit$prep_brms_nma()
# study IDs, treatment nodes, connected networks, references, effect direction,
# and exact multi-arm sampling covariance matrices across all imputations.
verify_data_and_covariance <- function(
  outcome = c("depression", "anxiety"),
  study_filter = NULL,
  tol = 1e-12
) {
  outcome <- match.arg(outcome)
  outcome_label <- switch(outcome, depression = "depressed", anxiety = "anxiety")

  source(here::here("R", "data_prep.R"), local = TRUE)
  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)

  new_prep <- prep_nma_data(
    outcome = outcome,
    by = c("def_target", "dis"),
    study_filter = study_filter,
    quiet = TRUE
  )

  raw_legacy <- suppressMessages(
    vit$get_vitamin_data(outcome = outcome, imputed_data = TRUE)
  ) |>
    lapply(function(d) {
      d <- d |>
        dplyr::mutate(
          def_target = ifelse(
            def_or_insuff == 1,
            as.character(vit.def.target),
            "none"
          ),
          dis = .data[[outcome_label]]
        )
      if (!is.null(study_filter)) d <- study_filter(d)
      d
    })

  old_preps <- lapply(raw_legacy, function(d) {
    suppressWarnings(suppressMessages(
      vit$prep_brms_nma(
        data = d,
        family = "student-t",
        confounders = confounders ~ 0,
        main = main ~ 0 + .trt,
        by = c("def_target", "dis"),
        tau_form = tau ~ 1 + (1 | .network)
      )
    ))
  })
  old_prep <- list(
    data = lapply(old_preps, `[[`, "data"),
    network_refs = old_preps[[1]]$network_refs
  )

  # 1. Check imputation count
  stopifnot(length(new_prep$data) == length(old_prep$data))

  # 2. Check node -> reference mapping (network partitions & references)
  old_nr <- old_prep$network_refs |>
    dplyr::mutate(
      treatment = as.character(treatment),
      reference = as.character(reference)
    ) |>
    dplyr::arrange(treatment)
  new_nr <- new_prep$network_refs |>
    dplyr::transmute(
      treatment = as.character(.node),
      reference = as.character(reference_node),
      network_id = as.integer(.network_id)
    ) |>
    dplyr::arrange(treatment)

  if (!identical(old_nr$treatment, new_nr$treatment)) {
    stop("Treatment node sets differ for outcome: ", outcome)
  }
  if (!identical(old_nr$reference, new_nr$reference)) {
    diff_rows <- old_nr$reference != new_nr$reference
    stop(
      "Per-network reference treatments differ for outcome ", outcome, ":\n",
      paste(
        sprintf(
          "  %s: legacy=%s vs new=%s",
          old_nr$treatment[diff_rows],
          old_nr$reference[diff_rows],
          new_nr$reference[diff_rows]
        ),
        collapse = "\n"
      )
    )
  }

  # Verify identical connected-component partition (bijection of network IDs)
  old_parts <- split(old_nr$treatment, old_nr$network)
  new_parts <- split(new_nr$treatment, new_nr$network_id)
  old_sig <- sort(vapply(old_parts, paste, "", collapse = "|"))
  new_sig <- sort(vapply(new_parts, paste, "", collapse = "|"))
  if (!identical(old_sig, new_sig)) {
    stop("Connected network partitions differ for outcome: ", outcome)
  }

  # 3. Check per-imputation contrast rows and multi-arm covariance matrices
  max_y_diff <- 0
  max_se_diff <- 0
  max_cov_diff <- 0
  n_multiarm_checked <- 0L
  cov_checks <- list()

  for (k in seq_along(new_prep$data)) {
    d_new <- new_prep$data[[k]] |>
      dplyr::arrange(.study, .node)
    d_old <- old_prep$data[[k]] |>
      dplyr::mutate(
        .study = as.character(.study),
        .node = as.character(.trt)
      ) |>
      dplyr::arrange(.study, .node)

    if (!identical(d_new$.study, d_old$.study) || !identical(d_new$.node, d_old$.node)) {
      stop("Study/treatment contrast rows differ in imputation ", k, " for ", outcome)
    }

    max_y_diff <- max(max_y_diff, max(abs(d_new$y - d_old$y)))
    max_se_diff <- max(max_se_diff, max(abs(d_new$.se - d_old$.se)))

    # Check exact study-level covariance matrix V_s for every study
    studies <- unique(d_new$.study)
    for (s in studies) {
      idx <- which(d_new$.study == s)
      V_new <- study_cov_matrix(d_new$.se[idx], d_new$.ref_se[idx]^2)
      V_old <- study_cov_matrix(d_old$.se[idx], d_old$.cov[idx])

      # Confirm Cholesky decomposition succeeds (positive definite)
      chol(V_new)

      # Confirm ref_se is constant within study (required by brmsnma Stan tdata)
      if (length(idx) > 1L && max(abs(diff(d_new$.ref_se[idx]))) > tol) {
        stop("Non-constant .ref_se within multi-arm study: ", s)
      }

      diff_s <- max(abs(V_new - V_old))
      max_cov_diff <- max(max_cov_diff, diff_s)

      if (length(idx) > 1L) {
        n_multiarm_checked <- n_multiarm_checked + 1L
        if (k == 1L) {
          cov_checks[[s]] <- tibble::tibble(
            study = s,
            n_contrasts = length(idx),
            ref_arm = unique(d_new$.ref[idx]),
            ref_se = unique(d_new$.ref_se[idx]),
            legacy_cov = unique(d_old$.cov[idx]),
            implied_cov = unique(d_new$.ref_se[idx])^2,
            max_mat_diff = diff_s
          )
        }
      }
    }
  }

  passed <- (max_y_diff <= tol) && (max_se_diff <= tol) && (max_cov_diff <= tol)
  if (!passed) {
    stop(sprintf(
      "Data/covariance verification failed for %s: max_y_diff=%.3e, max_se_diff=%.3e, max_cov_diff=%.3e",
      outcome, max_y_diff, max_se_diff, max_cov_diff
    ))
  }

  list(
    outcome = outcome,
    passed = passed,
    m = length(new_prep$data),
    n_studies = new_prep$n_studies,
    n_networks = nrow(new_prep$networks),
    n_nodes = nrow(new_nr),
    n_multiarm_study_imputations = n_multiarm_checked,
    max_y_diff = max_y_diff,
    max_se_diff = max_se_diff,
    max_cov_diff = max_cov_diff,
    networks = new_prep$networks,
    multiarm_summary_imp1 = dplyr::bind_rows(cov_checks)
  )
}

# (b) Posterior equivalence comparison: compare new brmsnma relative effects and
# heterogeneity against a legacy vitfit object, flagging differences exceeding
# `smd_tol` (default 0.02 SMD) or `mcse_mult` x combined MCMC SE (default 2).
compare_legacy_posterior <- function(
  new_rel,
  new_tau,
  legacy_fit,
  network_refs,
  smd_tol = 0.02,
  mcse_mult = 2.0
) {
  # Extract legacy main treatment effects directly from posterior draws
  # Legacy coefs are `b_main_.trt<cleaned_node>`
  box::use(vit = R / vit)

  rel_sum <- summary(new_rel)
  rel_mcse <- posterior::summarise_draws(new_rel$draws, mcse_mean = posterior::mcse_mean)
  rel_sum$new_mcse <- rel_mcse$mcse_mean

  # Map (network, treatment) -> legacy .node -> cleaned brms coef name
  node_map <- network_refs |>
    dplyr::transmute(
      network = as.character(network),
      treatment = as.character(treatment),
      .node = as.character(.node),
      legacy_coef = paste0("b_main_", vit$special_clean_names(paste0(".trt", .node)))
    )

  old_vars <- posterior::variables(legacy_fit)
  old_draws <- posterior::as_draws_rvars(
    legacy_fit,
    variable = intersect(node_map$legacy_coef, old_vars)
  )

  cmp <- rel_sum |>
    dplyr::mutate(
      network = as.character(network),
      treatment = as.character(treatment)
    ) |>
    dplyr::left_join(node_map, by = c("network", "treatment"))

  old_stats <- lapply(cmp$legacy_coef, function(v) {
    if (!is.na(v) && v %in% names(old_draws)) {
      s <- posterior::summarise_draws(
        old_draws[[v]],
        "mean",
        ~ posterior::quantile2(.x, probs = c(0.025, 0.975)),
        mcse_mean = posterior::mcse_mean
      )
      tibble::tibble(
        old_mean = s$mean,
        old_q2.5 = s[["q2.5"]],
        old_q97.5 = s[["q97.5"]],
        old_mcse = s$mcse_mean
      )
    } else {
      tibble::tibble(
        old_mean = NA_real_,
        old_q2.5 = NA_real_,
        old_q97.5 = NA_real_,
        old_mcse = NA_real_
      )
    }
  }) |>
    dplyr::bind_rows()

  effects_cmp <- dplyr::bind_cols(
    cmp |>
      dplyr::select("network", "treatment", "reference", ".node", "mean", "q2.5", "q97.5", "new_mcse"),
    old_stats
  ) |>
    dplyr::rename(new_mean = mean, new_q2.5 = q2.5, new_q97.5 = q97.5) |>
    dplyr::mutate(
      diff_mean = new_mean - old_mean,
      diff_q2.5 = new_q2.5 - old_q2.5,
      diff_q97.5 = new_q97.5 - old_q97.5,
      comb_mcse = sqrt(new_mcse^2 + old_mcse^2),
      z_mcse = abs(diff_mean) / pmax(comb_mcse, 1e-12),
      flagged = abs(diff_mean) > smd_tol & z_mcse > mcse_mult
    )

  # Compare tau (log-tau intercept + per-network tau)
  tau_new_sum <- posterior::summarise_draws(
    new_tau,
    "mean", "median",
    ~ posterior::quantile2(.x, probs = c(0.025, 0.975)),
    mcse_mean = posterior::mcse_mean
  ) |>
    dplyr::mutate(network = names(new_tau)) |>
    dplyr::select(
      "network",
      new_mean = "mean",
      new_median = "median",
      new_q2.5 = "q2.5",
      new_q97.5 = "q97.5",
      new_mcse = "mcse_mean"
    )

  # Legacy tau per network: exp(b_tau_Intercept + r_network__tau[k, Intercept])
  old_tau_int <- posterior::as_draws_rvars(legacy_fit, variable = "b_tau_Intercept")[[1L]]
  old_tau_sd <- posterior::as_draws_rvars(legacy_fit, variable = "sd_.network__tau_Intercept")[[1L]]
  old_r_names <- grep("^r_\\.network__tau\\[", old_vars, value = TRUE)
  old_r_mat <- posterior::as_draws_rvars(legacy_fit, variable = old_r_names)[["r_.network__tau"]]

  net_id_map <- network_refs |>
    dplyr::select("network", ".network_id") |>
    dplyr::distinct()

  old_tau_rows <- lapply(seq_len(nrow(net_id_map)), function(i) {
    k <- as.integer(net_id_map$.network_id[i])
    rv <- exp(old_tau_int + old_r_mat[k, "Intercept"])
    s <- posterior::summarise_draws(
      rv,
      "mean", "median",
      ~ posterior::quantile2(.x, probs = c(0.025, 0.975)),
      mcse_mean = posterior::mcse_mean
    )
    tibble::tibble(
      network = as.character(net_id_map$network[i]),
      old_mean = s$mean,
      old_median = s$median,
      old_q2.5 = s[["q2.5"]],
      old_q97.5 = s[["q97.5"]],
      old_mcse = s$mcse_mean
    )
  }) |>
    dplyr::bind_rows()

  tau_cmp <- tau_new_sum |>
    dplyr::left_join(old_tau_rows, by = "network") |>
    dplyr::mutate(
      diff_mean = new_mean - old_mean,
      diff_median = new_median - old_median,
      comb_mcse = sqrt(new_mcse^2 + old_mcse^2),
      flagged = abs(diff_median) > smd_tol & (abs(diff_mean) / pmax(comb_mcse, 1e-12)) > mcse_mult
    )

  # Hyperparameters of log(tau)
  new_log_mean <- attr(new_tau, "log_mean")
  new_log_sd <- attr(new_tau, "log_sd")[[1L]]
  hyper_cmp <- tibble::tibble(
    parameter = c("log_tau_intercept", "log_tau_sd"),
    new_mean = c(mean(new_log_mean), mean(new_log_sd)),
    old_mean = c(mean(old_tau_int), mean(old_tau_sd)),
    diff_mean = new_mean - old_mean
  )

  list(
    effects = effects_cmp,
    tau = tau_cmp,
    tau_hyper = hyper_cmp,
    n_effects_flagged = sum(effects_cmp$flagged, na.rm = TRUE),
    n_tau_flagged = sum(tau_cmp$flagged, na.rm = TRUE)
  )
}

# Reconstruct exact `.ref` from legacy `control` column and run a strictly
# matched-input / matched-likelihood brmsnma fit against `legacy_fit_path`.
# Note: legacy `vit.r` passes unscaled Cholesky `S_L` to `multi_student_t_cholesky_lpdf`
# with fixed `nu = 4.0` (marginal variance 2*V), whereas `brmsnma` scales by
# `sqrt((nu - 2) / nu)` so marginal variance equals V. Scaling `.se` and `.ref_se`
# by `sqrt(2)` with `prior(constant(4), class = "nu")` matches legacy `vit.r`
# mathematically to isolate any pipeline bugs from the parameterization change.
verify_legacy_equivalence <- function(
  legacy_fit_path = here::here("outputs", "saved_models", "depression", "model_depression_all_data.rds"),
  extracts_path = here::here("outputs", "summaries", "primary", "depression.rds"),
  iter = 2000L,
  warmup = 1000L,
  chains = 4L,
  workers = 6L,
  cores = 2L,
  seed = 994407320L
) {
  legacy_fit <- readRDS(legacy_fit_path)
  ext_new <- readRDS(extracts_path)

  clean_ctrl <- function(x) {
    x <- gsub("z[.]", "", as.character(x))
    x <- gsub(",", ", ", x)
    x <- gsub("aerobic_exercise", "aerobic exercise", x)
    gsub("SSRI_TCA", "SSRI/TCA", x)
  }

  d_old1 <- legacy_fit$prep$data[[1]] |> dplyr::arrange(as.character(.study), as.character(.trt))
  d_new1 <- ext_new$data[[1]] |> dplyr::arrange(.study, .node)
  old_ctrl1 <- clean_ctrl(d_old1$control)
  ref_diffs <- tibble::tibble(
    study = d_new1$.study,
    trt = d_new1$.trt,
    old_ref = old_ctrl1,
    new_ref = d_new1$.ref
  ) |>
    dplyr::filter(old_ref != new_ref)

  node_to_trt <- ext_new$network_refs |>
    dplyr::select(".node", ".trt" = "treatment", "network") |>
    dplyr::distinct()

  matched_data <- lapply(legacy_fit$prep$data, function(d_old) {
    d_old |>
      dplyr::mutate(
        .study = as.character(.study),
        .node = as.character(.trt),
        .ref = clean_ctrl(control),
        .se_matched = sqrt(2) * as.numeric(.se),
        .ref_se_matched = sqrt(2) * sqrt(as.numeric(.cov))
      ) |>
      dplyr::select(".study", ".node", ".ref", "y", ".se_matched", ".ref_se_matched") |>
      dplyr::left_join(node_to_trt, by = ".node") |>
      dplyr::mutate(network = factor(network, levels = levels(ext_new$data[[1]]$network)))
  })

  refs_call <- as.call(c(as.name("c"), as.list(ext_new$refs)))
  f_matched <- brmsnma::bf(
    eval(bquote(
      y | nma_contrast(.study, .se_matched, .ref_se_matched) ~
        nma_trt(.trt, .ref, by = network, network_ref = .(refs_call)) +
        (1 | nma_gr(.study))
    )),
    tau ~ 1 + (1 | network)
  )
  prior_matched <- brmsnma::prior(normal(0, 2.5), class = "b") +
    brmsnma::prior(student_t(5, -1.495, 1.080), class = "Intercept", dpar = "tau") +
    brmsnma::prior(normal(0, 0.5), class = "sd", dpar = "tau") +
    brmsnma::prior(constant(4), class = "nu")

  old_backend <- getOption("brms.backend")
  options(brms.backend = "cmdstanr")
  on.exit(options(brms.backend = old_backend), add = TRUE)

  old_plan <- future::plan()
  future::plan(future::multisession, workers = workers)
  on.exit(future::plan(old_plan), add = TRUE)

  fit_matched <- brmsnma::brm_nma_multiple(
    formula = f_matched,
    data = matched_data,
    family = brms::student(),
    prior = prior_matched,
    chains = chains,
    iter = iter,
    warmup = warmup,
    cores = cores,
    control = list(adapt_delta = 0.99, max_treedepth = 15L),
    seed = seed,
    refresh = 0L,
    silent = 2L
  )

  rel_m <- brmsnma::nma_relative_effects(fit_matched, type = "mean", networks = "within")
  tau_m <- brmsnma:::nma_heterogeneity(fit_matched)

  cmp <- compare_legacy_posterior(
    new_rel = rel_m,
    new_tau = tau_m,
    legacy_fit = legacy_fit,
    network_refs = ext_new$network_refs
  )

  list(
    ref_diffs_vs_oct30 = ref_diffs,
    comparison = cmp
  )
}

if (sys.nframe() == 0L) {
  for (out in c("depression", "anxiety")) {
    res <- verify_data_and_covariance(out)
    cat(sprintf(
      "\n[PASS] %s: m=%d, studies=%d, networks=%d, nodes=%d, multi-arm checks=%d (max diff: y=%.2e, se=%.2e, V=%.2e)\n",
      res$outcome, res$m, res$n_studies, res$n_networks, res$n_nodes,
      res$n_multiarm_study_imputations, res$max_y_diff, res$max_se_diff, res$max_cov_diff
    ))
    print(res$networks)
    cat("Multi-arm studies (imputation 1):\n")
    print(res$multiarm_summary_imp1)
  }
}
