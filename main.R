# Master pipeline runner for the vitamin_meta brmsnma analysis pipeline.
#
# Main inputs:  CLI flags or `run_pipeline()` arguments controlling:
#   - `mode`:          "full" (manuscript defaults) or "smoke" (fast check, outputs/smoke/)
#   - `analyses`:      "all" or subset of available analysis names (see AVAILABLE_ANALYSES)
#   - `outcomes`:      c("depression", "anxiety")
#   - `run_models`:    TRUE to fit & extract; FALSE to regenerate figures/tables from saved extracts
#   - `keep_fits`:     TRUE to cache full fits outside Google Drive (~/Library/Caches/vitamin_meta)
#   - `restore_renv`:  TRUE to run renv::restore() before executing (opt-in)
#   - `render_quarto`: TRUE to render outputs/documents via Quarto (enabled in Section 4)
# Main outputs: saved extracts under `outputs[/smoke]/summaries/`, figures under
#               `outputs[/smoke]/figures_brmsnma/`, tables under `outputs[/smoke]/tables_brmsnma/`,
#               and run log in `job_output.txt`.
#
# Examples:
#   Rscript main.R --mode=smoke --analyses=primary,combined --run-models=FALSE
#   Rscript main.R --mode=full --analyses=primary,low_bias,gaussian --keep-fits=TRUE
#   source("main.R"); run_pipeline(mode = "full", run_models = FALSE)

AVAILABLE_ANALYSES <- c(
  "primary",
  "low_bias",
  "some_and_low_bias",
  "bias_adjusted",
  "gaussian",
  "duration_cat",
  "dose",
  "no_gain_scores",
  "no_iran",
  "adverse_events",
  "vitamin_levels",
  "bias_meta_regression",
  "bias_by_year",
  "combined"
)

# Run a pipeline unit inside an isolated environment so options / future plans
# do not leak across analyses (no `rm(list = ls())` needed).
run_isolated <- function(expr_fn) {
  old_opts <- options()
  old_plan <- future::plan()
  on.exit({
    future::plan(old_plan)
    options(brms.backend = old_opts$brms.backend)
  }, add = TRUE)

  env <- new.env(parent = environment(expr_fn))
  environment(expr_fn) <- env
  expr_fn()
}

run_pipeline <- function(
  mode = c("full", "smoke"),
  analyses = "all",
  outcomes = c("depression", "anxiety"),
  run_models = TRUE,
  keep_fits = FALSE,
  restore_renv = FALSE,
  render_quarto = FALSE,
  log_file = here::here("job_output.txt")
) {
  mode <- match.arg(mode)

  if (isTRUE(restore_renv)) {
    renv::restore(prompt = FALSE)
  }

  suppressPackageStartupMessages({
    library(here)
    library(dplyr)
    library(rlang)
    library(cli)
    library(brms)
    library(brmsnma)
    library(future)
  })

  if (identical(analyses, "all")) {
    selected <- AVAILABLE_ANALYSES
  } else {
    unknown <- setdiff(analyses, AVAILABLE_ANALYSES)
    if (length(unknown) > 0L) {
      stop(
        "Unknown analysis name(s): ", paste(unknown, collapse = ", "),
        "\nAvailable: ", paste(AVAILABLE_ANALYSES, collapse = ", ")
      )
    }
    selected <- analyses
  }

  # Logging matching legacy main.R (with clean teardown on exit)
  if (!is.null(log_file)) {
    rlang::global_entrace(enable = TRUE, class = c("error", "warning", "message"))
    log_con <- file(log_file, open = "wt")
    sink(log_con, split = TRUE)
    sink(log_con, type = "message")
    on.exit({
      tryCatch(print(rlang::last_warnings()), error = function(e) NULL)
      tryCatch(print(rlang::last_error()), error = function(e) NULL)
      sink(type = "message")
      sink()
      close(log_con)
    }, add = TRUE)
  }

  source(here::here("R", "config.R"), local = TRUE)
  config <- pipeline_config(
    mode = mode,
    keep_fits = keep_fits,
    run_models = run_models
  )

  cli::cli_h1("vitamin_meta pipeline (mode = {mode}, run_models = {run_models})")
  cli::cli_inform("Selected analyses: {paste(selected, collapse = ', ')}")
  cli::cli_inform("Outcomes: {paste(outcomes, collapse = ', ')}")

  results <- list()

  # 1. Primary (all-studies) analysis
  if ("primary" %in% selected) {
    for (out in outcomes) {
      results[[paste0("primary_", out)]] <- run_isolated(function() {
        source(here::here("R", "run_analysis.R"), local = TRUE)
        source(here::here("R", "analyses", "primary.R"), local = TRUE)
        run_analysis(primary_spec(out, config = config), config)
      })
    }
  }

  # 2. Sensitivity analyses (per outcome)
  sens_names <- intersect(
    selected,
    c(
      "low_bias", "some_and_low_bias", "bias_adjusted",
      "gaussian", "duration_cat", "dose", "no_gain_scores", "no_iran"
    )
  )
  if (length(sens_names) > 0L) {
    for (out in outcomes) {
      for (sn in sens_names) {
        results[[paste0(sn, "_", out)]] <- run_isolated(function() {
          source(here::here("R", "run_analysis.R"), local = TRUE)
          source(here::here("R", "analyses", "sensitivity.R"), local = TRUE)
          sp <- sensitivity_specs(out, config = config)[[sn]]
          run_analysis(sp, config)
        })
      }
    }
  }

  # 3. Other analyses
  if ("adverse_events" %in% selected) {
    for (sub in c("all", "low_bias")) {
      results[[paste0("adverse_events_", sub)]] <- run_isolated(function() {
        source(here::here("R", "analyses", "other.R"), local = TRUE)
        run_adverse_events(subset = sub, config = config)
      })
    }
  }

  if ("vitamin_levels" %in% selected) {
    for (sub in c("all", "low_bias")) {
      results[[paste0("vitamin_levels_", sub)]] <- run_isolated(function() {
        source(here::here("R", "analyses", "other.R"), local = TRUE)
        run_vitamin_levels(subset = sub, config = config)
      })
    }
  }

  if ("bias_meta_regression" %in% selected) {
    for (out in outcomes) {
      results[[paste0("bias_meta_regression_", out)]] <- run_isolated(function() {
        source(here::here("R", "analyses", "other.R"), local = TRUE)
        run_bias_meta_regression(outcome = out, config = config)
      })
    }
  }

  if ("bias_by_year" %in% selected) {
    results$bias_by_year <- run_isolated(function() {
      source(here::here("R", "analyses", "other.R"), local = TRUE)
      run_bias_by_year(config = config)
    })
  }

  # 4. Combined cross-analysis & descriptive outputs
  if ("combined" %in% selected) {
    results$combined <- run_isolated(function() {
      source(here::here("R", "combined.R"), local = TRUE)
      run_combined(config = config, outcomes = outcomes)
    })
  }

  # 5. Quarto rendering (Section 4)
  if (isTRUE(render_quarto)) {
    cli::cli_h2("Rendering Quarto documents")
    quarto::quarto_render(
      input = here::here("outputs", "documents"),
      output_format = "all"
    )
  }

  cli::cli_alert_success("Pipeline finished cleanly.")
  invisible(results)
}

# Parse simple `--key=value` CLI arguments when invoked via `Rscript main.R`.
parse_cli_args <- function(args) {
  out <- list(
    mode = "full",
    analyses = "all",
    outcomes = c("depression", "anxiety"),
    run_models = TRUE,
    keep_fits = FALSE,
    restore_renv = FALSE,
    render_quarto = FALSE
  )
  as_flag <- function(v) tolower(v) %in% c("true", "t", "1", "yes")
  for (a in args) {
    if (!startsWith(a, "--") || !grepl("=", a, fixed = TRUE)) next
    parts <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1L]]
    key <- gsub("-", "_", parts[1L], fixed = TRUE)
    val <- parts[2L]
    if (key == "mode") out$mode <- val
    if (key == "analyses") out$analyses <- strsplit(val, ",", fixed = TRUE)[[1L]]
    if (key == "outcomes") out$outcomes <- strsplit(val, ",", fixed = TRUE)[[1L]]
    if (key == "run_models") out$run_models <- as_flag(val)
    if (key == "keep_fits") out$keep_fits <- as_flag(val)
    if (key == "restore_renv") out$restore_renv <- as_flag(val)
    if (key == "render_quarto") out$render_quarto <- as_flag(val)
  }
  out
}

if (sys.nframe() == 0L) {
  cli_opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))
  do.call(run_pipeline, cli_opts)
}
