# Data preparation boundary wrapping vit$get_vitamin_data().
#
# Main inputs:  outcome ("depression" or "anxiety"), optional study filter,
#               subgrouping columns `by`, and optional `vit$get_vitamin_data()` args.
# Main outputs: a list with:
#   - `data`:         list of contrast-level data frames (one per imputation),
#                     each with `.study`, `.trt`, `.ref`, `y`, `.se`, `.ref_se`,
#                     `.n`, `.ref_n`, `network`, `.network_id`, `.node`,
#                     `.ref_node`, plus study-level covariates.
#   - `network_refs`: tibble mapping each treatment node to its connected network
#                     and per-network reference treatment.
#   - `refs`:         named character vector `c(<network> = <reference>)` for
#                     `brmsnma::nma_trt(..., by = network, network_ref = ...)`.
#   - `outcome`, `outcome_label`, `by`, `m`, `n_studies`.

# Connected components of the study-treatment graph, deterministic ordering.
find_network_components <- function(study, treatment) {
  edges <- cbind(as.character(study), as.character(treatment))
  g <- igraph::graph_from_edgelist(edges, directed = FALSE)
  comp_all <- igraph::components(g)$membership
  trts <- unique(as.character(treatment))
  comp_all[trts]
}

# Build readable, unique labels for connected networks from their subgrouping
# columns (e.g. def_target, dis). If two disconnected components share the same
# subgroup values (such as placebo vs antidepressant subnetworks), disambiguate
# using each component's reference treatment.
make_network_labels <- function(comp_df, outcome_label, by) {
  format_dis <- function(val) {
    if (outcome_label == "depressed") {
      ifelse(as.character(val) == "1", "Depressed", "Non-depressed")
    } else {
      ifelse(as.character(val) == "1", "Anxious", "Non-anxious")
    }
  }

  format_def <- function(val) {
    v <- as.character(val)
    ifelse(v == "none", "No deficiency", paste0(tools::toTitleCase(v), " deficient"))
  }

  if (identical(by, c("def_target", "dis"))) {
    base_label <- paste0(
      format_def(comp_df$def_target),
      " | ",
      format_dis(comp_df$dis)
    )
  } else if (!is.null(by) && length(by) > 0L) {
    base_label <- apply(
      comp_df[, by, drop = FALSE],
      1L,
      function(row) paste(row, collapse = " | ")
    )
  } else {
    base_label <- paste0("Network ", comp_df$.network_id)
  }

  dup <- base_label %in% base_label[duplicated(base_label)]
  ifelse(
    dup,
    paste0(base_label, " (", comp_df$reference, ")"),
    base_label
  )
}

# Identify connected networks and choose one reference treatment per network.
# Matches vit$network_references() priority:
#   1. explicit `trt_ref` if present in the component,
#   2. "placebo" if present in the component,
#   3. treatment most frequently appearing as a study reference arm (`is.na(y)`).
resolve_network_refs <- function(arm_df, by, outcome_label, trt_ref = NULL) {
  trt_levels <- sort(unique(as.character(arm_df$.node)))
  # Place global placebo_none_0 first if present so network IDs match vit.r
  if (!is.null(trt_ref) && trt_ref[1] %in% trt_levels) {
    trt_levels <- c(trt_ref[1], setdiff(trt_levels, trt_ref[1]))
  } else {
    placebo_global <- grep("^placebo($|_)", trt_levels, ignore.case = TRUE, value = TRUE)
    if ("placebo_none_0" %in% trt_levels) {
      trt_levels <- c("placebo_none_0", setdiff(trt_levels, "placebo_none_0"))
    } else if (length(placebo_global) > 0L) {
      trt_levels <- c(placebo_global[1], setdiff(trt_levels, placebo_global[1]))
    }
  }

  raw_comp <- find_network_components(arm_df$study, arm_df$.node)[trt_levels]
  net_id <- match(raw_comp, unique(raw_comp))

  ref_arms <- as.character(arm_df$.node[is.na(arm_df$y)])

  node_to_base <- stats::setNames(arm_df$.base_trt, arm_df$.node)
  node_to_meta <- arm_df |>
    dplyr::select(".node", dplyr::all_of(by)) |>
    dplyr::distinct()

  comp_ids <- seq_len(max(net_id))
  comp_rows <- lapply(comp_ids, function(k) {
    cand_nodes <- trt_levels[net_id == k]
    cand_base <- unname(node_to_base[cand_nodes])

    ref_node <- if (k == 1L && !is.null(trt_ref) && trt_ref[1] %in% cand_nodes) {
      trt_ref[1]
    } else if (any(trt_ref %in% cand_nodes)) {
      intersect(trt_ref, cand_nodes)[1]
    } else if (any(grepl("^placebo($|[[:space:]]|\\()", cand_base, ignore.case = TRUE))) {
      cand_nodes[which(grepl("^placebo($|[[:space:]]|\\()", cand_base, ignore.case = TRUE))[1]]
    } else {
      counts <- table(factor(ref_arms, levels = cand_nodes))
      names(counts)[which.max(counts)]
    }

    meta_k <- node_to_meta[node_to_meta$.node %in% cand_nodes, , drop = FALSE]
    meta_summary <- lapply(by, function(col) {
      vals <- unique(as.character(meta_k[[col]]))
      if (length(vals) != 1L) {
        stop(sprintf(
          "Connected network %d spans multiple values of `%s`: %s",
          k, col, paste(vals, collapse = ", ")
        ))
      }
      vals
    })
    names(meta_summary) <- by

    tibble::as_tibble(c(
      list(
        .network_id = k,
        reference_node = ref_node,
        reference = unname(node_to_base[ref_node])
      ),
      meta_summary
    ))
  })

  comp_tbl <- dplyr::bind_rows(comp_rows)
  comp_tbl$network <- make_network_labels(comp_tbl, outcome_label, by)

  if (anyDuplicated(comp_tbl$network)) {
    stop("Duplicate network labels generated: ", paste(comp_tbl$network, collapse = ", "))
  }

  node_tbl <- tibble::tibble(
    .node = trt_levels,
    treatment = unname(node_to_base[trt_levels]),
    .network_id = net_id
  ) |>
    dplyr::left_join(comp_tbl, by = ".network_id")

  list(
    node_tbl = node_tbl,
    comp_tbl = comp_tbl,
    refs = stats::setNames(comp_tbl$reference, comp_tbl$network),
    refs_node = stats::setNames(comp_tbl$reference_node, as.character(comp_tbl$.network_id))
  )
}

# Convert one arm-format imputation dataset (from vit$get_vitamin_data()) into
# contrast-level rows for brmsnma::nma_contrast().
prep_one_imputation <- function(
  raw_df,
  outcome_label,
  by = c("def_target", "dis"),
  study_filter = NULL,
  trt_ref = NULL,
  trt_col = "intervention",
  class_col = NULL,
  drop_same_trt_ref = FALSE
) {
  d <- raw_df |>
    dplyr::mutate(
      def_target = ifelse(
        def_or_insuff == 1,
        as.character(vit.def.target),
        "none"
      ),
      dis = .data[[outcome_label]]
    )

  if (!is.null(study_filter)) {
    d <- study_filter(d)
  }

  d <- d |>
    dplyr::mutate(
      .base_trt = as.character(.data[[trt_col]]),
      .base_class = if (!is.null(class_col)) as.character(.data[[class_col]]) else NA_character_
    )

  if (isTRUE(drop_same_trt_ref)) {
    # Drop contrast rows whose treatment label equals their study's reference arm
    # (e.g. two doses in the same tdd.cat bucket).
    ref_map <- d[is.na(d$y), c("study", ".base_trt"), drop = FALSE]
    names(ref_map)[2L] <- ".tmp_ref_trt"
    d <- d |>
      dplyr::left_join(ref_map, by = "study") |>
      dplyr::filter(is.na(y) | .base_trt != .tmp_ref_trt) |>
      dplyr::select(-".tmp_ref_trt")
    keep_studies <- unique(d$study[!is.na(d$y)])
    d <- d[d$study %in% keep_studies, , drop = FALSE]
  }

  if (!is.null(by) && length(by) > 0L) {
    missing_by <- setdiff(by, names(d))
    if (length(missing_by) > 0L) {
      stop("`by` column(s) missing from data: ", paste(missing_by, collapse = ", "))
    }
    for (col in by) {
      if (anyNA(d[[col]])) {
        stop("`by` column `", col, "` contains missing values.")
      }
    }
    d$.node <- do.call(
      paste,
      c(list(d$.base_trt), lapply(by, function(col) as.character(d[[col]])), sep = "_")
    )
  } else {
    d$.node <- d$.base_trt
  }

  # Validate each study has exactly one reference arm (is.na(y)) and >= 1 contrast arm
  ref_rows <- d[is.na(d$y), , drop = FALSE]
  con_rows <- d[!is.na(d$y), , drop = FALSE]

  ref_counts <- table(as.character(ref_rows$study))
  con_counts <- table(as.character(con_rows$study))
  all_studies <- unique(as.character(d$study))

  bad_ref <- setdiff(all_studies, names(ref_counts)[ref_counts == 1L])
  if (length(bad_ref) > 0L) {
    stop(
      "Studies without exactly one reference arm (is.na(y)): ",
      paste(bad_ref, collapse = ", ")
    )
  }
  bad_con <- setdiff(all_studies, names(con_counts)[con_counts >= 1L])
  if (length(bad_con) > 0L) {
    stop(
      "Studies without contrast rows (!is.na(y)): ",
      paste(bad_con, collapse = ", ")
    )
  }

  if (anyNA(ref_rows$sd.y) || any(!is.finite(ref_rows$sd.y)) || any(ref_rows$sd.y <= 0)) {
    stop("Reference-arm standard errors (`sd.y` on `is.na(y)` rows) must be finite and positive.")
  }
  if (anyNA(con_rows$sd.y) || any(!is.finite(con_rows$sd.y)) || any(con_rows$sd.y <= 0)) {
    stop("Contrast standard errors (`sd.y` on `!is.na(y)` rows) must be finite and positive.")
  }

  net_info <- resolve_network_refs(d, by = by, outcome_label = outcome_label, trt_ref = trt_ref)

  # Map each study's reference arm (treatment, node, SE, sample size) onto contrast rows.
  # For multi-arm studies, the covariance between contrasts sharing the reference
  # arm equals `.ref_se^2` (= `sd.y^2` of the reference row, matching vit$get_se_df()).
  ref_lookup <- tibble::tibble(
    .study = as.character(ref_rows$study),
    .ref = ref_rows$.base_trt,
    .ref_node = ref_rows$.node,
    .ref_class = ref_rows$.base_class,
    .ref_se = as.numeric(ref_rows$sd.y),
    .ref_n = as.numeric(ref_rows$final.N)
  )

  node_lookup <- net_info$node_tbl |>
    dplyr::select(".node", ".network_id", "network")

  contrast_df <- con_rows |>
    dplyr::mutate(
      .study = as.character(study),
      .trt = .base_trt,
      .trt_class = .base_class,
      .se = as.numeric(sd.y),
      .n = as.numeric(final.N)
    ) |>
    dplyr::left_join(ref_lookup, by = ".study") |>
    dplyr::left_join(node_lookup, by = ".node")

  # Verify treatment and reference arms fall in the same connected network
  ref_net <- node_lookup$network[match(contrast_df$.ref_node, node_lookup$.node)]
  if (!identical(contrast_df$network, ref_net)) {
    stop("Treatment and reference arms in the same study mapped to different networks.")
  }

  # Set deterministic factor ordering for `network`
  contrast_df$network <- factor(contrast_df$network, levels = net_info$comp_tbl$network)
  contrast_df$.network_id <- factor(
    contrast_df$.network_id,
    levels = as.character(net_info$comp_tbl$.network_id)
  )

  list(
    data = contrast_df,
    network_refs = net_info$node_tbl,
    comp_tbl = net_info$comp_tbl,
    refs = net_info$refs,
    refs_node = net_info$refs_node
  )
}

# Main entry point: load and prepare contrast data for all imputations.
prep_nma_data <- function(
  outcome = c("depression", "anxiety"),
  by = c("def_target", "dis"),
  study_filter = NULL,
  trt_ref = NULL,
  trt_col = "intervention",
  class_col = NULL,
  drop_same_trt_ref = FALSE,
  max_imputations = Inf,
  simple_analysis = TRUE,
  include_full_bias = FALSE,
  no_gain_scores = FALSE,
  additive_tx = FALSE,
  min_time = 4,
  max_time = 12,
  imputed_data = TRUE,
  quiet = TRUE
) {
  outcome <- match.arg(outcome)
  outcome_label <- switch(
    outcome,
    depression = "depressed",
    anxiety = "anxiety"
  )

  if (!here::here() %in% getOption("box.path", default = character())) {
    options(box.path = unique(c(here::here(), getOption("box.path"))))
  }
  box::use(vit = R / vit)
  load_call <- function() {
    vit$get_vitamin_data(
      outcome = outcome,
      simple_analysis = simple_analysis,
      include_full_bias = include_full_bias,
      no_gain_scores = no_gain_scores,
      additive_tx = additive_tx,
      min_time = min_time,
      max_time = max_time,
      imputed_data = imputed_data
    )
  }
  raw <- if (isTRUE(quiet)) suppressMessages(load_call()) else load_call()

  if (is.data.frame(raw)) {
    raw <- list(raw)
  }
  if (is.finite(max_imputations) && length(raw) > max_imputations) {
    raw <- raw[seq_len(as.integer(max_imputations))]
  }

  prepped <- lapply(
    raw,
    prep_one_imputation,
    outcome_label = outcome_label,
    by = by,
    study_filter = study_filter,
    trt_ref = trt_ref,
    trt_col = trt_col,
    class_col = class_col,
    drop_same_trt_ref = drop_same_trt_ref
  )

  # Confirm identical network structure and references across imputations
  ref_tbl_1 <- prepped[[1]]$network_refs
  refs_1 <- prepped[[1]]$refs
  studies_1 <- sort(unique(prepped[[1]]$data$.study))

  for (k in seq_along(prepped)[-1L]) {
    if (!identical(prepped[[k]]$refs, refs_1)) {
      stop("Imputation ", k, " has different network references than imputation 1.")
    }
    if (!identical(prepped[[k]]$network_refs, ref_tbl_1)) {
      stop("Imputation ", k, " has different network topology than imputation 1.")
    }
    if (!identical(sort(unique(prepped[[k]]$data$.study)), studies_1)) {
      stop("Imputation ", k, " has different studies than imputation 1.")
    }
  }

  # Add study counts to component summary
  d1 <- prepped[[1]]$data
  study_counts <- d1 |>
    dplyr::group_by(network) |>
    dplyr::summarise(
      n_studies = dplyr::n_distinct(.study),
      n_contrasts = dplyr::n(),
      .groups = "drop"
    )
  comp_tbl <- prepped[[1]]$comp_tbl |>
    dplyr::left_join(study_counts, by = "network")

  list(
    data = lapply(prepped, `[[`, "data"),
    network_refs = ref_tbl_1,
    networks = comp_tbl,
    refs = refs_1,
    refs_node = prepped[[1]]$refs_node,
    outcome = outcome,
    outcome_label = outcome_label,
    by = by,
    m = length(prepped),
    n_studies = length(studies_1)
  )
}
