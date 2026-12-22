library(dplyr)
library(brms)
options(brms.backend = "cmdstanr", box.path = here::here())
box::use(vit = R / vit)
# Load brmsnma after vit (which imports multinma) so brmsnma's nma_nodesplit
# S3 methods take precedence over multinma's.
library(brmsnma)

# One row per contrast with the study's reference arm (the row where y is NA).
# Networks are deficiency x baseline symptoms, split where treatments don't connect.
make_contrasts <- function(arms, outcome) {
  symptom <- c(depression = "depressed", anxiety = "anxiety")[[outcome]]

  contrasts <- arms |>
    mutate(
      deficiency = if_else(def_or_insuff == 1, as.character(vit.def.target), "none"),
      symptoms = .data[[symptom]],
      trt = as.character(intervention),
      se = sd.y
    ) |>
    group_by(study) |>
    mutate(ref = trt[is.na(y)], ref_se = se[is.na(y)]) |>
    ungroup() |>
    filter(!is.na(y))

  # A network's reference is the first of these treatments that it contains;
  # don't call droplevels() on trt or ref, as it can change the reference.
  trts <- sort(unique(c(contrasts$trt, contrasts$ref)))
  trts <- union(intersect(c("placebo", "antidepressant", "none"), trts), trts)

  contrasts |>
    group_by(deficiency, symptoms) |>
    mutate(
      piece = igraph::components(
        igraph::graph_from_data_frame(data.frame(trt, ref), directed = FALSE)
      )$membership[trt],
      network = paste0(deficiency, "_", symptoms, if (max(piece) > 1) paste0("_", piece))
    ) |>
    ungroup() |>
    mutate(trt = factor(trt, trts), ref = factor(ref, trts))
}

# Human-readable network label derived from (network code, reference, outcome).
# Used in both R/tables.R and R/figures.R so figures and tables share identical labels.
label_network <- function(network, reference, outcome) {
  sym_yes <- if (outcome == "depression") "Depressed" else "Anxious"
  sym_no <- if (outcome == "depression") "Non-depressed" else "Not enrolled for anxiety"

  mapply(function(net, ref) {
    if (net == "all") return("All studies")
    if (net == "net_1") return("Main network")
    if (net == "net_2") return(paste0("Secondary network (", ref, ")"))

    # Strip optional connected-component suffix (_1, _2) after _0/_1 symptom code
    base <- sub("(_[01])_[0-9]+$", "\\1", net)
    parts <- strsplit(base, "_", fixed = TRUE)[[1]]
    def_raw <- parts[1]
    sym_code <- parts[2]

    def_lbl <- if (def_raw == "none") {
      "Unselected for deficiency"
    } else {
      paste(sub("^([a-z])", "\\U\\1", def_raw, perl = TRUE), "deficient")
    }
    sym_lbl <- if (sym_code == "1") sym_yes else sym_no
    lbl <- paste(def_lbl, sym_lbl, sep = " | ")
    if (ref != "placebo") paste0(lbl, " (", ref, ")") else lbl
  }, as.character(network), as.character(reference), USE.NAMES = FALSE)
}
