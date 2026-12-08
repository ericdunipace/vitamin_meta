library(dplyr)
library(brms)
library(brmsnma)
options(brms.backend = "cmdstanr", box.path = here::here())
box::use(vit = R / vit)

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
