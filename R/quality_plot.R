library(dplyr)
library(tidyr)
library(forcats)
library(ggplot2)
library(here)
source(here("R", "data.R"))

fig_dir <- here("outputs", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# Full set of eligible studies (including trials > 12 weeks and dose trials)
cli::cli_inform("Making risk of bias figures")
full_studies <- vit$get_vitamin_data(
  outcome = NA_character_,
  simple_analysis = FALSE,
  include_full_bias = TRUE,
  additive_tx = TRUE,
  min_time = 4,
  max_time = Inf,
  imputed_data = TRUE
)[[1]] |>
  distinct(study) |>
  pull(study)

qual <- readRDS(here("data", "quality.rds")) |>
  filter(study %in% full_studies)

domain_labels <- c(
  bias.sequence = "Random sequence generation",
  bias.concealment = "Allocation concealment",
  bias.blinding.participants = "Blinding of participants and personnel",
  bias.blinding.outcome = "Blinding of outcome assessment",
  bias.incomplete.outcome = "Incomplete outcome data",
  bias.selective.outcome = "Selective outcome reporting",
  bias.other = "Other sources of bias",
  bias.overall = "Overall"
)

rob_long <- qual |>
  pivot_longer(cols = -study, names_to = "domain", values_to = "judgment") |>
  mutate(
    domain = factor(domain_labels[domain], levels = unname(domain_labels)),
    judgment = factor(as.character(judgment), levels = c("high", "some concerns", "low"))
  ) |>
  filter(!is.na(judgment))

# ---- Domain-level summary stacked bar chart ----
rob_summary <- rob_long |>
  count(domain, judgment) |>
  group_by(domain) |>
  mutate(percent = 100 * n / sum(n)) |>
  ungroup() |>
  mutate(
    sep = if_else(domain == "Overall", "under", "over"),
    domain = fct_rev(domain)
  )

rob_plot <- ggplot(rob_summary, aes(x = domain, y = percent, fill = judgment)) +
  geom_bar(stat = "identity", position = "stack") +
  coord_flip() +
  scale_y_continuous(labels = \(x) paste0(x, "%")) +
  scale_fill_manual(
    values = c("low" = "#3A8F6A", "some concerns" = "#D9903D", "high" = "#C43C3C"),
    labels = c("low" = "Low", "some concerns" = "Unclear", "high" = "High")
  ) +
  labs(x = NULL, y = "Percentage", fill = "Judgment", title = "Risk of Bias") +
  facet_grid(rows = vars(sep), scales = "free_y", space = "free_y") +
  vit$theme_vit() +
  theme(
    panel.border = element_blank(),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    panel.grid = element_blank(),
    strip.text = element_blank(),
    strip.text.y.right = element_blank(),
    strip.background = element_blank()
  )

ggsave(here(fig_dir, "rob.pdf"), rob_plot, width = 8, height = 5)
ggsave(here(fig_dir, "rob.png"), rob_plot, width = 8, height = 5, dpi = 300, bg = "white")

# ---- Domain-by-study traffic-light plots via vit$traffic_light() (two halves) ----
short_labels <- c(
  bias.sequence = "D1:\nSequence",
  bias.concealment = "D2:\nConcealment",
  bias.blinding.participants = "D3:\nBlinding\n(part.)",
  bias.blinding.outcome = "D4:\nBlinding\n(out.)",
  bias.incomplete.outcome = "D5:\nIncomplete",
  bias.selective.outcome = "D6:\nSelective",
  bias.other = "D7:\nOther",
  bias.overall = "Overall"
)

rob_tl <- qual |>
  pivot_longer(cols = -study, names_to = "domain", values_to = "judgment") |>
  mutate(
    domain = factor(short_labels[domain], levels = unname(short_labels)),
    judgment = factor(
      as.character(judgment),
      levels = c("low", "some concerns", "high"),
      labels = c("low", "unclear", "high")
    )
  ) |>
  filter(!is.na(judgment))

studies_sorted <- sort(unique(rob_tl$study))
mid <- ceiling(length(studies_sorted) / 2)
halves <- list(
  studies_sorted[seq_len(mid)],
  studies_sorted[seq(mid + 1, length(studies_sorted))]
)

for (i in seq_along(halves)) {
  sub_tl <- rob_tl |>
    filter(study %in% halves[[i]]) |>
    mutate(study = factor(study, levels = halves[[i]]))

  p_tl <- vit$traffic_light(sub_tl, size = 2.2) +
    theme(strip.text.y.left = element_text(angle = 0, hjust = 1, size = 7.5),
          strip.text.x = element_text(size = 7.5))

  h <- max(6, 1.5 + 0.24 * length(halves[[i]]))
  stem <- paste0("rob_traffic_light_", i)
  ggsave(here(fig_dir, paste0(stem, ".pdf")), p_tl, width = 8.5, height = h)
  ggsave(here(fig_dir, paste0(stem, ".png")), p_tl, width = 8.5, height = h, dpi = 300, bg = "white")
}
