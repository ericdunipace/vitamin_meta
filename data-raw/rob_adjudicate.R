# Risk of bias (Cochrane RoB 1): build study-level ratings from the Covidence
# consensus, apply the third-reviewer adjudication table, and derive the
# overall judgment with a stated rule.
#
# Inputs
#   data-raw/local/review-461908-all-data-quality-assessment-*.csv  (Covidence export)
#   data-raw/rob_adjudication.csv  (one row per changed/filled domain cell)
#   data-raw/raw_clean.csv         (study ids)
#   data/quality.rds               (current ratings; comparison and labels only)
# Output
#   data/quality_adjudicated.rds   (same columns/levels as data/quality.rds)
#
# Overall rule (applied to the 7 domains after adjudication):
#   high    if any domain is high
#   low     if sequence, concealment, both blinding domains and incomplete
#           outcome data are all low (unclear selective reporting / other bias
#           alone does not prevent a low rating)
#   unclear otherwise
#
# Run from the project root: Rscript data-raw/rob_adjudicate.R

library(dplyr)

covidence_file <- "data-raw/local/review-461908-all-data-quality-assessment-20261212121620.csv"
domains <- c(
  "bias.sequence", "bias.concealment", "bias.blinding.participants",
  "bias.blinding.outcome", "bias.incomplete.outcome",
  "bias.selective.outcome", "bias.other"
)
key_domains <- domains[1:5]

#### Covidence consensus ####
# two header rows; then per domain three columns (judgement, quotes, comments)
raw <- read.csv(covidence_file, header = FALSE, skip = 2, stringsAsFactors = FALSE)
cons <- raw[, c(1, 2, seq(3, 24, 3))]
names(cons) <- c("key", "reviewer", domains, "consensus.overall")
cons <- cons %>%
  filter(reviewer == "Consensus") %>%
  select(-reviewer) %>%
  mutate(across(-key, ~ na_if(trimws(.x), ""))) %>%
  distinct(key, .keep_all = TRUE)

#### Studies in the analysis data ####
# study ids come from the extraction (final_clean.R checks against the same file)
current <- readRDS("data/quality.rds") %>%
  mutate(across(everything(), as.character)) %>%
  distinct(study, .keep_all = TRUE)

# Covidence key is "Author Year"; analysis id is "Author/Year/Country[/n]"
ids <- read.csv("data-raw/raw_clean.csv", stringsAsFactors = FALSE) %>%
  filter(Study.Year.Country != "") %>%
  distinct(study = Study.Year.Country) %>%
  mutate(key = sub("^([^/]+)/([0-9]+).*", "\\1 \\2", study))

stopifnot("study missing from Covidence export" = all(ids$key %in% cons$key))

long <- ids %>%
  left_join(cons, by = "key") %>%
  tidyr::pivot_longer(all_of(domains), names_to = "domain", values_to = "consensus")

#### Apply adjudication table ####
adj <- read.csv("data-raw/rob_adjudication.csv", stringsAsFactors = FALSE) %>%
  select(key = study, domain, adjudicated)

stopifnot(
  "adjudication rows that match no study/domain" =
    nrow(anti_join(adj, long, by = c("key", "domain"))) == 0,
  "adjudicated values must be low/unclear/high" =
    all(adj$adjudicated %in% c("low", "unclear", "high"))
)

long <- long %>%
  left_join(adj, by = c("key", "domain")) %>%
  mutate(rating = coalesce(adjudicated, consensus))

stopifnot("blank domain ratings remain" = !anyNA(long$rating))

#### Overall rule ####
rated <- long %>%
  select(study, key, consensus.overall, domain, rating) %>%
  tidyr::pivot_wider(names_from = domain, values_from = rating) %>%
  mutate(
    any_high = if_any(all_of(domains), ~ .x == "high"),
    key_low = if_all(all_of(key_domains), ~ .x == "low"),
    bias.overall = case_when(any_high ~ "high", key_low ~ "low", TRUE ~ "unclear")
  )

#### Compare with current ratings ####
compare <- rated %>%
  select(study, consensus.overall, new = bias.overall) %>%
  left_join(
    current %>% transmute(study, current = recode(bias.overall, "some concerns" = "unclear")),
    by = "study"
  )

cat("\nOverall: current analysis data vs adjudicated rule\n")
print(table(current = compare$current, adjudicated = compare$new))
cat("\nOverall: Covidence consensus vs adjudicated rule\n")
print(table(consensus = compare$consensus.overall, adjudicated = compare$new, useNA = "ifany"))
cat("\nStudies whose overall rating changes from the current analysis data:\n")
print(as.data.frame(filter(compare, current != new) %>% arrange(study)), row.names = FALSE)

#### Save (same format as data/quality.rds) ####
quality_adj <- rated %>%
  select(study, all_of(domains), bias.overall) %>%
  mutate(across(-study, ~ recode(.x, "unclear" = "some concerns"))) %>%
  mutate(across(everything(), as.factor)) %>%
  as.data.frame()
attr(quality_adj, "labels") <- attr(readRDS("data/quality.rds"), "labels")

saveRDS(quality_adj, "data/quality_adjudicated.rds")
