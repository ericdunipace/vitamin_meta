library(dplyr)
library(tidyr)
library(tibble)
library(forcats)
library(stringr)

#### Setup ####
# reload box module
if (length(ls()) > 1 || length(ls()) == 0) {
  rm(list = ls())
  box::purge_cache()
  tryCatch(
    {
      evalq(
        box::use(vit = .. / R / vit),
        envir = .GlobalEnv
      )
    },
    error = function(e) {
      message("Could not load ../R/vit; trying R/vit")

      evalq(
        box::use(vit = R / vit),
        envir = .GlobalEnv
      )
    }
  )
} else {
  box::reload(vit)
}

#### Read in CSV ####
data <- read.csv("data-raw/raw_clean.csv") %>%
  filter(Study.Year.Country != "")

#### Clean data ####
labels <- read.csv("data-raw/raw_clean.csv", nrows = 1, header = FALSE)[1, ] %>%
  as.character()

# R useful column names
c(
  "study",
  "title",
  "design",
  "blinded",
  "target",
  "population",
  "pct_def_obs",
  "baseline.vitamin",
  "baseline.vitamin.sd",
  "end.vitamin",
  "end.vitamin.sd",
  "selection.criteria",
  "psych.dx",
  "vit.def.target",
  "vit.def.status",
  "pop.dx",
  "total.N",
  "intervention",
  "dose",
  "frequency",
  "tdd",
  "number.treatment.arms",
  "assigned.N",
  "duration",
  "scale",
  "baseline.N",
  "baseline.outcome.mean",
  "baseline.outcome.sd",
  "final.N",
  "final.outcome.mean",
  "final.outcome.sd",
  "final.outcome.se",
  "age",
  "age.sd",
  "male",
  "findings",
  "adverse.events",
  "bias.sequence",
  "bias.concealment",
  "bias.blinding.participants",
  "bias.blinding.outcome",
  "bias.incomplete.outcome",
  "bias.selective.outcome",
  "bias.other",
  "bias.overall",
  "notes",
  "flag",
  "gain.score.mean",
  "gain.score.sd",
  "gain.score.se",
  "p",
  "secondary.flag",
  "secondary.gm.mean",
  "secondary.gm.sd",
  "adverse.rate",
  "adverse.count",
  "adverse.censor.dir",
  "adverse.censor.cut",
  "adverse.total"
) -> cn

colnames(data) <- cn

# get and separate vitamin info
vitamin.baseline <- vit$vitamin_data_to_SI(data, "baseline.vitamin")
vitamin.end <- vit$vitamin_data_to_SI(data, "end.vitamin")
vb.sd <- vit$vitamin_data_to_SI(data, "baseline.vitamin.sd")
ve.sd <- vit$vitamin_data_to_SI(data, "end.vitamin.sd")

# combine vitamin data
vitamins <- vitamin.baseline %>%
  select(id, intervention, name, dose, std_value, any_of("pct_deficient")) %>%
  pivot_wider(
    id_cols = c("id", "intervention", "dose"),
    names_from = "name",
    names_prefix = "baseline.",
    values_from = "std_value"
  ) %>%
  select(-`baseline.NA`) %>%
  full_join(
    vitamin.end %>%
      select(id, intervention, name, dose, std_value) %>%
      pivot_wider(
        id_cols = c("id", "intervention", "dose"),
        names_from = "name",
        names_prefix = "end.",
        values_from = "std_value"
      ) %>%
      select(-`end.NA`),
    by = c("id", "intervention", "dose")
  ) %>%
  full_join(
    vb.sd %>%
      select(id, intervention, name, dose, std_value) %>%
      pivot_wider(
        id_cols = c("id", "intervention", "dose"),
        names_from = "name",
        names_prefix = "sd.baseline.",
        values_from = "std_value"
      ) %>%
      select(-`sd.baseline.NA`),
    by = c("id", "intervention", "dose")
  ) %>%
  full_join(
    ve.sd %>%
      select(id, intervention, name, dose, std_value) %>%
      pivot_wider(
        id_cols = c("id", "intervention", "dose"),
        names_from = "name",
        names_prefix = "sd.end.",
        values_from = "std_value"
      ) %>%
      select(-`sd.end.NA`),
    by = c("id", "intervention", "dose")
  )

vit_tbl <- tribble(
  ~var                      , ~cutoff_name     , ~direction , ~vitamin_label ,
  "baseline.zinc"           , "zinc"           , "<="       , "zinc"         ,
  "baseline.B9"             , "vitamin B9"     , "<="       , "vitamin B9"   ,
  "baseline.homocysteine"   , "homocysteine"   , ">="       , "vitamin B12"  , # functional marker
  "baseline.B1"             , "vitamin B1"     , "<="       , "vitamin B1"   ,
  "baseline.B2"             , "vitamin B2"     , "<="       , "vitamin B2"   ,
  "baseline.B6"             , "vitamin B6"     , "<="       , "vitamin B6"   ,
  "baseline.D"              , "vitamin D"      , "<="       , "vitamin D"    ,
  "baseline.B12"            , "vitamin B12"    , "<="       , "vitamin B12"  ,
  "baseline.magnesium"      , "magnesium"      , "<="       , "magnesium"    ,
  "baseline.ferritin"       , "ferritin"       , "<="       , "ferritin"     ,
  "baseline.C"              , "vitamin C"      , "<="       , "vitamin C"    ,
  "baseline.selenium"       , "selenium"       , "<="       , "selenium"     ,
  "baseline.selenoproteinP" , "selenoproteinP" , "<="       , "selenium"     , # proxy
  "baseline.methylmalonate" , "methylmalonate" , ">="       , "vitamin B12"  , # functional marker
  "baseline.rbc.B9"         , "rbc.B9"         , "<="       , "vitamin B9"
)
cut_tbl <- enframe(vit$cutoff_vitamins, name = "cutoff_name", value = "cutoff")

# add deficiency flags
for (j in 1:nrow(vit_tbl)) {
  vitamins[[paste0("def.", vit_tbl$vitamin_label[j])]] <- NA_real_
}
vn <- gsub(
  "def.",
  "",
  names(vitamins)[which(startsWith(names(vitamins), "def."))]
)
for (i in 1:nrow(vitamins)) {
  for (j in 1:nrow(vit_tbl)) {
    var <- vit_tbl$var[j]
    cut_name <- vit_tbl$cutoff_name[j]
    direction <- vit_tbl$direction[j]
    vit_label <- vit_tbl$vitamin_label[j]
    cutoff <- cut_tbl %>% filter(cutoff_name == cut_name) %>% pull(cutoff)
    col_label <- paste0("def.", vit_label)
    if (vitamins[i, var] %>% is.na()) {
      next
    }
    if (is.na(vitamins[i, col_label])) {
      vitamins[i, col_label] <- 0L
    }
    if (direction == "<=") {
      if (isTRUE(vitamins[i, var] <= cutoff)) {
        vitamins[i, col_label] <- 1L
      }
    } else {
      if (isTRUE(vitamins[i, var] >= cutoff)) {
        vitamins[i, col_label] <- 1L
      }
    }
  }
  check_row <- vitamins[i, which(startsWith(names(vitamins), "def."))]
  if (any(!is.na(check_row)) && any(check_row[!is.na(check_row)] == 1)) {
    def.ind <- which(
      vitamins[i, which(startsWith(names(vitamins), "def."))] == 1
    )
    vitamins[i, "calc.vit.def.target"] <- paste(
      vn[def.ind],
      collapse = ", "
    )
  } else if (any(!is.na(check_row)) && any(check_row[!is.na(check_row)] == 0)) {
    vitamins[i, "calc.vit.def.target"] <- "none"
  } else {
    vitamins[i, "calc.vit.def.target"] <- NA_character_
  }

  if (
    !is.na(vitamins[i, "calc.vit.def.target"]) &&
      vitamins[i, "calc.vit.def.target"] == ""
  ) {
    vitamins[i, "calc.vit.def.target"] <- NA_character_
  }
}

vitamins <- vitamins %>%
  group_by(id) %>%
  mutate(cc = strsplit(calc.vit.def.target, ", ")) %>%
  mutate(
    calc.vit.def.status = ifelse(
      !is.na(calc.vit.def.target),
      paste(unique(unlist(cc[!is.na(calc.vit.def.target)])), collapse = ","),
      NA_character_
    )
  ) %>%
  select(-cc)

#### dose data ####
dose <- data %>%
  select(study, intervention, tdd) %>%
  distinct() %>%
  mutate(
    tdd = as.character(tdd),
    group = intervention,
    orig.tdd = tdd,
    dummy = 1L
  ) %>%
  separate_rows(intervention, tdd, sep = ",\\s*") %>%
  mutate(intervention = as.factor(intervention)) %>%
  mutate(
    intervention = fct_recode(
      intervention,
      "calcium" = "Calcium",
      "iron" = "Iron",
      "placebo" = "Placebo",
      "antidepressant" = "TCA/SSRI",
      "antidepressant" = "SSRI/TCA",
      "magnesium" = "Magnesium",
      "magnesium" = "magnesium ",
      "multinutrient" = "multivitamin",
      "multinutrient" = "multi-nutrient",
      "vitamin B3" = "Vitamin B 3",
      "vitamin B3" = "Vitamin B3",
      "vitamin B1" = "Vitamin B1",
      "vitamin B1" = "vitamin b1",
      "vitamin B2" = "Vitamin B2",
      "vitamin B2" = "vitamin b2",
      "vitamin B12" = "vitamin b12",
      "vitamin B3" = "vitamin b3",
      "vitamin B5" = "vitamin b5",
      "vitamin B5" = "Vitamin B5",
      "vitamin B6" = "vitamin b6",
      "vitamin B6" = "Vitamin B6",
      "vitamin B7" = "vitamin b7",
      "vitamin B7" = "Vitamin B7",
      "vitamin B9" = "vitamin b9",
      "vitamin B9" = "Vitamin B9",
      "vitamin B12" = "Vitamin B12",
      "vitamin C" = "Vitamin C",
      "vitamin D" = "vitamin d",
      "vitamin D" = "Vitamin D high",
      "vitamin D" = "vitamin D low",
      "vitamin D" = "Vitamin D",
      "zinc" = "Zinc",
      "fluoxetine" = "Fluoxetine",
      "citalopram" = "Citalopram",
      "escitalopram" = "Escitalopram",
      "none" = "None",
      "aerobic_exercise" = "aerobic exercise",
    )
  ) %>%
  mutate(
    intervention.names = str_remove(as.character(intervention), "^vitamin\\s+")
  ) %>%
  mutate(tdd.char = tdd) %>%
  mutate(
    unit = stringr::str_extract(tdd.char, "[a-zA-Z/μµ]+"),
    tdd = stringr::str_extract(tdd.char, "\\d+\\.?\\d*")
  ) %>%
  mutate(tdd = as.numeric(tdd))

# Fail fast if any eligible micronutrient arm has a blank or unparseable daily dose
# (previously silently set to 0, misclassifying blank doses into the lowest dose band).
eligible_nutrients <- c(
  "vitamin A", "vitamin D", "vitamin B1", "vitamin B2", "vitamin B3",
  "vitamin B5", "vitamin B6", "vitamin B7", "vitamin B9", "vitamin B12",
  "vitamin C", "magnesium", "zinc", "selenium", "iron"
)
missing_tdd <- dose %>%
  filter(
    as.character(intervention) %in% eligible_nutrients,
    tolower(trimws(coalesce(tdd.char, ""))) != "various",
    is.na(tdd) | tdd <= 0
  )
if (nrow(missing_tdd) > 0L) {
  stop(
    "Missing or non-positive total average daily dose for active micronutrient arm(s):\n",
    paste(sprintf("  %s | %s (tdd.char = %s)", missing_tdd$study, missing_tdd$intervention, missing_tdd$tdd.char), collapse = "\n")
  )
}

dose <- dose %>%
  mutate(
    tdd = ifelse(
      is.na(tdd),
      0,
      ifelse(
        unit %in% c("IU", "iu") & intervention == "vitamin D",
        tdd / 40,
        tdd
      )
    )
  ) %>%
  mutate(
    tdd = ifelse(
      unit %in% c("IU", "iu") & intervention == "vitamin A",
      tdd * 0.3,
      tdd
    )
  ) %>%
  mutate(unit = ifelse(unit %in% c("IU", "iu"), "ug", unit)) %>%
  mutate(unit = ifelse(is.na(unit), "g", unit)) %>%
  mutate(orig.unit = unit) %>%
  mutate(tdd = vit$convert_mass_to_g(tdd, unit)) %>%
  mutate(unit = "g") %>%
  mutate(
    dose_band = case_when(
      # --- Vitamin A (IU) ---
      intervention == "vitamin A" &
        tdd < vit$convert_mass_to_g(900 * 0.3, "ug") ~ "< 900 IU",
      intervention == "vitamin A" &
        tdd <= vit$convert_mass_to_g(3000 * 0.3, "ug") ~ "900 - 3000 IU",
      intervention == "vitamin A" &
        tdd > vit$convert_mass_to_g(3000 * 0.3, "ug") ~ "> 3000 IU",

      # --- Vitamin D (IU) --- (optional, remove if not needed)
      # 1 IU = 0.025 µg
      intervention == "vitamin D" &
        tdd < vit$convert_mass_to_g(1000 * 0.025, "ug") ~ "< 1000 IU",
      intervention == "vitamin D" &
        tdd <= vit$convert_mass_to_g(3000 * 0.025, "ug") ~ "1000 - 3000 IU",
      intervention == "vitamin D" &
        tdd > vit$convert_mass_to_g(3000 * 0.025, "ug") ~ "> 3000 IU",

      # --- Vitamin B1 (mg) ---
      intervention == "vitamin B1" &
        tdd < vit$convert_mass_to_g(10, "mg") ~ "< 10 mg",
      intervention == "vitamin B1" &
        tdd <= vit$convert_mass_to_g(100, "mg") ~ "10 - 100 mg",
      intervention == "vitamin B1" &
        tdd > vit$convert_mass_to_g(100, "mg") ~ "> 100 mg",

      # --- Vitamin B2 (mg) ---
      intervention == "vitamin B2" &
        tdd < vit$convert_mass_to_g(10, "mg") ~ "< 10 mg",
      intervention == "vitamin B2" &
        tdd <= vit$convert_mass_to_g(25, "mg") ~ "10 - 25 mg",
      intervention == "vitamin B2" &
        tdd > vit$convert_mass_to_g(25, "mg") ~ "> 25 mg",

      # --- Vitamin B3 (mg) ---
      intervention == "vitamin B3" &
        tdd < vit$convert_mass_to_g(50, "mg") ~ "< 50 mg",
      intervention == "vitamin B3" &
        tdd <= vit$convert_mass_to_g(500, "mg") ~ "50 - 500 mg",
      intervention == "vitamin B3" &
        tdd > vit$convert_mass_to_g(500, "mg") ~ "> 500 mg",

      # --- Vitamin B5 (mg) ---
      intervention == "vitamin B5" &
        tdd < vit$convert_mass_to_g(10, "mg") ~ "< 10 mg",
      intervention == "vitamin B5" &
        tdd <= vit$convert_mass_to_g(100, "mg") ~ "10 - 100 mg",
      intervention == "vitamin B5" &
        tdd > vit$convert_mass_to_g(100, "mg") ~ "> 100 mg",

      # --- Vitamin B6 (mg) ---
      intervention == "vitamin B6" &
        tdd < vit$convert_mass_to_g(10, "mg") ~ "< 10 mg",
      intervention == "vitamin B6" &
        tdd <= vit$convert_mass_to_g(50, "mg") ~ "10 - 50 mg",
      intervention == "vitamin B6" &
        tdd > vit$convert_mass_to_g(50, "mg") ~ "> 50 mg",

      # --- Vitamin B7 (biotin, µg) ---
      intervention == "vitamin B7" &
        tdd < vit$convert_mass_to_g(30, "ug") ~ "< 30 µg",
      intervention == "vitamin B7" &
        tdd <= vit$convert_mass_to_g(300, "ug") ~ "30 - 300 µg",
      intervention == "vitamin B7" &
        tdd > vit$convert_mass_to_g(300, "ug") ~ "> 300 µg",

      # --- Vitamin B9 (folic acid, mg) ---
      intervention == "vitamin B9" &
        tdd < vit$convert_mass_to_g(0.4, "mg") ~ "< 0.5 mg",
      intervention == "vitamin B9" &
        tdd <= vit$convert_mass_to_g(5, "mg") ~ "0.5 - 5 mg",
      intervention == "vitamin B9" &
        tdd > vit$convert_mass_to_g(5, "mg") ~ "> 5 mg",

      # --- Vitamin B12 (µg) ---
      intervention == "vitamin B12" &
        tdd < vit$convert_mass_to_g(250, "ug") ~ "< 250 µg",
      intervention == "vitamin B12" &
        tdd <= vit$convert_mass_to_g(1000, "ug") ~ "250 - 1000 µg",
      intervention == "vitamin B12" &
        tdd > vit$convert_mass_to_g(1000, "ug") ~ "> 1000 µg",

      # --- Vitamin C (mg) ---
      intervention == "vitamin C" &
        tdd < vit$convert_mass_to_g(200, "mg") ~ "< 200 mg",
      intervention == "vitamin C" &
        tdd <= vit$convert_mass_to_g(1000, "mg") ~ "200 - 1000 mg",
      intervention == "vitamin C" &
        tdd > vit$convert_mass_to_g(1000, "mg") ~ "> 1000 mg",

      # --- Vitamin E (IU) ---
      # assume 1 IU ≈ 0.67 mg alpha-tocopherol
      intervention == "vitamin E" &
        tdd < vit$convert_mass_to_g(100 * 0.67, "mg") ~ "< 100 IU",
      intervention == "vitamin E" &
        tdd <= vit$convert_mass_to_g(400 * 0.67, "mg") ~ "100 - 400 IU",
      intervention == "vitamin E" &
        tdd > vit$convert_mass_to_g(400 * 0.67, "mg") ~ "> 400 IU",

      # --- Iron (mg elemental) ---
      intervention == "iron" &
        tdd < vit$convert_mass_to_g(18, "mg") ~ "< 18 mg",
      intervention == "iron" &
        tdd <= vit$convert_mass_to_g(45, "mg") ~ "18 - 45 mg",
      intervention == "iron" &
        tdd > vit$convert_mass_to_g(45, "mg") ~ "> 45 mg",

      # --- Magnesium (mg) ---
      intervention == "magnesium" &
        tdd < vit$convert_mass_to_g(200, "mg") ~ "< 200 mg",
      intervention == "magnesium" &
        tdd <= vit$convert_mass_to_g(400, "mg") ~ "200 - 400 mg",
      intervention == "magnesium" &
        tdd > vit$convert_mass_to_g(400, "mg") ~ "> 400 mg",

      # --- Selenium (µg) ---
      intervention == "selenium" &
        tdd < vit$convert_mass_to_g(100, "ug") ~ "< 100 µg",
      intervention == "selenium" &
        tdd <= vit$convert_mass_to_g(200, "ug") ~ "100 - 200 µg",
      intervention == "selenium" &
        tdd > vit$convert_mass_to_g(200, "ug") ~ "> 200 µg",

      # --- Zinc (mg) ---
      intervention == "zinc" &
        tdd < vit$convert_mass_to_g(15, "mg") ~ "< 15 mg",
      intervention == "zinc" &
        tdd <= vit$convert_mass_to_g(30, "mg") ~ "15 - 30 mg",
      intervention == "zinc" &
        tdd > vit$convert_mass_to_g(30, "mg") ~ "> 30 mg",

      intervention == "placebo" ~ "placebo",
      intervention == "none" ~ "none",

      TRUE ~ NA_character_
    )
  ) %>%
  pivot_wider(
    id_cols = c("study", "group", "orig.tdd"),
    names_from = c("intervention.names"),
    names_sort = TRUE,
    values_from = c("dummy", "tdd", "dose_band"),
    values_fill = list(dummy = 0, tdd = 0, dose_band = NA_character_)
    # names_prefix = c("z.")
  ) %>%
  rename_with(~ sub("^dummy_", "z\\.", .x), starts_with("dummy_")) %>%
  rename_with(~ sub("^tdd_", "d\\.", .x), starts_with("tdd_")) %>%
  rename_with(~ sub("^dose_band_", "cd\\.", .x), starts_with("dose_band_")) %>%
  mutate(
    z.antidepressant = case_when(
      z.citalopram == 1 ~ 1,
      z.escitalopram == 1 ~ 1,
      z.imipramine == 1 ~ 1,
      z.fluoxetine == 1 ~ 1,
      z.nortriptyline == 1 ~ 1,
      z.amitriptyline == 1 ~ 1,
      z.SSRI == 1 ~ 1,
      # z.SSRI_TCA == 1 ~ 1,
      z.antidepressant == 1 ~ 1,
      .default = 0
    )
  ) %>%
  select(
    -c(
      z.amitriptyline,
      z.escitalopram,
      z.citalopram,
      z.imipramine,
      z.fluoxetine,
      z.nortriptyline,
      z.SSRI
    )
  ) %>%
  select(
    -c(
      d.amitriptyline,
      d.escitalopram,
      d.citalopram,
      d.imipramine,
      d.fluoxetine,
      d.nortriptyline,
      d.SSRI
    )
  ) %>%
  mutate(
    d.antidepressant = ifelse(z.antidepressant == 1, 1, d.antidepressant)
  ) %>%
  mutate(
    d.aerobic_exercise = ifelse(z.aerobic_exercise == 1, 1, d.aerobic_exercise)
  ) %>%
  mutate(
    cd.antidepressant = ifelse(
      z.antidepressant == 1,
      "various",
      cd.antidepressant
    )
  ) %>%
  mutate(
    cd.aerobic_exercise = ifelse(
      z.aerobic_exercise == 1,
      "N/A",
      cd.aerobic_exercise
    )
  ) %>%
  mutate(
    intervention = apply(select(., z.A:z.zinc) == 1, 1, function(x) {
      paste(names(select(., z.A:z.zinc))[x], collapse = ",")
    }),
    intervention = as.factor(intervention),
    tdd = apply(select(., d.A:d.zinc), 1, function(x) {
      paste0(
        sub("d\\.", "", names(select(., d.A:d.zinc))[which(x > 0)]),
        " (",
        x[which(x > 0)],
        " g)",
        collapse = ", "
      )
    }),
    tdd = ifelse(
      intervention == "z.placebo" | intervention == "z.none",
      NA_character_,
      tdd
    ),
    tdd = gsub("antidepressant (1 g)", "antidepressant (various)", tdd),
    tdd = gsub("aerobic_exercise \\(1 g\\)", "aerobic exercise (N/A)", tdd) %>%
      as.factor(),
    tdd.cat = apply(select(., cd.A:cd.zinc), 1, function(x) {
      paste0(
        sub("cd\\.", "", names(select(., cd.A:cd.zinc))[which(x != 0)]),
        " (",
        x[which(!is.na(x))],
        ")",
        collapse = ", "
      )
    }),
    tdd.cat = gsub(
      "antidepressant \\(1 g\\)",
      "antidepressant (various)",
      tdd.cat
    ),
    tdd.cat = ifelse(intervention == "z.placebo", "placebo (N/A)", tdd.cat),
    tdd.cat = ifelse(intervention == "z.none", "none (N/A)", tdd.cat),
    tdd.cat = gsub(
      "aerobic_exercise \\(N/A\\)",
      "aerobic exercise (N/A)",
      tdd.cat
    )
  ) %>%
  select(-c(starts_with("cd."))) %>%
  mutate(
    d.antidepressant = ifelse(z.antidepressant == 1, 0, d.antidepressant)
  ) %>%
  mutate(
    d.aerobic_exercise = ifelse(
      !is.na(d.aerobic_exercise),
      0,
      d.aerobic_exercise
    )
  )


#### add vitamin data back to full data ####
# clean other parts of data
full_data <- data %>%
  select(-starts_with("bias"), bias.overall) %>%
  select(-c(baseline.vitamin, end.vitamin)) %>%
  select(-c(notes, adverse.events)) %>%
  select(-c(population, selection.criteria, number.treatment.arms)) %>%
  select(-c(findings)) %>%
  left_join(
    vitamins,
    by = c("study" = "id", "intervention", "tdd" = "dose")
  ) %>%
  mutate(
    age = as.numeric(age),
    male = as.numeric(male) / 100,
    total.N = as.numeric(total.N),
    assigned.N = as.numeric(assigned.N),
    baseline.N = as.numeric(baseline.N),
    final.N = as.numeric(final.N),
    duration = as.numeric(duration),
    blinded = as.factor(blinded),
    target = as.factor(target),
    psych.dx = str_trim(psych.dx) %>% as.factor() %>% fct_na_level_to_value(""),
    vit.def.target = str_trim(vit.def.target) %>% as.factor() %>% fct_na_level_to_value(""),
    vit.def.status = str_trim(vit.def.status) %>% as.factor() %>% fct_na_level_to_value(""),
    calc.vit.def.target = as.factor(calc.vit.def.target),
    calc.vit.def.status = as.factor(calc.vit.def.status),
    pop.dx = str_trim(pop.dx) %>% as.factor() %>% fct_na_level_to_value(""),
    # Keep the extraction exactly as reported.  Completed/converted values are
    # deliberately stored in different fields so the imputation bank can never
    # overwrite an extracted number.
    baseline.outcome.mean_obs = as.numeric(baseline.outcome.mean),
    baseline.outcome.sd_obs = as.numeric(baseline.outcome.sd),
    final.outcome.mean_obs = as.numeric(final.outcome.mean),
    final.outcome.sd_obs = as.numeric(final.outcome.sd),
    final.outcome.se_obs = as.numeric(final.outcome.se),
    gain.score.mean_obs = as.numeric(gain.score.mean),
    gain.score.sd_obs = as.numeric(gain.score.sd),
    gain.score.se_obs = as.numeric(gain.score.se),
    final.outcome.sd = ifelse(
      is.na(final.outcome.sd),
      as.numeric(final.outcome.se) * sqrt(final.N),
      as.numeric(final.outcome.sd)
    ),
    gain.score.sd = ifelse(
      is.na(gain.score.sd) & flag == "gain scores",
      as.numeric(gain.score.se) * sqrt(final.N),
      as.numeric(gain.score.sd)
    ),
    final.outcome.mean = as.numeric(final.outcome.mean),
    baseline.outcome.mean = as.numeric(baseline.outcome.mean),
    baseline.outcome.sd = as.numeric(baseline.outcome.sd),
    gain.score.mean = as.numeric(gain.score.mean),
    # dummy = 1L,
    group = intervention,
    orig.dose = dose,
    orig.tdd = tdd,
    # dose = tdd,
    frequency = as.factor(frequency),
    adverse.rate = as.numeric(adverse.rate),
    adverse.count = as.numeric(adverse.count),
    adverse.censor.cut = as.numeric(adverse.censor.cut),
    adverse.total = as.numeric(adverse.total),
    adverse.censor.dir = ifelse(
      adverse.censor.dir == "",
      NA_character_,
      adverse.censor.dir
    )
  ) %>%
  select(-c(intervention, tdd)) %>%
  left_join(dose, by = c("study", "group", "orig.tdd")) %>%
  mutate(
    bias = factor(bias.overall, levels = c("low", "some concerns", "high"))
  ) %>%
  filter(flag != "duplicate" & flag != "unusable") %>%
  filter(
    !grepl(
      "z.omega-3|z.calcium|z.multinutrient|z.A|z.folinate|z.glycine|z.phosphatidylserine",
      intervention
    )
  ) %>%
  group_by(study, scale) %>%
  filter(n() > 1) %>%
  ungroup() %>%
  mutate(
    # psych.dx.temp = case_when(
    #   scale == "Beck Depression Inventory" & baseline.outcome.mean >= 14 ~ "depression",
    #   scale == "von Zersen mood scale (ZMS)" & baseline.outcome.mean >= 27 ~ "depression",
    #   scale == "PHQ-9" & baseline.outcome.mean >= 10 ~ "depression",
    #   scale == "MADRS" & baseline.outcome.mean >= 7 ~ "depression",
    #   scale == "BDI-II" & baseline.outcome.mean >= 14 ~ "depression",
    #   scale == "HAM-D" & baseline.outcome.mean >= 8 ~ "depression",
    #   scale == "HADS-D" & baseline.outcome.mean >= 8 ~ "depression",
    #   scale == "DASS-21, depression" & baseline.outcome.mean >= 5 ~ "depression",
    #   scale == "DASS-21, anxiety" & baseline.outcome.mean >= 4 ~ "anxiety",
    #   scale == "CES-D" & baseline.outcome.mean >= 16 ~ "depression",
    #   scale == "HAM-A" & baseline.outcome.mean >= 8 ~ "anxiety",
    #   scale == "SIGH-SAD" & baseline.outcome.mean >= 20 ~ "depression",
    #   scale == "BAI" & baseline.outcome.mean >= 8 ~ "anxiety",
    #   scale == "Log BAI" & baseline.outcome.mean >= log(8) ~ "anxiety",
    #   scale == "EPDS" & baseline.outcome.mean >= 10 ~ "depression",
    #   scale == "HADS-A" & baseline.outcome.mean >= 8 ~ "anxiety",
    #   scale == "GDS" & baseline.outcome.mean >= 10 ~ "depression",
    #   scale == "STAI-S" & baseline.outcome.mean >= 40 ~ "anxiety",
    #   scale == "depression per HADS-D" & baseline.outcome.mean >= 8 ~ "depression",
    #   scale == "SCAARED" & baseline.outcome.mean >= 25 ~ "anxiety",
    #   scale == "MFQ" & baseline.outcome.mean >= 27 ~ "depression",
    #   scale == "GAD-7" & baseline.outcome.mean >= 10 ~ "anxiety",
    #   scale == "AUC BDI-II" & baseline.outcome.mean >= 14 ~ "depression",
    #   scale == "AUC MADRS" & baseline.outcome.mean >= 7 ~ "depression",
    #   scale == "HRS" & baseline.outcome.mean >= 18 ~ "anxiety",   # assumes HRS = HAM-A
    #   scale == "Yasavage and Brink Depression Scale" & baseline.outcome.mean >= 10 ~ "depression",
    #   scale == "BDI" & baseline.outcome.mean >= 10 ~ "depression",
    #   scale == "GDS-15" & baseline.outcome.mean >= 5 ~ "depression",
    #   scale == "MDI" & baseline.outcome.mean >= 20 ~ "depression",
    #   scale == "STAI-T" & baseline.outcome.mean >= 40 ~ "anxiety",
    #   scale == "SF-36 MH" & baseline.outcome.mean >= -42 ~ "depression",
    #   scale == "DASS-42, depression" & baseline.outcome.mean >= 10 ~ "depression",
    #   scale == "DASS-42, anxiety" & baseline.outcome.mean >= 8 ~ "anxiety",
    #   scale == "ΗDRS" & baseline.outcome.mean >= 8 ~ "depression",
    #   scale == "HSCL-25" & baseline.outcome.mean >= 1.75 ~ "depression",
    #   scale == "HADS-D >= 8" & baseline.outcome.mean >= 8 ~ "depression",
    #   scale == "HADS-A >=8" & baseline.outcome.mean >= 8 ~ "anxiety",
    #   TRUE ~ as.character(psych.dx)
    # ),
    psych.dx.temp = vit$psych_dx_scale(scale, baseline.outcome.mean),
    psych.dx.depression = ifelse(psych.dx.temp == "depression", 1, 0),
    psych.dx.anxiety = ifelse(psych.dx.temp == "anxiety", 1, 0)
  ) %>%
  group_by(study) %>%
  mutate(
    psych.dx.depression = any(psych.dx.depression == 1),
    psych.dx.anxiety = any(psych.dx.anxiety == 1),
    psych.dx.scale = case_when(
      psych.dx.depression & psych.dx.anxiety ~ "depression, anxiety",
      psych.dx.depression ~ "depression",
      psych.dx.anxiety ~ "anxiety",
      TRUE ~ "neither"
    )
  ) %>%
  select(
    -c(
      psych.dx.temp,
      psych.dx.depression,
      psych.dx.anxiety,
      orig.tdd,
      group,
      bias.overall
    )
  ) %>%
  ungroup() %>%
  # group_by(study) %>%
  # mutate(vit.def = {
  #   parts <- c(vit.def, calc.vit.def.total) |>
  #     str_split(",\\s*") |>
  #     unlist()
  #   parts <- parts[!is.na(parts) & parts != ""] |> unique()
  #   if (length(parts) > 1) {
  #     parts <- parts[parts != "none"]
  #   }
  #   paste(parts, collapse = ", ")
  # }) %>%
  # ungroup() %>%
  # mutate(vit.def = as.factor(vit.def) %>% fct_na_level_to_value("")) %>%
  mutate(
    country = str_split(study, "\\/") %>% sapply(`[`, 3) %>% as.factor(),
    year = str_extract(study, "\\d{4}") %>% as.numeric(),
    author = str_extract(study, "[A-Z][a-z]+") %>% as.factor()
  ) %>%
  mutate(
    country = fct_recode(
      country,
      "USA" = "US",
      "Tanzania" = "Tanzania-USA",
      "Iran" = "Iran-USA",
      "China" = "Australia-China",
      "Australia" = "AUS",
      "UK" = "Wales"
    )
  ) %>%
  droplevels()
# 3 warnings generated around age (some are NA), some male % not given,
# and some labels persisting in recode that were removed in original excel
dplyr::last_dplyr_warnings()


#### Create data for analyses ####
# arm-level rows -> one SMD per arm against the study's reference arm.
# data-raw/build_imputation_bank.R runs the same function on each completed
# dataset.
dose_data <- vit$arms_to_contrasts(full_data)

{
  analysis_data <- dose_data %>%
    filter(
      !(study %in%
        c(
          "Gugger/2019/Switzerland",
          "Narula/2017/Canada",
          "Nguyen/2009/Guatemala",
          "Venkatasubramanian/2013/India",
          "Mozaffari-Khosravi/2013/Iran"
        ))
    )
}

#### get quality data ####
# Source of truth: third-reviewer adjudicated RoB 1 ratings (Rule A), built by data-raw/rob_adjudicate.R
quality <- readRDS("data/quality_adjudicated.rds") %>%
  distinct(study, .keep_all = TRUE)
stopifnot(
  "study missing from quality_adjudicated.rds" =
    all(unique(data$study) %in% as.character(quality$study))
)

full_data$bias <- quality$bias.overall[match(full_data$study, quality$study)]

quality2 <- quality %>%
  filter(study %in% analysis_data$study)

attr(quality2, "labels") <-
  c(labels[grep("Sequence", labels):grep("overall risk of bias", labels)])

attr(quality, "labels") <-
  c(labels[grep("Sequence", labels):grep("overall risk of bias", labels)])

analysis_data$bias <- quality2$bias.overall[match(
  analysis_data$study,
  quality2$study
)]

dose_data$bias <- quality$bias.overall[match(dose_data$study, quality$study)]

study_rm <- quality$study[!(quality$study %in% analysis_data$study)]
# Vyas/2023/US/2 is the pooled re-entry of Vyas/2023/US; list the trial once
study_rm <- study_rm[study_rm != "Vyas/2023/US/2"]
print(study_rm |> sort())


study_rm_dose <- quality$study[!(quality$study %in% dose_data$study)]
study_rm_dose <- study_rm_dose[study_rm_dose != "Vyas/2023/US/2"]
print(study_rm_dose |> sort())

attr(dose_data, "dropped_studies") <- tibble::tibble(
  step = "final cleaning",
  study = sort(study_rm_dose)
)

attr(full_data, "dropped_studies") <- tibble::tibble(
  step = "final cleaning",
  study = sort(study_rm)
)

# Vyas 2023 (VITAL clinic sub-cohort) is a 2x2 factorial of vitamin D and fish
# oil. Outcomes are only reported for vitamin D vs placebo pooled over fish oil
# (354 vs 366; half of each group on fish oil), not for the arms without it.
# Both entries are dropped by `flag` in raw_clean.csv: Vyas/2023/US (by arm) is
# "duplicate" and Vyas/2023/US/2 (pooled) is "unusable". Okereke 2020 (same
# parent trial) was excluded at full-text review for fish oil.
dropped_notes <- tibble::tibble(
  step = c(
    "Multinutrient intervention",
    "Multinutrient intervention",
    "Multinutrient intervention",
    "Duplicate data",
    "Duplicate data. Also had treatments in exclusion criteria",
    "Data not usable: did not report means in each group",
    "Data not usable: did not provide depression or anxiety scale on inclusion list",
    "Data not usable: did not provide depression or anxiety scale on inclusion list",
    "Duplicate data",
    "Data not usable: did not report means in each group",
    "Data not usable: factorial trial with fish oil; vitamin D results not reported separately for participants not receiving fish oil"
  ),
  study = c(
    "Kennedy/2011/UK",
    "Katta/2023/New Zealand",
    "Mech/2016/USA",
    "Kaviani/2020/Iran",
    "Khajehnasiri/2015/Iran",
    "Calissendorff/2015/Sweden",
    "Muhihi/2022/Tanzania-USA",
    "Siahbazi/2017/Iran",
    "Wang/2023/AUS",
    "Alghamdi/2020/Saudi Arabia",
    "Vyas/2023/US"
  ),
) |>
  dplyr::arrange(study)

attr(full_data, "dropped_studies") <- dplyr::rows_upsert(
  attr(full_data, "dropped_studies"),
  dropped_notes,
  by = "study"
)

attr(dose_data, "dropped_studies") <- dplyr::rows_upsert(
  attr(dose_data, "dropped_studies"),
  dropped_notes,
  by = "study"
)

# check all studies have comparators
stopifnot(
  "one or more studies don't have comparitors" = all(
    analysis_data$study %>% table() %>% `>`(1)
  )
)

# check all studies have comparators
stopifnot(
  "one or more studies don't have comparitors" = all(
    dose_data$study %>% table() %>% `>`(1)
  )
)

#### Save Data ####
saveRDS(full_data, "data/vitamins_full.rds")
# saveRDS(analysis_data, "data/vitamins.rds")
saveRDS(dose_data, "data/vitamins.rds")
saveRDS(quality, "data/quality.rds")
