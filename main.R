library(here)

RUN_LOO <- TRUE # set TRUE for full reloo (adds ~6-8h; Appendix LOO tables only)

# source(here("R", "data_clean.R")) # only if want to rebuild data
source(here("R", "data.R"))
source(here("R", "analysis.R"))
source(here("R", "sensitivity.R"))
source(here("R", "secondary.R"))
source(here("R", "tables.R"))
source(here("R", "figures.R"))

cli::cli_inform("Rendering manuscript and appendix")
quarto::quarto_render(here("outputs", "documents"), output_format = "all")
