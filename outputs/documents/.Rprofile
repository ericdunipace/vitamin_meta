# Load the root project's renv when rendering from outputs/documents/
local({
  root <- normalizePath("../..", mustWork = FALSE)
  activate <- file.path(root, "renv", "activate.R")
  if (file.exists(activate)) {
    old <- setwd(root)
    on.exit(setwd(old), add = TRUE)
    source(activate, local = TRUE)
  }
})
