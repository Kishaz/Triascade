# Loads the scoring modules exactly as the app does. Tests run from tests/testthat/.
ROOT <- normalizePath(file.path("..", ".."))
APP  <- file.path(ROOT, "app")
local({ owd <- setwd(APP); on.exit(setwd(owd))
  source("ici_locked_reference.R", local = globalenv())
  source("score_cohort.R", local = globalenv()) })

ASSETS  <- readRDS(file.path(APP, "references", "ICI_v2_singscore.rds"))
EXAMPLE <- local({ x <- read.csv(file.path(APP, "example_cohort.csv"), check.names = FALSE)
  m <- as.matrix(x[, -1]); rownames(m) <- x[[1]]; m })
