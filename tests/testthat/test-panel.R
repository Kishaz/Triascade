test_that("the panel CSV defines 98 genes in five gene sets", {
  P <- load_panel(file.path(ROOT, "analysis", "ICI_98gene_panel.csv"))
  expect_named(P, c("SENSORY", "INTPOS", "INTNEG", "EXECPOS", "EXECNEG"))
  expect_equal(unname(lengths(P)), c(21L, 21L, 20L, 19L, 19L))
  expect_equal(length(unique(unlist(P))), 98L)
})

test_that("the app's panel asset matches the panel CSV", {
  P <- load_panel(file.path(ROOT, "analysis", "ICI_98gene_panel.csv"))
  for (s in names(P)) expect_setequal(toupper(ASSETS$panel[[s]]), toupper(P[[s]]))
  expect_setequal(ASSETS$panel_genes, unique(toupper(unlist(P))))
  expect_equal(ASSETS$n_genes, 98L)
})

test_that("every module gene is a panel gene", {
  M <- read.csv(file.path(ROOT, "analysis", "ICI_98_module_assignment.csv"))
  expect_true(all(toupper(M[[1]]) %in% ASSETS$panel_genes))
})

test_that("the analysis and app copies of the scoring module are identical", {
  a <- readLines(file.path(ROOT, "analysis", "ici_locked_reference.R"))
  b <- readLines(file.path(APP, "ici_locked_reference.R"))
  expect_identical(a, b)
})

test_that("the panel file is labeled with its panel version", {
  expect_equal(ASSETS$version, "ICI panel v1")
  expect_equal(ASSETS$panel_version, "v1")
  expect_equal(ASSETS$method, "singscore")
})
