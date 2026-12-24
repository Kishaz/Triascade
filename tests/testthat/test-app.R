test_that("the Shiny app builds", {
  skip_if_not_installed("shiny"); skip_if_not_installed("bslib")
  owd <- setwd(APP); on.exit(setwd(owd))
  app <- shiny::shinyAppDir(".")
  expect_s3_class(app, "shiny.appobj")
})

test_that("the input reader accepts CSV and TSV", {
  owd <- setwd(APP); on.exit(setwd(owd))
  env <- new.env(); source("app.R", local = env)
  x <- EXAMPLE[1:50, 1:3]
  f_csv <- tempfile(fileext = ".csv"); f_tsv <- tempfile(fileext = ".tsv")
  write.csv(data.frame(gene = rownames(x), x, check.names = FALSE), f_csv, row.names = FALSE)
  write.table(data.frame(gene = rownames(x), x, check.names = FALSE), f_tsv, sep = "\t", row.names = FALSE, quote = FALSE)
  for (f in c(f_csv, f_tsv)) {
    d <- env$read_expr_file(f, basename(f))
    expect_equal(dim(d), dim(x)); expect_equal(rownames(d), rownames(x))
  }
})
