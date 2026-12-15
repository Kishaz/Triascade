ARCH <- c("intact", "cold", "blocked", "execution-impaired")

test_that("an upload of at least MIN_COMPARE_N tumors is its own comparison set", {
  r <- score_uploaded(EXAMPLE[, 1:MIN_COMPARE_N], ASSETS)
  expect_equal(r$basis, "upload")
  expect_true(all(r$scores$archetype %in% ARCH))
  expect_equal(nrow(r$scores), MIN_COMPARE_N)
})

test_that("a smaller upload gets raw scores only and no archetype", {
  r <- score_uploaded(EXAMPLE[, 1:(MIN_COMPARE_N - 1)], ASSETS)
  expect_equal(r$basis, "none")
  expect_true(all(is.na(r$scores$archetype)))
  expect_false(anyNA(r$scores$Integration_raw))
  expect_match(r$basis_note, "At least|need at least")
})

test_that("a single patient is called against a matched reference set", {
  r <- score_uploaded(EXAMPLE[, 1, drop = FALSE], ASSETS, ref = EXAMPLE[, 2:41])
  expect_equal(r$basis, "reference")
  expect_equal(r$basis_n, 40)
  expect_true(r$scores$archetype %in% ARCH)
})

test_that("a reference set below MIN_COMPARE_N is not used", {
  r <- score_uploaded(EXAMPLE[, 1, drop = FALSE], ASSETS, ref = EXAMPLE[, 2:10])
  expect_equal(r$basis, "none")
})

test_that("a patient's raw scores are the same alone and inside a cohort", {
  alone  <- score_uploaded(EXAMPLE[, 5, drop = FALSE], ASSETS)$scores
  cohort <- score_uploaded(EXAMPLE, ASSETS)$scores
  cols <- paste0(LAYERS, "_raw")
  expect_equal(unlist(alone[1, cols]), unlist(cohort[5, cols]))
})

test_that("the example cohort covers the full panel and a whole-transcriptome background", {
  r <- score_uploaded(EXAMPLE, ASSETS)
  expect_equal(r$coverage, r$n_panel)
  expect_true(r$background_ok)
})
