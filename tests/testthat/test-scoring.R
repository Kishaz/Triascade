P <- ASSETS$panel
E <- EXAMPLE[, 1:12]

test_that("singscore layer scores stay within their theoretical ranges", {
  s <- score_singscore(E, P)
  expect_equal(nrow(s), ncol(E))
  expect_true(all(abs(s$Sensory) <= 0.5))
  expect_true(all(abs(s$Integration) <= 1 & abs(s$Execution) <= 1))
})

test_that("a tumor's singscore does not depend on the other tumors", {
  together <- score_singscore(E, P)
  alone    <- score_singscore(E[, 3, drop = FALSE], P)
  expect_equal(unlist(alone[1, LAYERS]), unlist(together[3, LAYERS]))
})

test_that("singscore is invariant to monotone transforms of expression", {
  lin <- 2^E - 1
  expect_equal(score_singscore(lin, P)[, LAYERS], score_singscore(E, P)[, LAYERS])
})

test_that("raising activating genes raises the layer score", {
  up <- E; g <- intersect(toupper(P$INTPOS), rownames(up))
  up[g, ] <- up[g, ] + 5
  expect_true(all(score_singscore(up, P)$Integration > score_singscore(E, P)$Integration))
})

test_that("cohort-median scores count genes coded high", {
  s <- score_cohort_median(EXAMPLE, P)
  expect_true(all(s$Sensory >= 0 & s$Sensory <= length(P$SENSORY)))
  expect_true(all(s$Integration >= -length(P$INTNEG) & s$Integration <= length(P$INTPOS)))
  expect_true(all(s$Sensory == round(s$Sensory)))
})

test_that("identifier harmonization recovers versioned Ensembl IDs and lower-case symbols", {
  x <- E[, 1:2]; rn <- rownames(x)
  rn[rn == "CXCL9"] <- "cxcl9"
  ens <- names(ASSETS$alias_map)[ASSETS$alias_map == "GZMB" & grepl("^ENSG", names(ASSETS$alias_map))][1]
  skip_if(is.na(ens), "no Ensembl alias for GZMB in the asset")
  rn[rn == "GZMB"] <- paste0(ens, ".7"); rownames(x) <- rn
  h <- harmonize(x, ASSETS)
  expect_true(all(c("CXCL9", "GZMB") %in% rownames(h$E)))
  expect_equal(h$coverage, harmonize(E[, 1:2], ASSETS)$coverage)
})
