test_that("Pairwise LRs and eligible pairings in example2", {
  s = pairwiseLR(example2, limit = 2, verbose = FALSE)
  expected = matrix(c(1, 0, NA, 1, 5, NA, NA, NA, 5), 3, byrow = TRUE,
                    dimnames = list(paste0("V", 1:3), paste0("M", 1:3)))
  expect_equal(s$LRmatrix, expected)

  # The limit filters the pairings, leaving the LR matrix intact
  expect_equal(s$pairings$V1, "*")
  expect_setequal(s$pairings$V2, c("*", "M2"))
  expect_setequal(s$pairings$V3, c("*", "M3"))
})

test_that("Identifying M2 makes M1 undisputed in the next step", {
  a = findUndisputed(example2, threshold = 5, verbose = FALSE)
  expect_equal(a$summary$Missing, "M3")

  b = findUndisputed(example2, threshold = 2, verbose = FALSE)
  s = b$summary
  expect_equal(s$Missing, c("M2", "M3", "M1"))
  expect_equal(s$Sample, c("V2", "V3", "V1"))
  expect_equal(s$LR, c(5, 5, 10))
  expect_equal(s$Conclusion, rep("Match (LR)", 3))
  expect_equal(s$Comment, paste("Undisputed, step", c(1, 1, 2)))
  expect_length(b$dviReduced$pm, 0)
  expect_length(b$dviReduced$pairings, 0)
})

test_that("One exclusion removes a pairing without removing either individual", {
  s = findExcluded(example2, maxIncomp = 0, verbose = FALSE)
  expect_equal(s$exclusionMatrix["V1", "M2"], 1)
  expect_false("M2" %in% s$dviReduced$pairings$V1)
  expect_length(s$excluded$sample, 0)
  expect_length(s$excluded$missing, 0)
})

test_that("Strict identification of V2 leaves V1 without candidates", {
  d = subsetDVI(example2, pm = c("V1", "V2"), missing = "M2", verbose = FALSE)
  s = findUndisputed(d, threshold = 2, strict = TRUE, verbose = FALSE)$summary
  expect_equal(s$Sample, c("V2", "V1"))
  expect_equal(s$Conclusion, c("Match (LR)", "No candidates"))
  expect_equal(s$Comment, c("Undisputed, step 1 (strict)", "No remaining pairings"))
})
