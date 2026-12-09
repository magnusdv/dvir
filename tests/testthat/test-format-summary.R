test_that("fixed identifications and unfilled rows share the same ordering", {
  dvi = setPairing(example2, c(V1 = "M1"), prune = FALSE, verbose = FALSE)$dviReduced
  dvi$missing = rev(dvi$missing)
  dvi$pm = rev(dvi$pm)
  am = formatSummary(list(dvi$identifications), "AM", dvi = dvi)
  pm = formatSummary(list(dvi$identifications), "PM", dvi = dvi)

  expect_equal(am$Family, c("F1", "F1", "F2"))
  expect_equal(am$Missing, c("M1", "M2", "M3"))
  expect_equal(pm$Sample, c("V1", "V2", "V3"))
  expect_equal(am$Sample, c("V1", NA, NA))
  expect_equal(pm$Missing, c("M1", NA, NA))
})

test_that("identifications from a removed family are not placed last", {
  dvi = setPairing(example2, c(V2 = "M2", V1 = "M1"), verbose = FALSE)$dviReduced
  am = formatSummary(list(dvi$identifications), "AM", dvi = dvi)
  pm = formatSummary(list(dvi$identifications), "PM", dvi = dvi)

  expect_equal(names(dvi$am), "F2")
  expect_equal(am$Family, c("F1", "F1", "F2"))
  expect_equal(am$Missing, c("M1", "M2", "M3"))
  expect_equal(pm$Sample, c("V1", "V2", "V3"))
})

test_that("dviSolve combines fixed and computed identifications in order", {
  dvi = setPairing(example2, c(V1 = "M1"), prune = FALSE, verbose = FALSE)$dviReduced
  res = dviSolve(dvi, threshold = 2, verbose = FALSE)

  expect_equal(res$AM$Family, c("F1", "F1", "F2"))
  expect_equal(res$AM$Missing, c("M1", "M2", "M3"))
  expect_equal(res$PM$Sample, c("V1", "V2", "V3"))
  expect_equal(which(res$AM$Conclusion == "Provided"), 1L)
  expect_equal(which(res$PM$Conclusion == "Provided"), 1L)
})

test_that("dviSolve retains all identifications when no active samples remain", {
  dvi = setPairing(example2, c(V3 = "M3", V2 = "M2", V1 = "M1"),
                   prune = FALSE, verbose = FALSE)$dviReduced
  res = dviSolve(dvi, detailedOutput = TRUE, verbose = FALSE)

  expect_equal(res$AM$Missing, c("M1", "M2", "M3"))
  expect_equal(res$PM$Sample, c("V1", "V2", "V3"))
  expect_equal(res$AM$Conclusion, rep("Provided", 3))
  expect_equal(res$PM$Conclusion, rep("Provided", 3))
  expect_null(res$LRmatrix)
  expect_length(res$jointTables, 0)
})

test_that("Pairwise classification accounts for row and column competitors", {
  m = matrix(c(2000, 1000, 0.1, 0.1, 3000, 0.1, 2, 1, 1000), 3, byrow = TRUE,
             dimnames = list(paste0("V", 1:3), paste0("M", 1:3)))
  expected = c("Disputed", "Disputed", "Probable")
  expect_equal(.pairwiseSummary(m, rownames(m), 1000)$Conclusion, expected)
  expect_equal(.pairwiseSummary(t.default(m), colnames(m), 1000)$Conclusion, expected)
  expect_equal(.pairwiseSummary(m, "V3", 1000, strict = TRUE)$Conclusion, "Disputed")
  s = .pairwiseSummary(m, "V1", 1000, identified = c(M2 = "identified as V2"), omit = "V2")
  expect_equal(s$Conclusion, "Probable")
  expect_match(s$Comment, "M2 (LR=1e+03) identified as V2", fixed = TRUE)
})

test_that("heli reports competing samples as disputed", {
  r = dviSolve(heli, verbose = FALSE)
  expect_equal(r$AM$Conclusion[r$AM$Missing == "MP1"], "Disputed")
  expect_equal(r$PM$Conclusion[match(c("PM1", "PM4", "PM5", "PM6"), r$PM$Sample)], rep("Disputed", 4))
  expect_equal(r$PM$Conclusion[match(c("PM2", "PM3"), r$PM$Sample)], rep("Match (GLR)", 2))
})

test_that("Skipping joint analysis retains pairwise results", {
  a = dviSolve(fire, joint = FALSE, detailedOutput = TRUE, verbose = FALSE)
  b = dviSolve(fire, maxAssign = 1, detailedOutput = TRUE, verbose = FALSE)
  expect_equal(a$AM$LR, unname(apply(a$LRmatrix, 2, max, na.rm = TRUE)))
  expect_equal(a$AM$Sample, rep("V1", 3))
  expect_equal(a$AM$Sample, b$AM$Sample)
  expect_equal(a$AM$LR, b$AM$LR)
  expect_equal(a$PM, b$PM)
  expect_length(b$jointTables, 0)
})

test_that("pairwise tables show up to two tied IDs when the best LR exceeds one", {
  m = matrix(c(2, 2, 2, 1, 1, 1, NA, NA, NA), 3,
             dimnames = list(paste0("V", 1:3), paste0("M", 1:3)))
  a = .amDrivenPairwise(example2, 1000, m)
  expect_equal(a$Sample, c("V1/V2/...", NA, NA))
  expect_equal(a$LR, c(2, 1, NA))

  m[] = t.default(m)
  p = .pmDrivenDVI(example2, 1000, m)
  expect_equal(p$Missing, c("M1/M2/...", NA, NA))
  expect_equal(p$Family, c("F1/F2", NA, NA))
  expect_equal(p$LR, a$LR)
})

test_that("inconclusive joint GLRs follow missing-person IDs", {
  d = example2
  d$missing = rev(d$missing)
  s = dviSolve(d, verbose = FALSE)$AM
  expect_equal(s$GLR, c(10, 50, NA))
})
