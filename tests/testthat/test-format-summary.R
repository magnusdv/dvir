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
  expect_equal(s$Family, c("F1", "F1", "F2"))
  expect_equal(s$Missing, c("M2", "M1", "M3"))
})

test_that("AM family selection subsets candidates while retaining PM rows", {
  a = amDrivenDVI(example2, fams = "F2", verbose = FALSE)
  b = amDrivenDVI(example2, fams = 2, verbose = FALSE)
  d = subsetDVI(example2, am = "F2", removeUnpairedPM = FALSE, verbose = FALSE)
  expect_equal(a, b)
  expect_equal(a, amDrivenDVI(d, verbose = FALSE))
  expect_equal(a$summary$AM$Missing, "M3")
  expect_equal(a$summary$PM$Sample, names(example2$pm))
  expect_true(all(is.na(a$summary$PM$Missing[1:2])))
})


test_that("Joint analysis reports no match when all GLRs are below one", {
  afr = c("1" = 0.1, "2" = 0.9)
  pm = singleton("V", sex = 1) |> addMarker(geno = "2/2", afreq = afr, name = "m")
  am = nuclearPed(father = "fa", mother = "mo", children = c("M1", "M2"), sex = c(1, 1)) |>
    addMarker(fa = "1/2", mo = "1/2", afreq = afr, name = "m")
  dvi = dviData(pm, am, missing = c("M1", "M2"))
  res = dviSolve(dvi, verbose = FALSE)$AM
  expect_equal(res$GLR, rep(1/(4 * 0.9^2), 2))
  expect_equal(res$Conclusion, rep("No match", 2))
})
