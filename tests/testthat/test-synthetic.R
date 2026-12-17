# One missing child with two typed parents
trio_dvi = function(geno = "1/1", parents = c("1/2", "1/2")) {
  afr = c("1" = 0.1, "2" = 0.9)
  pm = singleton("V", sex = 1) |>
    addMarker(geno = geno, afreq = afr, name = "m")
  am = nuclearPed(father = "fa", mother = "mo", children = "M", sex = 1) |>
    addMarker(geno = c(parents, NA), afreq = afr, name = "m")
  dviData(pm, am, "M")
}

test_that("The two homozygotes give LR = 1/(4p^2) for the corresponding allele", {
  a = dviSolve(trio_dvi("1/1"), threshold = 10, verbose = FALSE)
  expect_equal(a$AM$LR, 25)
  expect_equal(a$AM$Conclusion, "Match (LR)")
  expect_equal(a$PM$Conclusion, a$AM$Conclusion)

  b = dviSolve(trio_dvi("2/2"), threshold = 10, verbose = FALSE)
  expect_equal(b$AM$LR, 1/(4 * 0.9^2))
  expect_equal(b$AM$Conclusion, "No match")
  expect_equal(b$PM$Conclusion, b$AM$Conclusion)
})

test_that("Genetic exclusion differs from having no compatible pairings", {
  d = trio_dvi("2/2", parents = c("1/1", "1/1"))
  s = dviSolve(d, maxIncomp = 0, verbose = FALSE)
  expect_equal(s$AM$Conclusion, "Excluded")
  expect_equal(s$PM$Conclusion, "Excluded")

  # No genetic comparison is possible if the pairing is disallowed
  e = findExcluded(d, pairings = list(V = "*"), verbose = FALSE)$summary
  expect_equal(e$AM$Conclusion, "No candidates")
  expect_equal(e$PM$Conclusion, "No candidates")
  expect_equal(e$PM$Comment, "No compatible pairings")
})

test_that("Manual identification removes completed families", {
  a = setPairing(trio_dvi(), c(V = "M"), verbose = FALSE)
  expect_length(a$dviReduced$pm, 0)
  expect_length(a$dviReduced$missing, 0)
  expect_identical(a$dviReduced$identifications, a$summary)

  b = setPairing(example2, c(V3 = "M3"), verbose = FALSE)
  expect_equal(b$summary$Conclusion, "Provided")
  expect_equal(names(b$dviReduced$am), "F1")
  expect_equal(b$dviReduced$missing, c("M1", "M2"))
  expect_equal(names(b$dviReduced$pm), c("V1", "V2"))
})

test_that("Successive manual identifications retain only analysis fields", {
  a = setPairing(example2, c(V3 = "M3"), prune = FALSE, verbose = FALSE)
  b = setPairing(a$dviReduced, c(V1 = "M1"), prune = FALSE, verbose = FALSE)
  ids = b$dviReduced$identifications
  expect_named(ids, c("Family", "Missing", "Sample", "Conclusion", "Comment"))
  expect_equal(ids, rbind(a$summary, b$summary))
  expect_equal(names(b$dviReduced$pm), "V2")
})

test_that("Initial nonidentifiability accounts for removed PM samples", {
  afr = c("1" = 0.1, "2" = 0.9)
  pm = singletons(c("V1", "V2"), sex = 1:2) |>
    addMarker(V1 = "1/1", V2 = "1/1", afreq = afr, name = "m")
  am1 = nuclearPed(father = "fa", mother = "mo", children = "M1", sex = 1) |>
    addMarker(geno = c("1/2", "1/2", NA), afreq = afr, name = "m")
  am2 = singleton("M2", sex = 2) |>
    addMarker(afreq = afr, name = "m")
  dvi = dviData(pm, list(F1 = am1, F2 = am2), c("M1", "M2"))

  res = dviSolve(dvi, threshold = 10, verbose = FALSE)
  expect_equal(res$AM$Conclusion, c("Match (LR)", "Nonidentifiable"))
  expect_equal(res$AM$Comment[2], "No references in family")
  expect_equal(res$PM$Conclusion, c("Match (LR)", "No candidates"))
  expect_equal(res$PM$Comment[2], "No remaining pairings")
})

test_that("Excluding a child can make the missing mother nonidentifiable", {
  afr = c("1" = 0.01, "2" = 0.99)
  am = nuclearPed(father = "Father", mother = "Mother", children = "Child", sex = 1) |>
    addMarker(geno = c("1/1", NA, NA), afreq = afr, name = "m")
  pm = singletons(c("V1", "V2"), sex = 1:2) |>
    addMarker(V1 = "2/2", V2 = "1/1", afreq = afr, name = "m")
  dvi = dviData(pm, am, c("Mother", "Child"))
  expect_length(findNonidentifiable(dvi)$nonidentifiable, 0)

  res = dviSolve(dvi, maxIncomp = 0, detailedOutput = TRUE, verbose = FALSE)
  expect_equal(res$AM$Missing, c("Mother", "Child"))
  expect_equal(res$AM$Conclusion, c("Nonidentifiable", "Excluded"))
  expect_equal(res$AM$Comment, c("After excluding Child", "1+ inconsistencies"))
  expect_equal(res$PM$Conclusion, c("Excluded", "No candidates"))
  expect_equal(res$PM$Comment, c("1+ inconsistencies", "No remaining pairings"))
  expect_null(res$LRmatrix)

  # Identification of the child adds reference data instead
  pm = singletons(c("V1", "V2"), sex = 1:2) |>
    addMarker(V1 = "1/1", V2 = "1/1", afreq = afr, name = "m")
  dvi = dviData(pm, am, c("Mother", "Child"))
  res = dviSolve(dvi, threshold = 10, maxIncomp = 0, verbose = FALSE)
  expect_equal(res$AM$Conclusion, rep("Match (LR)", 2))
  expect_equal(res$AM$Sample, c("V2", "V1"))
})
