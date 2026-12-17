test_that("The two possible mother-daughter assignments have support 3:1", {
  # R is M1's mother and M2's grandmother
  afr = c("1" = 0.01, "2" = 0.002, "3" = 0.988)
  am = nuclearPed(mother = "R", children = "M1", sex = 2) |>
    addDaughter(parents = c("A", "M1"), id = "M2", verbose = FALSE) |>
    addMarker(R = "1/2", afreq = afr, name = "m")
  pm = singletons(c("V1", "V2"), sex = 2) |>
    addMarker(V1 = "1/1", V2 = "1/2", afreq = afr, name = "m")
  d = dviData(pm, am, c("M1", "M2"))

  # Joint LRs are 7500 and 2500, best single pairing has LR 150
  a = dviSolve(d, threshold = 20, verbose = FALSE)
  expect_equal(a$AM$Conclusion, rep("Group match", 2))
  expect_equal(a$AM$GLR, c(50, 50))
  expect_true(all(is.na(a$AM$LR)))
  expect_equal(a$AM$Comment, c("V2 favoured (3:1)", "V1 favoured (3:1)"))
  expect_equal(a$PM$Comment, c("M2 favoured (3:1)", "M1 favoured (3:1)"))

  # Lowering T to 3 resolves both identities
  b = dviSolve(d, threshold = 3, verbose = FALSE)
  expect_equal(b$AM$Conclusion, rep("Match (GLR)", 2))
  expect_equal(b$AM$Sample, c("V2", "V1"))

  # A higher threshold2 must not undo accepted individual matches
  r = dviSolve(d, threshold = 3, threshold2 = 10, verbose = FALSE)
  expect_equal(r$AM, b$AM)

  # Raising T to 100 gives a probable group only
  p = .complexFamDVI(d, threshold = 100)
  expect_equal(p$PM$Conclusion, rep("Group probable", 2))
  expect_length(p$identifiedPM, 0)

  # One sample, two possible identities
  one = .complexFamDVI(subsetDVI(d, pm = "V2", verbose = FALSE), threshold = 20)
  expect_equal(one$PM$Missing, "M1/M2")
  expect_equal(one$PM$Comment, "V2 matches {M1,M2}. Best: M1 (1.99:1).")
  expect_equal(one$AM$LR, c(150, 75.5))
  expect_equal(one$PM$LR, 150)
  expect_equal(names(one$identifiedPM), "V2")
  expect_length(one$identifiedAM, 0)
})

test_that("Three brothers can be recovered together or in part", {
  # Each child contributes a factor of 0.25 / 0.01^2
  afr = c("1" = 0.01, "2" = 0.99)
  miss = paste0("M", 1:3)
  am = nuclearPed(children = miss, sex = 1, father = "fa", mother = "mo") |>
    addMarker(fa = "1/2", mo = "1/2", afreq = afr, name = "m")
  pm = singletons(paste0("V", 1:3), sex = 1) |>
    addMarker(V1 = "1/1", V2 = "1/1", V3 = "1/1", afreq = afr, name = "m")

  a = dviSolve(dviData(pm, am, miss), threshold = 1000, verbose = FALSE)
  expect_equal(a$AM$Sample, rep("V1/V2/V3", 3))
  expect_equal(a$PM$Missing, rep("M1/M2/M3", 3))
  expect_equal(a$AM$Conclusion, rep("Group match", 3))
  expect_equal(a$AM$GLR, rep(2500, 3))
  expect_equal(a$AM$Comment, rep("Symmetric: {M1,M2,M3} = {V1,V2,V3}", 3))

  # Both samples belong to the family but no brother is individually identified
  two = .complexFamDVI(dviData(pm[1:2], am, miss), threshold = 1000)
  expect_equal(two$AM$Comment, rep("Symmetric: {V1,V2} match {M1,M2,M3}", 3))
  expect_equal(names(two$identifiedPM), c("V1", "V2"))
  expect_length(two$identifiedAM, 0)

  one = .complexFamDVI(dviData(pm[1], am, miss), threshold = 1000)
  expect_equal(one$PM$Comment, "Symmetric: V1 matches {M1,M2,M3}")
})

test_that("A three-way group requires all six assignments", {
  # Three cyclic permutations cover every pairing but only half the assignments
  j = data.frame(V1 = c("M1", "M2", "M3", "M1", "M2", "M3", "*"),
                 V2 = c("M2", "M3", "M1", "M3", "M1", "M2", "*"),
                 V3 = c("M3", "M1", "M2", "M2", "M3", "M1", "*"))
  v = names(j)
  m = paste0("M", 1:3)
  j[["LR[1:k]"]] = c(1, 1, 1, 20, 30, 40, 1000)
  expect_length(groupGLR(j, v, m, 10, 5), 0)

  g = groupGLR(j, v, m, 100, 10)
  expect_equal(g[[1]]$GLR, 1000)
  expect_false(g[[1]]$symmetric)
  s = .groupSummary(g[[1]], accepted = TRUE, am = fire$am, joint = j, LRmatrix = NULL)
  expect_equal(s$AM$Comment, rep("{M1,M2,M3} = {V1,V2,V3} (unequal support)", 3))

  # Symmetry requires a strict ratio below 1.0005 across all six assignments
  j[["LR[1:k]"]][4:6] = 1.00049
  expect_true(groupGLR(j, v, m, 100, 10)[[1]]$symmetric)
  j[["LR[1:k]"]][6] = 1.0005
  expect_false(groupGLR(j, v, m, 100, 10)[[1]]$symmetric)
})

test_that("Swapping a second pair does not affect support for the first", {
  # Two disjoint pairs, with the first swap only in row 3 for V1/V2
  j = data.frame(V1 = c("M1", "M1", "M2", "M2", "*"),
                 V2 = c("M2", "M2", "M1", "M1", "*"),
                 V3 = c("M3", "M4", "M3", "M4", "*"),
                 V4 = c("M4", "M3", "M4", "M3", "*"))
  v = names(j)
  j[["LR[1:k]"]] = c(1, 1, 5, 5, 1000)
  groups = groupGLR(j, v, paste0("M", 1:4), 100, 10)
  expect_length(groups, 2)
  expect_equal(groups[[1]]$ratio, 5)
  expect_true(groups[[2]]$symmetric)
})
