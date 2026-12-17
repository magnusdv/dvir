test_that("Fire identifies M1 individually and M2 and M3 as a group", {
  log = capture.output({
    s = dviSolve(fire, detailedOutput = TRUE)
  })
  expect_true("Number of assignments: 34 (exact)" %in% log)
  a = s$AM
  p = s$PM
  expect_equal(a$Sample, c("V1", "V2/V3", "V2/V3"))
  expect_equal(p$Missing, c("M1", "M2/M3", "M2/M3"))
  expect_equal(a$Conclusion, c("Match (GLR)", "Group match", "Group match"))
  group = "Symmetric, full sibs: {M2,M3} = {V2,V3}"
  expect_equal(a$Comment, c("Joint: {M1,M2,M3}", group, group))
  same = c("Conclusion", "Comment", "GLR")
  expect_equal(p[same], a[same])

  # The two best assignments differ only by swapping the siblings
  j = s$jointTables$F1
  expect_equal(nrow(j), 34)
  expect_equal(j$LR[1], 1.817622e12, tolerance = 1e-6)
  expect_equal(j$V1[1:2], c("M1", "M1"))
  expect_setequal(j$V2[1:2], c("M2", "M3"))
  expect_equal(j$V3[1:2], rev(j$V2[1:2]))
  expect_equal(j[["LR[1:k]"]][1:2], c(1, 1))
  expect_equal(a$GLR, c(70582.39, 2947149.10, 2947149.10), tolerance = 1e-6)

  # The largest LR within the group is different for V2 and V3
  expect_equal(a$LR, c(121.347585, 36.563503, 36.563503), tolerance = 1e-6)
  expect_equal(p$LR, c(121.347585, 36.563503, 1.312181), tolerance = 1e-6)
})

test_that("Raising the threshold changes the conclusions for fire", {
  a = dviSolve(fire, threshold = 1e5, verbose = FALSE)
  b = dviSolve(fire, threshold = 3e6, detailedOutput = TRUE, verbose = FALSE)
  expect_equal(a$AM$Conclusion, c("Probable (GLR)", "Group match", "Group match"))
  expect_equal(b$AM$Conclusion, c("Inconclusive", "Group probable", "Group probable"))
  expect_equal(b$PM$Conclusion, b$AM$Conclusion)
  expect_equal(b$AM$GLR, a$AM$GLR)

  # V1 has a larger pairwise LR for M2, but its best GLR is for M1
  expect_equal(b$PM$Missing[1], "M1")
  expect_equal(b$PM$LR[1], b$LRmatrix["V1", "M1"])

  # Above the group GLR, the siblings have individual GLRs of one
  r = dviSolve(fire, threshold = 3e6, threshold2 = 3e6, verbose = FALSE)
  expect_equal(r$AM$Conclusion, rep("Inconclusive", 3))
  expect_equal(r$AM$GLR[2:3], c(1, 1))
})

test_that("Only confirmed groups remove samples from further consideration", {
  a = .complexFamDVI(fire, threshold = 1e5)
  b = .complexFamDVI(fire, threshold = 3e6)
  expect_equal(names(a$identifiedAM), c("M2", "M3"))
  expect_equal(names(a$identifiedPM), c("V2", "V3"))
  expect_length(b$identifiedPM, 0)
})

test_that("One sample can match either sibling", {
  d = subsetDVI(fire, pm = "V2", missing = c("M2", "M3"), verbose = FALSE)
  s = .complexFamDVI(d, threshold = 100, threshold2 = 30)
  expect_equal(s$PM$Conclusion, "Group probable")
  expect_equal(s$PM$Comment, "Symmetric, full sibs: V2 matches {M2,M3}")
})

test_that("Competing families retain the strongest joint result in PM", {
  # V1 has two probable matches, V2 has one match and one probable
  a = data.frame(Sample = c("V1", "V2"), Missing = c("M1", "M2"), Family = "F1",
                 LR = c(12, 15), GLR = c(700, 400), Conclusion = "Probable (GLR)", Comment = "Joint: F1")
  b = data.frame(Sample = c("V1", "V2"), Missing = c("M3", "M4"), Family = "F2",
                 LR = c(35, 30), GLR = c(420, 1500), Conclusion = c("Probable (GLR)", "Match (GLR)"),
                 Comment = "Joint: F2")
  s = .jointSummary(rbind(a, b), list(a, b), threshold = 1000)
  p = s$PM[match(a$Sample, s$PM$Sample), ]
  expect_equal(p$Missing, c("M1", "M4"))
  expect_equal(p$Family, c("F1", "F2"))
  expect_equal(p$LR, c(12, 30))
  expect_equal(p$GLR, c(700, 1500))
  expect_equal(p$Conclusion, c("Probable (GLR)", "Disputed"))
  expect_equal(s$AM$Conclusion, rep(p$Conclusion, 2))
  expect_match(p$Comment[2], "Competitor: M2 (GLR=", fixed = TRUE)
})

test_that("Two families claiming the same probable group give one PM row per sample", {
  f2 = relabelDVI(fire, missingPrefix = "N", refPrefix = "S", othersPrefix = "X", familyPrefix = "G")
  d = dviData(fire$pm, c(fire$am, f2$am), c(fire$missing, f2$missing))
  s = dviSolve(d, threshold = 3e6, verbose = FALSE)
  expect_equal(sort(s$AM$Missing), sort(d$missing))
  expect_equal(s$PM$Sample, names(d$pm))
  expect_equal(s$PM$Conclusion[2:3], rep("Disputed", 2))
  p = amDrivenDVI(d, threshold = 3e6, verbose = FALSE)$summary$PM
  expect_equal(p$Conclusion[match(s$PM$Sample, p$Sample)], s$PM$Conclusion)
})
