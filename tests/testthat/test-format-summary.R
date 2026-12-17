test_that("Both directions count for disputes, but the row competitor is shown first", {
  m = matrix(c(400, 80, 600, 0), 2, byrow = TRUE,
             dimnames = list(c("M1", "M2"), c("V1", "V2")))
  a = .pairwiseSummary(m, "M1", 500, 50)
  expect_equal(a$Conclusion, "Disputed")
  expect_equal(a$Comment, "Competitor: V2 (LR=80)")

  # A confirmed identification takes V1 out of consideration
  b = .pairwiseSummary(m, "M1", 500, 50, identified = c(V1 = "identified as M2"), omit = "M2")
  expect_equal(b$Best[[1]], "V2")
  expect_equal(b$Conclusion, "Probable (LR)")
  expect_match(b$Comment, "identified as M2", fixed = TRUE)
})

test_that("Weak competition is reported in both heli tables", {
  s = dviSolve(heli, threshold = 500, verbose = FALSE)
  a = s$AM[s$AM$Missing == "MP4", ]
  p = s$PM[s$PM$Sample == "PM7", ]
  expect_equal(a$Conclusion, "Match (LR)")
  expect_equal(p$Conclusion, a$Conclusion)
  expect_equal(a$Comment, "Weak competitor: PM4 (LR=12)")
  expect_equal(p$Comment, "Weak competitor for MP4: PM4 (LR=12)")
  expect_equal(s$PM$Conclusion[c(1, 4, 5, 6)], rep("Disputed", 4))
})

test_that("Competitors at the two thresholds have different effects", {
  m = matrix(c(400, 50, 100), 3, dimnames = list(c("V1", "V2", "V3"), "M1"))
  a = .pairwiseSummary(t.default(m), "M1", 500, 50)
  expect_equal(a$Conclusion, "Probable (LR)")
  expect_equal(a$Comment, "Competitors: V3 (LR=1e+02), V2")
  expect_equal(.pairwiseSummary(m, "V1", 500, 50, strict = TRUE)$Conclusion, "Disputed")

  # Raising the best LR to 500 changes all three PM rows
  m[1, 1] = 500
  p = .pairwiseSummary(m, rownames(m), 500, 50)
  expect_equal(p$Conclusion, rep("Disputed", 3))
})

test_that("Tied IDs are abbreviated and the same rival is listed only once", {
  m = matrix(c(500, 200, 0, 500, 200, 0, 500, 200, 0), 3,
             dimnames = list(paste0("V", 1:3), paste0("M", 1:3)))
  p = .pmDrivenDVI(example2, 500, 50, m)
  expect_equal(p$Missing[1], "M1/M2/...")
  expect_equal(p$Family[1], "F1/F2")
  expect_equal(p$Comment[1], "Equal best LRs. Competitor for M1/M2/...: V2 (LR=2e+02)")
})

test_that("Both ways to skip joint analysis retain pairwise results", {
  a = dviSolve(fire, joint = FALSE, verbose = FALSE)
  b = dviSolve(fire, maxAssign = 1, detailedOutput = TRUE, verbose = FALSE)
  expect_equal(a$AM$Sample, rep("V1", 3))
  expect_equal(a$AM$LR, unname(b$LRmatrix["V1", ]))
  expect_equal(b$AM$LR, a$AM$LR)
  expect_equal(b$PM, a$PM)
  expect_length(b$jointTables, 0)
})

test_that("AM rows follow missing IDs within families", {
  d = example2
  d$missing = rev(d$missing)
  s = dviSolve(d, verbose = FALSE)$AM
  expect_equal(s$Missing, c("M2", "M1", "M3"))
  expect_equal(s$Family, c("F1", "F1", "F2"))
})

test_that("Selecting an AM family retains all PM rows", {
  a = amDrivenDVI(example2, fams = "F2", verbose = FALSE)
  expect_equal(a, amDrivenDVI(example2, fams = 2, verbose = FALSE))
  expect_equal(a$summary$AM$Missing, "M3")
  expect_equal(a$summary$PM$Sample, names(example2$pm))
  expect_true(all(is.na(a$summary$PM$Missing[1:2])))
})

test_that("The GLR takes precedence in both grave tables", {
  s = dviSolve(grave, threshold = 1e8, verbose = FALSE)
  a = s$AM[7:8, ]
  p = s$PM[7:8, ]

  # For MP7 the LR exceeds threshold2 but the GLR does not
  expect_equal(a$Sample, c("V7", NA))
  expect_equal(p$Missing, c("MP7", NA))
  expect_equal(a$Conclusion, c("Inconclusive", "No match"))

  # For MP8 only the best GLR is shown
  expect_equal(a$LR, c(1.431619e7, NA), tolerance = 1e-6)
  expect_equal(a$GLR[1], 4.583693e6, tolerance = 1e-6)
  expect_equal(a$GLR[2], 0.4482818, tolerance = 1e-6)
  same = c("LR", "GLR", "Conclusion")
  expect_equal(p[same], a[same])
})
