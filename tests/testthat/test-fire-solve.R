test_that("dviSolve handles fire example with detailed output", {
  r = dviSolve(fire, detailedOutput = TRUE, verbose = FALSE)

  expect_named(r, c("AM", "PM", "LRmatrix", "exclusionMatrix", "jointTables"))

  expect_equal(
    r$AM,
    data.frame(
      Family = c("F1", "F1", "F1"),
      Missing = c("M1", "M2", "M3"),
      Sample = c("V1", "V2/V3", "V2/V3"),
      LR = c(121.347585, 36.563503, 36.563503),
      GLR = c(70582.39, 2947149.10, 2947149.10),
      Conclusion = c("Match (GLR)", "Symmetric match", "Symmetric match"),
      Comment = c("Joint: {M1,M2,M3}",
                  "Full siblings: {M2, M3} = {V2, V3}",
                  "Full siblings: {M2, M3} = {V2, V3}")
    ),
    tolerance = 1e-4
  )

  expect_equal(
    r$PM,
    data.frame(
      Sample = c("V1", "V2", "V3"),
      Missing = c("M1", "M2/M3", "M2/M3"),
      Family = c("F1", "F1", "F1"),
      LR = c(121.347585, 36.563503, 1.312181),
      GLR = c(70582.39, 2947149.10, 2947149.10),
      Conclusion = c("Match (GLR)", "Symmetric match", "Symmetric match"),
      Comment = c("Joint: {M1,M2,M3}",
                  "Full siblings: {V2, V3} = {M2, M3}",
                  "Full siblings: {V2, V3} = {M2, M3}")
    ),
    tolerance = 1e-4
  )

  expect_equal(
    r$LRmatrix,
    matrix(
      c(121.347585, 0.5826857, 0.002019597,
        398.582218, 36.563503, 1.312181,
        398.582218, 36.563503, 1.312181),
      nrow = 3,
      dimnames = list(c("V1", "V2", "V3"), c("M1", "M2", "M3"))
    ),
    tolerance = 1e-6
  )

  expect_equal(
    r$exclusionMatrix,
    matrix(0, nrow = 3, ncol = 3,
           dimnames = list(c("V1", "V2", "V3"), c("M1", "M2", "M3")))
  )

  j = r$jointTables$F1
  expect_equal(nrow(j), 34)
  expect_equal(names(j), c("V1", "V2", "V3", "loglik", "LR", "LR[1:k]", "M1", "M2", "M3"))

  expect_equal(
    j[1:6, ],
    data.frame(check.names = FALSE,
      V1 = c("M1", "M1", "*", "*", "M2", "M3"),
      V2 = c("M2", "M3", "M2", "M3", "M1", "M1"),
      V3 = c("M3", "M2", "M3", "M2", "M3", "M2"),
      loglik = c(-257.7327, -257.7327, -268.8973, -268.8973, -272.6291, -272.6291),
      LR = c(1.817622e+12, 1.817622e+12, 2.575178e+07, 2.575178e+07, 6.167391e+05, 6.167391e+05),
      `LR[1:k]` = c(1, 1, 70582.39, 70582.39, 2947149.10, 2947149.10),
      M1 = c("V1", "V1", "*", "*", "V2", "V2"),
      M2 = c("V2", "V3", "V2", "V3", "V1", "V3"),
      M3 = c("V3", "V2", "V3", "V2", "V3", "V1")
    ),
    tolerance = 1e-4
  )
})


test_that("Joint results use both thresholds", {
  a = dviSolve(fire, threshold = 1e5, detailedOutput = TRUE, verbose = FALSE)
  b = dviSolve(fire, threshold = 3e6, detailedOutput = TRUE, verbose = FALSE)

  expect_equal(a$AM$Conclusion, c("Probable (GLR)", "Symmetric match", "Symmetric match"))
  expect_equal(a$PM$Conclusion, a$AM$Conclusion)
  expect_equal(b$AM$Conclusion, c("Inconclusive", "Symmetric probable", "Symmetric probable"))
  expect_equal(b$PM$Conclusion, b$AM$Conclusion)
  expect_equal(a$AM$GLR, b$AM$GLR)
  expect_equal(a$AM$LR, b$AM$LR)
  expect_equal(a$AM$Sample, b$AM$Sample)
  expect_equal(a$jointTables, b$jointTables)
  expect_equal(b$PM$Sample, names(fire$pm))

  r = dviSolve(fire, threshold = 3e6, threshold2 = 3e6, verbose = FALSE)
  expect_equal(r$AM$Conclusion, rep("Inconclusive", 3))
  expect_equal(r$AM$GLR[2:3], c(1, 1))
})


test_that("Only significant joint matches are recorded as identifications", {
  a = .complexFamDVI(fire, threshold = 1e5)
  b = .complexFamDVI(fire, threshold = 3e6)
  expect_equal(names(a$identifiedAM), c("M2", "M3"))
  expect_equal(names(a$identifiedPM), c("V2", "V3"))
  expect_length(b$identifiedAM, 0)
  expect_length(b$identifiedPM, 0)

  s = amDrivenDVI(fire, threshold = 1e5, verbose = FALSE)$summary
  expect_equal(s$AM$Conclusion, a$AM$Conclusion)
  expect_equal(s$PM$Conclusion, s$AM$Conclusion)
})


test_that("A symmetric match of one sample reports the largest LR in PM", {
  d = subsetDVI(fire, pm = "V2", missing = c("M2", "M3"), verbose = FALSE)
  j = data.frame(V2 = c("M2", "M3", "*"), loglik = log(c(100, 100, 1)))
  lrs = matrix(c(36, 1), 1, dimnames = list("V2", c("M2", "M3")))
  s = symmetricGLR(d, jointTable = j, LRmatrix = lrs, threshold = 1000, threshold2 = 50)
  expect_equal(s$AM$Conclusion, rep("Symmetric probable", 2))
  expect_equal(s$PM$Conclusion, "Symmetric probable")
  expect_equal(s$AM$LR, c(36, 1))
  expect_equal(s$PM$LR, 36)
  expect_equal(s$PM$GLR, 100)
})


test_that("Competing joint PM results retain one coherent row", {
  a = data.frame(Sample = c("V1", "V2", "V3"), Missing = c("M1", "M2", "M3/M4"),
                 Family = "F1", LR = c(120, 150, 30), GLR = c(70582, 42000, 80000),
                 Conclusion = c("Probable (GLR)", "Probable (GLR)", "Symmetric probable"),
                 Comment = "Joint: F1")
  b = data.frame(Sample = c("V1", "V2", "V3"), Missing = c("M5", "M6", "M7/M8"),
                 Family = "F2", LR = c(350, 300, 20), GLR = c(42100, 150000, 120000),
                 Conclusion = c("Probable (GLR)", "Match (GLR)", "Symmetric match"),
                 Comment = "Joint: F2")
  s = .jointPMSummary(list(a, b))
  s = s[match(a$Sample, s$Sample), ]
  expect_equal(s$Sample, a$Sample)
  expect_equal(s$Missing, c("M1", "M6", "M7/M8"))
  expect_equal(s$Family, c("F1", "F2", "F2"))
  expect_equal(s$LR, c(120, 300, 20))
  expect_equal(s$GLR, c(70582, 150000, 120000))
  expect_equal(s$Conclusion, c("Disputed", "Match (GLR)", "Symmetric match"))
  expect_match(s$Comment[1], "Also: M5 (GLR=", fixed = TRUE)
  expect_match(s$Comment[2], "Also: M2 (GLR=", fixed = TRUE)
  expect_match(s$Comment[3], "Also: M3/M4 (GLR=", fixed = TRUE)
  expect_equal(.jointPMSummary(list(a)), a)
  expect_null(.jointPMSummary(list(NULL)))
})


test_that("Two complex families competing for samples give unique AM and PM rows", {
  f2 = relabelDVI(fire, missingPrefix = "N", refPrefix = "S", othersPrefix = "X",
                   familyPrefix = "G")
  d = dviData(fire$pm, c(fire$am, f2$am), c(fire$missing, f2$missing))
  r = dviSolve(d, threshold = 3e6, verbose = FALSE)
  expect_equal(sort(r$AM$Missing), sort(d$missing))
  expect_equal(sort(r$PM$Sample), sort(names(d$pm)))
  expect_equal(r$PM$Conclusion[match(c("V2", "V3"), r$PM$Sample)], rep("Disputed", 2))

  s = amDrivenDVI(d, threshold = 3e6, verbose = FALSE)$summary
  expect_equal(sort(s$AM$Missing), sort(d$missing))
  expect_equal(sort(s$PM$Sample), sort(names(d$pm)))
  expect_equal(s$PM$Conclusion[match(c("V2", "V3"), s$PM$Sample)], rep("Disputed", 2))
})


test_that("Joint analysis reports progress for diviana", {
  log = capture.output(dviSolve(fire, threshold = 1e5))
  expect_true(any(grepl("^------ AM-driven: Complex families", log)))
  expect_true(any(grepl("^1 complex family: F1$", log)))
  expect_true("Number of assignments: 34 (exact)" %in% log)
})
