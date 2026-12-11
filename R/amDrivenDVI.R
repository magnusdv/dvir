#' AM-driven DVI
#'
#' AM-driven identification, i.e., considering one AM family at a time. Simple
#' families (exactly 1 missing) are handled directly from the LR matrix, while
#' complex families are analysed with [dviJoint()]. If joint analysis is skipped,
#' pairwise LR summaries are returned without removing the corresponding families.
#'
#' Note: This function assumes that undisputed identifications have been
#' removed. Strange outputs may occur otherwise.
#'
#' @param dvi A `dviData` object.
#' @param fams Names or indices of families to include. By default, all families.
#' @param threshold LR threshold for 'certain' match.
#' @param threshold2 LR/GLR threshold for 'probable' match.
#' @param verbose A logical.
#'
#' @return A list of `dviReduced` and `summary`.
#'
#' @examples
#' w = amDrivenDVI(example2)
#' w$summary
#'
#' # Bigger example: Undisputed first
#' u = findUndisputed(planecrash)
#' u$summary
#'
#' # AM-driven analysis of the remaining
#' amDrivenDVI(u$dviReduced, threshold2 = 500)
#'
#' @export
amDrivenDVI = function(dvi, fams = NULL, threshold = 1e4, threshold2 = max(1, threshold/10), 
                       verbose = TRUE) {
  dvi = consolidateDVI(dvi)
  if(!is.null(fams))
    dvi = subsetDVI(dvi, am = fams, removeUnpairedPM = FALSE, verbose = FALSE)

  if(!length(dvi$pm) || !length(dvi$missing))
    return(list(dviReduced = dvi, summary = NULL))

  # Separate simple and complex families
  nMiss = nMissFam(dvi)
  smpl = names(nMiss)[nMiss == 1L]
  cmplx = names(nMiss)[nMiss > 1L]

  LRmat = pairwiseLR(dvi, check = FALSE, verbose = FALSE)$LRmatrix
  GLRmat = matrix(NA_real_, nrow(LRmat), ncol(LRmat), dimnames = dimnames(LRmat))
  summariesAM = summariesPM = list()
  identifiedAM = identifiedPM = skipped = character()

  # Analyse each complex family with the original set of samples
  for(fam in cmplx) {
    dvi1 = subsetDVI(dvi, am = fam, verbose = FALSE)
    if(verbose) cat(sprintf("Family %s: %d missing (%s)\n", fam, nMiss[fam], toString(dvi1$missing)))
    s = .complexFamDVI(dvi1, threshold = threshold, threshold2 = threshold2, LRmatrix = LRmat)
    if(!is.null(s$reason)) {
      skipped[fam] = s$reason
      next
    }
    summariesAM = c(summariesAM, list(s$AM))
    summariesPM = c(summariesPM, list(s$PM))
    GLRmat[rownames(s$GLRmatrix), colnames(s$GLRmatrix)] = s$GLRmatrix
    identifiedAM = c(identifiedAM, s$identifiedAM)
    identifiedPM = c(identifiedPM, s$identifiedPM)
  }

  # Independent family analyses can identify the same sample
  if(anyDuplicated.default(names(identifiedPM)))
    identifiedPM = vapply(split.default(identifiedPM, names(identifiedPM)), toString, "")

  # Simple and skipped families use the remaining pairwise candidates
  family = getFamily(dvi, dvi$missing)
  ids = dvi$missing[family %in% c(smpl, names(skipped))]
  if(length(ids)) {
    s = .amDrivenPairwise(dvi, threshold2, LRmat, identified = identifiedPM,
                          omit = names(identifiedAM), skipped = skipped, ids = ids)
    summariesAM = c(summariesAM, list(s))
  }
  summaryAM = formatSummary(summariesAM, "AM")

  # Resolve competing joint results before summarising unreported samples
  jointPM = .jointPMSummary(summariesPM)
  summariesPM = list(jointPM)
  GLRmat = GLRmat[, family %in% .mysetdiff(cmplx, names(skipped)), drop = FALSE]
  remainingPM = .mysetdiff(names(dvi$pm), names(identifiedPM))
  ids = .mysetdiff(remainingPM, jointPM$Sample)
  if(length(ids)) {
    s = .pmDrivenDVI(dvi, threshold2, LRmat, identified = identifiedAM,
                     omit = names(identifiedPM), ids = ids, GLRmatrix = GLRmat)
    summariesPM = c(summariesPM, list(s))
  }
  summaryPM = formatSummary(summariesPM, "PM")

  # Retain skipped families, removing each simple family's first best sample
  remainMissing = dvi$missing[family %in% names(skipped)]
  dviRed = NULL
  if(length(remainMissing)) {
    simpleMP = dvi$missing[family %in% smpl]
    best = lapply(simpleMP, function(m) rownames(LRmat)[which.max(LRmat[, m])])
    remainVics = .mysetdiff(remainingPM, unlist(best, use.names = FALSE))
    dviRed = subsetDVI(dvi, pm = remainVics, missing = remainMissing, verbose = FALSE)
  }

  if(verbose) {
    print(summaryAM)
    nam = length(dviRed$am)
    cat(sprintf("Reduced dataset: %d %s remaining\n", nam, if(nam == 1L) "family" else "families"))
  }

  list(dviReduced = dviRed, summary = list(AM = summaryAM, PM = summaryPM))
}


# One PM row per sample across joint family analyses
.jointPMSummary = function(dfs) {
  s = do.call(rbind, unname(dfs))
  if(is.null(s) || !anyDuplicated.default(s$Sample))
    return(s)

  dup = which(duplicated.default(s$Sample) | duplicated.default(s$Sample, fromLast = TRUE))
  keep = rep(TRUE, nrow(s))
  for(i in split.default(dup, s$Sample[dup])) {
    # Accepted matches take precedence; otherwise report the largest GLR
    accepted = i[s$Conclusion[i] %in% c("Match (GLR)", "Symmetric match")]
    cand = if(length(accepted)) accepted else i
    j = cand[which.max(s$GLR[cand])]
    if(length(accepted) != 1L)
      s$Conclusion[j] = "Disputed"

    # Keep the selected LR, GLR and IDs together; mention the alternatives
    others = i[i != j]
    k = head(others, 3L)
    txt = sprintf("%s (GLR=%.4g)", s$Missing[k], s$GLR[k])
    if(length(others) > 3L) txt = c(txt, "...")
    note = paste("Also:", toString(txt))
    if(!is.na(s$Comment[j])) note = paste(s$Comment[j], note, sep = ". ")
    s$Comment[j] = note
    keep[others] = FALSE
  }
  s[keep, , drop = FALSE]
}


# Display tied IDs in matrix order
.shortIDs = function(ids) {
  if(!length(ids)) return(NA_character_)
  if(length(ids) > 2L) ids = c(ids[1:2], "...")
  paste(ids, collapse = "/")
}

# Summarise rows of an LR matrix, checking competitors in both directions
.pairwiseSummary = function(LRmatrix, ids, threshold2, strict = FALSE, identified = NULL, omit = NULL) {
  tol = sqrt(.Machine$double.eps)

  # Separate available candidates from joint matches
  claimed = .myintersect(colnames(LRmatrix), names(identified))
  mat = LRmatrix[, colnames(LRmatrix) %notin% claimed, drop = FALSE]
  candidates = colnames(mat)
  competing = if(strict) mat > 1 + tol else mat >= threshold2
  competing[is.na(competing)] = FALSE
  competing[rownames(mat) %in% omit, ] = FALSE
  nRivals = colSums(competing)

  n = length(ids)
  best = vector("list", n)
  comment = rep("No available pairwise LRs", n)
  LR = rep(NA_real_, n)
  concl = rep("Inconclusive", n)

  # Limit long comments to three entries
  lrText = function(id, x, joint = NULL) {
    k = seq_len(min(length(id), 3L))
    txt = sprintf("%s (LR=%.2g)", id[k], x[k])
    if(length(joint)) txt = paste(txt, joint[k])
    if(length(id) > 3L) txt = c(txt, "...")
    toString(txt)
  }

  for(i in seq_along(ids)) {
    # Find the best available LR, including values below threshold2
    id = ids[i]
    lrs = mat[id, ]
    LR[i] = .safeMax(lrs)
    if(is.na(LR[i]))
      next
    comment[i] = NA_character_
    top = which(lrs == LR[i])
    if(LR[i] > 1 + tol)
      best[[i]] = candidates[top]
    if(LR[i] < threshold2 || LR[i] <= 1 + tol) {
      if(LR[i] < 1 - tol) concl[i] = "No match"
      next
    }

    # Check both directions; use the most contested column among tied winners
    tied = length(top) > 1L && any(competing[id, top])
    also = which(lrs < LR[i] & competing[id, ])
    j = top[which.max(nRivals[top])]
    rivals = rownames(mat)[competing[, j] & rownames(mat) != id]

    if(!tied && !length(also) && !length(rivals)) {
      concl[i] = "Probable"
      lower = which(lrs < LR[i])
      k = lower[which.max(lrs[lower])]
      runner = if(length(k)) lrText(candidates[k], lrs[k]) else "-"
      comment[i] = paste("Runner-up:", runner)
      next
    }

    concl[i] = "Disputed"
    txt = character()
    if(tied) txt = "Equal best LRs"
    if(length(also)) txt = c(txt, paste("Also:", lrText(candidates[also], lrs[also])))
    if(length(rivals)) {
      rival = lrText(rivals, mat[rivals, j])
      txt = c(txt, paste(candidates[j], "also matches", rival))
    }
    comment[i] = paste(txt, collapse = ". ")
  }

  # Append relevant pairings to individuals already identified by joint analysis
  if(length(claimed)) {
    for(i in seq_along(ids)) {
      hits = claimed[which(LRmatrix[ids[i], claimed] >= threshold2)]
      if(!length(hits))
        next
      note = lrText(hits, LRmatrix[ids[i], hits], identified[hits])
      comment[i] = if(is.na(comment[i])) note else paste(comment[i], note, sep = ". ")
    }
  }
  data.frame(ID = as.character(ids), Best = I(best), LR = LR, Conclusion = concl,
             Comment = comment, row.names = NULL)
}


.amDrivenPairwise = function(dvi, threshold2, LRmatrix, strict = FALSE, identified = NULL,
                             omit = NULL, skipped = NULL, ids = dvi$missing) {
  s = .pairwiseSummary(t.default(LRmatrix), ids, threshold2, strict, identified, omit)
  fam = unname(getFamily(dvi, ids))

  # Append the reason for skipping joint analysis in the affected families
  i = which(fam %in% names(skipped))
  if(length(i)) {
    reason = skipped[fam[i]]
    s$Comment[i] = ifelse(is.na(s$Comment[i]), reason, paste(s$Comment[i], reason, sep = ". "))
  }

  data.frame(Family = fam, Missing = s$ID, Sample = vapply(s$Best, .shortIDs, ""),
             s[c("LR", "Conclusion", "Comment")], row.names = NULL)
}


.complexFamDVI = function(dvi1, threshold = 1e4, threshold2 = max(1, threshold/10),
                          LRmatrix = NULL, maxAssign = 1e5, verbose = FALSE, progress = FALSE, ...) {
  vics = names(dvi1$pm)
  if(!length(vics))
    return(list(reason = "Joint analysis skipped: No remaining samples"))

  joint = tryCatch(dviJoint(dvi1, maxAssign = maxAssign, verbose = verbose, progress = progress, ...),
                   dviMaxAssign = identity)
  if(inherits(joint, "dviMaxAssign"))
    return(list(reason = sprintf("Joint analysis skipped: >%.0f assignments", maxAssign)))

  # Find individual GLR matches, then look for symmetry among unconfirmed assignments
  LRmatrix = LRmatrix %||% pairwiseLR(dvi1, verbose = FALSE)$LRmatrix
  p = pairwiseGLR(dvi1, jointTable = joint, LRmatrix = LRmatrix,
                  threshold = threshold, threshold2 = threshold2)
  s = p$summary
  matched = if(!is.null(s)) s[s$Conclusion == "Match (GLR)", , drop = FALSE]
  j = joint
  if(length(matched$Sample))
    j = j[, names(j) %notin% c(matched$Sample, matched$Missing), drop = FALSE]
  sym = symmetricGLR(p$dviReduced, jointTable = j, LRmatrix = LRmatrix,
                     threshold = threshold, threshold2 = threshold2, verbose = verbose)

  # A symmetric assignment takes precedence over its individual probable pairings
  if(!is.null(s) && !is.null(sym$AM))
    s = s[s$Missing %notin% sym$AM$Missing & s$Sample %notin% sym$PM$Sample, , drop = FALSE]
  if(!is.null(s) && (isTRUE(verbose) || "details" %in% verbose))
    print(s)

  # Record accepted matches before filling the remaining AM rows
  symMatch = if(identical(sym$AM$Conclusion[1], "Symmetric match")) sym
  identifiedAM = c(setNames(sprintf("identified as %s", matched$Sample), matched$Missing),
                   setNames(sprintf("in symmetric match with %s", symMatch$AM$Sample), symMatch$AM$Missing))
  identifiedPM = c(setNames(sprintf("identified as %s", matched$Missing), matched$Sample),
                   setNames(sprintf("in symmetric match with %s", symMatch$PM$Missing), symMatch$PM$Sample))
  am = formatSummary(list(s, sym$AM), "AM", dvi = dvi1)
  pm = formatSummary(list(s, sym$PM), "PM")

  # For remaining MPs, the best LR and GLR can occur for different samples
  vics = .mysetdiff(vics, names(identifiedPM))
  tol = sqrt(.Machine$double.eps)
  for(i in which(is.na(am$Conclusion))) {
    m = am$Missing[i]
    lr = LRmatrix[vics, m]
    glr = p$GLRmatrix[vics, m]
    am$LR[i] = .safeMax(lr)
    am$GLR[i] = .safeMax(glr)
    am$Conclusion[i] = if(isTRUE(am$GLR[i] < 1 - tol)) "No match" else "Inconclusive"
    best = vics[which(lr == am$LR[i] & lr > 1 + tol)]
    am$Sample[i] = .shortIDs(best)
    bestGLR = vics[which(glr == am$GLR[i] & glr > 1 + tol)]
    if(length(bestGLR) && !.mysetequal(best, bestGLR))
      am$Comment[i] = paste("Best GLR:", .shortIDs(bestGLR))
  }

  list(AM = am, PM = pm, joint = joint, GLRmatrix = p$GLRmatrix,
       identifiedAM = identifiedAM, identifiedPM = identifiedPM)
}

#' @importFrom verbalisr verbalise
symmetricGLR = function(dvi, jointTable = NULL, LRmatrix = NULL, threshold = 1e4,
                        threshold2 = threshold, verbose = FALSE) {
  fam = names(dvi$am)
  vics = names(dvi$pm)
  missing = dvi$missing

  if(length(vics) * length(missing) <= 1) # both nonzero; not both 1
    return(NULL)

  j = jointTable %||% dviJoint(dvi, verbose = FALSE)
  if(nrow(j) < 3)
    return(NULL)

  # Diffs between 1st and 2nd rows
  r1 = j[1, vics]
  r2 = j[2, vics]
  diffs = r1 != r2
  nDiff = sum(diffs)
  if(nDiff == 0 || nDiff > 2 || any(r1[diffs] == "*", r2[diffs] == "*"))
    return(NULL)

  # One sample matching two MPs, or two samples matching two MPs
  vic = vics[diffs]
  if(nDiff == 1) {
    miss = .myintersect(missing, j[1:2, vic])
    inGroup = j[[vic]] %in% miss
  }
  else {
    if(!.mysetequal(r1[diffs], r2[diffs]))
      return(NULL)
    miss = .myintersect(missing, r1[diffs])
    inGroup = j[[vic[1]]] %in% miss & j[[vic[2]]] %in% miss
  }
  GLR = exp(j$loglik[1] - j$loglik[match(FALSE, inGroup)])
  if(is.na(GLR) || GLR <= 1 || GLR < min(threshold, threshold2))
    return(NULL)
  conclusion = if(GLR >= threshold) "Symmetric match" else "Symmetric probable"

  # Report the largest pairwise LR among the symmetric candidates
  LRmatrix = LRmatrix %||% pairwiseLR(dvi, check = FALSE, verbose = FALSE)$LRmatrix
  lrs = LRmatrix[vic, miss, drop = FALSE]
  lrVics = pmax(lrs[, 1], lrs[, 2], na.rm = TRUE)
  lrMiss = if(nDiff == 1) lrs[1, ] else pmax(lrs[1, ], lrs[2, ], na.rm = TRUE)

  rel = verbalisr::verbalise(dvi$am, miss) |>
    format(cap = nDiff == 2, simplify = TRUE, collapse = " + ")
  if(nDiff == 1) {
    commentAM = sprintf("%s also matches %s (%s)", vic, rev(miss), rel)
    commentPM = sprintf("%s and %s are %s", miss[1], miss[2], rel)
  }
  else {
    commentAM = sprintf("%s: {%s} = {%s}", rel, toString(miss), toString(vic))
    commentPM = sprintf("%s: {%s} = {%s}", rel, toString(vic), toString(miss))
  }

  summaryAM = data.frame(Family = fam, Missing = miss, Sample = paste(vic, collapse = "/"),
                         LR = lrMiss, GLR = GLR, Conclusion = conclusion,
                         Comment = commentAM, row.names = NULL)
  summaryPM = data.frame(Sample = vic, Family = fam, Missing = paste(miss, collapse = "/"),
                         LR = lrVics, GLR = GLR, Conclusion = conclusion,
                         Comment = commentPM, row.names = NULL)
  list(AM = summaryAM, PM = summaryPM)
}


.pmDrivenDVI = function(dvi, threshold2, LRmatrix, strict = FALSE, identified = NULL,
                        omit = NULL, ids = names(dvi$pm), GLRmatrix = NULL) {
  s = .pairwiseSummary(LRmatrix, ids, threshold2, strict, identified, omit)
  s$GLR = rep(NA_real_, nrow(s))

  # GLR columns cover jointly analysed families; other candidates retain their LRs
  if(length(GLRmatrix)) {
    missing = .mysetdiff(colnames(LRmatrix), names(identified))
    G = GLRmatrix[ids, colnames(GLRmatrix) %in% missing, drop = FALSE]
    pairwise = .mysetdiff(missing, colnames(G))
    tol = sqrt(.Machine$double.eps)

    for(i in seq_along(ids)) {
      glr = G[i, ]
      s$GLR[i] = .safeMax(glr)
      if(s$Conclusion[i] %in% c("No match", "Inconclusive")) {
        evidence = .safeMax(c(glr, LRmatrix[ids[i], pairwise]))
        s$Conclusion[i] = if(isTRUE(evidence < 1 - tol)) "No match" else "Inconclusive"
      }

      bestGLR = colnames(G)[which(glr == s$GLR[i] & glr > 1 + tol)]
      if(!length(bestGLR) || .mysetequal(s$Best[[i]], bestGLR))
        next
      note = paste("Best GLR:", .shortIDs(bestGLR))
      s$Comment[i] = if(is.na(s$Comment[i])) note else paste(s$Comment[i], note, sep = ". ")
    }
  }

  # Look up families before formatting tied missing-person IDs
  fam = getFamily(dvi, colnames(LRmatrix))
  families = vapply(s$Best, function(x) .shortIDs(unique.default(fam[x])), "")
  data.frame(Sample = s$ID, Family = families, Missing = vapply(s$Best, .shortIDs, ""),
             s[c("LR", "GLR", "Conclusion", "Comment")], row.names = NULL)
}
