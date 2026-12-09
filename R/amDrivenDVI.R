#' AM-driven DVI
#'
#' AM-driven identification, i.e., considering one AM family at a time. Simple
#' families (exactly 1 missing) are handled directly from the LR matrix, while
#' nonsimple families are analysed with [dviJoint()]. If joint analysis is skipped,
#' pairwise LR summaries are returned without removing the corresponding families.
#'
#' Note: This function assumes that undisputed identifications have been
#' removed. Strange outputs may occur otherwise.
#'
#' The AM table covers the selected families. For remaining PM samples,
#' pairwise comparisons include eligible missing persons from all families.
#'
#' @param dvi A `dviData` object.
#' @param fams Names or indices of families to consider. By default, all
#'   families. Special keywords: "simple" (all families with exactly 1 missing)
#'   and "nonsimple" (all families with > 1 missing).
#' @param threshold LR threshold for 'certain' match.
#' @param threshold2 LR threshold for 'probable' match in pairwise summaries.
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
  
  if(!length(dvi$pm) || !length(dvi$missing))
    return(list(dviReduced = dvi, summary = NULL))

  # Select families and count their missing persons
  nMiss = nMissFam(dvi)
  if(identical(fams, "simple"))
    nMiss = nMiss[nMiss == 1L]
  else if(identical(fams, "nonsimple"))
    nMiss = nMiss[nMiss > 1L]
  else if(!is.null(fams)) {
    nMiss = nMiss[fams]
    if(anyNA(nMiss))
      stop2("Unknown family: ", fams[is.na(nMiss)])
  }
  if(!any(nMiss > 0L)) {
    if(verbose) cat("No reduction of the dataset\n")
    return(list(dviReduced = dvi, summary = NULL))
  }

  LRmat = pairwiseLR(dvi, check = FALSE, verbose = FALSE)$LRmatrix
  summariesAM = summariesPM = list()
  identifiedAM = identifiedPM = skipped = character()

  # Analyse each complex family with the original set of samples
  for(fam in names(nMiss)[nMiss > 1L]) {
    dvi1 = subsetDVI(dvi, am = fam, verbose = FALSE)
    if(verbose) cat(sprintf("Family %s: %d missing (%s)\n", fam, nMiss[fam], toString(dvi1$missing)))
    s = .complexFamDVI(dvi1, threshold = threshold, LRmatrix = LRmat)
    if(!is.null(s$reason)) {
      skipped[fam] = s$reason
      next
    }
    summariesAM = c(summariesAM, list(s$AM))
    summariesPM = c(summariesPM, list(s$PM))
    identifiedAM = c(identifiedAM, s$identifiedAM)
    identifiedPM = c(identifiedPM, s$identifiedPM)
  }

  # Independent family analyses can identify the same sample
  if(anyDuplicated(names(identifiedPM)))
    identifiedPM = vapply(split(identifiedPM, names(identifiedPM)), toString, "")

  # Simple and skipped families use the remaining pairwise candidates
  simple = names(nMiss)[nMiss == 1L]
  family = getFamily(dvi, dvi$missing)
  ids = dvi$missing[family %in% c(simple, names(skipped))]
  if(length(ids)) {
    s = .amDrivenPairwise(dvi, threshold2, LRmat, identified = identifiedPM,
                          omit = names(identifiedAM), skipped = skipped, ids = ids)
    summariesAM = c(summariesAM, list(s))
  }
  summaryAM = formatSummary(summariesAM, "AM")

  remainingPM = .mysetdiff(names(dvi$pm), names(identifiedPM))
  if(length(remainingPM)) {
    s = .pmDrivenDVI(dvi, threshold2, LRmat, identified = identifiedAM,
                     omit = names(identifiedPM), ids = remainingPM)
    summariesPM = c(summariesPM, list(s))
  }
  summaryPM = formatSummary(summariesPM, "PM")

  # Reduce each simple family using its first best sample in the original matrix
  simpleMP = dvi$missing[family %in% simple]
  best = lapply(simpleMP, function(m) rownames(LRmat)[which.max(LRmat[, m])])
  remainVics = .mysetdiff(remainingPM, unlist(best, use.names = FALSE))
  analysed = summaryAM$Missing[summaryAM$Family %notin% names(skipped)]
  remainMissing = .mysetdiff(dvi$missing, analysed)
  dviRed = NULL
  if(length(remainMissing))
    dviRed = subsetDVI(dvi, pm = remainVics, missing = remainMissing, verbose = FALSE)

  if(verbose) {
    print(summaryAM)
    nam = length(dviRed$am)
    cat(sprintf("Reduced dataset: %d %s remaining\n", nam, if(nam == 1L) "family" else "families"))
  }

  list(dviReduced = dviRed, summary = list(AM = summaryAM, PM = summaryPM))
}


# Display tied IDs in matrix order
.shortIDs = function(ids) {
  if(!length(ids)) return(NA_character_)
  if(length(ids) > 2L) ids = c(ids[1:2], "...")
  paste(ids, collapse = "/")
}

# Summarise rows of an LR matrix, checking competitors in both directions
.pairwiseSummary = function(LRmatrix, ids, threshold2, strict = FALSE, identified = NULL, omit = NULL) {
  n = length(ids)
  best = vector("list", n)
  comment = rep("No available pairwise LRs", n)
  jointNote = rep(NA_character_, n)
  LR = rep(NA_real_, n)
  concl = rep("Inconclusive", n)
  rowIDs = rownames(LRmatrix)
  colIDs = colnames(LRmatrix)
  rows = match(ids, rowIDs)

  # Jointly identified individuals are considered only for comments
  active = which(rowIDs %notin% omit)
  claimed = colIDs %in% names(identified)
  available = which(!claimed)
  claimed = which(claimed)
  candidates = colIDs[available]
  competing = function(x) if(strict) x > 1 else x >= threshold2
  nShow = 3L
  lrText = function(id, x, joint = NULL) {
    k = seq_len(min(length(id), nShow))
    txt = sprintf("%s (LR=%.2g)", id[k], x[k])
    if(length(joint)) txt = paste(txt, joint[k])
    if(length(id) > nShow) txt = c(txt, "...")
    toString(txt)
  }

  # Keep enough competitors in each column to omit the focal row and show overflow
  rivalsByCol = lapply(available, function(j) {
    k = which(competing(LRmatrix[active, j]))
    active[head(k, nShow + 2L)]
  })
  nRivals = lengths(rivalsByCol)

  for(i in which(!is.na(rows))) {
    r = rows[i]
    hits = claimed[which(LRmatrix[r, claimed] >= threshold2)]
    if(length(hits))
      jointNote[i] = lrText(colIDs[hits], LRmatrix[r, hits], identified[colIDs[hits]])

    # Find the best available LR, including values below threshold2
    lrs = LRmatrix[r, available]
    j = which.max(lrs)
    if(!length(j))
      next
    comment[i] = NA_character_
    LR[i] = lrs[j]
    top = which(lrs == LR[i])
    if(LR[i] > 1)
      best[[i]] = candidates[top]
    if(LR[i] < threshold2) {
      if(LR[i] < 1) concl[i] = "No match"
      next
    }

    # Check alternatives in this row and in the columns of all tied winners
    tied = length(top) > 1L && competing(LR[i])
    also = which(lrs < LR[i] & competing(lrs))
    j = top[which.max(nRivals[top])]
    rivals = rivalsByCol[[j]]
    rivals = rivals[rivals != r]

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
      rival = lrText(rowIDs[rivals], LRmatrix[rivals, available[j]])
      txt = c(txt, paste(candidates[j], "also matches", rival))
    }
    comment[i] = paste(txt, collapse = ". ")
  }

  i = which(!is.na(jointNote))
  comment[i] = ifelse(is.na(comment[i]), jointNote[i], paste(comment[i], jointNote[i], sep = ". "))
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


.complexFamDVI = function(dvi1, threshold = 1e4, LRmatrix = NULL, maxAssign = 1e5,
                          verbose = FALSE, progress = FALSE, ...) {
  vics = names(dvi1$pm)
  if(!length(vics))
    return(list(reason = "Joint analysis skipped: No remaining samples"))

  joint = tryCatch(dviJoint(dvi1, maxAssign = maxAssign, verbose = verbose, progress = progress, ...),
                   dviMaxAssign = identity)
  if(inherits(joint, "dviMaxAssign"))
    return(list(reason = sprintf("Joint analysis skipped: >%.0f assignments", maxAssign)))

  # Find individual GLR matches, then look for symmetry in the remaining assignments
  LRmatrix = LRmatrix %||% pairwiseLR(dvi1, verbose = FALSE)$LRmatrix
  p = pairwiseGLR(dvi1, jointTable = joint, LRmatrix = LRmatrix, threshold = threshold)
  s = p$summary
  j = joint
  if(!is.null(s)) {
    if(isTRUE(verbose) || "details" %in% verbose)
      print(s)
    j = j[, names(j) %notin% c(s$Sample, s$Missing), drop = FALSE]
  }
  sym = symmetricGLR(p$dviReduced, jointTable = j, LRmatrix = LRmatrix,
                     threshold = threshold, verbose = verbose)

  # Record accepted matches before filling the remaining AM rows
  identifiedAM = c(setNames(sprintf("identified as %s", s$Sample), s$Missing),
                   setNames(sprintf("in symmetric match with %s", sym$AM$Sample), sym$AM$Missing))
  identifiedPM = c(setNames(sprintf("identified as %s", s$Missing), s$Sample),
                   setNames(sprintf("in symmetric match with %s", sym$PM$Missing), sym$PM$Sample))
  am = formatSummary(list(s, sym$AM), "AM", dvi = dvi1)
  pm = formatSummary(list(s, sym$PM), "PM")

  # For inconclusive results, the best LR and GLR can occur for different samples
  for(i in which(is.na(am$Conclusion))) {
    m = am$Missing[i]
    lr = LRmatrix[vics, m]
    glr = p$GLRmatrix[vics, m]
    am$Conclusion[i] = "Inconclusive"
    am$LR[i] = .safeMax(lr)
    am$GLR[i] = .safeMax(glr)
    if(!isTRUE(am$LR[i] > 1))
      next
    best = vics[which(lr == am$LR[i])]
    am$Sample[i] = .shortIDs(best)
    bestGLR = vics[which(glr == am$GLR[i])]
    if(length(bestGLR) && !.mysetequal(best, bestGLR))
      am$Comment[i] = paste("Best GLR:", .shortIDs(bestGLR))
  }

  list(AM = am, PM = pm, joint = joint, identifiedAM = identifiedAM, identifiedPM = identifiedPM)
}

#' @importFrom verbalisr verbalise
symmetricGLR = function(dvi, jointTable = NULL, LRmatrix = NULL, threshold = 1e4, verbose = FALSE) {
  fam = names(dvi$am)
  vics = names(dvi$pm)
  missing = dvi$missing
  
  if(length(vics) * length(missing) <= 1) # both nonzero; not both 1
    return(NULL)
  
  j = jointTable %||% dviJoint(dvi, verbose = FALSE)
  if(nrow(j) < 3)
    return(NULL)
  
  # Pairwise matrix (usually precomputed)
  LRmatrix = LRmatrix %||% pairwiseLR(dvi, check = FALSE, verbose = FALSE)$LRmatrix
  
  # Diffs between 1st and 2nd rows
  r1 = j[1, vics]; r2 = j[2, vics]
  diffs = r1 != r2
  if(sum(diffs) > 2 || any(r1[diffs] == "*", r2[diffs] == "*"))
    return(NULL)
  
  # Summaries
  summaryAM = summaryPM = NULL
  
  # Case 1: Single vic matching 2 missing
  # TODO: Doesn't handle vic matching 3 or more missing
  if(sum(diffs) == 1) {
    vic = vics[diffs]
    miss = .myintersect(missing, j[1:2, vic]) # intersect: for sorting
    endIdx = match(FALSE, j[[vic]] %in% miss) # 1st row not matching top 2
    GLR = exp(j$loglik[1] - j$loglik[endIdx])
    if(is.na(GLR) || GLR < threshold)
      return(NULL)

    lrs = LRmatrix[vic, miss] # vector of length 2

    rel = verbalisr::verbalise(dvi$am, miss) |> 
      format(cap = FALSE, simplify = TRUE, collapse = " + ")
    summaryAM = data.frame(Family = fam, Missing = miss, Sample = vic, 
                           LR = lrs, GLR = GLR, 
                           Conclusion = "Symmetric match", 
                           Comment = sprintf("%s also matches %s (%s)", vic, rev(miss), rel), 
                           row.names = NULL)
    
    summaryPM = data.frame(Sample = vic, Family = fam, 
                           Missing = paste(miss, collapse = "/"),
                           LR = if(equalNums(lrs, tol = 1e-3)) lrs[1] else NA_real_,  
                           GLR = GLR, 
                           Conclusion = "Symmetric match", 
                           Comment = sprintf("%s and %s are %s", miss[1], miss[2], rel), 
                           row.names = NULL)
  }
  else if(sum(diffs) == 2 && .mysetequal(r1[diffs], r2[diffs])) {  # Symmetric pair
    vic = vics[diffs]
    miss = .myintersect(missing, r1[diffs]) # intersect: for sorting
    endIdx = match(FALSE, j[[vic[1]]] %in% miss & j[[vic[2]]] %in% miss) # 1st row not matching
    GLR = exp(j$loglik[1] - j$loglik[endIdx])
    if(is.na(GLR) || GLR < threshold)
      return(NULL)

    # Pairwise LRs (report if equal)
    lrVics = sapply(vic, function(v) {
      lrv = LRmatrix[v, miss]
      if(equalNums(lrv, tol = 1e-3)) lrv[1] else NA_real_
    })
    lrMiss = sapply(miss, function(m) {
      lrm = LRmatrix[vic, m]
      if(equalNums(lrm, tol = 1e-3)) lrm[1] else NA_real_
    })
    
    rel = verbalisr::verbalise(dvi$am, miss) |> 
      format(cap = TRUE, simplify = TRUE, collapse = " + ")
    
    summaryAM = data.frame(Family = fam, Missing = miss, 
                           Sample = paste(vic, collapse = "/"), 
                           LR = lrMiss, GLR = GLR, 
                           Conclusion = "Symmetric match", 
                           Comment = sprintf("%s: {%s} = {%s}", rel, toString(miss), toString(vic)), 
                           row.names = NULL)
    
    summaryPM = data.frame(Sample = vic, Family = fam, 
                           Missing = paste(miss, collapse = "/"), 
                           LR = lrVics, GLR = GLR, 
                           Conclusion = "Symmetric match", 
                           Comment = sprintf("%s: {%s} = {%s}", rel, toString(vic), toString(miss)), 
                           row.names = NULL)
  }
  
  # Return summaries
  list(AM = summaryAM, PM = summaryPM)
}


.pmDrivenDVI = function(dvi, threshold2, LRmatrix, strict = FALSE, identified = NULL,
                        omit = NULL, ids = names(dvi$pm)) {
  s = .pairwiseSummary(LRmatrix, ids, threshold2, strict, identified, omit)

  # Look up families before formatting tied missing-person IDs
  fam = getFamily(dvi, colnames(LRmatrix))
  families = vapply(s$Best, function(x) .shortIDs(unique.default(fam[x])), "")
  data.frame(Sample = s$ID, Family = families, Missing = vapply(s$Best, .shortIDs, ""),
             s[c("LR", "Conclusion", "Comment")], row.names = NULL)
}
