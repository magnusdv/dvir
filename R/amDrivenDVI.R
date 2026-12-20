#' AM-driven DVI
#'
#' AM-driven identification, i.e., considering one AM family at a time. Simple families
#' (exactly 1 missing) are handled directly from the LR matrix, while complex families are
#' analysed with [dviJoint()]. If joint analysis is skipped, pairwise LR summaries are
#' returned without removing the corresponding families.
#'
#' Note: This function assumes that undisputed identifications have been removed. Strange
#' outputs may occur otherwise.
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
    identifiedPM = vapply(split.default(identifiedPM, names(identifiedPM)), function(x) toString(x[nzchar(x)]), "")

  # Simple and skipped families use the remaining pairwise candidates
  family = getFamily(dvi, dvi$missing)
  ids = dvi$missing[family %in% c(smpl, names(skipped))]
  if(length(ids)) {
    s = .amDrivenPairwise(dvi, threshold, threshold2, LRmat, identified = identifiedPM,
                          omit = .mysetdiff(dvi$missing, ids), skipped = skipped, ids = ids)
    summariesAM = c(summariesAM, list(s))
  }
  summaryAM = formatSummary(summariesAM, "AM")

  # Resolve competing joint results before summarising unreported samples
  joint = .jointSummary(summaryAM, summariesPM, threshold)
  summaryAM = joint$AM
  summariesPM = list(joint$PM)
  GLRmat = GLRmat[, family %in% .mysetdiff(cmplx, names(skipped)), drop = FALSE]
  remainingPM = .mysetdiff(names(dvi$pm), names(identifiedPM))
  ids = .mysetdiff(remainingPM, joint$PM$Sample)
  if(length(ids)) {
    s = .pmDrivenDVI(dvi, threshold, threshold2, LRmat, identified = identifiedAM,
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


# Show at most three IDs and the LR of the strongest competitor
.competitorText = function(id, x, stat = "LR", weak = FALSE, joint = NULL, target = NULL) {
  k = if(weak) which.max(x) else head(order(x, decreasing = TRUE), 3L)
  txt = id[k]
  val = sub("e\\+?(-?)0*", "e\\1", sprintf("%.2g", x[k[1]]))  # LR format
  txt[1] = sprintf("%s (%s=%s)", txt[1], stat, val)

  # Already identified candidates are listed separately
  if(length(joint)) txt = paste(txt, joint[k])
  if(!weak && length(id) > 3L) txt = c(txt, "...")
  if(length(joint)) return(toString(txt))

  label = pluralise("Competitor", length(id), numberFirst = FALSE)
  if(weak) label = "Weak competitor"
  if(length(target)) label = paste(label, "for", target)
  paste0(label, ": ", toString(txt))
}


# Keep all AM rows but only the strongest joint result per sample in PM
.jointSummary = function(am, dfs, threshold) {
  s = do.call(rbind, unname(dfs))
  if(is.null(s))
    return(list(AM = am, PM = s))

  dup = which(duplicated.default(s$Sample) | duplicated.default(s$Sample, fromLast = TRUE))
  keep = rep(TRUE, nrow(s))
  for(i in split.default(dup, s$Sample[dup])) {
    j = i[which.max(s$GLR[i])]
    keep[i[i != j]] = FALSE
    accepted = s$GLR[i] >= threshold - sqrt(.Machine$double.eps)

    # Retain the existing PM-only rule for overlaps involving groups
    if(any(startsWith(s$Conclusion[i], "Group"))) {
      if(sum(accepted) != 1L) s$Conclusion[j] = "Disputed"
      rows = j
    }
    else {
      # Two probable results remain probable
      if(any(accepted)) s$Conclusion[i] = "Disputed"
      rows = i
    }

    # Each family sees the other candidates for this sample
    for(r in rows) {
      k = i[i != r]
      note = .competitorText(s$Missing[k], s$GLR[k], "GLR")
      s$Comment[r] = paste(s$Comment[r], note, sep = ". ")
    }
    if(length(rows) > 1L) {
      idx = match(s$Missing[i], am$Missing)
      am$Conclusion[idx] = s$Conclusion[i]
      am$Comment[idx] = s$Comment[i]
    }
  }
  
  # Pairwise matches competing with probable joint matches
  hits = which(am$Conclusion == "Match (LR)" & am$Sample %in% s$Sample)
  for(i in hits) {
    j = which(s$Sample == am$Sample[i])
    if(!all(s$Conclusion[j] %in% c("Probable (GLR)", "Group probable")))
      next

    # Mark both sides as disputed
    k = match(s$Missing[j], am$Missing, nomatch = 0L)
    am$Conclusion[c(i, k)] = "Disputed"
    am$Comment[i] = .competitorText(s$Missing[j], s$GLR[j], "GLR")
    note = .competitorText(am$Missing[i], am$LR[i])
    am$Comment[k] = paste(am$Comment[k], note, sep = ". ")

    # Show the pairwise match in the PM table
    s[j[keep[j]], ] = am[i, names(s)]
  }
  
  list(AM = am, PM = s[keep, , drop = FALSE])
}

# Display tied IDs in matrix order
.shortIDs = function(ids) {
  if(!length(ids)) return(NA_character_)
  if(length(ids) > 2L) ids = c(ids[1:2], "...")
  paste(ids, collapse = "/")
}

# Summarise rows of an LR matrix, checking competitors in both directions
.pairwiseSummary = function(LRmatrix, ids, threshold, threshold2, strict = FALSE,
                            identified = NULL, omit = NULL, joint = NULL) {
  tol = sqrt(.Machine$double.eps)
  cutoff = min(threshold, threshold2)

  # Separate available candidates from joint matches
  claimed = .myintersect(colnames(LRmatrix), names(identified))
  mat = LRmatrix[, colnames(LRmatrix) %notin% c(claimed, joint), drop = FALSE]
  candidates = colnames(mat)
  mat[rownames(mat) %in% omit, ] = NA_real_

  n = length(ids)
  best = vector("list", n)
  comment = rep(NA_character_, n)
  LR = rep(NA_real_, n)
  concl = rep("Inconclusive", n)

  for(i in seq_along(ids)) {
    # Find the best available LR, including values below threshold2
    id = ids[i]
    lrs = mat[id, ]
    LR[i] = .safeMax(lrs)
    if(is.na(LR[i]))
      next

    top = which(lrs == LR[i])
    if(LR[i] > 1 + tol)
      best[[i]] = candidates[top]
    if(LR[i] < cutoff || LR[i] <= 1 + tol) {
      if(LR[i] < 1 - tol) concl[i] = "No match"
      next
    }

    # Check both directions, counting rivals of tied candidates only once
    rival = mat[, top[1]]
    for(j in top[-1L])
      rival = pmax.int(rival, mat[, j], na.rm = TRUE)
    other = which(lrs > 1 + tol & lrs < LR[i])
    k = which(rival > 1 + tol & rownames(mat) != id)

    # A dispute normally requires one hit at each threshold
    tied = length(top) > 1L
    high = LR[i] >= threshold
    competitor = max(0, lrs[other], rival[k], if(tied) LR[i])
    concl[i] = if(high) "Match (LR)" else "Probable (LR)"
    if(competitor == 0) next
    if(strict || competitor >= threshold || (high && competitor >= cutoff))
      concl[i] = "Disputed"

    # Prefer ordinary competitors when both directions qualify
    weak = competitor < cutoff
    if(!weak) {
      other = other[lrs[other] >= cutoff]
      k = k[rival[k] >= cutoff]
    }
    txt = if(tied) "Equal best LRs"
    if(length(other))
      txt = c(txt, .competitorText(candidates[other], lrs[other], weak = weak))
    else if(length(k))
      txt = c(txt, .competitorText(rownames(mat)[k], rival[k], weak = weak, target = .shortIDs(best[[i]])))
    comment[i] = paste(txt, collapse = ". ")
  }

  if(!length(joint)) comment[is.na(LR)] = "No available pairwise LRs"

  # Only individual identifications carry a comment
  claimed = claimed[nzchar(identified[claimed])]
  if(length(claimed)) {
    for(i in seq_along(ids)) {
      hits = claimed[which(LRmatrix[ids[i], claimed] >= threshold2)]
      if(!length(hits))
        next
      note = .competitorText(hits, LRmatrix[ids[i], hits], joint = identified[hits])
      comment[i] = if(is.na(comment[i])) note else paste(comment[i], note, sep = ". ")
    }
  }
  data.frame(ID = as.character(ids), Best = I(best), LR = LR, Conclusion = concl,
             Comment = comment, row.names = NULL)
}


.amDrivenPairwise = function(dvi, threshold, threshold2, LRmatrix, strict = FALSE, identified = NULL,
                             omit = NULL, skipped = NULL, ids = dvi$missing) {
  s = .pairwiseSummary(t.default(LRmatrix), ids, threshold, threshold2, strict, identified, omit)
  fam = unname(getFamily(dvi, ids))

  # Append the reason for skipping joint analysis in the affected families
  i = which(fam %in% names(skipped))
  if(length(i)) {
    reason = skipped[fam[i]]
    sep = ifelse(endsWith(s$Comment[i], "."), " ", ". ")
    s$Comment[i] = ifelse(is.na(s$Comment[i]), reason, paste0(s$Comment[i], sep, reason))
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

  if(threshold <= 1)
    stop2("Argument `threshold` must exceed 1: ", threshold)

  # Both individual and group GLRs use the full joint table
  missing = dvi1$missing
  LRmatrix = LRmatrix %||% pairwiseLR(dvi1, verbose = FALSE)$LRmatrix
  G = pairwiseGLR(joint, vics, missing)
  groups = groupGLR(joint, vics, missing, threshold, threshold2)
  tol = sqrt(.Machine$double.eps)

  # A group takes precedence over probable individual pairings within it
  report = G > 1 + tol & G >= min(threshold, threshold2) - tol
  grouped = unlist(lapply(groups, `[[`, "vics"), use.names = FALSE)
  report[grouped, ] = FALSE
  idx = which(report, arr.ind = TRUE)
  v = vics[idx[, 1]]
  m = missing[idx[, 2]]
  accepted = G[idx] >= threshold - tol

  # Individual matches have the same rows in both orientations
  amRows = pmRows = vector("list", length(groups) + 1L)
  if(length(v)) {
    concl = rep("Probable (GLR)", length(v))
    concl[accepted] = "Match (GLR)"
    amRows[[1]] = pmRows[[1]] = data.frame(
      Family = names(dvi1$am), Missing = m, Sample = v,
      LR = LRmatrix[cbind(v, m)], GLR = G[idx], Conclusion = concl,
      Comment = sprintf("Joint: {%s}", paste(missing, collapse = ",")), row.names = NULL)
  }
  identifiedAM = setNames(sprintf("identified as %s", v[accepted]), m[accepted])
  identifiedPM = setNames(sprintf("identified as %s", m[accepted]), v[accepted])

  # A partial group allocates the samples without claiming any individual MP
  for(i in seq_along(groups)) {
    g = groups[[i]]
    accepted = g$GLR >= threshold - tol
    s = .groupSummary(g, accepted, dvi1$am, joint, LRmatrix)
    amRows[[i + 1L]] = s$AM
    pmRows[[i + 1L]] = s$PM
    if(!accepted)
      next

    identifiedPM[g$vics] = ""
    if(length(g$vics) == length(g$missing))
      identifiedAM[g$missing] = ""
  }
  am = formatSummary(amRows, "AM", dvi = dvi1)
  pm = formatSummary(pmRows, "PM")

  # Summarise unresolved MPs using samples still available
  vics = .mysetdiff(vics, names(identifiedPM))
  for(i in which(is.na(am$Conclusion))) {
    m = am$Missing[i]
    s = .unresolvedGLR(LRmatrix[vics, m], G[vics, m], threshold2)
    am$Sample[i] = .shortIDs(vics[s$best])
    am$LR[i] = s$LR
    am$GLR[i] = s$GLR
    am$Conclusion[i] = s$Conclusion
  }

  list(AM = am, PM = pm, joint = joint, GLRmatrix = G,
       identifiedAM = identifiedAM, identifiedPM = identifiedPM)
}


# Unresolved joint rows in either orientation
.unresolvedGLR = function(lr, glr, threshold2) {
  tol = sqrt(.Machine$double.eps)
  g = .safeMax(glr)

  # Compare LRs only among pairings with the best GLR
  idx = if(is.na(g)) seq_along(lr) else which(glr == g)
  l = .safeMax(lr[idx])
  score = if(is.na(g)) l else g
  noMatch = isTRUE(score < 1 - tol) && !isTRUE(l >= threshold2)

  # Below one, report the GLR alone
  if(isTRUE(g < 1 - tol)) l = NA_real_
  if(!isTRUE(g > 1 + tol) && !isTRUE(l > 1 + tol))
    idx = integer()
  else if(!is.na(l))
    idx = idx[which(lr[idx] == l)]

  list(best = idx, LR = l, GLR = g,
       Conclusion = if(noMatch) "No match" else "Inconclusive")
}


# AM and PM rows for a single group
#' @importFrom verbalisr verbalise
.groupSummary = function(g, accepted, am, joint, LRmatrix) {
  m = g$missing
  v = g$vics
  MPs = paste(m, collapse = "/")
  samples = paste(v, collapse = "/")
  partial = length(v) < length(m)
  conclusion = if(accepted) "Group match" else "Group probable"

  # Each AM pairing is unambiguous for a single sample
  lrAM = lrPM = NA_real_
  if(g$symmetric || length(v) == 1L) {
    lrs = LRmatrix[v, m, drop = FALSE]
    lrAM = vapply(m, function(id) .safeMax(lrs[, id]), 0)
    lrPM = vapply(v, function(id) .safeMax(lrs[id, ]), 0)
  }

  # Show both sets, with a single sample written without braces
  mm = paste0("{", paste(m, collapse = ","), "}")
  vv = paste0("{", paste(v, collapse = ","), "}")
  sets = paste(mm, "=", vv)
  if(partial)
    sets = if(length(v) == 1L) paste(v, "matches", mm) else paste(vv, "match", mm)

  # For three missing persons, report only whether support is equal
  if(length(m) == 3L) {
    commentAM = commentPM = if(g$symmetric) paste("Symmetric:", sets) else paste(sets, "(unequal support)")
  }
  else if(g$symmetric) {
    rel = format(verbalise(am, m), cap = FALSE, simplify = TRUE, collapse = " + ")
    rel = sub("siblings", "sibs", rel, fixed = TRUE)
    commentAM = commentPM = sprintf("Symmetric, %s: %s", rel, sets)
  }

  # For unequal pairs, give the preferred identity and ratio
  else if(partial)
    commentAM = commentPM = sprintf("%s. Best: %s (%.3g:1).", sets, joint[[v]][1], g$ratio)
  else {
    commentAM = sprintf("%s favoured (%.3g:1)", unlist(joint[1, m]), g$ratio)
    commentPM = sprintf("%s favoured (%.3g:1)", unlist(joint[1, v]), g$ratio)
  }

  summaryAM = data.frame(Family = names(am), Missing = m, Sample = samples,
                         LR = lrAM, GLR = g$GLR, Conclusion = conclusion,
                         Comment = commentAM, row.names = NULL)
  summaryPM = data.frame(Sample = v, Family = names(am), Missing = MPs,
                         LR = lrPM, GLR = g$GLR, Conclusion = conclusion,
                         Comment = commentPM, row.names = NULL)
  list(AM = summaryAM, PM = summaryPM)
}


.pmDrivenDVI = function(dvi, threshold, threshold2, LRmatrix, strict = FALSE, identified = NULL,
                        omit = NULL, ids = names(dvi$pm), GLRmatrix = NULL) {
  # Keep joint candidates out of the pairwise classification
  joint = .mysetdiff(colnames(GLRmatrix), names(identified))
  s = .pairwiseSummary(LRmatrix, ids, threshold, threshold2, strict, identified, omit, joint)
  s$GLR = rep(NA_real_, nrow(s))

  # Reportable joint results have already been handled
  if(length(joint)) {
    unresolved = which(s$Conclusion %in% c("No match", "Inconclusive"))
    for(i in unresolved) {
      v = ids[i]
      res = .unresolvedGLR(LRmatrix[v, joint], GLRmatrix[v, joint], threshold2)

      # A simple family may supply the only viable pairing
      if(!is.na(s$LR[i]) && is.na(res$GLR)) next
      if(isTRUE(s$LR[i] > 1) && isTRUE(res$GLR <= 1)) next

      s$Best[[i]] = joint[res$best]
      s$LR[i] = res$LR
      s$GLR[i] = res$GLR
      s$Conclusion[i] = res$Conclusion
    }
  }

  # Look up families before formatting tied missing-person IDs
  fam = getFamily(dvi, colnames(LRmatrix))
  families = vapply(s$Best, function(x) .shortIDs(unique.default(fam[x])), "")
  data.frame(Sample = s$ID, Family = families, Missing = vapply(s$Best, .shortIDs, ""),
             s[c("LR", "GLR", "Conclusion", "Comment")], row.names = NULL)
}
