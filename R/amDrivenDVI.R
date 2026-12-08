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
#' @param dvi A `dviData` object.
#' @param fams A character; the names of families to consider. By default, all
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
  
  #if(verbose)
  #  cat("AM-driven analysis\n")
  
  if(!length(dvi$pm) || !length(dvi$missing))
    return(list(dviReduced = dvi, summary = NULL))
  
  if(is.null(fams))
    famnames = names(dvi$am)
  else if(identical(fams, "simple"))
    famnames = getSimpleFams(dvi)
  else if(identical(fams, "nonsimple"))
    famnames = setdiff(names(dvi$am), getSimpleFams(dvi))
  else
    famnames = fams

  # Number of missing in each fam
  comp = getFamily(dvi, ids = dvi$missing)
  nMiss = sapply(famnames, function(fam) sum(comp == fam))
  names(nMiss) = famnames
  
  # Compute LR matrix once and for all
  LRmat = pairwiseLR(dvi, check = FALSE, verbose = FALSE)$LRmatrix
  
  # List of summaries (to be combined below)
  summariesAM = summariesPM = NULL
  skipped = setNames(logical(length(famnames)), famnames)
  
  for(fam in famnames) {
    
    dvi1 = subsetDVI(dvi, am = fam, verbose = FALSE)
    if(verbose)
      cat(sprintf("Family %s: %d missing (%s)", fam, length(dvi1$missing), 
                  toString(dvi1$missing)))
    
    if(nMiss[fam] == 1) {
      s0 = .amDrivenPairwise(dvi1, threshold2 = threshold2, LRmatrix = LRmat)
      s = list(AM = s0, PM = s0)
    }
    else {
      s = .complexFamDVI(dvi1, threshold = threshold, threshold2 = threshold2,
                         LRmatrix = LRmat, verbose = FALSE)
      skipped[fam] = is.null(s$joint)
    }
   
    summariesAM = c(summariesAM, list(s$AM))
    summariesPM = c(summariesPM, list(s$PM))
    if(verbose)
      cat(" -->", if(is.null(s$AM)) "Inconclusive" else toString(unique(s$AM$Conclusion)), "\n")
  }
  
  if(verbose) cat("\nAM-driven results:\n")
  
  summaryAM = formatSummary(summariesAM, "AM")
  summaryPM = formatSummary(summariesPM, "PM")
  
  if(is.null(summaryAM)) {
    if(verbose)
      cat("No reduction of the dataset\n")
    return(list(dviReduced = dvi, summary = NULL))
  }
  
  # Reduce DVI, but retain families for which joint analysis was skipped
  analysed = summaryAM$Missing[!skipped[summaryAM$Family]]
  remainMissing = setdiff(dvi$missing, analysed)
  remainVics = setdiff(names(dvi$pm), summaryPM$Sample)
  if(length(remainMissing))
    dviRed = subsetDVI(dvi, pm = remainVics, missing = remainMissing, verbose = FALSE)
  else
    dviRed = NULL
  
  if(verbose)  {
    nam = length(dviRed$am)
    cat("Reduced dataset:", if(nam==1) "1 family remaining\n" else paste(nam, "families remaining\n"))
  }
  
  # Handle victims with no match
  if(length(remainVics)) {
    summList = lapply(remainVics, function(id) {
      maxLR = .safeMax(LRmat[id, ])
      if(is.na(maxLR)) {
        conclusion = "No match"
        comment = "No remaining pairings"
      }
      else {
        bestMatch = colnames(LRmat)[which.max(LRmat[id, ])]
        conclusion = ifelse(maxLR > threshold, "Disputed", "No match")
        comment = sprintf("Best: %s (LR=%.3g)", bestMatch, maxLR)
      }
      data.frame(Sample = id,  Conclusion = conclusion, Comment = comment, row.names = NULL)
    })
    summ = do.call(rbind, summList)
    summaryPM = formatSummary(list(summaryPM, summ), "PM")
  }
  
  list(dviReduced = dviRed, summary = list(AM = summaryAM, PM = summaryPM))
}


# Summarise pairwise evidence for each missing person, independently of family structure
.amDrivenPairwise = function(dvi, threshold2, LRmatrix = NULL) {
  if(is.null(LRmatrix))
    LRmatrix = pairwiseLR(dvi, check = FALSE, verbose = FALSE)$LRmatrix

  fam = getFamily(dvi, dvi$missing)

  # As in the PM-driven summary, retain competing LRs in the supplied matrix
  summaries = lapply(dvi$missing, function(miss) {
    lrs = if(is.null(LRmatrix)) numeric() else LRmatrix[, miss]
    names(lrs) = rownames(LRmatrix)
    maxLR = .safeMax(lrs, default = NA_real_)
    bestMatch = if(is.na(maxLR)) NA_character_ else names(lrs)[which.max(lrs)]

    # Significant candidates and runner-up(s), using the PM-driven threshold convention
    high = lrs[!is.na(lrs) & lrs >= threshold2 - .Machine$double.eps]
    rups = lrs[!is.na(lrs) & names(lrs) != bestMatch]

    if(length(high) > 1) {
      concl = "Disputed"
      also = high[names(high) != bestMatch]
      comment = paste("Also:", paste(sprintf("%s (LR=%.2g)", names(also), also), collapse = ", "))
    }
    else if(length(high) == 1) {
      concl = "Probable"
      ruptxt = if(length(rups)) sprintf("%s (LR=%.2g)", names(rups)[which.max(rups)], max(rups)) else "-"
      comment = paste("Runner-up:", ruptxt)
    }
    else if(is.na(maxLR)) {
      concl = "Inconclusive"
      comment = "No available pairwise LRs"
    }
    else if(maxLR >= 1) {
      concl = "Inconclusive"
      comment = sprintf("Best: %s", bestMatch)
    }
    else {
      concl = "No match"
      comment = NA_character_
    }

    data.frame(Family = unname(fam[miss]), Missing = miss, Sample = bestMatch,
               LR = maxLR, Conclusion = concl, Comment = comment, row.names = NULL)
  })
  do.call(rbind, summaries)
}


.complexFamDVI = function(dvi1, threshold = 1e4, threshold2 = max(1, threshold/10),
                          LRmatrix = NULL, joint = TRUE, verbose = FALSE, progress = FALSE, ...) {
  
  verbose = if(isTRUE(verbose)) c("input", "status", "details") else if(isFALSE(verbose)) character(0) else verbose
  show = function(type, expr) {if(type %in% verbose) force(expr)}
  
  origDvi = dvi1
  summAM = summPM = list()
  
  # Joint analysis can be skipped deliberately, or if no samples remain or the grid is too large
  j = if(joint && length(dvi1$pm))
    tryCatch(dviJoint(dvi1, verbose = verbose, progress = progress, ...),
             dviMaxAssign = identity)

  if(is.null(j) || inherits(j, "dviMaxAssign")) {
    reason = if(!joint) "Joint analysis skipped" else if(is.null(j))
      "Joint analysis skipped: No remaining samples" else
        sprintf("Joint analysis skipped: >%.0f assignments", j$maxAssign)
    msg = if(inherits(j, "dviMaxAssign")) paste("SKIPPED:", conditionMessage(j)) else reason
    show("status", cat(sprintf("Family %s: %s\n", names(dvi1$am), msg)))
  
    # Pairwise results are independent suggestions, not joint identifications
    s = .amDrivenPairwise(dvi1, threshold2 = threshold2, LRmatrix = LRmatrix)
    s$Sample[s$Conclusion %in% c("Inconclusive", "No match")] = NA_character_
    s$Comment = paste0(ifelse(is.na(s$Comment), "", paste0(s$Comment, ". ")), reason)
    return(list(AM = s, PM = NULL, joint = NULL))
  }
  
  j0 = j # store for output
  
  # Pairwise matrix (usually precomputed)
  if(is.null(LRmatrix))
    LRmatrix = pairwiseLR(dvi1, check = FALSE, verbose = FALSE)$LRmatrix
  
  # Pairwise GLR
  pairGLR = pairwiseGLR(dvi1, jointTable = j, LRmatrix = LRmatrix, threshold = threshold)

  # If any significant GLRs, add to summaries and reduce  
  if(!is.null(s <- pairGLR$summary)) {
    
    show("details", {cat("\nPairwise GLR:\n"); print(s)})
    
    summAM = c(summAM, list(s))
    summPM = c(summPM, list(s))
    dvi1 = pairGLR$dviReduced
    j = j[, !names(j) %in% c(s$Sample, s$Missing), drop = FALSE] # If empty dvi: Only loglik column
  } 
  
  # Symmetric GLR
  symGLR = symmetricGLR(dvi1, jointTable = j, LRmatrix = LRmatrix, threshold = threshold, verbose = verbose)
  if(!is.null(s <- symGLR)) {
    summAM = c(summAM, list(s$AM))
    summPM = c(summPM, list(s$PM))
  }

  summaryAM = formatSummary(summAM, "AM", dvi = origDvi)
  summaryPM = formatSummary(summPM, "PM")  # don't fill

  # Inconclusive: add best GLR
  inconc = is.na(summaryAM$GLR)
  if(any(inconc)) {
    GLRmatrix = pairGLR$GLRmatrix
    summaryAM$GLR[inconc] = apply(GLRmatrix[, inconc, drop = FALSE], 2, .safeMax)
    summaryAM$Conclusion[inconc] = "Inconclusive"
    
    # Also add best LR for each missing
    miss = summaryAM$Missing[inconc]
    best = apply(LRmatrix[, miss, drop = FALSE], 2, .safeMax)
    summaryAM$LR[inconc] = best
  }

  # Return summaries for this family
  list(AM = summaryAM, PM = summaryPM, joint = j0)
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


.pmDrivenDVI = function(dvi, threshold2, LRmatrix = NULL, origdvi = dvi) {
  
  vics = names(dvi$pm)
  nv = length(vics)
  
  if(is.null(LRmatrix))
    LRmatrix = pairwiseLR(dvi, check = FALSE, verbose = FALSE)$LRmatrix
  
  # Note: If LRmatrix is supplied, do not subset it to the current dvi. 
  # Remaining PMs at this stage are normally disputed, and we want the full comparison.
  
  famMap = getFamily(origdvi, colnames(LRmatrix))
  fam = character(nv)
  miss = character(nv)
  LR = numeric(nv)
  concl = character(nv)
  comment = character(nv)
  
  for(i in seq_len(nv)) {
    v = vics[i]
    lrs = LRmatrix[v, ]
    names(lrs) = colnames(LRmatrix)

    # Max LR and the corresponding missing (first of, if several)
    maxLR = .safeMax(lrs)
    if(is.na(maxLR))
      stop2("Something is wrong: No LRs for victim ", v)
    bestMatch = names(lrs)[which.max(lrs)]
    
    # All LRs exceeding threshold
    high = lrs[!is.na(lrs) & lrs >= threshold2 - .Machine$double.eps]
  
    # Runners-up
    rups = lrs[!is.na(lrs) & names(lrs) != bestMatch]
    
    LR[i] = maxLR
    
    if(length(high) > 1) {
      fam[i] = famMap[bestMatch]
      miss[i] = bestMatch
      concl[i] = "Disputed"
      also = high[names(high) != bestMatch]
      comment[i] = paste("Also:", paste(sprintf("%s (LR=%.2g)", names(also), also), collapse = ", "))
    }
    else if(length(high) == 1) {
      fam[i] = famMap[bestMatch]
      miss[i] = bestMatch
      concl[i] = "Probable"
      if(length(rups) > 0) 
        ruptxt = sprintf("%s (LR=%.2g)", names(rups)[which.max(rups)], max(rups))
      else 
        ruptxt = "-"
      comment[i] = paste("Runner-up:", ruptxt)
    }
    else if(maxLR >= 1) {
      concl[i] =  "Inconclusive"
      comment[i] = sprintf("Best: %s", bestMatch)
    }
    else {
      concl[i] = "No match"
      comment[i] = NA
    }
  }
  
  # Summary
  data.frame(Sample = vics, Family = fam, Missing = miss, LR = LR, 
             Conclusion = concl, Comment = comment, row.names = NULL)
}
