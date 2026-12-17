#' Undisputed identifications in a DVI problem
#'
#' This function uses the pairwise LR matrix to find *undisputed* matches between victims
#' and missing individuals. An identification \eqn{V_i = M_j} is called undisputed,
#' relative to a threshold T, if the corresponding likelihood ratio \eqn{LR_{i,j} \geq T}
#' AND \eqn{LR_{i,j}} is at least T times greater than all other pairwise LRs involving
#' \eqn{V_i} or \eqn{M_j}.
#'
#' If the parameter `strict` is set to TRUE, the last criterion is replaced with the
#' stronger requirement that all other pairwise LRs involving \eqn{V_i} or \eqn{M_j} must
#' be at most 1.
#'
#' @param dvi A `dviData` object, typically created with [dviData()].
#' @param pairings A list of possible pairings for each victim. If NULL, all
#'   sex-consistent pairings are used.
#' @param ignoreSex A logical.
#' @param threshold A number greater than 1, the threshold signifying a significant LR.
#' @param strict A logical affecting the definition of being undisputed (see Details).
#'   Default: FALSE.
#' @param limit A nonnegative number passed to [pairwiseLR()] to filter the remaining
#'   pairings. The search for undisputed matches uses the full LR matrix regardless of
#'   this limit.
#' @param nkeep An integer, or NULL. If given, only the `nkeep` most likely pairings are
#'   kept for each victim.
#' @param numCores Deprecated and ignored.
#' @param keepLRmatrs A logical; for internal purposes. Default: FALSE.
#' @param verbose A logical. Default: TRUE.
#'
#' @seealso [pairwiseLR()], [findExcluded()]
#'
#' @return A list with the following entries:
#'
#'  * `dviReduced`: A reduced version of `dvi`, where undisputed
#'   victims/missing persons are removed, and data from undisputed victims inserted into
#'   the reference data.
#'
#'  * `summary`: A data frame summarising the undisputed matches. Victims without
#'   remaining pairings are marked `No candidates`.
#'
#'  * `LRmatrix`: The last pairwise LR matrix computed, or a list of all
#'   such matrices if `keepLRmatrs = TRUE`.
#'
#' @examples
#'
#' \donttest{
#' u1 = findUndisputed(planecrash, verbose = FALSE)
#' u1$summary
#'
#' # With `strict = TRUE`, the match M3 = V2 goes away
#' u2 = findUndisputed(planecrash, strict = TRUE, verbose = FALSE)
#' u2$summary
#'
#' # Reason: M3 has LR > 1 also against V7
#' u2$LRmatrix[, "M3"] |> round(2)
#' }
#'
#' @export
findUndisputed = function(dvi, pairings = NULL, ignoreSex = FALSE, 
                          threshold = 1e4, strict = FALSE,
                          limit = 0, nkeep = NULL, numCores = 1, 
                          keepLRmatrs = FALSE, verbose = TRUE) {
  
  if(verbose) {
    cat("Finding undisputed matches\n")
    cat("Pairwise LR threshold =", threshold, "\n")
  }

  if(!isTRUE(length(threshold) == 1 && threshold > 1))
    stop2("`threshold` must be a number larger than 1: ", threshold %||% "NULL")
  
  # Ensure proper dviData object
  dvi = consolidateDVI(dvi)
  
  if(!length(dvi$pm) || !length(dvi$missing))
    return(list(dviReduced = dvi, summary = NULL))
  
  # AM components (for use in output)
  comp = getFamily(dvi, dvi$missing)
  
  # Initialise pairings if not given
  dvi$pairings = pairings %||% dvi$pairings %||% generatePairings(dvi, ignoreSex = ignoreSex)
  
  # Initialise output
  RES = list()
  
  if(keepLRmatrs)
    LRmatrices = list()
  
  # Loop until problem solved - or no more undisputed matches
  stp = 0
  ss = NULL
  
  while(TRUE) {
    
    stp = stp + 1
    
    if(verbose)
      cat(sprintf("\nStep %d:\n", stp))
    
    vics = names(dvi$pm)
    missing = dvi$missing
    
    # Pairwise LR matrix
    if(is.null(ss))
      ss = pairwiseLR(dvi, limit = limit, nkeep = nkeep, check = FALSE, verbose = verbose)
    
    B = ss$LRmatrix
    if(keepLRmatrs)
      LRmatrices[[stp]] = B
    
    # Indices of undisputed matches
    undisp = undisputedEntries(B, threshold, strict = strict)
    nu = nrow(undisp)
    
    if(verbose) {
      if(nu == 0) 
        cat(sprintf("No%s undisputed matches\n", if(stp > 1) " further" else ""))
      else 
        cat(sprintf("%d undisputed match%s\n", nu, if(nu == 1) "" else "es"))
    }
    
    if(nu == 0)
      break
    
    for(i in seq_len(nu)) {
      rw = undisp[i,1]
      cl = undisp[i,2]
      vic = vics[rw] 
      RES[[vic]] = list(Step = stp, Missing = missing[cl], LR = B[rw,cl])
      
      if(verbose)
        cat(sprintf(" %s = %s (LR = %.3g)\n", vic, missing[cl], B[rw,cl]))
    }
    
    undispVics = vics[undisp[, 1]]
    undispMP = missing[undisp[, 2]]
    
    # Data from identified samples (keep for updating dviRed below)
    undispData = dvi$pm[undispVics]
    
    # Reduced DVI dataset
    newvics = setdiff(vics, undispVics)
    newmissing = setdiff(missing, undispMP)
    dvi = subsetDVI(dvi, pm = newvics, missing = newmissing, verbose = verbose)
    
    # Victims removed with no remaining pairings
    for(v in setdiff(newvics, names(dvi$pm)))
      RES[[v]] = list(Step = stp, Missing = NA, LR = NA)
    
      
    # Move vic data to AM data
    names(undispVics) = undispMP
    relevantMP = intersect(undispMP, unlist(labels(dvi$am)))
    if(length(relevantMP))
      dvi$am = transferMarkers(from = undispData, to = dvi$am, 
                               idsFrom = undispVics[relevantMP], 
                               idsTo = relevantMP, erase = FALSE)
    
    # Break?
    if(!length(newmissing) || !length(newvics))
      break
    
    # Reuse LRs if no surviving AM family received new genotype data
    if(length(relevantMP) || !is.null(nkeep)) {
      ss = NULL
    }
    else {
      ss$LRmatrix = ss$LRmatrix[names(dvi$pm), dvi$missing, drop = FALSE]
      ss$pairings = lapply(ss$pairings[names(dvi$pm)], .mysetdiff, y = undispMP)
    }
  }
  
  summary = do.call(rbind.data.frame, RES)
  isExcl = is.na(summary$Missing)
  step = paste0("Undisputed, step ", summary$Step, if(strict) " (strict)" else "")
  
  if(nrow(summary)) {
    summary$Sample = names(RES)
    summary$Family = comp[summary$Missing]
    summary$Conclusion = ifelse(isExcl, "No candidates", "Match (LR)")
    summary$Comment = ifelse(isExcl, "No remaining pairings", step)
    summary = summary[c("Family", "Missing", "Sample", "LR", "Conclusion", "Comment")]
    rownames(summary) = NULL
  }
  else {
    summary = NULL
  }
  
  # Update pairings using output from the last pairwiseLR
  if(length(dvi$pm) && length(dvi$missing))
    dvi$pairings = ss$pairings
  
  # Keep all or last LR matrix
  LRmatrix = if(keepLRmatrs) LRmatrices else B
  
  list(dviReduced = dvi, summary = summary, LRmatrix = LRmatrix)
}
