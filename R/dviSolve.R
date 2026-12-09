#' A complete workflow for solving a DVI case
#'
#' Wraps the main `dvir` workflow for DVI analysis and identification of likely AM--PM
#' matches.
#'
#' The function roughly implements the following workflow:
#'
#' - **Preparation and QC**
#'   - Consolidate data and validate input: [checkDVI()]
#'   - Generate pairings: [generatePairings()]
#'
#' - **Initial reduction**
#'   - Detect and remove nonidentifiable missing persons: [findNonidentifiable()]
#'
#' - **Iterative reduction** (repeat until stable)
#'   - Excluded individuals and pairings: [findExcluded()]
#'   - Undisputed matches from pairwise LRs: [findUndisputed()]
#'
#' - **AM-driven analysis**: [amDrivenDVI()]
#'   - Complex families (>1 missing): Joint analysis and GLRs, unless skipped
#'   - Simple and skipped families: Summarise the remaining pairwise LRs
#'
#' - **PM-driven analysis**
#'   - Summarise remaining victim samples.
#'
#' - **Output**
#'   - Format AM and PM summaries: [formatSummary()]
#'
#' @param dvi A `dviData` object.
#' @param threshold LR threshold for 'significant' match.
#' @param threshold2 LR threshold for 'probable' match. By default set to `threshold/10`.
#' @param maxIncomp	An integer passed onto [findExcluded()]. A pairing is excluded if the
#'   number of incompatible markers exceeds this.
#' @param ignoreSex A logical, by default FALSE.
#' @param strict A logical affecting the definition of undisputed and probable matches.
#'   See [findUndisputed()]. Default: FALSE.
#' @param limit	A number passed onto [findUndisputed()]; only pairwise LR values above
#'   this are considered.
#' @param joint A logical. If FALSE, summarise complex families using pairwise LRs instead
#'   of joint analysis. Default: TRUE.
#' @param maxAssign A positive integer, or `Inf`; the maximum number of assignments
#'   allowed in a joint analysis. Default: 1e5. Families exceeding this limit are
#'   summarised using pairwise LRs instead.
#' @param detailedOutput A logical, by default FALSE. See Details.
#' @param computeLR0 A logical. If TRUE, reference-free diagnostics are added to joint
#'   tables when `detailedOutput = TRUE`.
#' @param verbose,debug Logicals.
#'
#' @return A list of data frames `AM` and `PM` summarising the results,
#'   including any previously fixed identifications in `dvi$identifications`.
#'   If joint analysis is skipped, complex-family AM results contain pairwise LR
#'   summaries, with the reason for skipping given in the Comment column.
#'   Pairwise summaries name the best candidate when its LR exceeds 1. Ties are
#'   separated by a slash, with `/...` after the first two IDs if more are tied.
#'   On inconclusive joint AM rows, Sample refers to the best pairwise LR.
#'   If `detailedOutput = TRUE`, the output also includes:
#'
#' * `LRmatrix`: the LR matrix from the first call to `findUndisputed()`
#' * `exclusionMatrix` the exclusion matrix from the first call to `findExcluded()`
#' * `jointTables`: a list of joint tables for each complex family analysed jointly
#'
#' @examples
#' dviSolve(example2)
#' dviSolve(example2, threshold = 5, detailedOutput = TRUE, verbose = FALSE)
#'
#' @export
dviSolve = function(dvi, threshold = 1e4, threshold2 = max(1, threshold/10),
                    maxIncomp = 2, ignoreSex = FALSE, strict = FALSE, limit = 0,
                    joint = TRUE, maxAssign = 1e5, detailedOutput = FALSE, computeLR0 = FALSE,
                    verbose = TRUE, debug = FALSE) {

  timer = if(verbose) newTimer() else NULL

  origdvi = dvi = consolidateDVI(dvi)
  summariesAM = summariesPM = list(dvi$identifications)

  if(ignoreSex || is.null(dvi$pairings))
    dvi$pairings = generatePairings(dvi, ignoreSex = ignoreSex)

  # ---------------------------------------------------------------------------------------------
  logHeader("Checking dataset", verbose, timer)

  checkDVI(dvi, verbose = debug, ignoreSex = ignoreSex)
  if(verbose)
    cat("Ok\n")

  if(!length(dvi$pm) || !length(dvi$missing)) {
    res = list(AM = formatSummary(summariesAM, "AM", dvi = origdvi),
               PM = formatSummary(summariesPM, "PM", dvi = origdvi))
    if(detailedOutput) {
      res$LRmatrix = res$exclusionMatrix = NULL
      res$jointTables = list()
    }
    return(res)
  }
  
  # ---------------------------------------------------------------------------------------------
  logHeader("Nonidentifiable MPs", verbose, timer)
  
  non = findNonidentifiable(dvi)
  dvi = non$dviReduced
  summariesAM = c(summariesAM, list(non$summary))
  if(verbose)
    printSummary(non$summary, nulltext = "None")
  
  iter = 0

  # Loop until no change: excl, undisp, excl, ...
  while(TRUE) {
    
    iter = iter + 1
    
    # ---------------------------------------------------------------------------------------------
    logHeader("Exclusions, iteration" |> paste(iter), verbose, timer)

    excl = findExcluded(dvi, maxIncomp = maxIncomp, verbose = debug)

    # Store first exclusion matrix
    if(iter == 1)
      EXCLmat1 = excl$exclusionMatrix
    
    # Break loop if no change - but not in first iter!
    if(dviEqual(excl$dviReduced, dvi)) {
      if(verbose) cat("No exclusions", if(iter > 1) "; breaking loop", "\n", sep = "")
      if(iter > 1)
        break
    }
    else {
      s = excl$summary
      summariesAM = c(summariesAM, list(s$AM))
      summariesPM = c(summariesPM, list(s$PM))
      
      if(verbose) {
        removedPrs = removedPairings(excl$dviReduced, dvi)
        printSummary(s, addNewline = removedPrs > 0)
        
        if(removedPrs)
          cat(sprintf("Excluded %s\n", pluralise("individual pairing", removedPrs)))
      }
      dvi = excl$dviReduced
    }
    
    # ---------------------------------------------------------------------------------------------
    logHeader("Undisputed, iteration" |> paste(iter), verbose, timer)
    
    und = findUndisputed(dvi, threshold = threshold, strict = strict, limit = limit, 
                         keepLRmatrs = (iter == 1), verbose = debug)

    # Store first LR matrix
    if(iter == 1) {
      LRmat1 = und$LRmatrix[[1]]
      LRmat = und$LRmatrix[[length(und$LRmatrix)]]
    }
    else 
      LRmat = und$LRmatrix
    
    if(dviEqual(und$dviReduced, dvi)) {
      if(verbose) cat("No change; breaking loop\n")
      break
    }
    else {
      s = und$summary
      summariesAM = c(summariesAM, list(s))
      summariesPM = c(summariesPM, list(s))
      
      if(verbose) {
        removedPrs = removedPairings(und$dviReduced, dvi)
        printSummary(s, addNewline = removedPrs > 0)
        if(removedPrs) {
          a = pluralise("pairing", removedPrs)
          if(limit == 0) 
            cat(sprintf("Removed %s with LR = 0\n", a))
          else 
            cat(sprintf("Removed %s with LR < %g (`limit`)\n", a, limit))
        }
      }
      dvi = und$dviReduced
    }
  }

  
  # ---------------------------------------------------------------------------------------------
  logHeader("AM-driven: Complex families", verbose, timer)

  nMiss = nMissFam(dvi)
  complexFams = names(nMiss[nMiss > 1])
  missing = dvi$missing
  vics = names(dvi$pm)

  # The last reduction may have removed IDs after the LR matrix was computed
  if(is.null(LRmat))
    LRmat = matrix(NA_real_, length(vics), length(missing), dimnames = list(vics, missing))
  else if(length(vics) != nrow(LRmat) || length(missing) != ncol(LRmat))
    LRmat = LRmat[vics, missing, drop = FALSE]

  jointTabs = list()
  identifiedAM = identifiedPM = skipped = character()
  if(verbose)
    cat("Complex families:", length(complexFams), "\n")

  if(!joint) {
    skipped[complexFams] = "Joint analysis skipped"
    complexFams = character()
  }

  # Each joint analysis uses the PM samples still available to this family
  for(fam in complexFams) {
    dvi1 = subsetDVI(dvi, am = fam, pm = vics, verbose = FALSE)
    s = .complexFamDVI(dvi1, threshold = threshold, LRmatrix = LRmat, maxAssign = maxAssign,
                       computeLR0 = computeLR0 && detailedOutput,
                       verbose = if(verbose) "status" else FALSE)
    if(!is.null(s$reason)) {
      skipped[fam] = s$reason
      if(verbose)
        cat(fam, ": ", s$reason, "\n", sep = "")
      next
    }

    summariesAM = c(summariesAM, list(s$AM))
    summariesPM = c(summariesPM, list(s$PM))
    if(detailedOutput)
      jointTabs[[fam]] = s$joint
    if(verbose)
      print(s$AM)

    # The whole family has an AM summary, but only accepted matches leave the candidate pool
    missing = .mysetdiff(missing, s$AM$Missing)
    vics = .mysetdiff(vics, s$PM$Sample)
    identifiedAM[names(s$identifiedAM)] = s$identifiedAM
    identifiedPM[names(s$identifiedPM)] = s$identifiedPM
  }

  # ---------------------------------------------------------------------------------------------
  logHeader("AM-driven: Pairwise summaries", verbose, timer)

  if(length(missing)) {
    s = .amDrivenPairwise(dvi, threshold2, LRmat, strict = strict, ids = missing,
                          identified = identifiedPM, omit = names(identifiedAM), skipped = skipped)
    summariesAM = c(summariesAM, list(s))
    if(verbose)
      print(s)
  }

  # ---------------------------------------------------------------------------------------------
  logHeader("PM-driven: Remaining victims", verbose, timer)

  if(verbose)
    cat("Remaining victims:", length(vics), "\n")
  if(length(vics)) {
    s = .pmDrivenDVI(dvi, threshold2, LRmat, strict = strict, ids = vics,
                     identified = identifiedAM, omit = names(identifiedPM))
    summariesPM = c(summariesPM, list(s))
  }

  # Collect results
  resultAM = formatSummary(summariesAM, orientation = "AM", dvi = origdvi)
  resultPM = formatSummary(summariesPM, orientation = "PM", dvi = origdvi)

  res = list(AM = resultAM, PM = resultPM)
  
  if(detailedOutput) {
    res$LRmatrix = LRmat1
    res$exclusionMatrix = EXCLmat1
    res$jointTables = jointTabs
  }
  

  # ---------------------------------------------------------------------------------------------
  logHeader("Analysis complete", verbose, timer)
  
  res
}




# Utilities -----------------------------------------------------------------------------------


newTimer = function() {
  timer = new.env(parent = emptyenv())
  timer$start = timer$last = proc.time()[["elapsed"]]
  timer
}

formatTimer = function(x) {
  if(x < 10) 
    return(sprintf("%.1fs", x))

  x = round(x)
  if(x < 60) 
    sprintf("%ds", x)
  else if(x < 3600) 
    sprintf("%dm%02ds", x %/% 60, x %% 60)
  else 
    sprintf("%dh%02dm", x %/% 3600, (x %% 3600) %/% 60)
}

logHeader = function(x, verbose = TRUE, timer = NULL, width = 50) {
  if(!verbose)
    return(invisible(NULL))

  if(!is.null(timer)) {
    now = proc.time()[["elapsed"]]
    x = sprintf("%s  [+%s | %s]", x,
                formatTimer(now - timer$last),
                formatTimer(now - timer$start))
    timer$last = now
  }

  y = paste0(strrep("-", 6), " ", x, " ")
  cat("\n", y, strrep("-", max(0, width - nchar(y))), "\n\n", sep = "")
  invisible(NULL)
}


printSummary = function(s, nulltext = NULL, addNewline = FALSE) {
  if(is.null(s) || (length(s) == 2 && is.null(s$AM) && is.null(s$PM))) {
    if(!is.null(nulltext))
      cat(nulltext, "\n")
    return()
  }
  if(is.data.frame(s)) {
    print(s)
    if(addNewline) cat("\n")
    return(invisible())
  }
  
  if(!is.null(s$AM)) {
    cat("$AM\n"); print(s$AM)
  }
  if(!is.null(s$PM)) {
    cat("$PM\n"); print(s$PM)
  }
  if(addNewline) cat("\n")
}
