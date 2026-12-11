#' A complete workflow for solving a DVI case
#'
#' Analyse a DVI case and summarise likely AM--PM matches.
#'
#' @details The workflow is roughly as follows:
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
#'   - Nonidentifiable missing persons: [findNonidentifiable()]
#'   - Undisputed matches from pairwise LRs: [findUndisputed()]
#'
#' - **AM-driven analysis**: [amDrivenDVI()]
#'   - Complex families (>1 missing): Joint analysis and GLRs
#'   - Simple families: Summarise remaining pairwise LRs
#'
#' - **PM-driven analysis**
#'   - Summarise remaining victim samples.
#'
#' - **Output**
#'   - Format AM and PM summaries: [formatSummary()]
#'
#' **Conclusion codes**
#'
#' * `Undisputed`: Pairwise match satisfying the criteria in [findUndisputed()].
#' * `Match (GLR)`: Individual match supported by a joint GLR above or equal to `threshold`.
#' * `Symmetric match`: Joint GLR above or equal to `threshold` for a symmetric group assignment.
#' * `Probable`: Pairwise LR above or equal to `threshold2`, without strong competitors.
#' * `Probable (GLR)`: Individual match supported by a joint GLR between the two thresholds.
#' * `Symmetric probable`: Symmetric assignment supported by a joint GLR between the two thresholds.
#' * `Disputed`: Competing matches involving the same missing person or victim sample.
#' * `Inconclusive`: Some LR (or GLR) is at least 1, but none reach `threshold2`.
#' * `No match`: All available LRs (or GLRs) are below 1.
#' * `Excluded`: All considered pairings have too many genetic inconsistencies.
#' * `Excluded*`: No compatible pairings remain.
#' * `Nonidentifiable`: No genetic connection to reference individuals.
#' * `Nonidentifiable*`: Became nonidentifiable during iterative reduction.
#' * `Provided`: Identification supplied manually through [setPairing()] (allows custom conclusions).
#'
#' @param dvi A `dviData` object.
#' @param threshold LR threshold for 'significant' match.
#' @param threshold2 LR/GLR threshold for 'probable' match. By default set to `max(1,
#'   threshold/10)`.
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
#' @param sort A logical. If TRUE, sort output tables in natural order of family and
#'   individual IDs. Otherwise, retain the dataset order.
#' @param detailedOutput Include pairwise LR, exclusion and joint tables. Default: FALSE.
#' @param computeLR0 A logical. If TRUE, reference-free diagnostics are added to joint
#'   tables when `detailedOutput = TRUE`.
#' @param verbose,debug Logicals.
#'
#' @return A list with the following entries:
#'
#' * `AM`: A data frame with one row per missing person.
#' * `PM`: A data frame with one row per victim sample.
#'
#'   If `detailedOutput = TRUE`, the list also includes:
#'
#' * `LRmatrix`: The initial pairwise LR matrix.
#' * `exclusionMatrix`: The initial exclusion matrix.
#' * `jointTables`: A list of joint likelihood tables, one per jointly analysed family.
#'
#' @examples
#' dviSolve(example2)
#' dviSolve(example2, threshold = 5, detailedOutput = TRUE, verbose = FALSE)
#'
#' @export
dviSolve = function(dvi, threshold = 1e4, threshold2 = max(1, threshold/10),
                    maxIncomp = 2, ignoreSex = FALSE, strict = FALSE, limit = 0,
                    joint = TRUE, maxAssign = 1e5, sort = FALSE, detailedOutput = FALSE, 
                    computeLR0 = FALSE, verbose = TRUE, debug = FALSE) {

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
    res = list(AM = formatSummary(summariesAM, "AM", dvi = origdvi, sort = sort),
               PM = formatSummary(summariesPM, "PM", dvi = origdvi, sort = sort))
    if(detailedOutput) {
      res$LRmatrix = res$exclusionMatrix = NULL
      res$jointTables = list()
    }
    return(res)
  }
  
  # ---------------------------------------------------------------------------------------------
  logHeader("Nonidentifiable MPs", verbose, timer)

  non = findNonidentifiable(dvi)
  summariesAM = c(summariesAM, list(non$summary))
  nonPM = .mysetdiff(names(dvi$pm), names(non$dviReduced$pm))
  sPM = if(length(nonPM)) data.frame(Sample = nonPM, Conclusion = "Excluded*",
                                    Comment = "No compatible pairings")
  summariesPM = c(summariesPM, list(sPM))
  dvi = non$dviReduced
  if(verbose)
    printSummary(list(AM = non$summary, PM = sPM), nulltext = "None")

  # Repeat exclusions, nonidentifiability and undisputed matches until stable
  iter = 0
  while(TRUE) {
    iter = iter + 1
    logHeader(paste("Exclusions, iteration", iter), verbose, timer)
    excl = findExcluded(dvi, maxIncomp = maxIncomp, verbose = debug)
    if(iter == 1)
      EXCLmat1 = excl$exclusionMatrix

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

    # Excluded MPs may have been the only link to reference individuals
    if(length(excl$excluded$missing) && length(dvi$missing)) {
      non = findNonidentifiable(dvi)
      if(length(non$nonidentifiable)) {
        s = non$summary
        byFam = split.default(excl$summary$AM$Missing, excl$summary$AM$Family)
        exclText = vapply(byFam, function(x) toString(c(head(x, 2), if(length(x) > 2) "...")), "")
        s$Conclusion = "Nonidentifiable*"
        s$Comment = paste("After excluding", exclText[s$Family])
        summariesAM = c(summariesAM, list(s))
        nonPM = .mysetdiff(names(dvi$pm), names(non$dviReduced$pm))
        sPM = if(length(nonPM)) data.frame(Sample = nonPM, Conclusion = "Excluded*",
                                          Comment = "No compatible pairings")
        summariesPM = c(summariesPM, list(sPM))
        dvi = non$dviReduced
        logHeader(paste("Nonidentifiable MPs, iteration", iter), verbose, timer)
        if(verbose)
          printSummary(list(AM = s, PM = sPM))
      }
    }

    logHeader(paste("Undisputed, iteration", iter), verbose, timer)
    und = findUndisputed(dvi, threshold = threshold, strict = strict, limit = limit,
                         keepLRmatrs = (iter == 1), verbose = debug)

    # Store first and most recent LR matrices
    LRmat = und$LRmatrix
    if(iter == 1) {
      LRmat1 = LRmat[[1]]
      LRmat = if(length(LRmat)) LRmat[[length(LRmat)]] else NULL
    }
    if(dviEqual(und$dviReduced, dvi)) {
      if(verbose) cat("No change; breaking loop\n")
      break
    }
    s = und$summary
    summariesAM = c(summariesAM, list(s))
    summariesPM = c(summariesPM, list(s))
    if(verbose) {
      removedPrs = removedPairings(und$dviReduced, dvi)
      printSummary(s, addNewline = removedPrs > 0)
      if(removedPrs) {
        a = pluralise("pairing", removedPrs)
        txt = if(limit == 0) "LR = 0" else sprintf("LR < %g (`limit`)", limit)
        cat(sprintf("Removed %s with %s\n", a, txt))
      }
    }
    dvi = und$dviReduced
  }

  # The last reduction may have removed IDs after the LR matrix was computed
  missing = dvi$missing
  vics = names(dvi$pm)
  if(is.null(LRmat))
    LRmat = matrix(NA_real_, length(vics), length(missing), dimnames = list(vics, missing))
  else if(length(vics) != nrow(LRmat) || length(missing) != ncol(LRmat))
    LRmat = LRmat[vics, missing, drop = FALSE]

  # ---------------------------------------------------------------------------------------------
  logHeader("AM-driven: Complex families", verbose, timer)

  nMiss = nMissFam(dvi)
  cmplx = names(nMiss)[nMiss > 1L]
  GLRmat = matrix(NA_real_, nrow(LRmat), ncol(LRmat), dimnames = dimnames(LRmat))
  jointTabs = jointPM = list()
  identifiedAM = identifiedPM = skipped = character()
  ncomp = length(cmplx)
  if(verbose) {
    if(ncomp == 0)
      cat("0 complex families\n")
    else
      cat(sprintf("%d complex famil%s: %s\n\n", ncomp,
                  if(ncomp == 1L) "y" else "ies", toString(cmplx)))
  }

  if(!joint && ncomp) {
    if(verbose) cat("Joint analysis skipped\n")
    skipped[cmplx] = "Joint analysis skipped"
    cmplx = character()
  }

  # Each joint analysis uses the PM samples still available to this family
  for(fam in cmplx) {
    dvi1 = subsetDVI(dvi, am = fam, pm = vics, verbose = FALSE)
    if(verbose) cat("Family ", fam, "\n", sep = "")
    s = .complexFamDVI(dvi1, threshold = threshold, threshold2 = threshold2,
                       LRmatrix = LRmat, maxAssign = maxAssign, computeLR0 = computeLR0 && detailedOutput,
                       verbose = if(verbose) "status" else FALSE)
    if(!is.null(s$reason)) {
      skipped[fam] = s$reason
      if(verbose)
        cat(fam, ": ", s$reason, "\n", sep = "")
      next
    }

    summariesAM = c(summariesAM, list(s$AM))
    jointPM[[fam]] = s$PM
    GLRmat[rownames(s$GLRmatrix), colnames(s$GLRmatrix)] = s$GLRmatrix
    if(detailedOutput)
      jointTabs[[fam]] = s$joint
    if(verbose)
      print(s$AM)

    # The whole family has an AM summary, but only accepted matches leave the candidate pool
    missing = .mysetdiff(missing, s$AM$Missing)
    vics = .mysetdiff(vics, names(s$identifiedPM))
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

  # Resolve competing joint results before summarising unreported samples
  jointPM = .jointPMSummary(jointPM)
  summariesPM = c(summariesPM, list(jointPM))
  GLRmat = GLRmat[, colnames(GLRmat) %notin% missing, drop = FALSE]
  ids = .mysetdiff(vics, jointPM$Sample)
  if(verbose)
    cat("Remaining victims:", length(ids), "\n")
  if(length(ids)) {
    s = .pmDrivenDVI(dvi, threshold2, LRmat, strict = strict, ids = ids,
                     identified = identifiedAM, omit = names(identifiedPM), GLRmatrix = GLRmat)
    summariesPM = c(summariesPM, list(s))
  }

  # Collect results
  resultAM = formatSummary(summariesAM, orientation = "AM", dvi = origdvi, sort = sort)
  resultPM = formatSummary(summariesPM, orientation = "PM", dvi = origdvi, sort = sort)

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
    cat("$AM\n")
    print(s$AM)
  }
  if(!is.null(s$PM)) {
    cat("$PM\n")
    print(s$PM)
  }
  if(addNewline) cat("\n")
}
