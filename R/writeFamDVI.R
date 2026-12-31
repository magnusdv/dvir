#' Export DVI data to Familias
#'
#' Convenience wrapper for [pedFamilias::writeFam()] with `params$dvi = TRUE`.
#'
#' @param x A `dviData` object.
#' @inheritParams pedFamilias::writeFam
#' @param complex A character, either "error" or "first", indicating how to handle complex
#'   families, i.e., with more than one missing person. If "error" (default), the function
#'   stops with an error. If "first", only the first missing person per family (in the
#'   order of `x$missing`) is marked as missing. Families without any missing persons are
#'   omitted.
#' @param trimUntypedLeaves Logical. If TRUE (default), recursively remove untyped leaves
#'   other than the targeted missing persons before export. 
#'
#' @return The file name is returned invisibly.
#'
#' @seealso [familias2dvir()], [pedFamilias::writeFam()]
#'
#' @examples
#' writeFamDVI(planecrash, tempfile(fileext = ".fam"))
#'
#' @export
writeFamDVI = function(x, famfile = "dvi.fam", params = NULL, dbOnly = FALSE,
                       openFam = FALSE, FamiliasPath = NULL, complex = c("error", "first"), 
                       trimUntypedLeaves = TRUE, verbose = TRUE) {
  x = consolidateDVI(x)
  complex = match.arg(complex)

  # Remove untyped leaves, retaining missing persons
  if(!dbOnly && trimUntypedLeaves) {
    x$am = lapply(x$am, function(a) {
      b = trim(a, .mysetdiff(untypedMembers(a), x$missing), verbose = FALSE)
      if(is.ped(b)) b else a
    })
  }

  # Reduce to one missing person per family if requested
  if(!dbOnly && complex == "first") {
    fams = getFamily(x, x$missing)
    dup = duplicated.default(fams)
    keep = names(x$am) %in% fams
    if(any(dup) && verbose)
      cat("Complex families detected. Only one from each family is marked as missing.\n")
    if(any(!keep) && verbose)
      cat("Omitting AM families without any missing persons: ", toString(names(x$am)[!keep]), "\n")
    x$missing = x$missing[!dup]
    x$am = x$am[keep]
  }

  # Ensure DVI mode
  params$dvi = TRUE

  pedFamilias::writeFam(x, famfile = famfile, params = params, dbOnly = dbOnly,
                        openFam = openFam, FamiliasPath = FamiliasPath,
                        verbose = verbose)
}
