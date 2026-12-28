#' Export DVI data to Familias
#'
#' Convenience wrapper for [pedFamilias::writeFam()] with `params$dvi = TRUE`.
#'
#' @param x A `dviData` object.
#' @inheritParams pedFamilias::writeFam
#' @param complex How to handle complex families. The default, `"error"`, requires exactly
#'   one missing person per family. With `"first"`, only the first missing person per
#'   family (in the order of `x$missing`) is targeted for identification. Other pedigree
#'   members are retained, and families without missing persons are omitted.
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
                        openFam = FALSE, FamiliasPath = NULL, verbose = TRUE,
                        complex = c("error", "first"), trimUntypedLeaves = TRUE) {
  x = consolidateDVI(x)
  complex = match.arg(complex)

  # Reduce to one missing person per family if requested
  if(!dbOnly && complex == "first") {
    fams = getFamily(x, x$missing)
    dup = duplicated(fams)
    keep = names(x$am) %in% fams
    if(any(dup))
      warning("Only the first missing person in each AM family is targeted; omitted targets: ",
              toString(x$missing[dup]), call. = FALSE)
    if(any(!keep))
      warning("AM families without missing persons are omitted: ",
              toString(names(x$am)[!keep]), call. = FALSE)
    x$missing = x$missing[!dup]
    x$am = x$am[keep]
    
    # Remove untyped leaves, retaining missing persons
    if(!dbOnly && trimUntypedLeaves) {
      x$am = lapply(x$am, function(a) {
        b = trim(a, .mysetdiff(untypedMembers(a), x$missing), verbose = FALSE)
        if(is.ped(b)) b else a
      })
    }
  }

  # Ensure DVI mode
  params$dvi = TRUE

  pedFamilias::writeFam(x, famfile = famfile, params = params, dbOnly = dbOnly,
                        openFam = openFam, FamiliasPath = FamiliasPath,
                        verbose = verbose)
}
