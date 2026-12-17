#' Plot undisputed identifications
#'
#' @inheritParams plotSolution
#' @param undisputed A data frame containing the undisputed matches, typically the entry
#'   `summary` in output from [findUndisputed()] (only three first columns used).
#' @param ... Further arguments passed on to [plotSolution()].
#'
#' @return NULL
#'
#' @seealso [findUndisputed()], [plotSolution()]
#' @examples
#'
#' res = findUndisputed(example2, threshold = 2, verbose = FALSE)
#' u = res$summary
#' plotUndisputed(example2, u, marker = 1)
#'
#' @export
plotUndisputed = function(dvi, undisputed, ...){
  
  # Ignore samples left without candidates
  if(NROW(undisputed))
    undisputed = undisputed[!is.na(undisputed$Missing), , drop = FALSE]
  if(!NROW(undisputed))
    stop2("No undisputed to plot.")
  
  # Include only families with identification(s)
  dvi = subsetDVI(dvi, am = unique(undisputed$Family), verbose = FALSE)
  
  # Assignment as named vector (vic = miss)
  a = undisputed$Missing
  names(a) = undisputed$Sample

  plotSolution(dvi, assignment = a, ...)
}
