pairwiseGLR = function(dvi, jointTable = NULL, LRmatrix = NULL, threshold = 1e4, threshold2 = threshold,
                        verbose = FALSE) {
  
  dvi = consolidateDVI(dvi)
  pm = dvi$pm
  vics = names(pm)
  missing = dvi$missing
  
  if(threshold <= 1) 
    stop2("Argument `threshold` must exceed 1: ", threshold)
  
  # Pairwise LR matrix (as additional info)
  LRmat = LRmatrix %||% pairwiseLR(dvi, verbose = FALSE)$LRmatrix
  
  # Joint table (should normally be supplied)
  joint = jointTable %||% dviJoint(dvi, verbose = verbose)
  
  # Initialise GLR matrix
  G = matrix(NA_real_, nrow = length(vics), ncol = length(missing), 
             dimnames = list(vics, missing))
  
  # Fill matrix row-wise
  for (v in vics) {
    # corresponding column of joint table
    a = joint[[v]]
    
    # If all equal (to '*' or some Mj): GLR not defined
    if(length(unique.default(a)) < 2)
      next
    
    # Index of 1st row with v = m, for each m in miss
    idxNumer = match(missing, a)
    
    # Index of 1st row with v != m
    idxDenom = ifelse(idxNumer == 1, which(a != a[1])[1], 1)
    
    # Insert in matrix
    ll = joint$loglik
    G[v,  ] = exp(ll[idxNumer] - ll[idxDenom])
  }
  
  # Summarise significant and probable matches, but reduce only for the former
  T = threshold - sqrt(.Machine$double.eps)
  idx = which(G >= T | (G > 1 & G >= threshold2), arr.ind = TRUE)
  v = vics[idx[, 1]]
  m = missing[idx[, 2]]
  accepted = G[idx] >= T
  summ = NULL
  if(length(v)) {
    summ = data.frame(
      Family = getFamily(dvi, m), Missing = m, Sample = v,
      LR = LRmat[cbind(v, m)], GLR = G[idx],
      Conclusion = ifelse(accepted, "Match (GLR)", "Probable (GLR)"),
      Comment = sprintf("Joint: {%s}", paste0(missing, collapse = ",")),
      row.names = NULL)
  }
  foundVics = v[accepted]
  foundMiss = m[accepted]

  # Data from identified samples (keep for updating dviRed below)
  foundData = pm[foundVics]
   
  # Reduced DVI dataset
  newvics = .mysetdiff(vics, foundVics)
  newmissing = .mysetdiff(missing, foundMiss)
  dviRed = subsetDVI(dvi, pm = newvics, missing = newmissing, verbose = verbose)
  
  # Move vic data to AM data
  names(foundVics) = foundMiss
  relevantMP = intersect(foundMiss, labels(dviRed$am))
  if(length(relevantMP))
    dviRed$am = transferMarkers(from = foundData, to = dviRed$am, 
                                idsFrom = foundVics[relevantMP], 
                                idsTo = relevantMP, erase = FALSE)
    
  list(dviReduced = dviRed, GLRmatrix = G, summary = summ)
}
