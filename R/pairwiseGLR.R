# Individual GLRs from a joint table sorted by decreasing likelihood
pairwiseGLR = function(joint, vics, missing) {
  ll = joint$loglik
  G = matrix(NA_real_, length(vics), length(missing), dimnames = list(vics, missing))

  for(v in vics) {
    # First row assigning v differently from the best solution
    a = joint[[v]]
    other = match(TRUE, a != a[1])
    if(is.na(other))
      next

    # For each MP, find the best assignment with and without this pairing
    with = match(missing, a)
    without = rep.int(1L, length(missing))
    without[missing == a[1]] = other
    G[v, ] = exp(ll[with] - ll[without])
  }
  G
}


# Find groups of two or three MPs whose samples cannot be assigned individually
groupGLR = function(joint, vics, missing, threshold, threshold2) {
  # Only samples assigned in the best solution can belong to a group
  best = vapply(joint[vics], `[`, "", 1L)
  best = best[best != "*"]
  groups = setNames(vector("list", length(best)), names(best))
  tol = sqrt(.Machine$double.eps)
  ratio = joint[["LR[1:k]"]]

  # Look for matches first, then probable groups among the remaining MPs
  cuts = if(threshold2 < threshold) c(threshold, threshold2) else threshold
  for(cut in cuts) {
    # Include ties even when the lower threshold is 1
    top = which(ratio < max(1 + tol, cut - tol))
    if(length(top) < 2L || length(missing) < 2L)
      next

    for(sample in names(best)) {
      # Possible identities of this sample in the competing assignments
      m = unique.default(joint[[sample]][top])
      if(length(m) %notin% 2:3 || any(m %notin% missing))
        next

      # All samples assigned to these MPs must stay in the group
      v = names(best)[best %in% m]
      m = .myintersect(missing, m)
      inside = Reduce(`&`, lapply(joint[v], `%in%`, table = m))

      # For a partial group, no other sample may take a remaining place
      if(length(v) < length(m))
        inside = inside & Reduce(`&`, lapply(joint[m], `%in%`, table = c(v, "*")))

      # The first assignment breaking the group determines its GLR
      outside = match(FALSE, inside)
      if(is.na(outside) || outside <= length(top))
        next

      # Keep the best row for each order, ignoring changes elsewhere
      local = unname(joint[top, v, drop = FALSE])
      orders = do.call(paste, c(local, sep = "\r"))
      rows = top[!duplicated.default(orders)]

      # Require all ways of assigning these samples to distinct MPs
      nOrders = factorial(length(m)) / factorial(length(m) - length(v))
      if(length(rows) != nOrders)
        next

      # Compare the best and worst of the distinct orders
      groups[[sample]] = list(missing = m, vics = v, GLR = ratio[outside],
                              symmetric = max(ratio[rows]) < 1.0005, ratio = ratio[rows[2]])
      missing = .mysetdiff(missing, m)
    }
  }
  groups[lengths(groups) > 0L]
}
