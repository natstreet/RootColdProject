# dendrogram_order.R: rotate the branches of an hclust tree so that labelled groups read in ascending order.
# Used by make_Fig4.R so that the core clusters read 1, 2, 3, 4 from the top of the dendrogram.
#
# rotate_hclust(tr, g): g gives a numeric label for each leaf (in the original row order of the clustered matrix).
# At every merge, the two branches are swapped when the mean label of the first exceeds that of the second.
# Branches with equal means (for example two branches inside one cluster) are never swapped, so the leaf order
# within a cluster stays as hclust returned it. Only the drawing order changes: the merge pairs, heights and the
# cluster membership are unchanged. tr$order is rebuilt from tr$merge (first branch first), so the drawn
# dendrogram and the row order always agree.

merge_traversal <- function(merge) {
  n <- nrow(merge); mem <- vector("list", n)
  for (i in seq_len(n)) {
    side <- lapply(merge[i, ], function(k) if (k < 0) -k else mem[[k]])
    mem[[i]] <- c(side[[1]], side[[2]])
  }
  mem[[n]]
}

rotate_hclust <- function(tr, g) {
  stopifnot(length(g) == length(tr$order), !anyNA(g))
  if (!identical(as.integer(merge_traversal(tr$merge)), as.integer(tr$order)))
    stop("tr$order is not the first-branch-first traversal of tr$merge")
  m <- tr$merge; n <- nrow(m); mem <- vector("list", n); swaps <- 0L
  for (i in seq_len(n)) {
    a <- if (m[i, 1] < 0) -m[i, 1] else mem[[m[i, 1]]]
    b <- if (m[i, 2] < 0) -m[i, 2] else mem[[m[i, 2]]]
    if (mean(g[a]) > mean(g[b])) { m[i, ] <- m[i, 2:1]; mem[[i]] <- c(b, a); swaps <- swaps + 1L }
    else mem[[i]] <- c(a, b)
  }
  tr$merge <- m; tr$order <- mem[[n]]
  stopifnot(identical(as.integer(merge_traversal(tr$merge)), as.integer(tr$order)))
  attr(tr, "swaps") <- swaps
  tr
}
