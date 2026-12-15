Roeforcol <- function(meta, usecolname) {
  if (!all(c("recluster", usecolname) %in% names(meta))) {
    stop("Expected recluster and the requested grouping column in meta.")
  }
  # Use the same cells and the same ordering for both margins.
  observed <- table(meta[["recluster"]], meta[[usecolname]])
  observed <- observed[rowSums(observed) > 0, colSums(observed) > 0, drop = FALSE]
  if (!length(observed)) stop("No cells with both cluster and group labels.")
  expected <- outer(rowSums(observed), colSums(observed)) / sum(observed)
  as.data.frame.matrix(observed / expected)
}