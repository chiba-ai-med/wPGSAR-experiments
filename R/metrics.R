# Ranking metrics that do not depend on the order of the genes.

# Area under the precision-recall curve as average precision. Precision and
# recall are evaluated once per distinct score, so tied genes enter together
# and their order cannot matter.
auprc_ties <- function(score, positive) {
  stopifnot(length(score) == length(positive), is.logical(positive), sum(positive) > 0)
  levels_desc <- sort(unique(score), decreasing = TRUE)
  grp <- match(score, levels_desc)
  tp <- cumsum(tabulate(grp[positive], nbins = length(levels_desc)))
  n <- cumsum(tabulate(grp, nbins = length(levels_desc)))
  sum(diff(c(0, tp)) / sum(positive) * (tp / n))
}

# Expected number of genes of each class among the top K when genes with the
# same score are ordered uniformly at random: the tie group that straddles
# rank K contributes (free slots) * (class count in group) / (group size).
topk_expected <- function(score, class, k) {
  stopifnot(length(score) == length(class), k >= 1, k <= length(score))
  class <- factor(class)
  levels_desc <- sort(unique(score), decreasing = TRUE)
  grp <- match(score, levels_desc)
  size <- tabulate(grp, nbins = length(levels_desc))
  before <- cumsum(c(0, size))[seq_along(size)]
  take <- pmin(pmax(k - before, 0), size) / size
  out <- vapply(levels(class), function(cl) sum(take[grp[class == cl]]), numeric(1))
  out
}
