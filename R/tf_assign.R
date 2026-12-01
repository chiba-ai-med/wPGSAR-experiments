# tf_assign(): marginal correlation and standardized multiple regression of
# candidate genes on the activities of all TFs (second PoC, no iteration).
# Base R only. Sourced after R/wpgsa2.R (uses norm1()); not part of wPGSAR.
#
#   Z   genes standardized over samples (sample SD)
#   W   = norm1(A0)                         known network, TF x known gene
#   E   = row z-score of W %*% Z[known, ]   TF x sample
#   C   = E %*% t(Zcand) / (n - 1)          marginal correlation, TF x candidate
#   RE  = E %*% t(E) / (n - 1)              correlation between TF activities
#   B   = solve(RE, C)                      standardized multiple regression
#                                           coefficients of every candidate on
#                                           all TF activities at once
#
# Candidates are the expressed genes registered to no TF (no non-zero weight
# in A0, or no column in A0 at all). Their expression never enters E, so all
# candidates are evaluated with the same matrix products.
#
# If RE is numerically singular the function stops; it never substitutes a
# ridge or a pseudo-inverse.
tf_assign <- function(A0, X) {
  A0 <- as.matrix(A0)
  X <- as.matrix(X)
  stopifnot(
    is.numeric(A0), is.numeric(X),
    !is.null(rownames(A0)), !is.null(colnames(A0)), !is.null(rownames(X)),
    !anyDuplicated(rownames(A0)), !anyDuplicated(colnames(A0)), !anyDuplicated(rownames(X)),
    all(is.finite(A0)), all(is.finite(X)), ncol(X) >= 3L
  )
  n <- ncol(X)

  constant <- apply(X, 1L, function(x) max(x) == min(x))
  genes <- sort(rownames(X)[!constant], method = "radix")
  dropped <- list(
    genes_zero_variance = rownames(X)[constant],
    genes_not_in_expression = setdiff(colnames(A0), rownames(X))
  )
  Xg <- X[genes, , drop = FALSE]
  Z <- (Xg - rowMeans(Xg)) / apply(Xg, 1L, stats::sd)

  A <- A0[, genes[genes %in% colnames(A0)], drop = FALSE]
  known <- colnames(A)[colSums(abs(A)) > 0]
  empty <- rowSums(abs(A[, known, drop = FALSE])) == 0
  dropped$tfs_without_targets <- rownames(A)[empty]
  A <- A[!empty, known, drop = FALSE]
  if (nrow(A) == 0L) stop("No TF has a non-zero weight on a usable gene.")
  candidates <- setdiff(genes, known)
  if (length(candidates) == 0L) stop("No candidate gene: every expressed gene is registered to a TF.")

  W <- norm1(A)
  E_raw <- W %*% Z[known, , drop = FALSE]
  sd_E <- apply(E_raw, 1L, stats::sd)
  if (any(sd_E == 0)) stop("A TF activity is constant over the samples.")
  E <- (E_raw - rowMeans(E_raw)) / sd_E

  Zc <- Z[candidates, , drop = FALSE]
  C <- E %*% t(Zc) / (n - 1)
  RE <- E %*% t(E) / (n - 1)
  condition_number <- kappa(RE, exact = TRUE)
  if (rcond(RE) < .Machine$double.eps) {
    stop(sprintf("RE is singular (condition number %.3g): the standardized multiple regression cannot be solved. No ridge is applied.", condition_number))
  }
  B <- solve(RE, C)

  list(E = E, C = C, RE = RE, B = B, condition_number = condition_number, W = W,
       tfs = rownames(E), known = known, candidates = candidates, dropped = dropped, n_samples = n)
}

# For every gene (column): the largest absolute value over TFs, the TF that
# attains it, and which TFs are within `tol` of it (ties).
argmax_abs <- function(M, tol) {
  a <- abs(M)
  top <- apply(a, 2L, max)
  tied <- a >= rep(top, each = nrow(a)) - tol
  list(score = top, tf = apply(a, 2L, which.max), tied = tied, n_tied = colSums(tied))
}

# Weight with which each gene belongs to the top k: 1 above rank k, 0 below,
# and the expected membership under a random order for a group of exactly
# equal scores that straddles rank k (same convention as topk_expected() in
# R/metrics.R).
topk_weights <- function(score, k) {
  stopifnot(k >= 1, k <= length(score))
  levels_desc <- sort(unique(score), decreasing = TRUE)
  grp <- match(score, levels_desc)
  size <- tabulate(grp, nbins = length(levels_desc))
  before <- cumsum(c(0, size))[seq_along(size)]
  (pmin(pmax(k - before, 0), size) / size)[grp]
}

# Outcome of reporting the top k genes of `score`, each assigned to the TF(s)
# flagged in `tied` (TF x gene, from argmax_abs). `truth` is the row index of
# the true TF of a hidden target and NA for a background gene.
#   w  membership weight in the top k;  p  probability that the assigned TF is
#   the true one (0 or 1 without ties; 0 for background).
score_topk <- function(score, tied, truth, k) {
  w <- topk_weights(score, k)
  hidden <- !is.na(truth)
  p <- numeric(length(score))
  p[hidden] <- tied[cbind(truth[hidden], which(hidden))] / colSums(tied)[hidden]
  list(w = w, p = p, hidden = hidden,
       counts = c(correct = sum(w * p), wrong_tf = sum(w[hidden] * (1 - p[hidden])), background = sum(w[!hidden])))
}
