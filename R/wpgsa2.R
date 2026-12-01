# wPGSA2(): experimental network-propagation variant of wPGSA (proof of concept).
# Base R only. Sourced, not a package; not part of wPGSAR.
#
# Orientation follows wPGSAR::wPGSA(): the network matrix is TF x gene, the
# expression matrix is gene x sample, and TF-level quantities are
# (TF x gene) %*% (gene x sample).
#
# Unlike wPGSA(), the weights are signed. The TF activity E returned here is a
# signed weighted sum of standardized expression, NOT the `tstat` of wPGSA():
# the weighted-variance formula of wPGSA() assumes non-negative weights and is
# deliberately not used.
#
# Update rule (fixed for the first PoC), n = number of samples:
#   B0 = norm1(A0);  B = B0
#   repeat n_iter times:
#     E = B %*% Z
#     S = E %*% t(Z) / (n - 1)
#     B = norm1((1 - lambda) * B0 + lambda * norm1(S))
# S of the first iteration equals B0 %*% cor(t(Z)); the gene x gene correlation
# matrix is never formed here.

# Divide every row (TF) by the sum of its absolute values. An all-zero row is
# returned unchanged.
norm1 <- function(M) {
  d <- rowSums(abs(M))
  d[d == 0] <- 1
  M / d
}

#' @param A0 signed initial weight matrix, TF x gene, with row and column names.
#' @param X expression matrix, gene x sample, with row names. Never modified.
#' @param lambda weight of the propagated network in the update, in [0, 1].
#' @param n_iter number of updates (>= 1).
#' @return list with
#'   iterations  list of length n_iter; element k holds, for update k,
#'               B_in (network used), E = B_in %*% Z (TF x sample),
#'               S (TF x gene score used to rank candidate targets) and
#'               B (network after the update);
#'   S, E, B     those of the last iteration; B0; Z;
#'   genes, tfs  names actually used (genes sorted by name);
#'   dropped     genes and TFs removed, with the reason.
wPGSA2 <- function(A0, X, lambda = 0.5, n_iter = 3L) {
  A0 <- as.matrix(A0)
  X <- as.matrix(X)
  stopifnot(
    is.numeric(A0), is.numeric(X),
    !is.null(rownames(A0)), !is.null(colnames(A0)), !is.null(rownames(X)),
    !anyDuplicated(rownames(A0)), !anyDuplicated(colnames(A0)), !anyDuplicated(rownames(X)),
    all(is.finite(A0)), all(is.finite(X)),
    length(lambda) == 1L, is.finite(lambda), lambda >= 0, lambda <= 1,
    length(n_iter) == 1L, n_iter >= 1, n_iter == round(n_iter),
    ncol(X) >= 3L
  )
  n <- ncol(X)

  # Genes are matched by name and put in sorted order.
  genes <- sort(intersect(colnames(A0), rownames(X)), method = "radix")
  if (length(genes) == 0L) stop("A0 and X share no gene name.")
  dropped <- list(
    genes_not_in_expression = setdiff(colnames(A0), genes),
    genes_not_in_network = setdiff(rownames(X), genes)
  )
  A <- A0[, genes, drop = FALSE]
  Xg <- X[genes, , drop = FALSE]

  # Standardize every gene across samples (sample standard deviation).
  # Constant genes are removed and recorded.
  constant <- apply(Xg, 1L, function(x) max(x) == min(x))
  dropped$genes_zero_variance <- genes[constant]
  genes <- genes[!constant]
  A <- A[, genes, drop = FALSE]
  Xg <- Xg[genes, , drop = FALSE]
  Z <- (Xg - rowMeans(Xg)) / apply(Xg, 1L, stats::sd)

  # A TF without any remaining non-zero weight cannot be normalized.
  empty <- rowSums(abs(A)) == 0
  dropped$tfs_without_targets <- rownames(A)[empty]
  A <- A[!empty, , drop = FALSE]
  if (nrow(A) == 0L) stop("No TF has a non-zero weight on a usable gene.")

  B0 <- norm1(A)
  B <- B0
  iterations <- vector("list", n_iter)
  for (k in seq_len(n_iter)) {
    E <- B %*% Z
    S <- E %*% t(Z) / (n - 1)
    B_new <- norm1((1 - lambda) * B0 + lambda * norm1(S))
    iterations[[k]] <- list(B_in = B, E = E, S = S, B = B_new)
    B <- B_new
  }
  last <- iterations[[n_iter]]
  list(
    iterations = iterations, S = last$S, E = last$E, B = last$B,
    B0 = B0, Z = Z, genes = genes, tfs = rownames(B0), dropped = dropped,
    lambda = lambda, n_iter = as.integer(n_iter), n_samples = n
  )
}
