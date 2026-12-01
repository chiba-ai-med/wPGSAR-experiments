# Third PoC: shared-coefficient assignment over several conditions and the
# rule for choosing conditions. Sourced after R/tf_assign.R (uses
# tf_assign(), argmax_abs()); base R only.
#
# For one condition c, tf_assign(A0, X_c) gives
#   E_c   TF x sample, from the known targets, standardized within c
#   C_c   = E_c %*% t(Z_c) / (n_c - 1), signed correlation, TF x candidate
#   RE_c  = correlation matrix of the estimated activities
#
# Shared-coefficient regression over a set D of conditions,
#   minimize_W  sum_{c in D} ||X_c - W E_c||_F^2 / (n_c - 1),
#   at most one non-zero entry per gene (row of W).
# Because genes and activities are standardized within each condition, the
# loss of putting gene g on TF t with coefficient w is
#   sum_c (1 - 2 w C_c[t, g] + w^2) = |D| (1 - 2 w S[t, g] + w^2),
#   S = mean_c C_c,
# minimized at w = S[t, g] with value |D| (1 - S[t, g]^2). The best TF of a
# gene is therefore argmax_t |S[t, g]|: signed correlations are averaged
# first, the absolute value is taken afterwards.
#
# `fits`: list of tf_assign() results of the conditions in D (same TFs and
# candidates). Returns S, the loss of every (TF, gene), and per gene the
# chosen TF, the TFs tied with it within `tol`, and the signed coefficient.
shared_assign <- function(fits, tol, genes = fits[[1]]$candidates) {
  stopifnot(all(vapply(fits, function(f) identical(f$tfs, fits[[1]]$tfs) && all(genes %in% f$candidates), logical(1))))
  S <- Reduce(`+`, lapply(fits, function(f) f$C[, genes, drop = FALSE])) / length(fits)
  a <- argmax_abs(S, tol)
  list(S = S, loss = length(fits) * (1 - S^2), tf = a$tf, tied = a$tied, n_tied = a$n_tied,
       coefficient = stats::setNames(S[cbind(a$tf, seq_len(ncol(S)))], colnames(S)))
}

# J(D) = max_{t<u} | mean_{c in D} R_c[t, u] | for a list of TF x TF
# correlation matrices. Nothing but these matrices enters the rule.
condition_J <- function(R_list) {
  M <- Reduce(`+`, R_list) / length(R_list)
  max(abs(M[upper.tri(M)]))
}

# Indices of the sets whose J is within `tol` of the smallest (ties kept).
select_min_J <- function(J, tol) which(J <= min(J) + tol)

# Counts for a fixed list of genes given which TFs are (tied-)assigned.
# `truth`: row index of the true TF, NA for background; `unstable`: logical.
score_fixed <- function(tied, truth, unstable) {
  hidden <- !is.na(truth)
  p <- numeric(length(truth))
  p[hidden] <- tied[cbind(truth[hidden], which(hidden))] / colSums(tied)[hidden]
  st <- hidden & !unstable
  un <- hidden & unstable
  c(correct = sum(p[hidden]), wrong_tf = sum(1 - p[hidden]), background = sum(!hidden),
    stable_correct = sum(p[st]), stable_wrong = sum(1 - p[st]),
    unstable_correct = sum(p[un]), unstable_wrong = sum(1 - p[un]))
}
