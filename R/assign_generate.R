# Synthetic data of 01_poc (R/simulate.R) generalized to any number of TFs
# with disjoint target sets. Sourced by the 02_assign scripts; R/simulate.R is
# left untouched, and R/assign_positive_control.R checks that this generator
# with 2 TFs reproduces the committed results of 01_poc.
#
#   x[g, ] = sign_g * effect_size * a_t + noise_sd * eps   target g of TF t
#   x[g, ] =                              noise_sd * eps   background gene
#   a = L %*% u, L = lower Cholesky factor of the correlation matrix R
# The standard normals are drawn from set.seed(seed) in the order u (TF by TF)
# and then eps, so that the 2-TF case is a1 = u1, a2 = rho * u1 +
# sqrt(1 - rho^2) * u2 with the same random numbers as 01_poc.

# Gene layout: for every TF its known targets, then its hidden targets; the
# background genes last. Within a group the activated genes come first.
tf_design <- function(n_tf, n_known, n_hidden, n_background, repressed_fraction) {
  alternate <- function(m) {
    n_neg <- round(m * repressed_fraction)
    c(rep(1, m - n_neg), rep(-1, n_neg))
  }
  tfs <- sprintf("TF%d", seq_len(n_tf))
  per_tf <- n_known + n_hidden
  n_gene <- n_tf * per_tf + n_background
  data.frame(
    gene = sprintf("g%04d", seq_len(n_gene)),
    tf = c(rep(tfs, each = per_tf), rep(NA, n_background)),
    role = c(rep(c(rep("known", n_known), rep("hidden", n_hidden)), n_tf), rep("background", n_background)),
    sign = c(rep(c(alternate(n_known), alternate(n_hidden)), n_tf), rep(0, n_background)),
    stringsAsFactors = FALSE
  )
}

# Known network: signed weights on the known targets only, one column per gene.
known_network <- function(design, known_weight) {
  tfs <- unique(stats::na.omit(design$tf))
  A0 <- matrix(0, length(tfs), nrow(design), dimnames = list(tfs, design$gene))
  for (t in tfs) {
    idx <- which(design$tf %in% t & design$role == "known")
    A0[t, idx] <- known_weight * design$sign[idx]
  }
  A0
}

correlation_matrix <- function(rho12, rho13 = NULL, rho23 = NULL) {
  if (is.null(rho13)) return(matrix(c(1, rho12, rho12, 1), 2))
  matrix(c(1, rho12, rho13, rho12, 1, rho23, rho13, rho23, 1), 3)
}

simulate_tf_expression <- function(seed, design, R, n, effect_size, noise_sd) {
  tfs <- unique(stats::na.omit(design$tf))
  stopifnot(nrow(R) == length(tfs))
  L <- t(chol(R))
  n_gene <- nrow(design)
  set.seed(seed)
  U <- matrix(rnorm(length(tfs) * n), length(tfs), n, byrow = TRUE)
  eps <- matrix(rnorm(n_gene * n), n_gene, n)
  act <- L %*% U
  rownames(act) <- tfs
  X <- noise_sd * eps
  for (t in tfs) {
    idx <- which(design$tf %in% t)
    X[idx, ] <- X[idx, ] + effect_size * outer(design$sign[idx], act[t, ])
  }
  dimnames(X) <- list(design$gene, sprintf("s%02d", seq_len(n)))
  list(X = X, activity = act)
}
