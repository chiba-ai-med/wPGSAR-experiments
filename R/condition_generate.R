# Data of one condition for the third PoC: the generator of 02
# (simulate_tf_expression() in R/assign_generate.R) with one addition, a
# per-gene switch `active` (1 = regulated in this condition, 0 = regulation
# lost). With all genes active it draws the same random numbers in the same
# order and returns exactly the data of the 02 generator
# (checked in R/condition_positive_control.R). Sourced after R/assign_generate.R.
simulate_condition <- function(seed, design, R, n, effect_size, noise_sd, active = rep(1, nrow(design))) {
  tfs <- unique(stats::na.omit(design$tf))
  stopifnot(nrow(R) == length(tfs), length(active) == nrow(design))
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
    X[idx, ] <- X[idx, ] + effect_size * outer(design$sign[idx] * active[idx], act[t, ])
  }
  dimnames(X) <- list(design$gene, sprintf("s%02d", seq_len(n)))
  list(X = X, activity = act)
}

# Condition-dependent hidden targets: for every TF the first
# `unstable_per_tf / 2` activated and the first `unstable_per_tf / 2`
# repressed hidden targets. Known targets and background are never unstable.
unstable_targets <- function(design, unstable_per_tf) {
  flag <- rep(FALSE, nrow(design))
  if (unstable_per_tf == 0) return(flag)
  stopifnot(unstable_per_tf %% 2 == 0)
  for (t in unique(stats::na.omit(design$tf))) for (s in c(1, -1)) {
    idx <- which(design$tf %in% t & design$role == "hidden" & design$sign == s)
    flag[idx[seq_len(unstable_per_tf / 2)]] <- TRUE
  }
  flag
}

# Which genes keep their regulation in one added condition.
draw_active <- function(seed, unstable, p_loss) {
  active <- rep(1, length(unstable))
  if (p_loss > 0 && any(unstable)) {
    set.seed(seed)
    active[unstable] <- as.numeric(stats::runif(sum(unstable)) >= p_loss)
  }
  active
}
