# Reference implementation of the wPGSA2 update written independently of
# R/wpgsa2.R: scalar for-loops only, no matrix product, no norm1(), no scale().
# Used only by R/positive_control.R. Expects A0 (TF x gene) and X
# (gene x sample) that already share the same genes in the same order and
# contain no constant gene.
wpgsa2_naive <- function(A0, X, lambda, n_iter) {
  n_tf <- nrow(A0); n_gene <- ncol(A0); n <- ncol(X)
  blank <- function(nr, nc, rn, cn) matrix(0, nr, nc, dimnames = list(rn, cn))
  tfs <- rownames(A0); genes <- colnames(A0); samples <- colnames(X)

  Z <- blank(n_gene, n, genes, samples)
  for (g in seq_len(n_gene)) {
    total <- 0
    for (s in seq_len(n)) total <- total + X[g, s]
    mu <- total / n
    ss <- 0
    for (s in seq_len(n)) ss <- ss + (X[g, s] - mu)^2
    sdev <- sqrt(ss / (n - 1))
    for (s in seq_len(n)) Z[g, s] <- (X[g, s] - mu) / sdev
  }

  row_l1 <- function(M) {
    out <- M
    for (t in seq_len(nrow(M))) {
      total <- 0
      for (g in seq_len(ncol(M))) total <- total + abs(M[t, g])
      for (g in seq_len(ncol(M))) out[t, g] <- M[t, g] / total
    }
    out
  }

  B0 <- row_l1(A0)
  B <- B0
  iterations <- vector("list", n_iter)
  for (k in seq_len(n_iter)) {
    E <- blank(n_tf, n, tfs, samples)
    for (t in seq_len(n_tf)) for (s in seq_len(n)) {
      acc <- 0
      for (g in seq_len(n_gene)) acc <- acc + B[t, g] * Z[g, s]
      E[t, s] <- acc
    }
    S <- blank(n_tf, n_gene, tfs, genes)
    for (t in seq_len(n_tf)) for (g in seq_len(n_gene)) {
      acc <- 0
      for (s in seq_len(n)) acc <- acc + E[t, s] * Z[g, s]
      S[t, g] <- acc / (n - 1)
    }
    P <- row_l1(S)
    M <- blank(n_tf, n_gene, tfs, genes)
    for (t in seq_len(n_tf)) for (g in seq_len(n_gene)) {
      M[t, g] <- (1 - lambda) * B0[t, g] + lambda * P[t, g]
    }
    B_new <- row_l1(M)
    iterations[[k]] <- list(B_in = B, E = E, S = S, B = B_new)
    B <- B_new
  }
  list(B0 = B0, Z = Z, iterations = iterations)
}
