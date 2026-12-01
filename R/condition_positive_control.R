# Positive control of the third PoC (shared-coefficient assignment over
# conditions and the selection rule J).
#
#   Rscript R/condition_positive_control.R config/03_condition.json results/raw/03_condition/positive_control
#
# Small example (2 TFs, 2 conditions, 5 candidates), checked from the top:
# E of each condition, cor() gene by gene, the matrix-product correlations,
# their mean S; then a naive implementation that assumes one TF at a time,
# fits the coefficient shared by all conditions with lm() (observations
# standardized within condition, weight 1 / (n_c - 1)) and keeps the TF with
# the smallest weighted residual sum of squares. Equal and unequal sample
# sizes, noiseless (hand-computed values) and noisy. Then the pieces used by
# the simulation: generator, correlation matrices, J, ties, loss of regulation.
# Writes checks.csv and trace.json; exits with an error if a check fails.
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
for (f in c("common.R", "wpgsa2.R", "tf_assign.R", "assign_generate.R", "condition_generate.R", "condition_select.R")) {
  source(file.path(root, "R", f))
}
options(width = 220)
cfg <- read_json(args[1])
out_dir <- args[2]
pc <- cfg$positive_control
tol <- pc$tolerance
tie_tol <- cfg$method$tie_tolerance

checks <- list()
add <- function(case, check, error, detail = "") {
  # The CSV writer of R/common.R does not quote: no comma inside a field.
  case <- gsub(",", ";", case, fixed = TRUE); check <- gsub(",", ";", check, fixed = TRUE); detail <- gsub(",", ";", detail, fixed = TRUE)
  checks[[length(checks) + 1L]] <<- data.frame(
    case = case, check = check, max_abs_error = error, tolerance = tol,
    pass = is.finite(error) && error <= tol, detail = detail, stringsAsFactors = FALSE
  )
}
maxdiff <- function(a, b) {
  stopifnot(identical(dim(a), dim(b)))
  max(abs(a - b))
}
std <- function(v) (v - mean(v)) / stats::sd(v)

## ---- small example ---------------------------------------------------------
tfs <- c("TF1", "TF2")
known <- c("k11", "k12", "k21", "k22")
cand <- c("bg", "flip", "neg", "t2", "tie")          # sorted, as tf_assign() returns them
A0 <- matrix(0, 2, 4, dimnames = list(tfs, known))
A0["TF1", c("k11", "k12")] <- c(2, -1)
A0["TF2", c("k21", "k22")] <- c(1, -3)
small_condition <- function(n, flip_sign) {
  stopifnot(n %% 3 == 0)
  p <- std(rep(c(-1, 0, 1), n / 3))
  q <- std(rep(c(1, -2, 1), n / 3))
  r <- std(rep(seq_len(n / 3) - mean(seq_len(n / 3)), each = 3))
  X <- rbind(
    k11 = 2 * p + 5, k12 = -p + 3, k21 = q + 4, k22 = -2 * q,
    bg = 2 * r + 3, flip = 0.6 * p + flip_sign * 0.7 * q + sqrt(0.15) * r,
    neg = -1.5 * p, t2 = 2 * q + 1, tie = p + q
  )
  colnames(X) <- sprintf("s%02d", seq_len(n))
  list(X = X, activity = rbind(TF1 = p, TF2 = q))
}

# Independent E: explicit sums over the known targets, no matrix product.
ref_E <- function(X) {
  E <- matrix(0, 2, ncol(X), dimnames = list(tfs, colnames(X)))
  for (t in tfs) {
    raw <- numeric(ncol(X))
    for (g in known) raw <- raw + A0[t, g] / sum(abs(A0[t, ])) * std(X[g, ])
    E[t, ] <- std(raw)
  }
  E
}

# Naive shared-coefficient fit: one TF at a time, lm() without intercept on
# the observations of all conditions, weights 1 / (n_c - 1).
naive_shared <- function(Xs, Es) {
  w <- unlist(lapply(Xs, function(X) rep(1 / (ncol(X) - 1), ncol(X))))
  coef <- loss <- matrix(NA_real_, 2, length(cand), dimnames = list(tfs, cand))
  for (g in cand) for (t in tfs) {
    d <- data.frame(y = unlist(lapply(Xs, function(X) std(X[g, ]))), e = unlist(lapply(Es, function(E) E[t, ])))
    fit <- stats::lm(y ~ 0 + e, data = d, weights = w)
    coef[t, g] <- stats::coef(fit)[["e"]]
    loss[t, g] <- sum(w * stats::residuals(fit)^2)
  }
  list(coef = coef, loss = loss, tied = loss <= rep(apply(loss, 2, min), each = 2) + 1e-8)
}

run_small <- function(case, ns, noise_sd = 0, seed = NULL) {
  dats <- list(small_condition(ns[1], +1), small_condition(ns[2], -1))
  if (noise_sd > 0) {
    set.seed(seed)
    dats <- lapply(dats, function(d) { d$X <- d$X + noise_sd * matrix(rnorm(length(d$X)), nrow(d$X)); d })
  }
  Xs <- lapply(dats, `[[`, "X")
  fits <- lapply(Xs, function(X) tf_assign(A0, X))
  Es <- lapply(Xs, ref_E)
  for (c in 1:2) {
    stopifnot(identical(fits[[c]]$candidates, cand), length(unlist(fits[[c]]$dropped)) == 0L)
    add(case, sprintf("1 condition %d (n = %d) E: matrix vs explicit sums", c, ns[c]), maxdiff(unname(fits[[c]]$E), unname(Es[[c]])))
    C_cor <- vapply(cand, function(g) vapply(tfs, function(t) stats::cor(Es[[c]][t, ], Xs[[c]][g, ]), numeric(1)), numeric(2))
    add(case, sprintf("2 condition %d cor() gene by gene vs matrix-product correlation", c), maxdiff(unname(fits[[c]]$C), unname(C_cor)))
    Zc <- t(apply(Xs[[c]][cand, ], 1, std))
    add(case, sprintf("3 condition %d X_c %%*%% t(E_c) / (n_c - 1) vs C of tf_assign()", c),
        maxdiff(unname(t(Zc %*% t(Es[[c]]) / (ns[c] - 1))), unname(fits[[c]]$C)))
  }
  sh <- shared_assign(fits, tie_tol)
  add(case, "4 S vs mean of the per-condition correlations", maxdiff(sh$S, (fits[[1]]$C + fits[[2]]$C) / 2))
  nv <- naive_shared(Xs, Es)
  add(case, "5 coefficient: S vs lm() with one TF at a time", maxdiff(sh$S, nv$coef))
  add(case, "5 loss: |D| (1 - S^2) vs weighted residual sum of squares of lm()", maxdiff(sh$loss, nv$loss))
  add(case, "5 assignment (with ties): argmax |S| vs smallest weighted RSS", if (identical(unname(sh$tied), unname(nv$tied))) 0 else Inf,
      paste(sprintf("%s -> %s", cand, vapply(cand, function(g) paste(tfs[sh$tied[, g]], collapse = "="), character(1))), collapse = "; "))
  add(case, "5 coefficient of the chosen TF is the signed S", max(abs(sh$coefficient - nv$coef[cbind(sh$tf, seq_along(cand))])))
  list(fits = fits, shared = sh, naive = nv)
}

res <- list()
for (ns in pc$sample_sizes) {
  ns <- unlist(ns)
  case <- sprintf("small noiseless n = (%d; %d)", ns[1], ns[2])
  r <- run_small(case, ns)
  res[[case]] <- r
  sh <- r$shared
  # Hand-computed values.
  S_hand <- cbind(bg = c(0, 0), flip = c(0.6, 0), neg = c(-1, 0), t2 = c(0, 1), tie = c(1, 1) / sqrt(2))
  add(case, "6 per-condition correlations of `flip` vs hand-computed (0.6; +0.7) and (0.6; -0.7)",
      max(abs(r$fits[[1]]$C[, "flip"] - c(0.6, 0.7)), abs(r$fits[[2]]$C[, "flip"] - c(0.6, -0.7))))
  add(case, "6 S vs hand-computed", maxdiff(unname(sh$S), unname(S_hand)))
  add(case, "6 loss of `flip` vs hand-computed (1.28; 2)", max(abs(sh$loss[, "flip"] - c(1.28, 2))))
  mean_abs <- (abs(r$fits[[1]]$C) + abs(r$fits[[2]]$C)) / 2
  ok <- sh$tf[["flip"]] == 1 && sh$n_tied[["flip"]] == 1 && abs(sh$coefficient[["flip"]] - 0.6) < tol &&
    which.max(mean_abs[, "flip"]) == 2 && sh$tf[["neg"]] == 1 && sh$coefficient[["neg"]] < 0 && sh$tf[["t2"]] == 2
  add(case, "6 `flip` goes to TF1 with coefficient +0.6 (mean of absolute correlations would choose TF2); `neg` keeps a negative coefficient; `t2` goes to TF2",
      if (ok) 0 else Inf, sprintf("mean of absolute correlations of flip = (%.3f; %.3f)", mean_abs[1, "flip"], mean_abs[2, "flip"]))
  ties_ok <- all(sh$n_tied[c("bg", "tie")] == 2) && all(sh$n_tied[c("flip", "neg", "t2")] == 1)
  add(case, "6 ties are flagged for `tie` and `bg` only", if (ties_ok) 0 else Inf)
}
noisy <- run_small("small noisy n = (30; 45)", c(30, 45), pc$noisy_case$noise_sd, pc$noisy_case$seed)

## ---- pieces of the simulation ----------------------------------------------
sim <- cfg$simulation
n <- sim$n_samples_per_condition
design <- tf_design(sim$n_tf, sim$n_known_per_tf, sim$n_hidden_per_tf, sim$n_background, sim$repressed_fraction)
A <- known_network(design, sim$known_weight)
A <- A[, colSums(abs(A)) > 0]
R_base <- correlation_matrix(sim$base$rho12, sim$base$rho13, sim$base$rho23)

# Generator: with every gene active it is the generator of 02.
d_new <- simulate_condition(123, design, R_base, n, sim$effect_size, sim$noise_sd)
d_old <- simulate_tf_expression(123, design, R_base, n, sim$effect_size, sim$noise_sd)
add("generator", "7 simulate_condition() with all genes active vs simulate_tf_expression() of 02", max(maxdiff(d_new$X, d_old$X), maxdiff(d_new$activity, d_old$activity)))

# One condition only: the shared assignment is the correlation-only assignment of 02.
fit1 <- tf_assign(A, d_new$X)
one <- shared_assign(list(fit1), tie_tol)
add("generator", "7 a single condition: S is C and the assignment is argmax |C| of 02", max(maxdiff(one$S, fit1$C), max(abs(one$tf - argmax_abs(fit1$C, tie_tol)$tf))))

# J does not depend on the expression of the candidate genes.
X_other <- d_new$X
set.seed(7)
X_other[fit1$candidates, ] <- rnorm(length(fit1$candidates) * n)
add("selection rule", "8 R_c (hence J) is unchanged when the expression of all candidate genes is replaced", maxdiff(tf_assign(A, X_other)$RE, fit1$RE))
add("selection rule", "8 ties in J are all kept", if (identical(select_min_J(c(0.7, 0.5, 0.5 + 1e-12, 0.6), tie_tol), c(2L, 3L))) 0 else Inf)

pairs <- utils::combn(length(sim$scenarios[[1]]$candidates), sim$n_added_conditions)
J_tables <- list()
for (sc in sim$scenarios) {
  Rs <- lapply(sc$candidates, function(c) correlation_matrix(c$rho12, c$rho13, c$rho23))
  ev <- vapply(c(list(R_base), Rs), function(R) min(eigen(R, symmetric = TRUE, only.values = TRUE)$values), numeric(1))
  ok <- all(ev > 0) && !inherits(try(lapply(c(list(R_base), Rs), chol), silent = TRUE), "try-error")
  add(sprintf("scenario %s", sc$id), "9 population correlation matrices (base and 6 candidates) are positive definite", if (ok) 0 else Inf,
      sprintf("smallest eigenvalues %s", paste(sprintf("%.4f", ev), collapse = " ")))
  J <- apply(pairs, 2, function(ix) condition_J(c(list(R_base), Rs[ix])))
  best <- select_min_J(J, tie_tol)
  J_tables[[sc$id]] <- data.frame(set = apply(pairs, 2, function(ix) paste(vapply(sc$candidates[ix], `[[`, "", "id"), collapse = "+")), J_true = J)
  add(sprintf("scenario %s", sc$id), "9 population J of the 15 condition sets", 0,
      sprintf("min %.4f (%d set%s: %s); max %.4f", min(J), length(best), if (length(best) > 1) "s tied" else "", if (length(best) > 3) "all tied" else paste(J_tables[[sc$id]]$set[best], collapse = " "), max(J)))
  # Loss of regulation.
  unstable <- unstable_targets(design, sc$unstable_per_tf)
  good <- sum(unstable) == sc$unstable_per_tf * sim$n_tf && all(design$role[unstable] == "hidden") &&
    (sc$unstable_per_tf == 0 || all(tapply(design$sign[unstable], design$tf[unstable], sum) == 0))
  add(sprintf("scenario %s", sc$id), "10 condition-dependent targets: number per TF; hidden only; half activated", if (good) 0 else Inf,
      sprintf("%d unstable targets", sum(unstable)))
  if (sc$unstable_per_tf > 0) {
    active <- draw_active(99, unstable, sc$candidates[[1]]$p_loss)
    lost <- active == 0
    d_loss <- simulate_condition(123, design, R_base, n, sim$effect_size, sim$noise_sd, active)
    noise_only <- simulate_condition(123, design, R_base, n, 0, sim$noise_sd)$X
    ok <- all(unstable[lost]) && any(lost) && any(!lost & unstable)
    add(sprintf("scenario %s", sc$id), "10 loss of regulation: only unstable targets change; a lost target is pure noise; all other genes are identical",
        if (ok) max(maxdiff(d_loss$X[!lost, ], d_new$X[!lost, ]), maxdiff(d_loss$X[lost, ], noise_only[lost, ])) else Inf,
        sprintf("%d of %d unstable targets lost with p_loss = %s", sum(lost), sum(unstable), format(sc$candidates[[1]]$p_loss)))
  }
}

checks <- do.call(rbind, checks)
write_csv_exact(checks, file.path(out_dir, "checks.csv"))
cols <- function(M) lapply(stats::setNames(colnames(M), colnames(M)), function(g) as.numeric(M[, g]))
ex <- res[[1]]
write_json(list(
  provenance = provenance(), tolerance = tol, tie_tolerance = tie_tol,
  small_noiseless = list(
    C_condition_1 = cols(ex$fits[[1]]$C), C_condition_2 = cols(ex$fits[[2]]$C), S = cols(ex$shared$S), loss = cols(ex$shared$loss),
    mean_of_absolute_correlations = cols((abs(ex$fits[[1]]$C) + abs(ex$fits[[2]]$C)) / 2),
    assigned = as.list(stats::setNames(vapply(cand, function(g) paste(tfs[ex$shared$tied[, g]], collapse = "="), character(1)), cand)),
    coefficient = as.list(stats::setNames(ex$shared$coefficient, cand))
  ),
  population_J = lapply(J_tables, function(d) as.list(stats::setNames(d$J_true, d$set))),
  max_abs_error = max(checks$max_abs_error), all_pass = all(checks$pass)
), file.path(out_dir, "trace.json"))

print(checks[, c("case", "check", "max_abs_error", "pass")], row.names = FALSE, right = FALSE)
cat(sprintf("\n%d checks; maximum absolute error %.3g (tolerance %.0e)\n", nrow(checks), max(checks$max_abs_error), tol))
if (!all(checks$pass)) {
  cat("FAILED checks:\n")
  print(checks[!checks$pass, ], row.names = FALSE)
  quit(status = 1)
}
