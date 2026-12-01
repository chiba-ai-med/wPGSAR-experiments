# Positive control of the wPGSA2 update rule (2 TFs, 12 genes, 30 samples).
#
#   Rscript R/positive_control.R config/01_poc.json results/raw/01_poc/positive_control
#
# Writes checks.csv (one row per check: maximum absolute error, tolerance,
# pass) and trace.json (the matrices of the noiseless case, for following the
# first update by hand). Exits with an error if any check fails, so that the
# simulation of workflow/01_poc.smk cannot start on an unverified update.
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
source(file.path(root, "R/common.R"))
source(file.path(root, "R/wpgsa2.R"))
source(file.path(root, "R/wpgsa2_naive.R"))

options(width = 200)
cfg <- read_json(args[1])
out_dir <- args[2]
pc <- cfg$positive_control
tol <- pc$tolerance
lambda <- cfg$wpgsa2$lambda
n_iter <- max(unlist(cfg$wpgsa2$iterations))
n <- pc$n_samples
stopifnot(n %% 3 == 0, n %/% 3 == 10)

genes <- sprintf("g%02d", 1:12)
samples <- sprintf("s%02d", seq_len(n))
design <- data.frame(
  gene = genes,
  tf = c(rep("TF1", 4), rep("TF2", 4), rep(NA, 4)),
  role = c(rep(c("known", "known", "hidden", "hidden"), 2), rep("background", 4)),
  sign = c(rep(c(1, -1, 1, -1), 2), rep(0, 4)),
  stringsAsFactors = FALSE
)

# Initial network: known targets only, unequal signed weights.
A0 <- matrix(0, 2, 12, dimnames = list(c("TF1", "TF2"), genes))
A0["TF1", c("g01", "g02")] <- c(2, -1)
A0["TF2", c("g05", "g06")] <- c(1, -3)

# Latent activities: mean zero and exactly orthogonal over the 30 samples.
a1 <- rep(c(-1, 0, 1), n / 3)
a2 <- rep(c(1, -2, 1), n / 3)
# Background genes: constant within each block of three samples, hence
# exactly orthogonal to a1 and a2 after centring.
block <- function(v) rep(v, each = 3)
signal <- rbind(
  2 * a1 + 5, -1 * a1 + 3, 3 * a1 - 2, -0.5 * a1 + 1,
  1 * a2 + 4, -2 * a2, 0.5 * a2 + 7, -4 * a2 - 1,
  block(c(1, 1, 1, 1, 1, -1, -1, -1, -1, -1)),
  block(c(1, -1, 1, -1, 1, -1, 1, -1, 1, -1)) + 2,
  block(c(2, 0, -2, 0, 0, 0, 0, 2, 0, -2)),
  block(1:10)
)
dimnames(signal) <- list(genes, samples)

set.seed(pc$noisy_case$seed)
noisy <- signal + pc$noisy_case$noise_sd * matrix(rnorm(length(signal)), nrow(signal))

checks <- list()
add <- function(case, check, error, detail = "") {
  checks[[length(checks) + 1L]] <<- data.frame(
    case = case, check = check, max_abs_error = error, tolerance = tol,
    pass = is.finite(error) && error <= tol, detail = detail, stringsAsFactors = FALSE
  )
}
maxdiff <- function(a, b) {
  stopifnot(identical(dimnames(a), dimnames(b)))
  max(abs(a - b))
}

run_case <- function(case, X) {
  fit <- wPGSA2(A0, X, lambda = lambda, n_iter = n_iter)
  ref <- wpgsa2_naive(A0, X, lambda = lambda, n_iter = n_iter)
  stopifnot(identical(fit$genes, genes), length(unlist(fit$dropped)) == 0L)
  add(case, "Z: matrix vs loop", maxdiff(fit$Z, ref$Z))
  add(case, "B0: matrix vs loop", maxdiff(fit$B0, ref$B0))
  for (k in seq_len(n_iter)) {
    for (what in c("E", "S", "B")) {
      add(case, sprintf("iteration %d %s: matrix vs loop", k, what),
          maxdiff(fit$iterations[[k]][[what]], ref$iterations[[k]][[what]]))
    }
  }
  # First update against the gene x gene correlation matrix (check only).
  add(case, "iteration 1 S vs B0 %*% cor(t(X))", maxdiff(fit$iterations[[1]]$S, fit$B0 %*% stats::cor(t(X))))
  add(case, "iteration 1 S vs B0 %*% cor(t(Z))", maxdiff(fit$iterations[[1]]$S, fit$B0 %*% stats::cor(t(fit$Z))))
  add(case, "rows of every B sum to 1 in absolute value",
      max(vapply(fit$iterations, function(it) max(abs(rowSums(abs(it$B)) - 1)), numeric(1))))
  # Stopping earlier gives the same matrices as the first updates of a longer run.
  short <- wPGSA2(A0, X, lambda = lambda, n_iter = 3)
  add(case, "n_iter = 3 run vs first 3 updates of the longer run",
      max(vapply(1:3, function(k) max(maxdiff(short$iterations[[k]]$S, fit$iterations[[k]]$S),
                                      maxdiff(short$iterations[[k]]$B, fit$iterations[[k]]$B)), numeric(1))))
  # lambda = 0 never leaves B0.
  frozen <- wPGSA2(A0, X, lambda = 0, n_iter = 3)
  add(case, "lambda = 0: B stays B0 and S stays the first S",
      max(maxdiff(frozen$B, frozen$B0), maxdiff(frozen$S, fit$iterations[[1]]$S)))
  # Gene order, a constant gene, a gene missing from the network and a TF
  # without usable target must not change anything and must be recorded.
  set.seed(99)
  Xp <- rbind(X, const = rep(3.5, n), extra = rnorm(n))[sample(nrow(X) + 2L), ]
  Ap <- rbind(cbind(A0, const = c(1, 0), absent = c(0.5, 0)), TF3 = 0)[, sample(ncol(A0) + 2L)]
  Ap["TF3", "const"] <- 1
  perm <- wPGSA2(Ap, Xp, lambda = lambda, n_iter = n_iter)
  recorded <- identical(perm$dropped$genes_zero_variance, "const") &&
    identical(perm$dropped$genes_not_in_expression, "absent") &&
    identical(perm$dropped$genes_not_in_network, "extra") &&
    identical(perm$dropped$tfs_without_targets, "TF3")
  add(case, "shuffled genes + constant gene + unmatched genes + empty TF: same S and B",
      if (recorded) max(maxdiff(perm$S, fit$S), maxdiff(perm$B, fit$B)) else Inf,
      sprintf("dropped recorded correctly: %s", recorded))
  fit
}

fit0 <- run_case("noiseless", signal)
fit1 <- run_case("noisy", noisy)

# Closed-form values of the noiseless case.
#   E = standardized activity, S = +/-1 on the four targets of the TF and 0
#   elsewhere at every iteration, and after the first update
#   B = 0.5 * B0 + 0.5 * S / 4.
S_expected <- matrix(0, 2, 12, dimnames = list(c("TF1", "TF2"), genes))
S_expected["TF1", 1:4] <- c(1, -1, 1, -1)
S_expected["TF2", 5:8] <- c(1, -1, 1, -1)
B0_expected <- S_expected * 0
B0_expected["TF1", 1:2] <- c(2, -1) / 3
B0_expected["TF2", 5:6] <- c(1, -3) / 4
B1_expected <- S_expected * 0
B1_expected["TF1", 1:4] <- c(11, -7, 3, -3) / 24
B1_expected["TF2", 5:8] <- c(2, -4, 1, -1) / 8
E_expected <- rbind(TF1 = a1 / stats::sd(a1), TF2 = a2 / stats::sd(a2))
colnames(E_expected) <- samples

add("noiseless", "B0 vs hand-computed", maxdiff(fit0$B0, B0_expected))
add("noiseless", "iteration 1 E vs hand-computed (standardized activity)", maxdiff(fit0$iterations[[1]]$E, E_expected))
add("noiseless", "iteration 1 S vs hand-computed", maxdiff(fit0$iterations[[1]]$S, S_expected))
add("noiseless", "iteration 1 updated B vs hand-computed", maxdiff(fit0$iterations[[1]]$B, B1_expected))
add("noiseless", "S vs hand-computed at every iteration (fixed point)",
    max(vapply(fit0$iterations, function(it) maxdiff(it$S, S_expected), numeric(1))))

# Sign of the hidden targets (noiseless case): must equal the simulated direction.
hidden <- design[design$role == "hidden", ]
sign_ok <- vapply(seq_len(n_iter), function(k) {
  s <- fit0$iterations[[k]]$S
  all(sign(s[cbind(hidden$tf, hidden$gene)]) == hidden$sign)
}, logical(1))
add("noiseless", "hidden activated / repressed targets get the expected sign at every iteration",
    if (all(sign_ok)) 0 else Inf,
    paste(sprintf("%s:%s %+d -> S1 = %+.3f", hidden$tf, hidden$gene, as.integer(hidden$sign),
                  fit0$iterations[[1]]$S[cbind(hidden$tf, hidden$gene)]), collapse = "; "))
hidden_noisy <- fit1$iterations[[1]]$S[cbind(hidden$tf, hidden$gene)]

checks <- do.call(rbind, checks)
write_csv_exact(checks, file.path(out_dir, "checks.csv"))
as_rows <- function(M) lapply(split(M, row(M)), as.numeric) |> stats::setNames(rownames(M))
write_json(list(
  provenance = provenance(),
  lambda = lambda, n_iter = n_iter, tolerance = tol,
  design = design,
  noiseless = list(
    A0 = as_rows(A0), B0 = as_rows(fit0$B0),
    iteration_1 = list(S = as_rows(fit0$iterations[[1]]$S), S_expected = as_rows(S_expected),
                       B = as_rows(fit0$iterations[[1]]$B), B_expected = as_rows(B1_expected))
  ),
  noisy_hidden_S1 = stats::setNames(as.list(hidden_noisy), paste(hidden$tf, hidden$gene, sprintf("%+d", as.integer(hidden$sign)))),
  max_abs_error = max(checks$max_abs_error), all_pass = all(checks$pass)
), file.path(out_dir, "trace.json"))

print(checks[, c("case", "check", "max_abs_error", "pass")], row.names = FALSE, right = FALSE)
cat(sprintf("\nmaximum absolute error over all checks: %.3g (tolerance %.0e)\n", max(checks$max_abs_error), tol))
if (!all(checks$pass)) {
  cat("FAILED checks:\n")
  print(checks[!checks$pass, ], row.names = FALSE)
  quit(status = 1)
}
