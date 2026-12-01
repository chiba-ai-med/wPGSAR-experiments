# Positive control of the second PoC (correlation vs standardized multiple
# regression for assigning a candidate gene to a TF).
#
#   Rscript R/assign_positive_control.R config/02_assign.json results/raw/02_assign/positive_control \
#           config/01_poc.json results/raw/01_poc/simulation
#
# Checks, in this order: E, C, RE, B against independent computations (scalar
# loops, cor(), lm() gene by gene); the 2-TF identity
#   B1^2 - B2^2 = (C1^2 - C2^2) / (1 - rho^2),
# which implies that correlation and regression choose the same TF whenever
# there is no tie; identical counts of correlation-only and two-stage with
# 2 TFs; a 3-TF example in which the assignment does change; and that the
# generator reproduces the committed results of 01_poc.
# Writes checks.csv and trace.json and exits with an error if a check fails,
# so that the simulation of workflow/02_assign.smk cannot start.
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
for (f in c("common.R", "wpgsa2.R", "metrics.R", "tf_assign.R", "assign_generate.R", "assign_evaluate.R")) {
  source(file.path(root, "R", f))
}
options(width = 220)
cfg <- read_json(args[1])
out_dir <- args[2]
cfg01 <- read_json(args[3])
raw01 <- args[4]
pc <- cfg$positive_control
tol <- pc$tolerance
tie_tol <- cfg$method$tie_tolerance
n <- pc$n_samples
stopifnot(n == 30)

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
block <- function(v) rep(v, each = 3)

# Independent computation of E with scalar loops only.
loop_E <- function(A, X) {
  E <- matrix(0, nrow(A), ncol(X), dimnames = list(rownames(A), colnames(X)))
  for (t in seq_len(nrow(A))) {
    l1 <- 0
    for (g in colnames(A)) l1 <- l1 + abs(A[t, g])
    raw <- numeric(ncol(X))
    for (g in colnames(A)) {
      if (A[t, g] == 0) next
      total <- 0
      for (s in seq_len(ncol(X))) total <- total + X[g, s]
      mu <- total / ncol(X)
      ss <- 0
      for (s in seq_len(ncol(X))) ss <- ss + (X[g, s] - mu)^2
      sdev <- sqrt(ss / (ncol(X) - 1))
      for (s in seq_len(ncol(X))) raw[s] <- raw[s] + A[t, g] / l1 * (X[g, s] - mu) / sdev
    }
    mu <- sum(raw) / length(raw)
    sdev <- sqrt(sum((raw - mu)^2) / (length(raw) - 1))
    for (s in seq_along(raw)) E[t, s] <- (raw[s] - mu) / sdev
  }
  E
}

# E, C, RE, B of a fit against independent computations.
check_matrices <- function(case, fit, A_known, X) {
  E_ref <- loop_E(A_known, X)
  add(case, "1 E: matrix vs loop", maxdiff(fit$E, E_ref))
  Xc <- X[fit$candidates, , drop = FALSE]
  C_ref <- vapply(fit$candidates, function(g) vapply(fit$tfs, function(t) stats::cor(E_ref[t, ], Xc[g, ]), numeric(1)),
                  numeric(length(fit$tfs)))
  add(case, "2 C: matrix vs cor() gene by gene", maxdiff(unname(fit$C), unname(C_ref)))
  add(case, "3 RE: matrix vs cor(t(E))", maxdiff(unname(fit$RE), unname(stats::cor(t(E_ref)))))
  ev <- eigen(fit$RE, symmetric = TRUE, only.values = TRUE)$values
  add(case, "3 RE: condition number vs eigenvalue ratio", abs(fit$condition_number - max(ev) / min(ev)) / fit$condition_number,
      sprintf("condition number %.6g", fit$condition_number))
  B_ref <- vapply(fit$candidates, function(g) {
    d <- data.frame(y = std(Xc[g, ]), t(E_ref))
    unname(stats::coef(stats::lm(y ~ ., data = d))[-1])
  }, numeric(length(fit$tfs)))
  add(case, "4 B: matrix vs lm() gene by gene", maxdiff(unname(fit$B), unname(B_ref)))
}

# 2-TF identity and its consequence for the assignment.
check_two_tf <- function(case, fit, truth, ks) {
  rho <- fit$RE[1, 2]
  lhs <- fit$B[1, ]^2 - fit$B[2, ]^2
  rhs <- (fit$C[1, ]^2 - fit$C[2, ]^2) / (1 - rho^2)
  add(case, "5 identity B1^2 - B2^2 = (C1^2 - C2^2) / (1 - rho^2)", max(abs(lhs - rhs)), sprintf("rho = RE[1,2] = %.6g", rho))
  dC <- abs(fit$C[1, ]) - abs(fit$C[2, ])
  dB <- abs(fit$B[1, ]) - abs(fit$B[2, ])
  tied <- abs(dC) <= tie_tol
  disagree <- sum(sign(dC[!tied]) != sign(dB[!tied]))
  add(case, "5 non-tied candidates: correlation and regression choose the same TF", if (disagree == 0) 0 else Inf,
      sprintf("%d candidates, %d tied within %.0e, %d disagreements among the others", length(dC), sum(tied), tie_tol, disagree))
  for (k in ks) {
    ev <- evaluate_assignment(fit, truth, k, tie_tol)
    add(case, sprintf("6 K = %d: counts of correlation-only and two-stage are identical", k),
        max(abs(ev$counts["correlation", ] - ev$counts["two_stage", ])),
        paste(sprintf("%s %s", rownames(ev$counts), apply(ev$counts, 1, function(v) paste(format(v), collapse = "/"))), collapse = "; "))
    add(case, sprintf("6 K = %d: categories sum to K, fixed - broken = metric difference, equal background", k), max(ev$consistency))
    # Same counts from topk_expected() of 01_poc (R/metrics.R) for the correlation method.
    aC <- argmax_abs(fit$C, tie_tol)
    if (all(aC$n_tied[!is.na(truth)] == 1)) {
      cls <- ifelse(is.na(truth), "background", ifelse(aC$tf == truth, "correct", "wrong_tf"))
      # topk_expected() returns only the categories that occur; the others are 0.
      got <- topk_expected(aC$score, cls, k)
      ref <- c(correct = 0, wrong_tf = 0, background = 0)
      ref[names(got)] <- got
      add(case, sprintf("6 K = %d: correlation-only counts vs topk_expected() of 01_poc", k), max(abs(ref - ev$counts["correlation", names(ref)])))
    }
  }
}

## ---- 2 TFs, 12 genes -------------------------------------------------------
genes <- sprintf("g%02d", 1:12)
samples <- sprintf("s%02d", seq_len(n))
rho0 <- pc$two_tf$rho
pt <- std(rep(c(-1, 0, 1), n / 3))
qt <- std(rep(c(1, -2, 1), n / 3))
r1 <- block(c(1, 1, 1, 1, 1, -1, -1, -1, -1, -1))
r2 <- block(c(1, -1, 1, -1, 1, -1, 1, -1, 1, -1))
a1 <- pt
a2 <- rho0 * pt + sqrt(1 - rho0^2) * qt
signal <- rbind(
  2 * a1 + 5, -1 * a1 + 3, 3 * a1 - 2, -0.5 * a1 + 1,
  1 * a2 + 4, -2 * a2, 0.5 * a2 + 7, -4 * a2 - 1,
  r1, r2 + 2, pt + 2 * r1, 0.3 * pt - 0.5 * qt + r2
)
dimnames(signal) <- list(genes, samples)
design <- data.frame(
  gene = genes, tf = c(rep("TF1", 4), rep("TF2", 4), rep(NA, 4)),
  role = c(rep(c("known", "known", "hidden", "hidden"), 2), rep("background", 4)),
  sign = c(rep(c(1, -1, 1, -1), 2), rep(0, 4)), stringsAsFactors = FALSE
)
A0 <- matrix(0, 2, 12, dimnames = list(c("TF1", "TF2"), genes))
A0["TF1", c("g01", "g02")] <- c(2, -1)
A0["TF2", c("g05", "g06")] <- c(1, -3)
known <- c("g01", "g02", "g05", "g06")
cand <- setdiff(genes, known)
truth <- match(design$tf, c("TF1", "TF2"))[match(cand, genes)]
set.seed(pc$two_tf$noisy_case$seed)
noisy <- signal + pc$two_tf$noisy_case$noise_sd * matrix(rnorm(length(signal)), nrow(signal))

run_small <- function(case, X) {
  fit <- tf_assign(A0, X)
  stopifnot(identical(fit$candidates, cand), identical(fit$known, known), length(unlist(fit$dropped)) == 0L)
  check_matrices(case, fit, A0[, known], X)
  check_two_tf(case, fit, truth, 4)
  # Known-only columns in A0, shuffled genes, a constant gene, a network gene
  # without expression, a TF left without target, and an expressed gene without
  # a column in A0 (which must become a candidate).
  set.seed(99)
  Xp <- rbind(X, const = rep(3.5, n), extra = rnorm(n))[sample(nrow(X) + 2L), ]
  Ap <- rbind(cbind(A0[, known], const = 0, absent = c(0.5, 0)), TF3 = 0)[, sample(length(known) + 2L)]
  Ap["TF3", "const"] <- 1
  perm <- tf_assign(Ap, Xp)
  recorded <- identical(perm$dropped$genes_zero_variance, "const") && identical(perm$dropped$genes_not_in_expression, "absent") &&
    identical(perm$dropped$tfs_without_targets, "TF3") && identical(perm$candidates, sort(c(cand, "extra")))
  add(case, "7 known-only columns, shuffled genes, constant / unmatched genes, empty TF: same C and B; gene without column is a candidate",
      if (recorded) max(maxdiff(perm$C[, cand], fit$C), maxdiff(perm$B[, cand], fit$B), maxdiff(perm$E, fit$E)) else Inf,
      sprintf("dropped and candidates recorded correctly: %s", recorded))
  fit
}
fit0 <- run_small("2 TF noiseless", signal)
fit1 <- run_small("2 TF noisy", noisy)

# Closed-form values of the noiseless case.
hid <- c("g03", "g04", "g07", "g08")
C_hand <- rbind(TF1 = c(1, -1, rho0, -rho0), TF2 = c(rho0, -rho0, 1, -1))
B_hand <- rbind(TF1 = c(1, -1, 0, 0), TF2 = c(0, 0, 1, -1))
add("2 TF noiseless", "8 E vs hand-computed (the standardized activities)", maxdiff(unname(fit0$E), unname(rbind(a1, a2))))
add("2 TF noiseless", "8 C of the hidden targets vs hand-computed", maxdiff(unname(fit0$C[, hid]), unname(C_hand)))
add("2 TF noiseless", "8 RE[1,2] vs hand-computed rho and condition number vs (1 + rho) / (1 - rho)",
    max(abs(fit0$RE[1, 2] - rho0), abs(fit0$condition_number - (1 + rho0) / (1 - rho0))),
    sprintf("RE[1,2] = %.6g, condition number = %.6g", fit0$RE[1, 2], fit0$condition_number))
add("2 TF noiseless", "8 B of the hidden targets vs hand-computed", maxdiff(unname(fit0$B[, hid]), unname(B_hand)))
add("2 TF noiseless", "8 background genes orthogonal to both activities: C = B = 0", max(abs(fit0$C[, c("g09", "g10")]), abs(fit0$B[, c("g09", "g10")])))
aC0 <- argmax_abs(fit0$C, tie_tol); aB0 <- argmax_abs(fit0$B, tie_tol)
ties_ok <- all(aC0$n_tied[c("g09", "g10")] == 2, aB0$n_tied[c("g09", "g10")] == 2, aC0$n_tied[hid] == 1, aB0$n_tied[hid] == 1)
add("2 TF noiseless", "8 ties within rounding error are flagged as ties (orthogonal background) and nothing else is", if (ties_ok) 0 else Inf)
ev0 <- evaluate_assignment(fit0, truth, 4, tie_tol)
add("2 TF noiseless", "8 all 4 hidden targets reported with the correct TF by the three methods", max(abs(ev0$counts[, "correct"] - 4)))

# A duplicated TF makes RE singular: the function must stop and say so.
Adup <- rbind(A0, TF1copy = A0["TF1", ])
msg <- tryCatch({ tf_assign(Adup, noisy); "no error" }, error = function(e) conditionMessage(e))
add("2 TF noisy", "9 singular RE (duplicated TF) stops with an explicit error, no ridge", if (grepl("singular", msg) && grepl("No ridge", msg)) 0 else Inf, msg)

## ---- 2 TFs at the scale of the simulation ----------------------------------
sim <- cfg$simulation
ks <- c(unlist(cfg$evaluation$reported_pairs$trend_only), cfg$evaluation$reported_pairs$primary)
ks <- sort(ks)
d2 <- tf_design(2, sim$n_known_per_tf, sim$n_hidden_per_tf, sim$n_background, sim$repressed_fraction)
A2 <- known_network(d2, sim$known_weight)
A2 <- A2[, colSums(abs(A2)) > 0]
s2 <- pc$two_tf_simulation_scale
for (seed in seq(s2$seeds$first, s2$seeds$last)) {
  dat <- simulate_tf_expression(seed, d2, correlation_matrix(s2$rho), sim$n_samples, sim$effect_size, sim$noise_sd)
  fit <- tf_assign(A2, dat$X)
  tr <- match(d2$tf, fit$tfs)[match(fit$candidates, d2$gene)]
  case <- sprintf("2 TF simulation scale, seed %d", seed)
  if (seed == s2$seeds$first) check_matrices(case, fit, A2, dat$X)
  check_two_tf(case, fit, tr, ks)
}

## ---- 3 TFs: an assignment that changes -------------------------------------
rt <- std(r1)
b2 <- pt; b3 <- qt
b1 <- 0.9 * (pt + qt) / sqrt(2) + sqrt(0.19) * rt
X3 <- rbind(
  k11 = 2 * b1 + 1, k12 = -b1, k21 = b2 + 3, k22 = -3 * b2, k31 = 0.5 * b3, k32 = -b3 - 2,
  h1 = 1.5 * b1 - 1, h2 = -b2 + 2, h3 = 2 * b3, mix = 0.8 * b2 + 0.6 * b3, bg = r2 + 1
)
colnames(X3) <- samples
A3 <- matrix(0, 3, 6, dimnames = list(c("TF1", "TF2", "TF3"), c("k11", "k12", "k21", "k22", "k31", "k32")))
A3["TF1", 1:2] <- c(2, -1); A3["TF2", 3:4] <- c(1, -1); A3["TF3", 5:6] <- c(1, -3)
fit3 <- tf_assign(A3, X3)
check_matrices("3 TF swap example", fit3, A3, X3)
cc <- 0.9 / sqrt(2)
add("3 TF swap example", "8 RE vs hand-computed", maxdiff(unname(fit3$RE), matrix(c(1, cc, cc, cc, 1, 0, cc, 0, 1), 3)))
add("3 TF swap example", "8 C of the mixed candidate vs hand-computed (0.9 * 1.4 / sqrt(2), 0.8, 0.6)", max(abs(fit3$C[, "mix"] - c(cc * 1.4, 0.8, 0.6))))
add("3 TF swap example", "8 B of the mixed candidate vs hand-computed (0, 0.8, 0.6)", max(abs(fit3$B[, "mix"] - c(0, 0.8, 0.6))))
aC3 <- argmax_abs(fit3$C, tie_tol); aB3 <- argmax_abs(fit3$B, tie_tol)
swap_ok <- aC3$tf[["mix"]] == 1 && aB3$tf[["mix"]] == 2 && aC3$n_tied[["mix"]] == 1 && aB3$n_tied[["mix"]] == 1 &&
  all(aC3$tf[c("h1", "h2", "h3")] == 1:3) && all(aB3$tf[c("h1", "h2", "h3")] == 1:3)
add("3 TF swap example", "10 the mixed candidate goes to TF1 by correlation and to TF2 by regression; pure hidden targets keep their TF",
    if (swap_ok) 0 else Inf,
    sprintf("mix: C = (%s), B = (%s)", paste(sprintf("%.4f", fit3$C[, "mix"]), collapse = ", "), paste(sprintf("%.4f", fit3$B[, "mix"]), collapse = ", ")))

## ---- population correlation matrices of the simulation ---------------------
for (cond in sim$conditions) {
  R <- correlation_matrix(cond$rho12, cond$rho13, cond$rho23)
  ev <- eigen(R, symmetric = TRUE, only.values = TRUE)$values
  ok <- min(ev) > 0 && !inherits(try(chol(R), silent = TRUE), "try-error")
  add(sprintf("condition %s", cond$id), "11 population correlation matrix is positive definite", if (ok) 0 else Inf,
      sprintf("eigenvalues %s; determinant %.4g; condition number %.4g", paste(sprintf("%.4f", ev), collapse = ", "), det(R), max(ev) / min(ev)))
}

## ---- the generator reproduces 01_poc ---------------------------------------
sim01 <- cfg01$simulation
d01 <- tf_design(2, sim01$n_known_per_tf, sim01$n_hidden_per_tf, sim01$n_background, sim01$repressed_fraction)
A01 <- known_network(d01, sim01$known_weight)
worst <- 0; n_cmp <- 0
for (cond in sim01$conditions) {
  stored <- utils::read.csv(file.path(raw01, paste0(cond$id, ".metrics.csv")), stringsAsFactors = FALSE)
  stored <- stored[stored$n_iter == 1, ]
  for (seed in seq(sim01$seeds$first, sim01$seeds$last)) {
    dat <- simulate_tf_expression(seed, d01, correlation_matrix(cond$rho), sim01$n_samples, sim01$effect_size, sim01$noise_sd)
    S <- wPGSA2(A01, dat$X, lambda = cfg01$wpgsa2$lambda, n_iter = 1)$S
    for (t in rownames(S)) {
      keep <- !(d01$tf %in% t & d01$role == "known")
      ap <- auprc_ties(abs(S[t, keep]), (d01$tf %in% t)[keep])
      ref <- stored[stored$seed == seed & stored$tf == t, ]
      stopifnot(nrow(ref) == 1L)
      worst <- max(worst, abs(ap - ref$auprc), abs(stats::cor(dat$activity[1, ], dat$activity[2, ]) - ref$realised_cor))
      n_cmp <- n_cmp + 1L
    }
  }
}
add("generator vs 01_poc", "12 2-TF generator reproduces the committed n_iter = 1 AUPRC and activity correlation of 01_poc", worst,
    sprintf("%d seed x TF x condition values compared", n_cmp))

checks <- do.call(rbind, checks)
write_csv_exact(checks, file.path(out_dir, "checks.csv"))
cols <- function(M, g) lapply(stats::setNames(g, g), function(x) as.numeric(M[, x]))
write_json(list(
  provenance = provenance(), tolerance = tol, tie_tolerance = tie_tol,
  two_tf_noiseless = list(
    design = design, rho = fit0$RE[1, 2], condition_number = fit0$condition_number,
    C = cols(fit0$C, fit0$candidates), B = cols(fit0$B, fit0$candidates),
    counts_k4 = lapply(split(ev0$counts, rownames(ev0$counts)), as.numeric)
  ),
  three_tf_swap = list(
    RE = lapply(split(fit3$RE, row(fit3$RE)), as.numeric), condition_number = fit3$condition_number,
    C = cols(fit3$C, fit3$candidates), B = cols(fit3$B, fit3$candidates),
    assigned_by_correlation = as.list(stats::setNames(fit3$tfs[aC3$tf], fit3$candidates)),
    assigned_by_regression = as.list(stats::setNames(fit3$tfs[aB3$tf], fit3$candidates))
  ),
  max_abs_error = max(checks$max_abs_error), all_pass = all(checks$pass)
), file.path(out_dir, "trace.json"))

print(checks[, c("case", "check", "max_abs_error", "pass")], row.names = FALSE, right = FALSE)
cat(sprintf("\n%d checks; maximum absolute error %.3g (tolerance %.0e)\n", nrow(checks), max(checks$max_abs_error), tol))
if (!all(checks$pass)) {
  cat("FAILED checks:\n")
  print(checks[!checks$pass, ], row.names = FALSE)
  quit(status = 1)
}
