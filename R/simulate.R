# Simulation for one condition (one correlation between the two TF activities),
# all seeds.
#
#   Rscript R/simulate.R config/01_poc.json results/raw/01_poc/simulation rho050
#
# Every seed generates one data set and one known / hidden mask; wPGSA2 is run
# once with the largest number of updates and the S of updates 1, 2, 3, 5 are
# all scored on that same data and mask. (A run stopped earlier gives the same
# S; this is one of the checks of R/positive_control.R.)
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
source(file.path(root, "R/common.R"))
source(file.path(root, "R/wpgsa2.R"))
source(file.path(root, "R/metrics.R"))

cfg <- read_json(args[1])
out_dir <- args[2]
cond_id <- args[3]
sim <- cfg$simulation
cond <- Filter(function(c) identical(c$id, cond_id), sim$conditions)[[1]]
rho <- cond$rho
iterations <- unlist(cfg$wpgsa2$iterations)
lambda <- cfg$wpgsa2$lambda
seeds <- seq(sim$seeds$first, sim$seeds$last)

# Fixed layout of the genes (the model is exchangeable within a group).
n <- sim$n_samples
tfs <- c("TF1", "TF2")
per_tf <- sim$n_known_per_tf + sim$n_hidden_per_tf
n_gene <- 2 * per_tf + sim$n_background
alternate <- function(m) {
  n_neg <- round(m * sim$repressed_fraction)
  c(rep(1, m - n_neg), rep(-1, n_neg))
}
design <- data.frame(
  gene = sprintf("g%04d", seq_len(n_gene)),
  tf = c(rep(tfs, each = per_tf), rep(NA, sim$n_background)),
  role = c(rep(c(rep("known", sim$n_known_per_tf), rep("hidden", sim$n_hidden_per_tf)), 2),
           rep("background", sim$n_background)),
  sign = c(rep(c(alternate(sim$n_known_per_tf), alternate(sim$n_hidden_per_tf)), 2), rep(0, sim$n_background)),
  stringsAsFactors = FALSE
)
A0 <- matrix(0, 2, n_gene, dimnames = list(tfs, design$gene))
for (t in tfs) {
  idx <- which(design$tf %in% t & design$role == "known")
  A0[t, idx] <- sim$known_weight * design$sign[idx]
}

simulate_expression <- function(seed) {
  set.seed(seed)
  u1 <- rnorm(n); u2 <- rnorm(n)
  eps <- matrix(rnorm(n_gene * n), n_gene, n)
  act <- rbind(TF1 = u1, TF2 = rho * u1 + sqrt(1 - rho^2) * u2)
  X <- sim$noise_sd * eps
  for (t in tfs) {
    idx <- which(design$tf %in% t)
    X[idx, ] <- X[idx, ] + sim$effect_size * outer(design$sign[idx], act[t, ])
  }
  dimnames(X) <- list(design$gene, sprintf("s%02d", seq_len(n)))
  list(X = X, activity = act)
}

rows <- list()
cor_check <- 0
for (seed in seeds) {
  dat <- simulate_expression(seed)
  fit <- wPGSA2(A0, dat$X, lambda = lambda, n_iter = max(iterations))
  stopifnot(identical(fit$genes, design$gene), length(unlist(fit$dropped)) == 0L)
  cor_check <- max(cor_check, max(abs(fit$iterations[[1]]$S - fit$B0 %*% stats::cor(t(dat$X)))))
  realised <- stats::cor(dat$activity["TF1", ], dat$activity["TF2", ])
  for (t in tfs) {
    # Candidates: everything except the known targets of the evaluated TF.
    cand <- !(design$tf %in% t & design$role == "known")
    class <- ifelse(design$tf %in% t, "hidden", ifelse(is.na(design$tf), "background", "other"))[cand]
    truth <- design$sign[cand]
    k_top <- sum(class == "hidden")
    for (k in iterations) {
      s <- fit$iterations[[k]]$S[t, cand]
      top <- topk_expected(abs(s), factor(class, levels = c("hidden", "other", "background")), k_top)
      act_cor <- stats::cor(t(fit$iterations[[k]]$E), t(dat$activity))
      rows[[length(rows) + 1L]] <- data.frame(
        condition = cond_id, rho = rho, seed = seed, realised_cor = realised, tf = t, n_iter = k,
        n_candidates = sum(cand), n_hidden = k_top, n_other = sum(class == "other"),
        n_background = sum(class == "background"), top_k = k_top,
        auprc = auprc_ties(abs(s), class == "hidden"),
        topk_hidden = top[["hidden"]], topk_other = top[["other"]], topk_background = top[["background"]],
        sign_accuracy = mean(sign(s[class == "hidden"]) == truth[class == "hidden"]),
        cor_E_own_activity = act_cor[t, t], cor_E_other_activity = act_cor[t, setdiff(tfs, t)],
        stringsAsFactors = FALSE
      )
    }
  }
}
metrics <- do.call(rbind, rows)
write_csv_exact(metrics, file.path(out_dir, paste0(cond_id, ".metrics.csv")))
write_json(list(
  provenance = provenance(),
  condition = cond, lambda = lambda, iterations = iterations, seeds = range(seeds), n_seeds = length(seeds),
  n_genes = n_gene, n_samples = n,
  group_sizes = as.list(table(paste(ifelse(is.na(design$tf), "none", design$tf), design$role))),
  max_abs_error_S1_vs_B0_cor = cor_check
), file.path(out_dir, paste0(cond_id, ".meta.json")))
cat(sprintf("%s: %d seeds, %d rows; max |S1 - B0 %%*%% cor(t(X))| = %.3g\n", cond_id, length(seeds), nrow(metrics), cor_check))
