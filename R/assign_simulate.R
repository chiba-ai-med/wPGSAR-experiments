# Simulation of the second PoC for one condition (one population correlation
# matrix of the three TF activities), all seeds.
#
#   Rscript R/assign_simulate.R config/02_assign.json results/raw/02_assign/simulation asymmetric
#
# Every seed generates one data set and one known / hidden mask. tf_assign()
# is run once on it (it receives the known network and the expression only,
# never the latent activities or the labels) and the three methods are scored
# on the same C and B, hence on the same expression, mask and candidates.
#
#   <condition>.counts.csv  seed x K x method: correct, wrong_tf, background
#   <condition>.repair.csv  seed x K: what the regression did to the
#                           assignments of the genes selected by correlation
#   <condition>.seeds.csv   seed: conditioning of RE and activity recovery
#   <condition>.meta.json   provenance and internal consistency
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
for (f in c("common.R", "wpgsa2.R", "tf_assign.R", "assign_generate.R", "assign_evaluate.R")) {
  source(file.path(root, "R", f))
}
cfg <- read_json(args[1])
out_dir <- args[2]
cond_id <- args[3]
sim <- cfg$simulation
cond <- Filter(function(c) identical(c$id, cond_id), sim$conditions)[[1]]
R <- correlation_matrix(cond$rho12, cond$rho13, cond$rho23)
stopifnot(sim$n_tf == 3, min(eigen(R, symmetric = TRUE, only.values = TRUE)$values) > 0)
ks <- sort(c(unlist(cfg$evaluation$reported_pairs$trend_only), cfg$evaluation$reported_pairs$primary))
tie_tol <- cfg$method$tie_tolerance
seeds <- seq(sim$seeds$first, sim$seeds$last)

design <- tf_design(sim$n_tf, sim$n_known_per_tf, sim$n_hidden_per_tf, sim$n_background, sim$repressed_fraction)
A0 <- known_network(design, sim$known_weight)
A0 <- A0[, colSums(abs(A0)) > 0]          # the network lists the known targets only
expected_candidates <- sort(design$gene[design$role != "known"], method = "radix")
pairs <- list(c(1, 2), c(1, 3), c(2, 3))

counts <- list(); repair <- list(); per_seed <- list()
consistency <- c(sum_to_k = 0, repair_vs_metric = 0, background_equal = 0)
for (seed in seeds) {
  dat <- simulate_tf_expression(seed, design, R, sim$n_samples, sim$effect_size, sim$noise_sd)
  fit <- tf_assign(A0, dat$X)
  stopifnot(identical(fit$candidates, expected_candidates), length(unlist(fit$dropped)) == 0L)
  # Labels enter only here, for scoring.
  truth <- match(design$tf, fit$tfs)[match(fit$candidates, design$gene)]
  ties <- c(0, 0, 0, 0)
  for (k in ks) {
    ev <- evaluate_assignment(fit, truth, k, tie_tol)
    consistency <- pmax(consistency, ev$consistency)
    ties <- pmax(ties, c(ev$assignment_ties, ev$selection_ties))
    counts[[length(counts) + 1L]] <- data.frame(
      condition = cond_id, seed = seed, k = k, method = rownames(ev$counts), ev$counts,
      row.names = NULL, stringsAsFactors = FALSE
    )
    repair[[length(repair) + 1L]] <- data.frame(condition = cond_id, seed = seed, k = k, t(ev$repair), stringsAsFactors = FALSE)
  }
  latent <- stats::cor(t(dat$activity))
  own <- diag(stats::cor(t(fit$E), t(dat$activity)))
  per_seed[[length(per_seed) + 1L]] <- data.frame(
    condition = cond_id, seed = seed, condition_number = fit$condition_number,
    RE12 = fit$RE[1, 2], RE13 = fit$RE[1, 3], RE23 = fit$RE[2, 3],
    latent12 = latent[1, 2], latent13 = latent[1, 3], latent23 = latent[2, 3],
    cor_E_activity_TF1 = own[1], cor_E_activity_TF2 = own[2], cor_E_activity_TF3 = own[3],
    assignment_ties_C = ties[1], assignment_ties_B = ties[2], selection_ties_C = ties[3], selection_ties_B = ties[4],
    row.names = NULL, stringsAsFactors = FALSE
  )
}
counts <- do.call(rbind, counts); repair <- do.call(rbind, repair); per_seed <- do.call(rbind, per_seed)

# Tests of the bookkeeping: the three categories sum to K, fixed - broken is
# the difference of the primary metric, and correlation-only and two-stage
# select the same number of background genes, in every seed and K.
if (any(consistency > 1e-9)) {
  print(consistency)
  stop("inconsistent counts")
}
write_csv_exact(counts, file.path(out_dir, paste0(cond_id, ".counts.csv")))
write_csv_exact(repair, file.path(out_dir, paste0(cond_id, ".repair.csv")))
write_csv_exact(per_seed, file.path(out_dir, paste0(cond_id, ".seeds.csv")))
write_json(list(
  provenance = provenance(), condition = cond,
  population_correlation = lapply(split(R, row(R)), as.numeric),
  population_condition_number = kappa(R, exact = TRUE),
  seeds = range(seeds), n_seeds = length(seeds), k = ks,
  n_genes = nrow(design), n_samples = sim$n_samples, n_candidates = length(expected_candidates),
  n_hidden = sum(design$role == "hidden"), n_background = sum(design$role == "background"),
  consistency_max_abs = as.list(consistency),
  n_seeds_with_ties = sum(rowSums(per_seed[, grepl("ties", names(per_seed))]) > 0)
), file.path(out_dir, paste0(cond_id, ".meta.json")))
cat(sprintf("%s: %d seeds; consistency %s; condition number of RE %.3g (%.3g to %.3g)\n", cond_id, length(seeds),
            paste(sprintf("%s = %.2g", names(consistency), consistency), collapse = ", "),
            mean(per_seed$condition_number), min(per_seed$condition_number), max(per_seed$condition_number)))
