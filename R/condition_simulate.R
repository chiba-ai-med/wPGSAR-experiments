# Simulation of the third PoC for one scenario, all seeds.
#
#   Rscript R/condition_simulate.R config/03_condition.json results/raw/03_condition/simulation shared
#
# Per seed: evaluation data of the base condition and of the 6 candidate
# conditions, and an independent pilot of each of the 7 conditions. The K
# candidate genes are fixed from the base evaluation data. Every pair of
# added conditions (15) is evaluated on the evaluation data; the pair is
# chosen from the pilots (estimated J) or from the population correlations
# (true J) without looking at any evaluation result.
#
#   <scenario>.sets.csv     seed x 15 pairs: J (population, pilot), counts
#   <scenario>.methods.csv  seed x method: counts, chosen pair
#   <scenario>.seeds.csv    seed: diagnostics of the selection
#   <scenario>.meta.json    provenance, consistency checks
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
for (f in c("common.R", "wpgsa2.R", "tf_assign.R", "assign_generate.R", "condition_generate.R", "condition_select.R")) {
  source(file.path(root, "R", f))
}
cfg <- read_json(args[1])
out_dir <- args[2]
scenario_id <- args[3]
sim <- cfg$simulation
sc <- Filter(function(s) identical(s$id, scenario_id), sim$scenarios)[[1]]
tie_tol <- cfg$method$tie_tolerance
K <- sim$top_k
n <- sim$n_samples_per_condition
n_pilot <- sim$pilot$n_samples_per_condition
seeds <- seq(sim$seeds$first, sim$seeds$last)
n_cand <- length(sc$candidates)
stopifnot(n_cand == 6, sim$n_tf == 3)

design <- tf_design(sim$n_tf, sim$n_known_per_tf, sim$n_hidden_per_tf, sim$n_background, sim$repressed_fraction)
A0 <- known_network(design, sim$known_weight)
A0 <- A0[, colSums(abs(A0)) > 0]                     # the network lists the known targets only
unstable_all <- unstable_targets(design, sc$unstable_per_tf)
R_base <- correlation_matrix(sim$base$rho12, sim$base$rho13, sim$base$rho23)
R_cand <- lapply(sc$candidates, function(c) correlation_matrix(c$rho12, c$rho13, c$rho23))
ids <- vapply(sc$candidates, `[[`, "", "id")
pairs <- utils::combn(n_cand, sim$n_added_conditions)
set_name <- apply(pairs, 2, function(ix) paste(ids[ix], collapse = "+"))
# Population J of every set: structure only, no data.
J_true <- apply(pairs, 2, function(ix) condition_J(c(list(R_base), R_cand[ix])))
best_true <- select_min_J(J_true, tie_tol)
data_seed <- function(seed, d) 1000000 + 100 * seed + d
COUNTS <- c("correct", "wrong_tf", "background", "stable_correct", "stable_wrong", "unstable_correct", "unstable_wrong")
spearman <- function(a, b) if (stats::sd(a) == 0 || stats::sd(b) == 0) NA_real_ else stats::cor(a, b, method = "spearman")

sets <- list(); methods <- list(); per_seed <- list()
consistency <- c(sum_to_k = 0, background_equal = 0, selection_ties = 0)
for (seed in seeds) {
  gen <- function(d, R, m, active = rep(1, nrow(design))) simulate_condition(data_seed(seed, d), design, R, m, sim$effect_size, sim$noise_sd, active)$X
  active <- lapply(seq_len(n_cand), function(j) draw_active(2000000 + 100 * seed + j, unstable_all, sc$candidates[[j]]$p_loss))
  # Evaluation data (assignment) and independent pilots (selection of conditions).
  fit_base <- tf_assign(A0, gen(0, R_base, n))
  fit_cand <- lapply(seq_len(n_cand), function(j) tf_assign(A0, gen(1 + j, R_cand[[j]], n, active[[j]])))
  R_pilot_base <- tf_assign(A0, gen(1, R_base, n_pilot))$RE
  R_pilot_cand <- lapply(seq_len(n_cand), function(j) tf_assign(A0, gen(7 + j, R_cand[[j]], n_pilot, active[[j]]))$RE)

  # The K candidate genes: base condition only, fixed for every condition set.
  score <- argmax_abs(fit_base$C, tie_tol)$score
  w <- topk_weights(score, K)
  consistency["selection_ties"] <- max(consistency["selection_ties"], sum(w > 0 & w < 1))
  genes <- fit_base$candidates[w == 1]
  stopifnot(length(genes) == K)
  # Labels enter only here, for scoring.
  row <- match(genes, design$gene)
  truth <- match(design$tf[row], fit_base$tfs)
  unstable <- unstable_all[row]

  base_counts <- score_fixed(shared_assign(list(fit_base), tie_tol, genes)$tied, truth, unstable)
  set_counts <- t(apply(pairs, 2, function(ix) score_fixed(shared_assign(c(list(fit_base), fit_cand[ix]), tie_tol, genes)$tied, truth, unstable)))
  J_est <- apply(pairs, 2, function(ix) condition_J(c(list(R_pilot_base), R_pilot_cand[ix])))
  best_est <- select_min_J(J_est, tie_tol)

  consistency["sum_to_k"] <- max(consistency["sum_to_k"], abs(rowSums(set_counts[, 1:3]) - K), abs(sum(base_counts[1:3]) - K))
  consistency["background_equal"] <- max(consistency["background_equal"], abs(set_counts[, "background"] - base_counts[["background"]]))

  sets[[length(sets) + 1L]] <- data.frame(
    scenario = scenario_id, seed = seed, set = set_name, added_1 = ids[pairs[1, ]], added_2 = ids[pairs[2, ]],
    J_true = J_true, J_estimated = J_est, selected_by_estimated_J = seq_along(J_est) %in% best_est,
    selected_by_true_J = seq_along(J_est) %in% best_true, set_counts, row.names = NULL, stringsAsFactors = FALSE
  )
  avg <- function(ix) colMeans(set_counts[ix, , drop = FALSE])
  m <- rbind(base_only = base_counts, random_mean = avg(seq_len(ncol(pairs))), estimated_J = avg(best_est), true_J = avg(best_true))
  methods[[length(methods) + 1L]] <- data.frame(
    scenario = scenario_id, seed = seed, method = rownames(m),
    n_samples = c(n, rep(n * (1 + sim$n_added_conditions), 3)),
    n_sets_averaged = c(0L, ncol(pairs), length(best_est), length(best_true)),
    chosen_set = c("", "all", paste(set_name[best_est], collapse = "|"), if (length(best_true) == ncol(pairs)) "all tied" else paste(set_name[best_true], collapse = "|")),
    m[, COUNTS], row.names = NULL, stringsAsFactors = FALSE
  )
  per_seed[[length(per_seed) + 1L]] <- data.frame(
    scenario = scenario_id, seed = seed, n_unstable_among_k = sum(unstable),
    n_hidden_among_k = sum(!is.na(truth)), n_background_among_k = sum(is.na(truth)),
    J_true_of_estimated_choice = mean(J_true[best_est]), J_true_min = min(J_true), J_estimated_min = min(J_est),
    same_choice = identical(best_est, best_true),
    rank_correct_of_estimated_choice = mean(rank(-set_counts[, "correct"])[best_est]),
    spearman_Jtrue_correct = spearman(J_true, set_counts[, "correct"]),
    spearman_Jest_correct = spearman(J_est, set_counts[, "correct"]),
    spearman_Jest_Jtrue = spearman(J_est, J_true),
    pilot_base_R12 = R_pilot_base[1, 2], pilot_base_R13 = R_pilot_base[1, 3], pilot_base_R23 = R_pilot_base[2, 3],
    best_of_15 = max(set_counts[, "correct"]), worst_of_15 = min(set_counts[, "correct"]),
    stringsAsFactors = FALSE
  )
}
if (any(consistency > 1e-9)) {
  print(consistency)
  stop("inconsistent counts or ties in the selection of the K candidate genes")
}
sets <- do.call(rbind, sets); methods <- do.call(rbind, methods); per_seed <- do.call(rbind, per_seed)
write_csv_exact(sets, file.path(out_dir, paste0(scenario_id, ".sets.csv")))
write_csv_exact(methods, file.path(out_dir, paste0(scenario_id, ".methods.csv")))
write_csv_exact(per_seed, file.path(out_dir, paste0(scenario_id, ".seeds.csv")))
write_json(list(
  provenance = provenance(), scenario = sc[c("id", "role", "unstable_per_tf")],
  seeds = range(seeds), n_seeds = length(seeds), k = K,
  n_genes = nrow(design), n_candidate_genes = sum(design$role != "known"),
  evaluation_samples = list(base_only = n, with_added_conditions = n * (1 + sim$n_added_conditions)),
  pilot_samples = list(per_condition = n_pilot, conditions = 1 + n_cand, total = n_pilot * (1 + n_cand)),
  population_J = as.list(stats::setNames(J_true, set_name)),
  sets_with_smallest_population_J = set_name[best_true],
  consistency_max_abs = as.list(consistency)
), file.path(out_dir, paste0(scenario_id, ".meta.json")))
mm <- stats::aggregate(correct ~ method, methods, mean)
cat(sprintf("%s: %d seeds; correct pairs among %d: %s\n", scenario_id, length(seeds), K, paste(sprintf("%s %.2f", mm$method, mm$correct), collapse = ", ")))
