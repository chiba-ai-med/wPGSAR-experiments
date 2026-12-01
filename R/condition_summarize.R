# Evaluation tables of the third PoC.
#
#   Rscript R/condition_summarize.R config/03_condition.json results/raw/03_condition/simulation results/summary/03_condition
#
#   methods_summary.csv  mean and SD over seeds per scenario and method
#   paired_diff.csv      per seed: (test method) - (reference method)
#   paired_summary.csv   distribution of the paired differences; role = primary for
#                        the comparison fixed in config (`evaluation.primary_comparison`)
#   set_table.csv        the 15 condition sets: J, mean result, how often selected
#   selection.csv        how well the selection from the pilots worked
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
source(file.path(root, "R/common.R"))
options(width = 220)
cfg <- read_json(args[1])
raw_dir <- args[2]
out_dir <- args[3]
scenarios <- vapply(cfg$simulation$scenarios, function(s) s$id, character(1))
level <- cfg$decision$confidence_level
prim <- cfg$evaluation$primary_comparison
comparisons <- c(list(prim[c("test", "reference")]), cfg$evaluation$other_comparisons)
METHODS <- names(cfg$evaluation$methods)
COUNTS <- c("correct", "wrong_tf", "background", "stable_correct", "stable_wrong", "unstable_correct", "unstable_wrong")
METRICS <- c("correct", "stable_correct", "unstable_correct")
read_all <- function(ext) do.call(rbind, lapply(scenarios, function(id) {
  utils::read.csv(file.path(raw_dir, paste0(id, ".", ext, ".csv")), stringsAsFactors = FALSE)
}))
methods <- read_all("methods"); sets <- read_all("sets"); seeds <- read_all("seeds")

ms <- do.call(rbind, lapply(split(methods, list(methods$scenario, methods$method), drop = TRUE), function(d) {
  out <- data.frame(scenario = d$scenario[1], method = d$method[1], n_samples = d$n_samples[1], n_seeds = nrow(d), stringsAsFactors = FALSE)
  for (cn in COUNTS) { out[[paste0("mean_", cn)]] <- mean(d[[cn]]); out[[paste0("sd_", cn)]] <- stats::sd(d[[cn]]) }
  out
}))
ms <- ms[order(match(ms$scenario, scenarios), match(ms$method, METHODS)), ]
write_csv_exact(ms, file.path(out_dir, "methods_summary.csv"))

diffs <- do.call(rbind, lapply(comparisons, function(cmp) {
  a <- methods[methods$method == cmp$test, ]; b <- methods[methods$method == cmp$reference, ]
  m <- merge(a, b, by = c("scenario", "seed"), suffixes = c("_test", "_ref"))
  do.call(rbind, lapply(METRICS, function(mt) data.frame(
    m[, c("scenario", "seed")], comparison = paste0(cmp$test, "_vs_", cmp$reference), metric = mt,
    value_ref = m[[paste0(mt, "_ref")]], value_test = m[[paste0(mt, "_test")]],
    diff = m[[paste0(mt, "_test")]] - m[[paste0(mt, "_ref")]], stringsAsFactors = FALSE)))
}))
cmp_names <- vapply(comparisons, function(c) paste0(c$test, "_vs_", c$reference), character(1))
diffs <- diffs[order(match(diffs$comparison, cmp_names), match(diffs$metric, METRICS), match(diffs$scenario, scenarios), diffs$seed), ]
write_csv_exact(diffs, file.path(out_dir, "paired_diff.csv"))

summ <- do.call(rbind, lapply(split(diffs, list(diffs$scenario, diffs$comparison, diffs$metric), drop = TRUE), function(d) {
  m <- nrow(d); s <- stats::sd(d$diff); half <- stats::qt(1 - (1 - level) / 2, m - 1) * s / sqrt(m)
  lo <- mean(d$diff) - half; hi <- mean(d$diff) + half
  data.frame(
    scenario = d$scenario[1], comparison = d$comparison[1], metric = d$metric[1],
    role = if (d$scenario[1] == prim$scenario && d$comparison[1] == cmp_names[1] && d$metric[1] == "correct") "primary" else "context",
    n_seeds = m, mean_ref = mean(d$value_ref), mean_test = mean(d$value_test),
    mean_diff = mean(d$diff), sd_diff = s, ci_low = lo, ci_high = hi,
    median_diff = stats::median(d$diff), min_diff = min(d$diff), max_diff = max(d$diff),
    n_seeds_higher = sum(d$diff > 1e-9), n_seeds_lower = sum(d$diff < -1e-9), n_seeds_equal = sum(abs(d$diff) <= 1e-9),
    call = if (lo > 0) "better" else if (hi < 0) "worse" else "no clear difference", stringsAsFactors = FALSE)
}))
summ <- summ[order(match(summ$comparison, cmp_names), match(summ$metric, METRICS), match(summ$scenario, scenarios)), ]
write_csv_exact(summ, file.path(out_dir, "paired_summary.csv"))

st <- do.call(rbind, lapply(split(sets, list(sets$scenario, sets$set), drop = TRUE), function(d) {
  m <- nrow(d); half <- stats::qt(1 - (1 - level) / 2, m - 1) * stats::sd(d$correct) / sqrt(m)
  data.frame(
    scenario = d$scenario[1], set = d$set[1], added_1 = d$added_1[1], added_2 = d$added_2[1], n_seeds = m,
    J_true = d$J_true[1], mean_J_estimated = mean(d$J_estimated), sd_J_estimated = stats::sd(d$J_estimated),
    mean_correct = mean(d$correct), sd_correct = stats::sd(d$correct), ci_low = mean(d$correct) - half, ci_high = mean(d$correct) + half,
    mean_stable_correct = mean(d$stable_correct), mean_unstable_correct = mean(d$unstable_correct), mean_unstable_wrong = mean(d$unstable_wrong),
    n_selected_by_estimated_J = sum(d$selected_by_estimated_J), selected_by_true_J = d$selected_by_true_J[1], stringsAsFactors = FALSE)
}))
st <- st[order(match(st$scenario, scenarios), st$J_true, st$set), ]
write_csv_exact(st, file.path(out_dir, "set_table.csv"))

mean_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)
sel <- do.call(rbind, lapply(scenarios, function(id) {
  d <- seeds[seeds$scenario == id, ]; s <- sets[sets$scenario == id, ]
  data.frame(
    scenario = id, n_seeds = nrow(d),
    n_seeds_same_choice = sum(d$same_choice),
    J_true_min = d$J_true_min[1], mean_J_true_of_estimated_choice = mean(d$J_true_of_estimated_choice),
    mean_J_true_of_random_choice = mean(s$J_true[s$seed == s$seed[1]]),
    mean_rank_of_estimated_choice = mean(d$rank_correct_of_estimated_choice), rank_expected_at_random = (length(unique(s$set)) + 1) / 2,
    mean_spearman_Jtrue_correct = mean_na(d$spearman_Jtrue_correct), mean_spearman_Jest_correct = mean_na(d$spearman_Jest_correct),
    mean_spearman_Jest_Jtrue = mean_na(d$spearman_Jest_Jtrue),
    mean_best_of_15 = mean(d$best_of_15), mean_worst_of_15 = mean(d$worst_of_15),
    mean_pilot_base_R12 = mean(d$pilot_base_R12), mean_pilot_base_R13 = mean(d$pilot_base_R13), mean_pilot_base_R23 = mean(d$pilot_base_R23),
    mean_unstable_among_k = mean(d$n_unstable_among_k), mean_hidden_among_k = mean(d$n_hidden_among_k),
    mean_background_among_k = mean(d$n_background_among_k), stringsAsFactors = FALSE)
}))
write_csv_exact(sel, file.path(out_dir, "selection.csv"))

print(summ[summ$metric == "correct", c("scenario", "comparison", "role", "mean_ref", "mean_test", "mean_diff", "ci_low", "ci_high", "n_seeds_higher", "n_seeds_lower", "call")],
      row.names = FALSE, digits = 3)
print(st[, c("scenario", "set", "J_true", "mean_J_estimated", "mean_correct", "n_selected_by_estimated_J")], row.names = FALSE, digits = 3)
print(sel, row.names = FALSE, digits = 3)
