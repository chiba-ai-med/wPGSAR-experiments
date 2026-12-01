# Evaluation tables of the simulation.
#
#   Rscript R/summarize.R config/01_poc.json results/raw/01_poc/simulation results/summary/01_poc
#
#   metrics_by_seed.csv  metrics averaged over the TFs within a seed
#   by_iteration.csv     mean and SD over seeds per condition, n_iter and metric
#   paired_diff.csv      per seed: (n_iter = k) - (n_iter = 1), k = 2, 3, 5
#   paired_summary.csv   distribution of the paired differences per condition;
#                        role = primary for 3 vs 1, trend for 2 and 5
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
source(file.path(root, "R/common.R"))

options(width = 200)
cfg <- read_json(args[1])
raw_dir <- args[2]
out_dir <- args[3]
conds <- vapply(cfg$simulation$conditions, function(c) c$id, character(1))
ref <- cfg$wpgsa2$primary_comparison$reference
primary <- cfg$wpgsa2$primary_comparison$test
level <- cfg$decision$confidence_level
METRICS <- c("auprc", "topk_hidden", "topk_other", "topk_background", "sign_accuracy",
             "cor_E_own_activity", "cor_E_other_activity")
HIGHER_BETTER <- c(auprc = TRUE, topk_hidden = TRUE, topk_other = FALSE, topk_background = FALSE,
                   sign_accuracy = TRUE, cor_E_own_activity = NA, cor_E_other_activity = NA)

raw <- do.call(rbind, lapply(conds, function(id) {
  utils::read.csv(file.path(raw_dir, paste0(id, ".metrics.csv")), stringsAsFactors = FALSE)
}))
# Average over the TFs within a seed first.
by_seed <- stats::aggregate(raw[, c("realised_cor", "top_k", METRICS)],
                            raw[, c("condition", "rho", "seed", "n_iter")], mean)
by_seed <- by_seed[order(by_seed$rho, by_seed$seed, by_seed$n_iter), ]
write_csv_exact(by_seed, file.path(out_dir, "metrics_by_seed.csv"))

long <- do.call(rbind, lapply(METRICS, function(m) {
  data.frame(by_seed[, c("condition", "rho", "seed", "n_iter")], metric = m, value = by_seed[[m]], stringsAsFactors = FALSE)
}))
by_iter <- do.call(rbind, lapply(split(long, list(long$condition, long$n_iter, long$metric), drop = TRUE), function(d) {
  data.frame(condition = d$condition[1], rho = d$rho[1], n_iter = d$n_iter[1], metric = d$metric[1],
             n_seeds = nrow(d), mean = mean(d$value), sd = stats::sd(d$value),
             median = stats::median(d$value), min = min(d$value), max = max(d$value), stringsAsFactors = FALSE)
}))
by_iter <- by_iter[order(match(by_iter$metric, METRICS), by_iter$rho, by_iter$n_iter), ]
write_csv_exact(by_iter, file.path(out_dir, "by_iteration.csv"))

base <- long[long$n_iter == ref, c("condition", "seed", "metric", "value")]
names(base)[4] <- "value_ref"
diffs <- merge(long[long$n_iter != ref, ], base, by = c("condition", "seed", "metric"))
diffs$diff <- diffs$value - diffs$value_ref
diffs$comparison <- sprintf("%d_vs_%d", diffs$n_iter, ref)
diffs$role <- ifelse(diffs$n_iter == primary, "primary", "trend")
diffs <- diffs[order(match(diffs$metric, METRICS), diffs$rho, diffs$n_iter, diffs$seed),
               c("condition", "rho", "seed", "metric", "comparison", "role", "n_iter", "value_ref", "value", "diff")]
write_csv_exact(diffs, file.path(out_dir, "paired_diff.csv"))

summ <- do.call(rbind, lapply(split(diffs, list(diffs$condition, diffs$n_iter, diffs$metric), drop = TRUE), function(d) {
  m <- nrow(d); s <- stats::sd(d$diff); half <- stats::qt(1 - (1 - level) / 2, m - 1) * s / sqrt(m)
  lo <- mean(d$diff) - half; hi <- mean(d$diff) + half
  hb <- HIGHER_BETTER[[d$metric[1]]]
  call <- if (is.na(hb)) "not scored" else if (lo > 0) (if (hb) "better" else "worse") else
    if (hi < 0) (if (hb) "worse" else "better") else "no clear difference"
  data.frame(
    condition = d$condition[1], rho = d$rho[1], metric = d$metric[1], comparison = d$comparison[1], role = d$role[1],
    n_seeds = m, mean_ref = mean(d$value_ref), mean_test = mean(d$value),
    mean_diff = mean(d$diff), sd_diff = s, ci_low = lo, ci_high = hi,
    median_diff = stats::median(d$diff), min_diff = min(d$diff), max_diff = max(d$diff),
    n_seeds_higher = sum(d$diff > 0), n_seeds_lower = sum(d$diff < 0), n_seeds_equal = sum(d$diff == 0),
    higher_is_better = hb, call = call, stringsAsFactors = FALSE
  )
}))
summ <- summ[order(match(summ$metric, METRICS), summ$rho, summ$comparison), ]
write_csv_exact(summ, file.path(out_dir, "paired_summary.csv"))
print(summ[summ$role == "primary", c("metric", "rho", "mean_ref", "mean_test", "mean_diff", "ci_low", "ci_high", "call")],
      row.names = FALSE, digits = 3)
