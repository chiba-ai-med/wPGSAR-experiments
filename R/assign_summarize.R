# Evaluation tables of the second PoC.
#
#   Rscript R/assign_summarize.R config/02_assign.json results/raw/02_assign/simulation results/summary/02_assign
#
#   counts_by_method.csv  mean and SD over seeds of the three categories per condition, K and method
#   paired_diff.csv       per seed: (test method) - (reference method) for each category
#   paired_summary.csv    distribution of the paired differences; role = primary for
#                         the comparison fixed in config (`evaluation.primary_comparison`)
#   repair_summary.csv    on the genes selected by correlation: assignments fixed and broken by the regression
#   conditioning.csv      condition number of RE, estimated and latent activity correlations
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
source(file.path(root, "R/common.R"))
options(width = 220)
cfg <- read_json(args[1])
raw_dir <- args[2]
out_dir <- args[3]
conds <- vapply(cfg$simulation$conditions, function(c) c$id, character(1))
level <- cfg$decision$confidence_level
prim <- cfg$evaluation$primary_comparison
comparisons <- c(list(prim[c("test", "reference")]), cfg$evaluation$other_comparisons)
CATEGORIES <- c("correct", "wrong_tf", "background")
HIGHER_BETTER <- c(correct = TRUE, wrong_tf = FALSE, background = FALSE)
read_all <- function(ext) do.call(rbind, lapply(conds, function(id) {
  utils::read.csv(file.path(raw_dir, paste0(id, ".", ext, ".csv")), stringsAsFactors = FALSE)
}))
counts <- read_all("counts"); repair <- read_all("repair"); seeds <- read_all("seeds")
ord <- function(d) d[order(match(d$condition, conds), d$k), ]

by_method <- do.call(rbind, lapply(split(counts, list(counts$condition, counts$k, counts$method), drop = TRUE), function(d) {
  data.frame(condition = d$condition[1], k = d$k[1], method = d$method[1], n_seeds = nrow(d),
             mean_correct = mean(d$correct), sd_correct = stats::sd(d$correct),
             mean_wrong_tf = mean(d$wrong_tf), sd_wrong_tf = stats::sd(d$wrong_tf),
             mean_background = mean(d$background), sd_background = stats::sd(d$background), stringsAsFactors = FALSE)
}))
by_method <- by_method[order(match(by_method$condition, conds), by_method$k, by_method$method), ]
write_csv_exact(by_method, file.path(out_dir, "counts_by_method.csv"))

diffs <- do.call(rbind, lapply(comparisons, function(cmp) {
  a <- counts[counts$method == cmp$test, ]; b <- counts[counts$method == cmp$reference, ]
  m <- merge(a, b, by = c("condition", "seed", "k"), suffixes = c("_test", "_ref"))
  do.call(rbind, lapply(CATEGORIES, function(cat) data.frame(
    m[, c("condition", "seed", "k")], comparison = paste0(cmp$test, "_vs_", cmp$reference), metric = cat,
    value_ref = m[[paste0(cat, "_ref")]], value_test = m[[paste0(cat, "_test")]],
    diff = m[[paste0(cat, "_test")]] - m[[paste0(cat, "_ref")]], stringsAsFactors = FALSE)))
}))
diffs <- diffs[order(diffs$comparison, match(diffs$metric, CATEGORIES), match(diffs$condition, conds), diffs$k, diffs$seed), ]
write_csv_exact(diffs, file.path(out_dir, "paired_diff.csv"))

primary_name <- paste0(prim$test, "_vs_", prim$reference)
summ <- do.call(rbind, lapply(split(diffs, list(diffs$condition, diffs$k, diffs$comparison, diffs$metric), drop = TRUE), function(d) {
  m <- nrow(d); s <- stats::sd(d$diff); half <- stats::qt(1 - (1 - level) / 2, m - 1) * s / sqrt(m)
  lo <- mean(d$diff) - half; hi <- mean(d$diff) + half
  hb <- HIGHER_BETTER[[d$metric[1]]]
  call <- if (lo > 0) (if (hb) "better" else "worse") else if (hi < 0) (if (hb) "worse" else "better") else "no clear difference"
  data.frame(
    condition = d$condition[1], k = d$k[1], comparison = d$comparison[1], metric = d$metric[1],
    role = if (d$condition[1] == prim$condition && d$k[1] == prim$k && d$comparison[1] == primary_name && d$metric[1] == "correct") "primary" else "context",
    n_seeds = m, mean_ref = mean(d$value_ref), mean_test = mean(d$value_test),
    mean_diff = mean(d$diff), sd_diff = s, ci_low = lo, ci_high = hi,
    median_diff = stats::median(d$diff), min_diff = min(d$diff), max_diff = max(d$diff),
    n_seeds_higher = sum(d$diff > 0), n_seeds_lower = sum(d$diff < 0), n_seeds_equal = sum(d$diff == 0),
    higher_is_better = hb, call = call, stringsAsFactors = FALSE)
}))
summ <- summ[order(summ$comparison != primary_name, summ$comparison, match(summ$metric, CATEGORIES), match(summ$condition, conds), summ$k), ]
write_csv_exact(summ, file.path(out_dir, "paired_summary.csv"))

rep_summ <- do.call(rbind, lapply(split(repair, list(repair$condition, repair$k), drop = TRUE), function(d) {
  data.frame(
    condition = d$condition[1], k = d$k[1], n_seeds = nrow(d),
    mean_fixed = mean(d$fixed), mean_broken = mean(d$broken), mean_net = mean(d$fixed - d$broken),
    total_fixed = sum(d$fixed), total_broken = sum(d$broken),
    mean_both_correct = mean(d$both_correct), mean_both_wrong = mean(d$both_wrong),
    mean_reassigned_hidden = mean(d$reassigned_hidden), mean_reassigned_background = mean(d$reassigned_background),
    n_seeds_net_positive = sum(d$fixed > d$broken), n_seeds_net_negative = sum(d$fixed < d$broken),
    n_seeds_net_zero = sum(d$fixed == d$broken), n_seeds_no_change = sum(d$fixed == 0 & d$broken == 0),
    stringsAsFactors = FALSE)
}))
write_csv_exact(ord(rep_summ), file.path(out_dir, "repair_summary.csv"))

conditioning <- do.call(rbind, lapply(split(seeds, seeds$condition), function(d) {
  data.frame(
    condition = d$condition[1], n_seeds = nrow(d),
    mean_condition_number = mean(d$condition_number), median_condition_number = stats::median(d$condition_number),
    min_condition_number = min(d$condition_number), max_condition_number = max(d$condition_number),
    mean_RE12 = mean(d$RE12), mean_RE13 = mean(d$RE13), mean_RE23 = mean(d$RE23),
    mean_latent12 = mean(d$latent12), mean_latent13 = mean(d$latent13), mean_latent23 = mean(d$latent23),
    mean_cor_E_activity = mean(as.matrix(d[, grepl("^cor_E_activity", names(d))])),
    n_seeds_with_ties = sum(rowSums(d[, grepl("ties", names(d))]) > 0), stringsAsFactors = FALSE)
}))
conditioning <- conditioning[match(conds, conditioning$condition), ]
write_csv_exact(conditioning, file.path(out_dir, "conditioning.csv"))

print(summ[summ$metric == "correct", c("condition", "k", "comparison", "role", "mean_ref", "mean_test", "mean_diff", "ci_low", "ci_high", "call")],
      row.names = FALSE, digits = 3)
print(ord(rep_summ)[, 1:8], row.names = FALSE, digits = 3)
