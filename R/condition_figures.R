# Figures of the third PoC, drawn from the summary files only.
#
#   Rscript R/condition_figures.R config/03_condition.json results/summary/03_condition results/figures
#
#   03_condition_paired_diff  per-seed difference to the random choice of 2 conditions
#   03_condition_sets         the 15 condition sets: population J against the mean result
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(ggplot2))
cfg <- jsonlite::fromJSON(args[1], simplifyVector = FALSE)
sum_dir <- args[2]
fig_dir <- args[3]
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
scenarios <- vapply(cfg$simulation$scenarios, function(s) s$id, character(1))
sc_label <- c(shared = "shared targets (primary)", identical = "identical candidates (negative control)", unstable = "unstable targets (sensitivity)")[scenarios]
K <- cfg$simulation$top_k

INK <- "#191919"; MUTED <- "#666666"; GRID <- "#e6e6e6"; BLUE <- "#257de0"; FAINT <- "#9dc8f7"
theme_poc <- theme_minimal(base_size = 9) + theme(
  text = element_text(colour = INK), axis.text = element_text(colour = MUTED),
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3),
  strip.text = element_text(colour = INK, hjust = 0), plot.title = element_text(face = "bold", size = 10),
  plot.subtitle = element_text(colour = MUTED), plot.background = element_rect(fill = "white", colour = NA)
)
save <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
}
diffs <- utils::read.csv(file.path(sum_dir, "paired_diff.csv"), stringsAsFactors = FALSE)
summ <- utils::read.csv(file.path(sum_dir, "paired_summary.csv"), stringsAsFactors = FALSE)
sets <- utils::read.csv(file.path(sum_dir, "set_table.csv"), stringsAsFactors = FALSE)
n_seeds <- length(unique(diffs$seed))

cmp_label <- c(estimated_J_vs_random_mean = "J from pilots\n- random", true_J_vs_random_mean = "population J\n- random")
prep <- function(d) {
  d <- d[d$metric == "correct" & d$comparison %in% names(cmp_label), ]
  d$x <- factor(cmp_label[d$comparison], levels = cmp_label)
  d$panel <- factor(sc_label[d$scenario], levels = sc_label)
  d
}
d <- prep(diffs); s <- prep(summ)
set.seed(1)
p1 <- ggplot(d, aes(x, diff)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.4) +
  geom_point(position = position_jitter(width = 0.2, height = 0), colour = FAINT, size = 1, alpha = 0.8) +
  geom_errorbar(data = s, aes(y = mean_diff, ymin = ci_low, ymax = ci_high), width = 0.14, colour = INK, linewidth = 0.5) +
  geom_point(data = s, aes(y = mean_diff), colour = BLUE, size = 2.2) +
  facet_wrap(~panel, nrow = 1) +
  labs(
    title = sprintf("Correct TF-target pairs among K = %d: chosen conditions minus 2 conditions added at random", K),
    subtitle = sprintf("Same 90 samples budget; random = mean over the 15 pairs. Light points: %d seeds. Dark point and bar: mean and 95%% t interval.", n_seeds),
    x = "How the 2 added conditions were chosen", y = "Difference in correct pairs"
  ) + theme_poc
save(p1, "03_condition_paired_diff", 8.6, 3.4)

b <- sets[sets$scenario != "identical", ]
b$panel <- factor(sc_label[b$scenario], levels = sc_label)
p2 <- ggplot(b, aes(J_true, mean_correct)) +
  geom_point(position = position_jitter(width = 0.012, height = 0, seed = 1), colour = BLUE, size = 1.8) +
  facet_wrap(~panel, nrow = 1) +
  labs(
    title = "The 15 condition sets: population J against the mean number of correct pairs",
    subtitle = sprintf("One point per pair of added conditions (mean over %d seeds; points jittered horizontally). Intervals and selection counts: set_table.csv.", n_seeds),
    x = "Population J of {base, a, b}: largest absolute mean correlation between two TF activities", y = sprintf("Correct pairs among K = %d", K)
  ) + theme_poc
save(p2, "03_condition_sets", 8.6, 3.6)
