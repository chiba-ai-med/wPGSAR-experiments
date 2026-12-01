# Figures of the second PoC, drawn from the summary files only.
#
#   Rscript R/assign_figures.R config/02_assign.json results/summary/02_assign results/figures
#
#   02_assign_paired_diff       per-seed difference in correct pairs, two-stage - correlation only
#   02_assign_topk_composition  what the K reported pairs are, by method and condition
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(ggplot2))
cfg <- jsonlite::fromJSON(args[1], simplifyVector = FALSE)
sum_dir <- args[2]
fig_dir <- args[3]
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
conds <- vapply(cfg$simulation$conditions, function(c) c$id, character(1))
cond_label <- vapply(cfg$simulation$conditions, function(c) sprintf("%s\n(%.1f, %.1f, %.1f)", c$id, c$rho12, c$rho13, c$rho23), character(1))
k_primary <- cfg$evaluation$reported_pairs$primary
primary_name <- paste0(cfg$evaluation$primary_comparison$test, "_vs_", cfg$evaluation$primary_comparison$reference)

INK <- "#191919"; MUTED <- "#666666"; GRID <- "#e6e6e6"; BLUE <- "#257de0"; FAINT <- "#9dc8f7"; ORANGE <- "#f47230"; GREY <- "#c8c8c8"
theme_poc <- theme_minimal(base_size = 9) + theme(
  text = element_text(colour = INK), axis.text = element_text(colour = MUTED),
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3),
  strip.text = element_text(colour = INK, hjust = 0), plot.title = element_text(face = "bold", size = 10),
  plot.subtitle = element_text(colour = MUTED), legend.position = "top", legend.justification = "left",
  plot.background = element_rect(fill = "white", colour = NA)
)
save <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
}

diffs <- utils::read.csv(file.path(sum_dir, "paired_diff.csv"), stringsAsFactors = FALSE)
summ <- utils::read.csv(file.path(sum_dir, "paired_summary.csv"), stringsAsFactors = FALSE)
by_method <- utils::read.csv(file.path(sum_dir, "counts_by_method.csv"), stringsAsFactors = FALSE)
n_seeds <- length(unique(diffs$seed))

# Paired differences of the number of correct pairs.
prep <- function(d) {
  d <- d[d$comparison == primary_name & d$metric == "correct", ]
  d$x <- factor(cond_label[match(d$condition, conds)], levels = cond_label)
  d$panel <- factor(sprintf("K = %d%s", d$k, ifelse(d$k == k_primary, " (primary)", " (trend only)")),
                    levels = sprintf("K = %d%s", sort(unique(d$k)), ifelse(sort(unique(d$k)) == k_primary, " (primary)", " (trend only)")))
  d
}
d <- prep(diffs); s <- prep(summ)
set.seed(1)
p1 <- ggplot(d, aes(x, diff)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.4) +
  geom_point(position = position_jitter(width = 0.2, height = 0.08), colour = FAINT, size = 1, alpha = 0.8) +
  geom_errorbar(data = s, aes(y = mean_diff, ymin = ci_low, ymax = ci_high), width = 0.14, colour = INK, linewidth = 0.5) +
  geom_point(data = s, aes(y = mean_diff), colour = BLUE, size = 2.2) +
  facet_wrap(~panel, nrow = 1) +
  labs(
    title = "Correct TF-target pairs among K reported: two-stage minus correlation only, paired within seed",
    subtitle = sprintf("Same K genes for both methods; only the assigned TF differs. Light points: %d seeds (jittered). Dark point and bar: mean and 95%% t interval.", n_seeds),
    x = "Condition (population correlations rho12, rho13, rho23 of the TF activities)", y = "Difference in correct pairs"
  ) + theme_poc
save(p1, "02_assign_paired_diff", 8.6, 3.4)

# Composition of the K = primary reported pairs.
b <- by_method[by_method$k == k_primary, ]
long <- do.call(rbind, lapply(c("correct", "wrong_tf", "background"), function(cat) {
  data.frame(b[, c("condition", "method")], category = cat, value = b[[paste0("mean_", cat)]], stringsAsFactors = FALSE)
}))
cat_label <- c(correct = "hidden target, correct TF", wrong_tf = "hidden target, wrong TF", background = "background gene")
long$category <- factor(cat_label[long$category], levels = rev(cat_label))
long$method <- factor(c(correlation = "Correlation\nonly", regression = "Regression\nonly", two_stage = "Two-stage")[long$method],
                      levels = c("Correlation\nonly", "Regression\nonly", "Two-stage"))
long$panel <- factor(gsub("\n", " ", cond_label[match(long$condition, conds)]), levels = gsub("\n", " ", cond_label))
p2 <- ggplot(long, aes(method, value, fill = category)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.6) +
  geom_text(aes(label = sprintf("%.1f", value)), position = position_stack(vjust = 0.5), size = 2.6, colour = INK) +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_manual(values = stats::setNames(c(GREY, ORANGE, FAINT), rev(cat_label)), breaks = unname(cat_label), name = NULL) +
  scale_y_continuous(breaks = seq(0, k_primary, 10), expand = expansion(mult = c(0, 0.02))) +
  labs(
    title = sprintf("What the K = %d reported pairs are (mean over %d seeds)", k_primary, n_seeds),
    subtitle = "Correlation only and two-stage report the same genes, so their background counts are equal by construction.",
    x = NULL, y = "Pairs"
  ) + theme_poc
save(p2, "02_assign_topk_composition", 8.6, 3.8)
