# Figures of the PoC, drawn from the summary files only.
#
#   Rscript R/figures.R results/summary/01_poc results/figures
#
#   01_poc_paired_diff   per-seed difference (3 updates - 1 update) by condition
#   01_poc_by_iteration  metric against the number of updates by condition
args <- commandArgs(trailingOnly = TRUE)
suppressPackageStartupMessages(library(ggplot2))
sum_dir <- args[1]
fig_dir <- args[2]
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

INK <- "#191919"; MUTED <- "#666666"; GRID <- "#e6e6e6"; BLUE <- "#257de0"; FAINT <- "#9dc8f7"
LABELS <- c(
  auprc = "AUPRC of hidden targets\n(higher is better)",
  topk_other = "Other-TF targets in top K\n(lower is better)",
  sign_accuracy = "Sign accuracy of hidden targets\n(higher is better)"
)
theme_poc <- theme_minimal(base_size = 9) + theme(
  text = element_text(colour = INK), axis.text = element_text(colour = MUTED),
  panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
  panel.grid.major.y = element_line(colour = GRID, linewidth = 0.3),
  strip.text = element_text(colour = INK, hjust = 0), plot.title = element_text(face = "bold", size = 10),
  plot.subtitle = element_text(colour = MUTED), plot.caption = element_text(colour = MUTED, hjust = 0),
  plot.background = element_rect(fill = "white", colour = NA)
)
save <- function(p, name, w, h) {
  ggsave(file.path(fig_dir, paste0(name, ".pdf")), p, width = w, height = h)
  ggsave(file.path(fig_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 200)
}
rho_label <- function(rho) factor(sprintf("rho = %.1f", rho), levels = sprintf("rho = %.1f", sort(unique(rho))))

diffs <- utils::read.csv(file.path(sum_dir, "paired_diff.csv"), stringsAsFactors = FALSE)
summ <- utils::read.csv(file.path(sum_dir, "paired_summary.csv"), stringsAsFactors = FALSE)
by_seed <- utils::read.csv(file.path(sum_dir, "metrics_by_seed.csv"), stringsAsFactors = FALSE)
by_iter <- utils::read.csv(file.path(sum_dir, "by_iteration.csv"), stringsAsFactors = FALSE)
n_seeds <- length(unique(by_seed$seed))

# Paired differences of the primary comparison.
d <- diffs[diffs$role == "primary" & diffs$metric %in% names(LABELS), ]
s <- summ[summ$role == "primary" & summ$metric %in% names(LABELS), ]
d$panel <- factor(LABELS[d$metric], levels = LABELS); s$panel <- factor(LABELS[s$metric], levels = LABELS)
d$x <- rho_label(d$rho); s$x <- rho_label(s$rho)
set.seed(1)
p1 <- ggplot(d, aes(x, diff)) +
  geom_hline(yintercept = 0, colour = MUTED, linewidth = 0.4) +
  geom_point(position = position_jitter(width = 0.12, height = 0), colour = FAINT, size = 1.3) +
  geom_errorbar(data = s, aes(y = mean_diff, ymin = ci_low, ymax = ci_high), width = 0.12, colour = INK, linewidth = 0.5) +
  geom_point(data = s, aes(y = mean_diff), colour = BLUE, size = 2.4) +
  facet_wrap(~panel, scales = "free_y", nrow = 1) +
  labs(
    title = "wPGSA2: 3 updates minus 1 update, paired within seed",
    subtitle = sprintf("Light points: %d seeds (mean of the two TFs). Dark point and bar: mean and 95%% t interval.", n_seeds),
    x = "Correlation between the two TF activities (population value)", y = "Difference (3 updates - 1 update)"
  ) + theme_poc
save(p1, "01_poc_paired_diff", 8.2, 3.2)

# Metric against the number of updates.
long <- do.call(rbind, lapply(names(LABELS), function(m) {
  data.frame(by_seed[, c("rho", "seed", "n_iter")], metric = m, value = by_seed[[m]], stringsAsFactors = FALSE)
}))
long$panel <- factor(LABELS[long$metric], levels = LABELS); long$x <- rho_label(long$rho)
b <- by_iter[by_iter$metric %in% names(LABELS), ]
b$panel <- factor(LABELS[b$metric], levels = LABELS); b$x <- rho_label(b$rho)
p2 <- ggplot(long, aes(n_iter, value)) +
  geom_line(aes(group = seed), colour = FAINT, linewidth = 0.25, alpha = 0.7) +
  geom_line(data = b, aes(y = mean), colour = BLUE, linewidth = 0.8) +
  geom_point(data = b, aes(y = mean), colour = BLUE, size = 1.8) +
  facet_grid(panel ~ x, scales = "free_y", switch = "y") +
  scale_x_continuous(breaks = sort(unique(long$n_iter))) +
  labs(
    title = "wPGSA2: metrics by number of updates",
    subtitle = sprintf("Thin lines: %d seeds (mean of the two TFs). Thick line: mean over seeds. 2 and 5 updates are shown for the trend only.", n_seeds),
    x = "Number of updates (1 = one weighted correlation with the known targets)", y = NULL
  ) + theme_poc + theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, hjust = 0.5))
save(p2, "01_poc_by_iteration", 8.2, 6.4)
