# Evaluation of the three assignment methods on one fitted data set.
# Sourced after R/tf_assign.R.
#
# All methods report k pairs (gene, TF), each gene at most once:
#   correlation  rank by max_t |C|, assign to argmax_t |C|
#   regression   rank by max_t |B|, assign to argmax_t |B|
#   two_stage    rank by max_t |C|, assign to argmax_t |B|
# `truth`: row index of the true TF of each candidate, NA for background.
# Returns the counts per method and, for the genes selected by correlation
# (shared by correlation and two_stage), what the regression did to the
# assignment of the hidden targets.
ASSIGN_METHODS <- c("correlation", "regression", "two_stage")

evaluate_assignment <- function(fit, truth, k, tol) {
  aC <- argmax_abs(fit$C, tol)
  aB <- argmax_abs(fit$B, tol)
  res <- list(
    correlation = score_topk(aC$score, aC$tied, truth, k),
    regression = score_topk(aB$score, aB$tied, truth, k),
    two_stage = score_topk(aC$score, aB$tied, truth, k)
  )
  counts <- t(vapply(res, function(r) r$counts, numeric(3)))
  w <- res$correlation$w
  pC <- res$correlation$p
  pB <- res$two_stage$p
  h <- res$correlation$hidden
  repair <- c(
    fixed = sum(w[h] * (1 - pC[h]) * pB[h]),
    broken = sum(w[h] * pC[h] * (1 - pB[h])),
    both_correct = sum(w[h] * pC[h] * pB[h]),
    both_wrong = sum(w[h] * (1 - pC[h]) * (1 - pB[h])),
    reassigned_hidden = sum(w[h] * (aC$tf[h] != aB$tf[h])),
    reassigned_background = sum(w[!h] * (aC$tf[!h] != aB$tf[!h]))
  )
  # Internal consistency, to be zero up to rounding.
  consistency <- c(
    sum_to_k = max(abs(rowSums(counts) - k)),
    repair_vs_metric = abs((repair[["fixed"]] - repair[["broken"]]) - (counts["two_stage", "correct"] - counts["correlation", "correct"])),
    background_equal = abs(counts["two_stage", "background"] - counts["correlation", "background"])
  )
  list(counts = counts, repair = repair, consistency = consistency,
       assignment_ties = c(C = sum(aC$n_tied > 1), B = sum(aB$n_tied > 1)),
       selection_ties = c(C = sum(w > 0 & w < 1), B = sum(res$regression$w > 0 & res$regression$w < 1)))
}
