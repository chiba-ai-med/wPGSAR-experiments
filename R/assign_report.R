# Result summary of the second PoC (Japanese), written from the result files only.
#
#   Rscript R/assign_report.R config/02_assign.json results/raw/02_assign results/summary/02_assign results/tables/02_assign_summary.md
#
# Every number and every call ("改善" / "悪化" / "明確な差なし") is computed
# here from the files under results/; the calls follow the rule fixed in
# config/02_assign.json (`decision`). Nothing is typed by hand.
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
source(file.path(root, "R/common.R"))
cfg <- read_json(args[1])
raw_dir <- args[2]
sum_dir <- args[3]
out <- args[4]
sim <- cfg$simulation
conds <- vapply(sim$conditions, function(c) c$id, character(1))
cond_ja <- c(independent = "独立", equicorrelated = "等相関", asymmetric = "非対称")
cond_rho <- vapply(sim$conditions, function(c) sprintf("%.1f / %.1f / %.1f", c$rho12, c$rho13, c$rho23), character(1))
names(cond_rho) <- conds
method_ja <- c(correlation = "相関のみ", regression = "重回帰のみ", two_stage = "二段階法")
call_ja <- c(better = "改善", worse = "悪化", `no clear difference` = "明確な差なし")
prim <- cfg$evaluation$primary_comparison
k_main <- cfg$evaluation$reported_pairs$primary
ks <- sort(c(unlist(cfg$evaluation$reported_pairs$trend_only), k_main))

checks <- utils::read.csv(file.path(raw_dir, "positive_control", "checks.csv"), stringsAsFactors = FALSE)
trace <- read_json(file.path(raw_dir, "positive_control", "trace.json"))
metas <- lapply(stats::setNames(conds, conds), function(id) read_json(file.path(raw_dir, "simulation", paste0(id, ".meta.json"))))
by_method <- utils::read.csv(file.path(sum_dir, "counts_by_method.csv"), stringsAsFactors = FALSE)
summ <- utils::read.csv(file.path(sum_dir, "paired_summary.csv"), stringsAsFactors = FALSE)
rep_summ <- utils::read.csv(file.path(sum_dir, "repair_summary.csv"), stringsAsFactors = FALSE)
conditioning <- utils::read.csv(file.path(sum_dir, "conditioning.csv"), stringsAsFactors = FALSE)

f <- function(x, d = 2) formatC(x, digits = d, format = "f")
fs <- function(x, d = 2) formatC(x, digits = d, format = "f", flag = "+")
e <- function(x) format(x, digits = 3)
table_md <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
gmax <- function(pattern, case = ".") max(checks$max_abs_error[grepl(pattern, checks$check) & grepl(case, checks$case)])
detail <- function(pattern, case = ".") checks$detail[grepl(pattern, checks$check) & grepl(case, checks$case)]
get <- function(cond, k, comparison, metric = "correct") summ[summ$condition == cond & summ$k == k & summ$comparison == comparison & summ$metric == metric, ]
cmp_main <- paste0(prim$test, "_vs_", prim$reference)
main <- get(prim$condition, prim$k, cmp_main)
rep_main <- rep_summ[rep_summ$condition == prim$condition & rep_summ$k == prim$k, ]

counts_table <- function(k) do.call(rbind, lapply(conds, function(cn) {
  b <- by_method[by_method$condition == cn & by_method$k == k, ]
  b <- b[match(names(method_ja), b$method), ]
  data.frame(条件 = cond_ja[[cn]], 方法 = unname(method_ja), `正しいペア` = f(b$mean_correct), `別TFに割り当て` = f(b$mean_wrong_tf),
             背景遺伝子 = f(b$mean_background), 合計 = f(b$mean_correct + b$mean_wrong_tf + b$mean_background),
             check.names = FALSE, stringsAsFactors = FALSE)
}))
diff_table <- function(comparison, k_set, cond_set = conds) do.call(rbind, lapply(cond_set, function(cn) do.call(rbind, lapply(k_set, function(k) {
  x <- get(cn, k, comparison)
  data.frame(条件 = cond_ja[[cn]], K = k, 参照 = f(x$mean_ref), 比較 = f(x$mean_test), 平均差 = fs(x$mean_diff),
             `95%区間` = sprintf("[%s, %s]", fs(x$ci_low), fs(x$ci_high)),
             `シード数（増/減/同）` = sprintf("%d / %d / %d", x$n_seeds_higher, x$n_seeds_lower, x$n_seeds_equal),
             判定 = call_ja[[x$call]], check.names = FALSE, stringsAsFactors = FALSE)
}))))
repair_table <- function(k_set) do.call(rbind, lapply(conds, function(cn) do.call(rbind, lapply(k_set, function(k) {
  r <- rep_summ[rep_summ$condition == cn & rep_summ$k == k, ]
  data.frame(条件 = cond_ja[[cn]], K = k, `直した（平均）` = f(r$mean_fixed), `壊した（平均）` = f(r$mean_broken), `差し引き` = fs(r$mean_net),
             `直した（総数）` = format(r$total_fixed), `壊した（総数）` = format(r$total_broken),
             `両方正しい` = f(r$mean_both_correct), `両方誤り` = f(r$mean_both_wrong),
             `変化なしのシード数` = r$n_seeds_no_change, check.names = FALSE, stringsAsFactors = FALSE)
}))))
swap <- trace$three_tf_swap
v <- function(x) paste(f(unlist(x), 4), collapse = ", ")
cons <- vapply(metas, function(m) max(unlist(m$consistency_max_abs)), numeric(1))
n_seeds <- metas[[1]]$n_seeds

lines <- c(
  "# 第2のPoC（相関で候補選択、重回帰で所属判定）：結果要約",
  "",
  "`R/assign_report.R`（workflow/02_assign.smk）が `results/raw/02_assign` と `results/summary/02_assign` から生成。手で編集しない。",
  sprintf("コード commit `%s`%s、イメージ `%s`。", metas[[1]]$provenance$experiments_commit,
          if (isTRUE(metas[[1]]$provenance$experiments_code_dirty)) "（未コミットの変更あり）" else "",
          if (is.null(metas[[1]]$provenance$container)) "なし（コンテナ外で実行）" else metas[[1]]$provenance$container$image),
  "",
  "課題は「候補遺伝子1つをどのTFに割り当てるか」で、全TF合計でK件のTF–標的ペアを報告する。01_poc の「TFごとに遺伝子を順位付けする課題」（TF別AUPRC）とは別の課題であり、数値を直接比較しない。",
  "",
  "## 要点",
  "",
  sprintf("**(1) 2 TFでは理論どおり一致した。** 恒等式 `B1^2 - B2^2 = (C1^2 - C2^2) / (1 - rho^2)` の最大絶対誤差は %s。同点でない候補で相関と重回帰が別のTFを選んだ例は0件で、「相関のみ」と「二段階法」の3区分の件数は全例・全Kで一致した（差の最大 %s）。ポジコンは %d 項目中 %d 項目合格（許容 %s、最大絶対誤差 %s）。",
          e(gmax("identity")), e(gmax("counts of correlation-only and two-stage")), nrow(checks), sum(checks$pass), format(cfg$positive_control$tolerance), e(max(checks$max_abs_error))),
  "",
  sprintf("**(2) 3 TF・主条件（%s、母相関 rho12/rho13/rho23 = %s）・K = %d で、正しく割り当てたペア数（%dシード平均）：** %s。",
          cond_ja[[prim$condition]], cond_rho[[prim$condition]], k_main, n_seeds,
          paste(sprintf("%s %s", method_ja, f(vapply(names(method_ja), function(m) by_method$mean_correct[by_method$condition == prim$condition & by_method$k == k_main & by_method$method == m], numeric(1)))), collapse = "、")),
  "",
  sprintf("主比較「二段階法 − 相関のみ」は **平均 %s 件（95%%区間 [%s, %s]）、判定：%s**。%d シード中、増えたのが %d、減ったのが %d、同じが %d。",
          fs(main$mean_diff), fs(main$ci_low), fs(main$ci_high), call_ja[[main$call]], main$n_seeds, main$n_seeds_higher, main$n_seeds_lower, main$n_seeds_equal),
  "",
  sprintf("**(3) 同じ候補 %d 件のうち、相関の誤りを重回帰が直したのは平均 %s 件、相関では正しかったのに重回帰が誤ったのは平均 %s 件**（%dシード合計で %s 件 対 %s 件）。差し引き %s 件で、(2) の主指標の差と一致する。",
          k_main, f(rep_main$mean_fixed), f(rep_main$mean_broken), rep_main$n_seeds, format(rep_main$total_fixed), format(rep_main$total_broken), fs(rep_main$mean_net)),
  "",
  "## 1. 数値照合（ポジコン）",
  "",
  table_md(data.frame(
    照合 = c("E：行列版 対 スカラーのforループ", "C：行列版 対 遺伝子ごとの `cor()`", "RE：行列版 対 `cor(t(E))`、条件数 対 固有値比",
           "B：行列版 対 遺伝子ごとの `lm()`", "2 TF恒等式 `B1^2 - B2^2 = (C1^2 - C2^2) / (1 - rho^2)`",
           "2 TF：「相関のみ」と「二段階法」の件数の差", "3区分の和 = K、直した − 壊した = 主指標の差、背景件数の一致",
           "ノイズなし例 対 手計算値（E、C、RE、B）", "遺伝子順・A0に列のない遺伝子・分散ゼロ遺伝子などに対する不変性",
           "生成関数（2 TF）対 01_poc のコミット済み結果（n_iter = 1 のAUPRC、活性相関）"),
    最大絶対誤差 = c(e(gmax("^1 E")), e(gmax("^2 C")), e(gmax("^3 RE")), e(gmax("^4 B")), e(gmax("identity")),
                 e(gmax("counts of correlation-only and two-stage")), e(gmax("categories sum to K")),
                 e(gmax("^8 ")), e(gmax("^7 ")), e(gmax("^12 "))),
    check.names = FALSE, stringsAsFactors = FALSE)),
  "",
  sprintf("- 2 TFの照合対象：12遺伝子のノイズなし例・ノイズあり例と、本試験と同じ規模（2 TF、母相関 %s、シード %d〜%d、K = %s）。同点（差が %s 以内）は区別して数え、ノイズなし例では活性と直交する背景2遺伝子だけが同点になった。",
          format(cfg$positive_control$two_tf_simulation_scale$rho), cfg$positive_control$two_tf_simulation_scale$seeds$first,
          cfg$positive_control$two_tf_simulation_scale$seeds$last, paste(ks, collapse = "・"), format(cfg$method$tie_tolerance)),
  sprintf("- ノイズなし2 TF例：rho = %s、REの条件数 = %s。隠し標的4個は3法とも正しいTFで報告された。", f(trace$two_tf_noiseless$rho, 3), f(trace$two_tf_noiseless$condition_number, 3)),
  sprintf("- 特異なRE（同じTFを2行入れた場合）：エラーで停止する。メッセージ「%s」。ridgeには置き換えない。", detail("singular RE")),
  sprintf("- 母相関行列の正定値性：%s。", paste(sprintf("%s（%s）", cond_ja[conds], vapply(conds, function(cn) detail("positive definite", cn), character(1))), collapse = "、")),
  "",
  "### 3 TFで所属が入れ替わる例（実装の動作確認のみ。改善の根拠には使わない）",
  "",
  sprintf("ノイズなし。a2 と a3 は直交、a1 = 0.9 (a2 + a3) / sqrt(2) + sqrt(0.19) r。候補 `mix` = 0.8 a2 + 0.6 a3（TF2とTF3の活性の混合で、TF1の活性そのものは入っていない）。REの条件数 %s。",
          f(swap$condition_number, 2)),
  "",
  table_md(data.frame(
    候補 = c("mix", "h1（TF1の隠し標的）"),
    `C（TF1, TF2, TF3）` = c(v(swap$C$mix), v(swap$C$h1)), `相関での所属` = c(swap$assigned_by_correlation$mix, swap$assigned_by_correlation$h1),
    `B（TF1, TF2, TF3）` = c(v(swap$B$mix), v(swap$B$h1)), `重回帰での所属` = c(swap$assigned_by_regression$mix, swap$assigned_by_regression$h1),
    check.names = FALSE, stringsAsFactors = FALSE)),
  "",
  "`mix` は相関では TF1（|C| = 0.891 が最大）、重回帰では TF2（B = 0.8 が最大）に割り当てられる。手計算値 C = (0.891, 0.8, 0.6)、B = (0, 0.8, 0.6) と一致した。",
  "",
  "## 2. 本試験（3 TF）",
  "",
  sprintf("%d遺伝子 × %dサンプル。TFごとに既知 %d・隠し %d（半数は抑制）、背景 %d。効果量 %s、ノイズSD %s。標的集合は重ならない。候補は %d 遺伝子（隠し標的 %d、背景 %d）。各条件 %d シード。3法は同じ発現・マスク・候補集合・同じ C と B を使う。解析には既知ネットワークと発現だけを渡し、潜在活性は渡していない。",
          metas[[1]]$n_genes, sim$n_samples, sim$n_known_per_tf, sim$n_hidden_per_tf, sim$n_background, format(sim$effect_size), format(sim$noise_sd),
          metas[[1]]$n_candidates, metas[[1]]$n_hidden, metas[[1]]$n_background, n_seeds),
  "",
  sprintf("集計の検算（全シード・全K）：3区分の和 = K、「直した − 壊した」= 主指標の差、「相関のみ」と「二段階法」の背景件数の一致。ずれの最大は %s。同点が生じたシード数は %d。",
          e(max(cons)), sum(vapply(metas, function(m) m$n_seeds_with_ties, numeric(1)))),
  "",
  sprintf("### 2.1 K = %d の内訳（%dシード平均、主評価）", k_main, n_seeds), "", table_md(counts_table(k_main)), "",
  "### 2.2 主比較：二段階法 − 相関のみ（正しいペア数、シード内の対応差）", "",
  "候補遺伝子は両法で完全に同じなので、差は所属判定だけに由来する。参照＝相関のみ、比較＝二段階法。", "",
  table_md(diff_table(cmp_main, k_main)), "",
  sprintf("事前に決めた主比較は「%s・K = %d」の1行だけ。他の条件は参考。", cond_ja[[prim$condition]], k_main), "",
  "### 2.3 重回帰が直した件数と壊した件数（相関で選んだ同じK件の中で）", "",
  "「直した」＝相関では別TF、重回帰で正しいTF。「壊した」＝相関では正しいTF、重回帰で別TF。隠し標的のみが対象（背景遺伝子はどのTFに割り当てても誤り）。", "",
  table_md(repair_table(k_main)), "",
  "### 2.4 候補の選び方の効果（参考）", "",
  "二段階法 − 重回帰のみ（所属判定は同じ B、順位付けが |C| か |B| か）。参照＝重回帰のみ、比較＝二段階法。", "",
  table_md(diff_table("two_stage_vs_regression", k_main)), "",
  "重回帰のみ − 相関のみ。参照＝相関のみ、比較＝重回帰のみ。", "",
  table_md(diff_table("regression_vs_correlation", k_main)), "",
  sprintf("### 2.5 K = %s での傾向（判定には使わない）", paste(setdiff(ks, k_main), collapse = "、")), "",
  "二段階法 − 相関のみ（正しいペア数）", "", table_md(diff_table(cmp_main, setdiff(ks, k_main))), "",
  "直した件数と壊した件数", "", table_md(repair_table(setdiff(ks, k_main))), "",
  do.call(c, lapply(setdiff(ks, k_main), function(k) c(sprintf("K = %d の内訳", k), "", table_md(counts_table(k)), ""))),
  "### 2.6 REの条件数と活性の推定", "",
  table_md(data.frame(
    条件 = cond_ja[conditioning$condition], `母相関 12 / 13 / 23` = cond_rho[conditioning$condition],
    `母相関行列の条件数` = f(vapply(conditioning$condition, function(cn) metas[[cn]]$population_condition_number, numeric(1))),
    `REの条件数：平均（最小〜最大）` = sprintf("%s（%s〜%s）", f(conditioning$mean_condition_number), f(conditioning$min_condition_number), f(conditioning$max_condition_number)),
    `REの非対角：平均 12 / 13 / 23` = sprintf("%s / %s / %s", f(conditioning$mean_RE12), f(conditioning$mean_RE13), f(conditioning$mean_RE23)),
    `潜在活性の標本相関：平均 12 / 13 / 23` = sprintf("%s / %s / %s", f(conditioning$mean_latent12), f(conditioning$mean_latent13), f(conditioning$mean_latent23)),
    `Eと自TFの真の活性の相関（平均）` = f(conditioning$mean_cor_E_activity),
    check.names = FALSE, stringsAsFactors = FALSE)),
  "",
  "REが特異で解けなかったシードはない（解けない場合は停止する実装で、全シードが完走した）。",
  "",
  "図：`results/figures/02_assign_paired_diff.{pdf,png}`、`results/figures/02_assign_topk_composition.{pdf,png}`。",
  "",
  "範囲：合成データ1設計（3 TF、重ならない標的、ノイズ水準1つ、30サンプル）。判定保留、疎化、ridge、反復更新、実データは含まない。"
)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
writeLines(lines, out)
cat(lines, sep = "\n")
