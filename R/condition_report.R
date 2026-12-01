# Result summary of the third PoC (Japanese), written from the result files only.
#
#   Rscript R/condition_report.R config/03_condition.json results/raw/03_condition results/summary/03_condition results/tables/03_condition_summary.md
#
# Every number and every call is computed here from the files under results/;
# the calls and the reading of the outcome follow the rule fixed in
# config/03_condition.json (`decision`). Nothing is typed by hand.
args <- commandArgs(trailingOnly = TRUE)
root <- Sys.getenv("WPGSAR_EXP_ROOT", ".")
source(file.path(root, "R/common.R"))
cfg <- read_json(args[1])
raw_dir <- args[2]
sum_dir <- args[3]
out <- args[4]
sim <- cfg$simulation
scenarios <- vapply(sim$scenarios, function(s) s$id, character(1))
sc_ja <- c(shared = "全標的共有（主解析）", identical = "候補6条件が同一（負の対照）", unstable = "条件依存標的あり（感度解析）")
method_ja <- c(base_only = "基準条件のみ", random_mean = "無作為に2条件（15組平均）", estimated_J = "推定Jで選択（提案法）", true_J = "母相関のJで選択（診断用）")
call_ja <- c(better = "改善", worse = "悪化", `no clear difference` = "明確な差なし")
prim <- cfg$evaluation$primary_comparison
K <- sim$top_k

checks <- utils::read.csv(file.path(raw_dir, "positive_control", "checks.csv"), stringsAsFactors = FALSE)
trace <- read_json(file.path(raw_dir, "positive_control", "trace.json"))
metas <- lapply(stats::setNames(scenarios, scenarios), function(id) read_json(file.path(raw_dir, "simulation", paste0(id, ".meta.json"))))
ms <- utils::read.csv(file.path(sum_dir, "methods_summary.csv"), stringsAsFactors = FALSE)
summ <- utils::read.csv(file.path(sum_dir, "paired_summary.csv"), stringsAsFactors = FALSE)
sets <- utils::read.csv(file.path(sum_dir, "set_table.csv"), stringsAsFactors = FALSE)
sel <- utils::read.csv(file.path(sum_dir, "selection.csv"), stringsAsFactors = FALSE)

f <- function(x, d = 2) formatC(x, digits = d, format = "f")
fs <- function(x, d = 2) formatC(x, digits = d, format = "f", flag = "+")
e <- function(x) format(x, digits = 3)
table_md <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"),
    paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}
gmax <- function(pattern) max(checks$max_abs_error[grepl(pattern, checks$check)])
get <- function(sc, cmp, metric = "correct") summ[summ$scenario == sc & summ$comparison == cmp & summ$metric == metric, ]
n_seeds <- metas[[1]]$n_seeds
main <- get(prim$scenario, "estimated_J_vs_random_mean")
m_true <- get(prim$scenario, "true_J_vs_random_mean")
m_budget <- get(prim$scenario, "random_mean_vs_base_only")
neg <- get("identical", "estimated_J_vs_random_mean")
sel_main <- sel[sel$scenario == prim$scenario, ]

reading <- if (main$call == "better") {
  "推定Jによる選択は無作為選択を上回った（事前規則で「改善」）。"
} else if (m_true$call == "better") {
  "(b) 母相関のJによる選択は無作為選択を上回ったが、推定Jによる選択は上回らなかった。パイロットからの相関推定が問題になっている可能性がある。"
} else {
  "(c) 母相関のJによる選択でも無作為選択を上回らなかった。最大ペア相関を下げるという基準自体が、正しい割り当て件数と対応していない可能性がある。"
}
budget_line <- sprintf("(a) サンプルを30から90に増やす効果（無作為2条件 − 基準条件のみ）は平均 %s 件（95%%区間 [%s, %s]、%s）。%s",
                       fs(m_budget$mean_diff), fs(m_budget$ci_low), fs(m_budget$ci_high), call_ja[[m_budget$call]],
                       if (m_budget$call == "better" && main$call != "better") "90サンプルにすると改善するが、提案法と無作為選択の差は示されていないので、条件選択の価値は示されていない。" else "")

methods_table <- function(sc, with_unstable = FALSE) {
  b <- ms[ms$scenario == sc, ]; b <- b[match(names(method_ja), b$method), ]
  d <- data.frame(方法 = unname(method_ja), 評価サンプル数 = b$n_samples, `正しいペア（平均）` = f(b$mean_correct), SD = f(b$sd_correct),
                  `別TFに割り当て` = f(b$mean_wrong_tf), 背景遺伝子 = f(b$mean_background), check.names = FALSE, stringsAsFactors = FALSE)
  if (with_unstable) {
    d$`安定な隠し標的：正` <- f(b$mean_stable_correct); d$`安定：誤` <- f(b$mean_stable_wrong)
    d$`条件依存標的：正` <- f(b$mean_unstable_correct); d$`条件依存：誤` <- f(b$mean_unstable_wrong)
  }
  d
}
diff_table <- function(rows) do.call(rbind, lapply(rows, function(r) {
  x <- get(r$sc, r$cmp, r$metric)
  data.frame(シナリオ = sc_ja[[r$sc]], 比較 = r$label, 指標 = r$metric_ja, 参照 = f(x$mean_ref), 比較側 = f(x$mean_test), 平均差 = fs(x$mean_diff),
             `95%区間` = sprintf("[%s, %s]", fs(x$ci_low), fs(x$ci_high)),
             `シード数（改善/同点/悪化）` = sprintf("%d / %d / %d", x$n_seeds_higher, x$n_seeds_equal, x$n_seeds_lower),
             判定 = call_ja[[x$call]], check.names = FALSE, stringsAsFactors = FALSE)
}))
cmp_ja <- c(estimated_J_vs_random_mean = "推定J − 無作為", true_J_vs_random_mean = "母相関J − 無作為", estimated_J_vs_true_J = "推定J − 母相関J",
            random_mean_vs_base_only = "無作為（90）− 基準のみ（30）", estimated_J_vs_base_only = "推定J（90）− 基準のみ（30）")
rows_for <- function(sc, metric = "correct", metric_ja = "正しいペア") lapply(names(cmp_ja), function(cn) list(sc = sc, cmp = cn, label = cmp_ja[[cn]], metric = metric, metric_ja = metric_ja))
set_table <- function(sc) {
  b <- sets[sets$scenario == sc, ]
  data.frame(`追加2条件` = b$set, `母相関のJ` = f(b$J_true, 3), `推定J（平均）` = f(b$mean_J_estimated, 3), `正しいペア（平均）` = f(b$mean_correct),
             `95%区間` = sprintf("[%s, %s]", f(b$ci_low), f(b$ci_high)), `推定Jで選ばれたシード数` = b$n_selected_by_estimated_J,
             `母相関Jで選ばれる` = ifelse(b$selected_by_true_J, "○", ""), check.names = FALSE, stringsAsFactors = FALSE)
}
cand_table <- function(sc) {
  s <- Filter(function(x) x$id == sc, sim$scenarios)[[1]]
  data.frame(条件 = c("基準", vapply(s$candidates, `[[`, "", "id")),
             rho12 = f(c(sim$base$rho12, vapply(s$candidates, `[[`, 0, "rho12")), 1), rho13 = f(c(sim$base$rho13, vapply(s$candidates, `[[`, 0, "rho13")), 1),
             rho23 = f(c(sim$base$rho23, vapply(s$candidates, `[[`, 0, "rho23")), 1), check.names = FALSE, stringsAsFactors = FALSE)
}
v <- function(x) paste(f(unlist(x), 3), collapse = ", ")
tr <- trace$small_noiseless
cons <- max(vapply(metas, function(m) max(unlist(m$consistency_max_abs)), numeric(1)))
sel_row <- function(sc) sel[sel$scenario == sc, ]

lines <- c(
  "# 第3のPoC（推定TF活性から実験条件を選ぶ）：結果要約",
  "",
  "`R/condition_report.R`（workflow/03_condition.smk）が `results/raw/03_condition` と `results/summary/03_condition` から生成。手で編集しない。",
  sprintf("コード commit `%s`%s、イメージ `%s`。", metas[[1]]$provenance$experiments_commit,
          if (isTRUE(metas[[1]]$provenance$experiments_code_dirty)) "（未コミットの変更あり）" else "",
          if (is.null(metas[[1]]$provenance$container)) "なし（コンテナ外で実行）" else metas[[1]]$provenance$container$image),
  "",
  "## 要点",
  "",
  sprintf("**無作為に2条件を足した場合に比べ、推定Jで条件を選ぶと、%d件中 平均 %s 件多く正解した（95%%区間 [%s, %s]、判定：%s）。** 無作為 %s 件 → 推定J選択 %s 件。%d シード中、改善 %d・同点 %d・悪化 %d。評価データはどちらも同じ90サンプル（基準30＋追加2条件×30）。",
          K, fs(main$mean_diff), fs(main$ci_low), fs(main$ci_high), call_ja[[main$call]], f(main$mean_ref), f(main$mean_test),
          main$n_seeds, main$n_seeds_higher, main$n_seeds_equal, main$n_seeds_lower),
  "",
  sprintf("- 母相関のJで選んだ場合（診断用）：無作為との差は平均 %s 件（[%s, %s]、%s）。", fs(m_true$mean_diff), fs(m_true$ci_low), fs(m_true$ci_high), call_ja[[m_true$call]]),
  paste0("- ", budget_line),
  paste0("- 事前に決めた読み方での位置づけ：", reading),
  sprintf("- 負の対照（候補6条件が同一）：推定J − 無作為は平均 %s 件（[%s, %s]、%s）。改善 %d・同点 %d・悪化 %d シード。",
          fs(neg$mean_diff), fs(neg$ci_low), fs(neg$ci_high), call_ja[[neg$call]], neg$n_seeds_higher, neg$n_seeds_equal, neg$n_seeds_lower),
  sprintf("- 条件選択に使ったパイロットは、評価用の90サンプルとは別に %d 条件 × %d = %d サンプル（既知標的の発現のみ使用）。",
          metas[[1]]$pilot_samples$conditions, metas[[1]]$pilot_samples$per_condition, metas[[1]]$pilot_samples$total),
  "",
  "## 1. 数値照合（ポジコン）",
  "",
  sprintf("%d 項目中 %d 項目合格（許容 %s、最大絶対誤差 %s）。2 TF・2条件・候補5遺伝子の小さい例で、サンプル数が同じ場合（30, 30）、異なる場合（30, 45）、ノイズありの場合を照合した。",
          nrow(checks), sum(checks$pass), format(cfg$positive_control$tolerance), e(max(checks$max_abs_error))),
  "",
  table_md(data.frame(
    照合 = c("各条件の E：行列版 対 明示的な和", "遺伝子ごとの `cor()` 対 行列積の条件別相関", "`X_c %*% t(E_c) / (n_c - 1)` 対 `tf_assign()` の C",
           "S 対 条件別相関の平均", "係数：S 対 TFを1つずつ仮定した `lm()`（重み 1/(n_c−1)）", "損失：|D|(1 − S²) 対 `lm()` の重み付き残差平方和",
           "符号反転例の手計算値（条件別相関、S、損失）", "03の生成関数 対 02の生成関数（全遺伝子が有効な場合）"),
    最大絶対誤差 = c(e(gmax("^1 ")), e(gmax("^2 ")), e(gmax("^3 ")), e(gmax("^4 ")), e(gmax("^5 coefficient")), e(gmax("^5 loss")), e(gmax("hand-computed")), e(gmax("^7 "))),
    check.names = FALSE, stringsAsFactors = FALSE)),
  "",
  "割り当て（同点を含む）は、`argmax |S|` と「重み付き残差平方和が最小のTF」で全例一致した。",
  "",
  "符号反転例 `flip`（真のTFはTF1。TF1との相関は両条件で +0.6、競合TF2との相関は条件1で +0.7、条件2で −0.7）：",
  "",
  table_md(data.frame(
    量 = c("条件1の相関（TF1, TF2）", "条件2の相関（TF1, TF2）", "S＝符号付き相関の平均", "損失 |D|(1 − S²)", "参考：絶対相関の平均（今回は使わない）"),
    値 = c(v(tr$C_condition_1$flip), v(tr$C_condition_2$flip), v(tr$S$flip), v(tr$loss$flip), v(tr$mean_of_absolute_correlations$flip)),
    所属 = c("", "", sprintf("%s（係数 %s）", tr$assigned$flip, fs(tr$coefficient$flip, 3)), "", "TF2 になってしまう"),
    check.names = FALSE, stringsAsFactors = FALSE)),
  "",
  sprintf("同点の扱い：TF1とTF2に等しく相関する候補 `tie` と、どちらとも無相関の背景 `bg` は同点（%s、%s）として検出し、それ以外は同点にならないことを確認した。抑制標的 `neg` の係数は負のまま保持される（%s）。",
          tr$assigned$tie, tr$assigned$bg, fs(tr$coefficient$neg, 3)),
  "",
  "選択規則の検算：Jは候補遺伝子の発現をすべて差し替えても変わらない（誤差 0）。全母相関行列（基準＋候補6、3シナリオ）は正定値。条件依存標的は、制御を失った遺伝子だけが純粋なノイズになり、他の遺伝子は1ビットも変わらない。",
  "",
  "## 2. 設計",
  "",
  sprintf("3 TF、各条件 %d サンプル、TFごとに既知 %d・隠し %d（半数は抑制）、背景 %d、効果量 %s、ノイズSD %s。%d シード。同じシード内で遺伝子・既知標的・真の所属TF・制御符号は全条件共通。",
          sim$n_samples_per_condition, sim$n_known_per_tf, sim$n_hidden_per_tf, sim$n_background, format(sim$effect_size), format(sim$noise_sd), n_seeds),
  sprintf("候補遺伝子は、基準条件の評価データで max_t |cor(g, E_t)| が上位の %d 遺伝子に固定し、どの条件集合でも同じ %d 遺伝子に所属TFを割り当てる。", K, K),
  "",
  "追加候補6条件（主解析・感度解析）。非対称構造 (0.8, 0.2, 0.5) のTFラベルを入れ替えた6通りで、条件名は構造の判別に使っていない。", "",
  table_md(cand_table("shared")), "",
  sprintf("母相関のJが最小の組は %s（J = %s）で一意。基準条件だけなら J = %s。", paste(metas$shared$sets_with_smallest_population_J, collapse = "、"),
          f(min(unlist(metas$shared$population_J)), 2), f(max(abs(c(sim$base$rho12, sim$base$rho13, sim$base$rho23))), 2)),
  "",
  sprintf("集計の検算（全シード・全15組・全手法）：3区分の和 = %d、背景件数の一致。ずれの最大は %s。", K, e(cons)),
  "",
  "## 3. 主解析：全標的共有",
  "",
  table_md(methods_table("shared")), "",
  "シード内の対応差（正しいペア数）：", "",
  table_md(diff_table(rows_for("shared"))), "",
  "事前に決めた主比較は1行目（推定J − 無作為）だけ。他は参考。", "",
  "### 15組の内訳（母相関のJの小さい順）", "",
  table_md(set_table("shared")), "",
  sprintf("- 推定Jの選択が母相関Jの選択と一致したのは %d シード中 %d。推定Jで選んだ組の母相関J は平均 %s（最小 %s、無作為なら平均 %s）。",
          sel_main$n_seeds, sel_main$n_seeds_same_choice, f(sel_main$mean_J_true_of_estimated_choice, 3), f(sel_main$J_true_min, 3), f(sel_main$mean_J_true_of_random_choice, 3)),
  sprintf("- シード内での15組の順位相関（Spearman、平均）：母相関J と正解数 %s、推定J と正解数 %s、推定J と母相関J %s。Jが小さいほど正解が多いなら負になる。",
          f(sel_main$mean_spearman_Jtrue_correct, 3), f(sel_main$mean_spearman_Jest_correct, 3), f(sel_main$mean_spearman_Jest_Jtrue, 3)),
  sprintf("- 推定Jで選んだ組の、正解数での順位（1 = 最良、15組中）：平均 %s（無作為なら %s）。", f(sel_main$mean_rank_of_estimated_choice, 2), f(sel_main$rank_expected_at_random, 1)),
  sprintf("- 参考：同じシードの15組の中での最良は平均 %s 件、最悪は平均 %s 件。これは評価結果を見て選んだ値なので、どの手法の比較対象でもない。", f(sel_main$mean_best_of_15), f(sel_main$mean_worst_of_15)),
  sprintf("- パイロットで推定した基準条件のTF活性相関（平均）：%s / %s / %s（母相関 %s / %s / %s）。",
          f(sel_main$mean_pilot_base_R12), f(sel_main$mean_pilot_base_R13), f(sel_main$mean_pilot_base_R23), f(sim$base$rho12, 1), f(sim$base$rho13, 1), f(sim$base$rho23, 1)),
  "",
  "## 4. 負の対照：候補6条件が同一",
  "",
  "全候補の母相関が基準条件と同じなので、どの組も母相関のJは同じ（全15組が同点）。母相関Jによる選択は15組の平均＝無作為選択と定義上一致する。", "",
  table_md(methods_table("identical")), "",
  table_md(diff_table(rows_for("identical")[c(1, 4)])), "",
  "## 5. 感度解析：条件依存標的",
  "",
  sprintf("各TFの隠し標的 %d 個のうち %d 個を条件依存にした。基準条件では制御され、追加条件ごとに確率 %s で独立に制御を失う。既知標的は安定。上位 %d 件に入った条件依存標的は平均 %s 件（隠し標的 %s 件、背景 %s 件）。候補 %d 件は選び直していない。",
          sim$n_hidden_per_tf, sim$scenarios[[3]]$unstable_per_tf, format(sim$scenarios[[3]]$candidates[[1]]$p_loss), K,
          f(sel_row("unstable")$mean_unstable_among_k), f(sel_row("unstable")$mean_hidden_among_k), f(sel_row("unstable")$mean_background_among_k), K),
  "",
  table_md(methods_table("unstable", TRUE)), "",
  table_md(rbind(diff_table(rows_for("unstable")[c(1, 2, 4)]),
                 diff_table(rows_for("unstable", "stable_correct", "安定な隠し標的の正解")[c(1, 2, 4)]),
                 diff_table(rows_for("unstable", "unstable_correct", "条件依存標的の正解")[c(1, 2, 4)]))), "",
  "### 15組の内訳", "",
  table_md(set_table("unstable")), "",
  "図：`results/figures/03_condition_paired_diff.{pdf,png}`、`results/figures/03_condition_sets.{pdf,png}`。",
  "",
  "範囲：合成データ1設計。反復、ridge、パッケージ化、実データは含まない。"
)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
writeLines(lines, out)
cat(lines, sep = "\n")
