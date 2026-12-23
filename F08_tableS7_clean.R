################################################################################
#  F08_tableS7_clean.R —— 2026-12-15(delivered-result 干净口径包)
#  Table S7 xlsx(交付版式):S7A(方法级,10 行)+ S7B(基因型级,24 行)+ Notes 1-4。
#  数据 = py_output_clean/S7A_metrics_clean.csv 与 S7B_genotype_clean.csv
#  (classifier_chain_rf_clean.py 产出:RF ntree=500,canonical seed-42 划分)。
#  版式/措辞verbatim logic对齐交付版;差异仅在数字(干净重算)与 Note 1 的划分种子
#  (交付 Note 写 20261022,项目实际划分脚本 C02_Split_Train_Val.R set.seed(42)——
#   干净版按实际写 42,差异已在 README 登记)与 Note 2 的链级 jaccard 范围(重算)。
################################################################################

rm(list = ls()); gc()
this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (length(this_file)) setwd(dirname(normalizePath(this_file)))
TAB_OUT <- "../../result/Tables"
dir.create(TAB_OUT, recursive = TRUE, showWarnings = FALSE)
library(openxlsx)

a <- read.csv("py_output_clean/S7A_metrics_clean.csv", stringsAsFactors = FALSE)
b <- read.csv("py_output_clean/S7B_genotype_clean.csv", stringsAsFactors = FALSE)
j <- read.csv("py_output_clean/jaccard_comparison_clean.csv", stringsAsFactors = FALSE)

# range 口径随 Fig 6 对齐交付版(OOB-Youden 链值):改读单链 OOB 明细
co <- read.csv("py_output_clean/chain_oob_jaccard_clean.csv", stringsAsFactors = FALSE)
rng_range <- range(co$jaccard_oob[grepl("^Chain_[0-9]+$", co$model)])
fmt <- function(x, d) formatC(x, format = "f", digits = d)
ci <- function(lo, hi, d) paste0("(", fmt(lo, d), ", ", fmt(hi, d), ")")

# ---- S7A 行(交付顺序)----
order_a <- c("Independent labels (BR)", "CC (average of 25 random-order chains)",
             "ECC (genotype-frequency-order chain)")
rows_a <- list()
for (m in order_a) {
  am <- a[a$Method == m, ]
  for (th in c("Fixed 0.5", "Per-label OOB-Youden")) {
    r <- am[am$Threshold == th, ]
    rows_a[[length(rows_a) + 1]] <- c(m, th,
      fmt(r$Jaccard0, 4), ci(r$J0lo, r$J0hi, 4),
      fmt(r$Jaccard1, 4), ci(r$J1lo, r$J1hi, 4),
      fmt(r$Exact, 3), fmt(r$Hamming, 3), "")
  }
}
bn <- a[grepl("^Baseline", a$Method), ]
for (k in seq_len(nrow(bn))) {
  rows_a[[length(rows_a) + 1]] <- c(bn$Method[k], "—",
    fmt(bn$Jaccard0[k], 4), ci(bn$J0lo[k], bn$J0hi[k], 4),
    fmt(bn$Jaccard1[k], 4), ci(bn$J1lo[k], bn$J1hi[k], 4),
    fmt(bn$Exact[k], 3), fmt(bn$Hamming[k], 3), "")
}
mat_a <- do.call(rbind, rows_a)

# ---- S7B 行(3 方法 × 8 基因型,交付序 = S7A 阈值)----
rows_b <- list()
for (m in c("BR", "CC", "ECC")) {
  bm <- b[b$Method == m, ]
  for (i in seq_len(nrow(bm))) {
    r <- bm[i, ]
    prec_ci <- if (r$Prec == 0) "—" else ci(r$PrecLo, r$PrecHi, 3)
    rows_b[[length(rows_b) + 1]] <- c(m, r$Genotype, as.character(r$ValPos),
      fmt(r$Sens, 3), ci(r$SensLo, r$SensHi, 3),
      fmt(r$Prec, 3), prec_ci,
      fmt(r$F1, 3), fmt(r$PRAUC, 3))
  }
}
mat_b <- do.call(rbind, rows_b)

# ---- Notes(交付措辞;种子改 42;链级范围重算)----
chain_lo <- fmt(min(rng_range), 4); chain_hi <- fmt(max(rng_range), 4)
note1 <- "Note 1: This is a supplementary re-analysis with a fully explicit, seed-fixed protocol, reported alongside — not in place of — the per-chain values in Figure 6. Cohort n = 3,403; the same stratified 8:2 split as the single-label models (training set 2,723; internal validation set 680; split random seed 42); labels = the eight genotypes HPV52/16/58/51/39/59/18/56 (positives 43–186; Table S6); base learner = a per-genotype random forest (ntree = 500)."
note2 <- paste0("Note 2: CC = 25 single classifier chains with randomly permuted label orders (fixed seed), their predicted probabilities averaged on the validation set; ECC = the chain following the genotype-frequency ordering (HPV52>16>58>51>39>59>18>56). The two conventions of the Jaccard score differ only in how samples whose predicted and observed genotype sets are both empty (all-negative rows) are scored: 0 (left pair of columns) or 1 (right pair). The 25 individual chain-level Jaccard scores under the primary convention (range ", chain_lo, "–", chain_hi, ") are displayed in Figure 6 rather than tabulated row-by-row.")
note3 <- "Note 3: Thresholds: “Fixed 0.5” or “Per-label OOB-Youden” (each label’s threshold determined only from training-set probabilities — for BR the random-forest out-of-bag probabilities, for the chains the training-set forward probabilities — and applied uniformly to all three methods). At the 0.5 threshold predictions are almost all-negative (single-genotype training prevalence 1.3%–5.3%); the few residual positives are why the Jaccard scores under the zero_division=0 convention are small but not exactly 0."
note4 <- "Note 4: Confidence intervals for the Jaccard scores use a row-level bootstrap with 2,000 resamples; those for sensitivity/precision in S7B use the Wilson interval. F1 and PR-AUC are point estimates. These results are exploratory and cannot support conclusions about co-infection risk or clinical application."

hdr_a <- c("Method", "Decision threshold", "Jaccard (empty union scored 0)",
           "95% CI (bootstrap, 2,000)", "Jaccard (empty union scored 1)",
           "95% CI (bootstrap, 2,000)", "Exact match", "Hamming loss", "")
hdr_b <- c("Method", "Genotype", "Validation positives", "Sensitivity",
           "95% CI (Wilson)", "Precision", "95% CI (Wilson)", "F1", "PR-AUC")

wb <- createWorkbook(); addWorksheet(wb, "Sheet1")
title_font <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold")
body_font  <- createStyle(fontName = "Times New Roman", fontSize = 12)
hdr_font   <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold")

r <- 1
writeData(wb, 1, "Table S7A. Explicit-protocol supplementary re-analysis of multi-label genotype classification — method-level performance on the internal validation set (n = 680)", startRow = r, colNames = FALSE); r <- r + 1
writeData(wb, 1, t(as.matrix(hdr_a)), startRow = r, colNames = FALSE); r <- r + 1
writeData(wb, 1, as.data.frame(mat_a, stringsAsFactors = FALSE), startRow = r, colNames = FALSE); r <- r + nrow(mat_a)
writeData(wb, 1, "Table S7B. Genotype-specific metrics of the explicit-protocol re-analysis at per-label OOB-Youden thresholds (internal validation set, n = 680)", startRow = r, colNames = FALSE); r <- r + 1
writeData(wb, 1, t(as.matrix(hdr_b)), startRow = r, colNames = FALSE); r <- r + 1
writeData(wb, 1, as.data.frame(mat_b, stringsAsFactors = FALSE), startRow = r, colNames = FALSE); r <- r + nrow(mat_b)
for (nt in c(note1, note2, note3, note4)) {
  writeData(wb, 1, nt, startRow = r, colNames = FALSE); r <- r + 1
}
n_all <- r - 1
addStyle(wb, 1, title_font, rows = c(1, 12), cols = 1, gridExpand = FALSE)
addStyle(wb, 1, hdr_font, rows = c(2, 12), cols = 1:9, gridExpand = TRUE)
addStyle(wb, 1, body_font, rows = 1:n_all, cols = 1:9, gridExpand = TRUE)
setColWidths(wb, 1, cols = 1:9, widths = c(34, 20, 13, 13, 13, 13, 10, 10, 9))

out <- file.path(TAB_OUT, "Table S7. Explicit-protocol re-analysis of multi-label genotype prediction.xlsx")
saveWorkbook(wb, out, overwrite = TRUE)
cat("已保存:", out, "(", n_all, "行 )\n")
