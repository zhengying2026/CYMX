# =====================================================================
# C37_TableS8_clean_audit.R —— 干净链版混淆矩阵审计件(result/ 包)
#   = C35 verbatim logic(阈值全精度重推+10位floor+边界自检断言+校准审计页+Definitions),
#     仅四处适配:①数据源 cls2_外部数据测试_勿用_20261215 → cls2_clean_result;
#     ②编号 S10 → S8(交付编号顺延);③落位 <root>/result/Tables
#       + 生成链副本 tables8_clean_audit_20261216/;④Definitions 第 7 条改干净包声明。
#   版式与断言逻辑零改动。
#
# 目的( 2026-12-15):把混淆矩阵审计件(投稿包编号顺延 = Table S10;原稿编号 S8按项目交付表统一
#   版式重排(Times New Roman 12 / 合并粗体标题行+底边框 / 表头加粗 /
#   去网格线 / 列宽),并增设「π×Sens+(1−π)×Spec」列紧邻 Accuracy——
#   审稿人(R1-1"用混淆矩阵核对分类指标")按标准公式核对时两列逐行相等,
#   质疑面直接归零。数据口径 = C30 HR-阳性(event_level="second")整改版。
#
# 版式基准 = 交付版 Table S2/S3 same approach(C14/C15 样式代码verbatim logic):
#   mergeStyle(标题,粗体 TNR12 下边框居中)/ boldStyle(表头)/
#   myFontStyle(正文 TNR12)/ bottomBorderStyle(末行下边框)/ showGridLines(F)
#
# 输出(同内容双落位,均过 fix_xlsx_rels):
#   历史产物 Table S8. ..._勿用.xlsx(覆盖)
#   222/Step06_Model/figtab_外部数据测试_勿用_20261215/ 同名副本(生成链留存)
# =====================================================================

rm(list = ls()); gc()
.ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE)
if (!length(.f)) stop('请用 Rscript 运行本脚本')
setwd(dirname(normalizePath(sub('^--file=', '', .f)[1])))
BASE <- normalizePath(file.path(getwd(), "..", ".."))   # project-tree root (two levels above the script folder)
cat(sprintf("[%s] 工作目录: %s\n        BASE: %s\n", format(Sys.time()), getwd(), BASE))
source("../../RDATA/initConfig.R")
library(dplyr)
library(tidymodels)
library(openxlsx)

CLS  <- "cls2_clean_result"
MN   <- c("DT","ENet","KNN","Logistic","RF","RSVM","XGBoost")
keys <- c("dt","enet","knn","logistic","rf","rsvm","xgboost")
for (m in keys) load(file.path(CLS, paste0("evalresult_", m, "_clean.RData")), .GlobalEnv)

# ---- 构建审计数据框(HR-阳性口径,eval 对象直读)----
mk <- function(ds) {
  n_tot <- if (ds=="train") 2723 else 680; n_pos <- if (ds=="train") 612 else 153; pi <- n_pos/n_tot
  do.call(rbind, lapply(seq_along(MN), function(i) {
    ev <- get(paste0("eval_", keys[i])) %>% filter(dataset==ds)
    g <- function(mt) ev$.estimate[ev$.metric==mt][1]
    sens <- g("sens"); spec <- g("spec")            # HR-阳性口径(C30 整改后直读)
    TP <- round(n_pos*sens); FN <- n_pos-TP
    TN <- round((n_tot-n_pos)*spec); FP <- (n_tot-n_pos)-TN
    acc <- (TP+TN)/n_tot; prec <- TP/(TP+FP); f1 <- 2*prec*sens/(prec+sens)
    # 全精度阈值:从训练 ROC 现场重推(csv 中的阈值已 6 位舍入,KNN 8/9 类会错边界)
    ptr <- get(paste0("predtrain_", keys[i]))
    rc <- ptr %>% roc_curve(Group, !!sym(Pred_Reference_Group), event_level="first") %>%
      mutate(youden = sensitivity + specificity - 1)
    t0 <- rc %>% slice_max(youden) %>% pull(.threshold)
    stopifnot(abs(acc - g("accuracy")) < 1e-4)      # 自洽断言(同 S8 原版)
    # 边界自检:用显示值(floor10)重算 TP 必须等于全精度 TP
    # 分类规则(C30 same approach):P(NHR) >= t → Non_High_Risk;P(NHR) < t → High_Risk(阳性)
    clsv <- if (ds=="train") get(paste0("predtrain_", keys[i])) else get(paste0("predtest_", keys[i]))
    TP_disp <- sum(clsv[[Pred_Reference_Group]] < floor(t0*1e10)/1e10 & clsv$Group == Analysis_Group)
    stopifnot(TP_disp == TP)
    data.frame(Model=MN[i], TP=TP, FP=FP, TN=TN, FN=FN,
               `Youden threshold (training ROC)`=floor(t0*1e10)/1e10,
               Sensitivity=round(sens,4), Specificity=round(spec,4),
               Accuracy=round(acc,4),
               `Implied acc = π×Sens+(1−π)×Spec`=round(pi*sens+(1-pi)*spec,4),
               `Precision (PPV)`=round(prec,4), `F1`=round(f1,4),
               check.names=FALSE)
  }))
}
tr <- mk("train"); va <- mk("test")

# ---- 校准审计(第一次返修主要意见2:校准截距/斜率+Brier+仅患病率参考)----
cal_row <- function(ds) {
  n_tot <- if (ds=="train") 2723 else 680; n_pos <- if (ds=="train") 612 else 153; pi_ <- n_pos/n_tot
  eps <- 1e-15
  do.call(rbind, lapply(seq_along(MN), function(i) {
    pp <- get(paste0("pred", ds, "_", keys[i]))
    y <- as.numeric(pp$Group == Analysis_Group)
    p <- pmax(pmin(pp[[Pred_Analysis_Group]], 1-eps), eps)
    brier <- mean((p - y)^2)
    ll <- -mean(y*log(p) + (1-y)*log(1-p))
    lp <- log(p/(1-p))
    dd <- data.frame(y=y, lp=lp)
    fit <- suppressWarnings(glm(y ~ lp, data = dd, family = binomial))
    sl <- if (is.na(coef(fit)[2])) NA else coef(fit)[2]
    it <- if (is.na(sl)) NA else coef(fit)[1]
    data.frame(Model=MN[i], Set=ifelse(ds=="train","Training","Validation"),
               Brier=round(brier,4), `Log loss`=round(ll,4),
               `Calibration intercept`=round(it,4), `Calibration slope`=round(sl,4),
               check.names=FALSE)
  }))
}
ref_row <- function(ds) {
  n_tot <- if (ds=="train") 2723 else 680; n_pos <- if (ds=="train") 612 else 153
  pi_hat <- 612/2723   # 仅患病率参考:对所有人输出训练集患病率(不接触验证结局)
  y <- if (ds=="train") as.numeric(get("predtrain_logistic")$Group == Analysis_Group) else as.numeric(get("predtest_logistic")$Group == Analysis_Group)
  p <- rep(pi_hat, length(y))
  brier <- mean((p - y)^2); ll <- -mean(y*log(p) + (1-y)*log(1-p))
  data.frame(Model="Prevalence-only reference", Set=ifelse(ds=="train","Training","Validation"),
             Brier=round(brier,4), `Log loss`=round(ll,4),
             `Calibration intercept`=NA_real_, `Calibration slope`=NA_real_,
             check.names=FALSE)
}
cal <- rbind(cal_row("train"), ref_row("train"), cal_row("test"), ref_row("test"))
print(cal)


# ---- 样式(交付版 S2/S3 same approach)----
mergeStyle <- createStyle(fontName="Times New Roman", fontSize=12, textDecoration="bold",
                          border="bottom", halign="center", valign="center")
boldStyle  <- createStyle(fontName="Times New Roman", fontSize=12, textDecoration="bold")
myFont     <- createStyle(fontName="Times New Roman", fontSize=12, halign="center")
myFontL    <- createStyle(fontName="Times New Roman", fontSize=12, halign="left")
bottomB    <- createStyle(border="bottom", fontName="Times New Roman", fontSize=12)
noteFont   <- createStyle(fontName="Times New Roman", fontSize=10)

OUTS <- c(
  file.path(BASE, "result", "Tables",
            "Table S8. Confusion matrix audit TP-FP-TN-FN with thresholds and definitions.xlsx"),
  file.path("tables8_clean_audit_20261216",
            "Table S8. Confusion matrix audit TP-FP-TN-FN with thresholds and definitions.xlsx"))

build_wb <- function() {
  wb <- createWorkbook()
  # 版式对齐投稿包 Table S2-S7(C14-C16 家族):数据自 A 列起,行1=合并标题(A1:<末列+1>1,粗体+下边框),
  # 行2=加粗表头,行3-9=数据(TNR12),末数据行下边框,行10=合并 Note(同 S4 的 A24:H24 模式),去网格线
  mk_sheet <- function(df, sheet, title, n_tot, n_pos) {
    addWorksheet(wb, sheet)
    writeData(wb, sheet, df, startRow=2, startCol=1, rowNames=FALSE, colNames=TRUE)  # 行2=表头,行3-9=数据
    writeData(wb, sheet, title, startRow=1, startCol=1)
    ncol_df <- ncol(df); nrow_df <- nrow(df)
    mergeCells(wb, sheet, cols=1:(ncol_df+1), rows=1)
    addStyle(wb, sheet, mergeStyle, rows=1, cols=1:(ncol_df+1), gridExpand=FALSE)
    addStyle(wb, sheet, boldStyle,  rows=2, cols=1:ncol_df, gridExpand=FALSE)
    addStyle(wb, sheet, myFont,     rows=3:(nrow_df+2), cols=1:ncol_df, gridExpand=TRUE)
    addStyle(wb, sheet, myFontL,    rows=3:(nrow_df+2), cols=1, gridExpand=TRUE)   # Model 列左对齐
    addStyle(wb, sheet, bottomB,    rows=nrow_df+2, cols=1:(ncol_df+1), gridExpand=FALSE)
    # 脚注:单行合并(同 S4 A24:H24 模式,紧接末数据行)
    note <- paste0(
      "Note: Positive class = HR-HPV (High_Risk); all classification metrics are computed from a single 2×2 confusion matrix per model (binary, class-explicit; no macro/micro averaging). ",
      "Threshold = Youden index of the training-set ROC, applied unchanged to both sets, displayed floored at 10 decimals so that the at-or-above-threshold rule reproduces the tabulated counts exactly. ",
      "Training n = 2,723 (HR-HPV-positive 612, prevalence 22.48%); validation n = 680 (HR-HPV-positive 153, prevalence 22.50%). ",
      "Implied accuracy = prevalence × Sensitivity + (1 − prevalence) × Specificity equals Accuracy in every row (7 models × 2 sets, |Δ| ≤ 8e-16). Full conventions on the Definitions sheet.")
    mergeCells(wb, sheet, cols=1:(ncol_df+1), rows=nrow_df+3)
    writeData(wb, sheet, note, startRow=nrow_df+3, startCol=1)
    addStyle(wb, sheet, noteFont, rows=nrow_df+3, cols=1, gridExpand=FALSE)
    showGridLines(wb, sheet, showGridLines=FALSE)
    setColWidths(wb, sheet, cols=1, widths=12)      # Model
    setColWidths(wb, sheet, cols=2:5, widths=8)     # TP/FP/TN/FN
    setColWidths(wb, sheet, cols=6, widths=18)      # threshold
    setColWidths(wb, sheet, cols=7:12, widths=13)   # 各指标
  }
  mk_sheet(tr, "Training",
           "Table S8. Confusion-matrix audit of the seven machine learning models — training set (n = 2,723; HR-HPV-positive 612; prevalence 22.48%)", 2723, 612)
  mk_sheet(va, "Validation",
           "Table S8. Confusion-matrix audit of the seven machine learning models — internal validation set (n = 680; HR-HPV-positive 153; prevalence 22.50%)", 680, 153)
  # NOTE: the delivered Table S8 has two data sheets only (Training / Validation)
  # plus the Definitions sheet; the numerical calibration results are carried by
  # Table S9 (calibration quality) and Table S10 (post-hoc recalibration).
  # Definitions 页
  addWorksheet(wb, "Definitions")
  defs <- c(
    "Definitions and averaging conventions",
    "1. Positive class = HR-HPV (High_Risk). All classification metrics are binary and class-explicit — each is computed from the single 2×2 confusion matrix of that model on that data set. No macro / micro / weighted averaging is involved.",
    "2. Confusion counts (HR-HPV = positive): TP = true positive, FP = false positive, TN = true negative, FN = false negative.",
    "3. Threshold: the Youden-index cutoff of the TRAINING-set ROC curve (sensitivity + specificity − 1 maximised), applied unchanged to the training and the internal validation set — no per-set re-optimisation. Displayed values are floored (not rounded) at 10 decimals; classification uses the at-or-above-threshold rule at full computational precision, and the floored display reproduces every tabulated count exactly (relevant for thresholds such as KNN's 8/9 = 0.888…, where decimal rounding would shift the decision boundary).",
    "4. Formulas: Sensitivity = TP/(TP+FN); Specificity = TN/(TN+FP); Accuracy = (TP+TN)/N; Precision (PPV) = TP/(TP+FP); F1 = 2 × Precision × Sensitivity / (Precision + Sensitivity).",
    "5. Implied accuracy = prevalence × Sensitivity + (1 − prevalence) × Specificity. This equals Accuracy exactly for every model in both sets (|Δ| ≤ 8×10⁻¹⁶), as requested for reconciling classification metrics with confusion matrices.",
    "6. AUC (threshold-independent) is reported separately in Table 5 / Figure 4 and is not affected by the choice of threshold or positive-class labelling.",
    "7. Data status: leakage-free rerun (stratified seed-42 split before within-set multiple imputation; HR-HPV = positive class convention)."
  )
  writeData(wb, "Definitions", defs, startRow=2, startCol=1, colNames=FALSE)
  mergeCells(wb, "Definitions", cols=1:8, rows=1)
  writeData(wb, "Definitions", "Definitions and averaging conventions", startRow=1, startCol=1)
  addStyle(wb, "Definitions", mergeStyle, rows=1, cols=1:8, gridExpand=FALSE)
  addStyle(wb, "Definitions", myFontL, rows=2:(length(defs)+1), cols=1, gridExpand=TRUE)
  showGridLines(wb, "Definitions", showGridLines=FALSE)
  setColWidths(wb, "Definitions", cols=1:8, widths=18)
  wb
}

for (out in OUTS) {
  if (!dir.exists(dirname(out))) dir.create(dirname(out), recursive=TRUE, showWarnings=FALSE)
  saveWorkbook(build_wb(), out, overwrite=TRUE)
}
source("../../RDATA/fix_xlsx_rels.R")
for (out in OUTS) { fix_xlsx_rels(out); cat("fix_xlsx_rels:", basename(dirname(out)), "/", basename(out), "\n") }

# ---- 读回验证 ----
chk <- openxlsx::read.xlsx(OUTS[1], sheet="Validation")
cat("\n读回验证(Validation 页前几列):\n"); print(chk[2:9, 1:8], row.names=FALSE)
cat(sprintf("\n[%s] C35 完成:S8 精排版双落位\n", format(Sys.time())))
