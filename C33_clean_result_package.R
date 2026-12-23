# =====================================================================
# C33_clean_result_package.R —— 2026-12-15 新建(delivered result 干净口径包)
# 承接 C32(cls2_clean_result/)产出,生成交付版式:
#   Figure 4(8 panel 合图,pdf+tif,交付命名)→ result/Figures
#   Table 5(5A 训练+5B 验证+3 Notes,交付版式)/ S2 / S3 / S4 / S5 → result/Tables
# 结构 = C31 verbatim logic(PART A-H);差异:
#   · 数据源 = cls2_clean_result(canonical 干净链:C32 产出)
#   · PART A 的 Table Diagnostic 两件仅落内部审计目录(交付 Table 5 由 PART J 重建)
#   · PART E 合图按交付命名直出 result/Figures,并 pdftoppm 转 300dpi tif
#   · PART F ENet 标签按交付版 "Elastic Net (ENet)";S2-S5 直出 result/Tables
#     (S4/S5 文件名 DeLong 大小写对齐交付)
#   · C31 PART I(NRI/IDI)不在交付包,删除(另:PredictABEL 本机未装)
#   · 新增 PART J:Table 5(交付版式,Notes 数字按干净结果如实生成)
# =====================================================================
rm(list = ls()); gc()
.ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE)
if (!length(.f)) stop('请用 Rscript 运行本脚本')
setwd(dirname(normalizePath(sub('^--file=', '', .f)[1])))
cat(sprintf("[%s] 工作目录: %s\n", format(Sys.time()), getwd()))
source("../../RDATA/initConfig.R")

library(tidymodels)
library(tidyverse)
library(tidyr)
library(dplyr)

OUT_DIR <- "fig4_panels_clean_result"
TAB_OUT <- "../../result/Tables"
FIG_OUT <- "../../result/Figures"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(TAB_OUT, showWarnings = FALSE, recursive = TRUE)
dir.create(FIG_OUT, showWarnings = FALSE, recursive = TRUE)

Model_Name_Vector <- c("DT", "ENet", "KNN", "Logistic", "RF", "RSVM", "XGBoost")   # 原 C11:11
Model_Num <- length(Model_Name_Vector)
Model_Color_Vector <- c("#223D6C","#D20A13","#088247","#FFD121","#6E568C","#58CDD9","#91612D")  # 原 C11:13

# ---- 加载 C30 干净结果(替代原 list.files(cls2) 全量载入) ----
cat(sprintf("[%s] 载入 cls2_clean 7 模型结果...\n", format(Sys.time())))
for (m in c("dt","enet","knn","logistic","rf","rsvm","xgboost")) {
  load(file.path("cls2_clean_result", paste0("evalresult_", m, "_clean.RData")), .GlobalEnv)
}

plots <- list()

####################################################################
## PART A. Figure 4E/4F + Table 4(原 C11:20-86 verbatim logic)
####################################################################
eval <- bind_rows(
  eval_dt, eval_enet, eval_knn,
  eval_logistic, eval_rf, eval_rsvm,
  eval_xgboost
)

## train ##
p_train <- eval %>%
  filter(dataset == "train") %>%
  ggplot(aes(x = .metric, y = .estimate, color = model)) +
  geom_point() +
  geom_line(aes(group = model)) +
  scale_color_manual(values = setNames(Model_Color_Vector, Model_Name_Vector)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(title = "Training Set") +
  theme(plot.title = element_text(hjust = 0.5))
pdf(file = file.path(OUT_DIR, 'Figure 4E for Training.pdf'), height = 6, width = 6)
print(p_train); dev.off()
plots[5] <- list(p_train)

eval2 <- eval %>%
  dplyr::select(-.estimator) %>%
  filter(dataset == "train") %>%
  pivot_wider(names_from = .metric, values_from = .estimate)
eval2 <- eval2[, -1]
# 工程适配:原 write.xlsx2(xlsx 包/POI)在本机 R 4.3.3 环境损坏实测
# (mtcars 也只写出 1 行),改 openxlsx 写同内容(无表头无行名,版式同原 col.names=F)
suppressMessages(library(openxlsx))
wb_t4 <- createWorkbook(); addWorksheet(wb_t4, "Sheet1")
writeData(wb_t4, "Sheet1", eval2, colNames = FALSE, rowNames = FALSE)
saveWorkbook(wb_t4, file.path(OUT_DIR, paste0('Table Diagnostic value of different models for ', disease_name, ' in Training cohort', '.xlsx')), overwrite = TRUE)

## Test ##
p_test <- eval %>%
  filter(dataset == "test") %>%
  ggplot(aes(x = .metric, y = .estimate, color = model)) +
  geom_point() +
  geom_line(aes(group = model)) +
  scale_color_manual(values = setNames(Model_Color_Vector, Model_Name_Vector)) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 30, hjust = 1)) +
  labs(title = "Validation Set") +
  theme(plot.title = element_text(hjust = 0.5))
pdf(file = file.path(OUT_DIR, 'Figure 4F for Validation.pdf'), height = 6, width = 6)
print(p_test); dev.off()
plots[6] <- list(p_test)

eval2 <- eval %>%
  dplyr::select(-.estimator) %>%
  filter(dataset == "test") %>%
  pivot_wider(names_from = .metric, values_from = .estimate)
eval2 <- eval2[, -1]
wb_t4 <- createWorkbook(); addWorksheet(wb_t4, "Sheet1")
writeData(wb_t4, "Sheet1", eval2, colNames = FALSE, rowNames = FALSE)
saveWorkbook(wb_t4, file.path(OUT_DIR, paste0('Table Diagnostic value of different models for ', disease_name, ' in validation cohort', '.xlsx')), overwrite = TRUE)
cat(sprintf("[%s] PART A 完成:Figure 4E/4F + Table 4 两件\n", format(Sys.time())))

####################################################################
## PART B. Figure 4A/4B ROC(原 C11:88-189 / 348-449 verbatim logic)
####################################################################
predtrain <- list(
  predtrain_dt, predtrain_enet, predtrain_knn,
  predtrain_logistic, predtrain_rf, predtrain_rsvm,
  predtrain_xgboost
)
algorithm <- Model_Name_Vector
names(predtrain) <- algorithm

test <- data.frame(D = predtrain_logistic$Group,
                   DT = predtrain_dt[[Pred_Analysis_Group]],
                   ENet = predtrain_enet[[Pred_Analysis_Group]],
                   KNN = predtrain_knn[[Pred_Analysis_Group]],
                   Logistic = predtrain_logistic[[Pred_Analysis_Group]],
                   RF = predtrain_rf[[Pred_Analysis_Group]],
                   RSVM = predtrain_rsvm[[Pred_Analysis_Group]],
                   XGBoost = predtrain_xgboost[[Pred_Analysis_Group]])

library(ROCit)
resci <- data.frame()
for (i in 2:ncol(test)) {
  ROC <- rocit(score = test[, i], class = test[, 1])
  rt <- ciAUC(ROC)
  dt <- data.frame(algorithm = colnames(test)[i],
                   ROC = round(rt$AUC, 4),
                   Lower = round(rt$lower, 4),
                   Upper = round(rt$upper, 4))
  resci <- rbind(resci, dt)
}
resci <- resci[order(resci$algorithm), ]
resci$AUC <- paste0(resci$algorithm, ' AUC: ', resci$ROC, '(', resci$Lower, '-', resci$Upper, ')')
cat("训练集 ROC AUC(95%CI):\n"); print(resci[, 1:4])

library(plotROC)
library(RColorBrewer)
longtest <- melt_roc(test, "D", resci$algorithm)
colnames(longtest)[3] <- 'Algorithm'
longtest$D <- as.character(longtest$D)
longtest$D <- ifelse(longtest$D == Analysis_Group, 1, 0)
longtest$Algorithm <- factor(longtest$Algorithm, levels = resci$algorithm, labels = resci$AUC)
model_levels <- levels(longtest$Algorithm)

p <- ggplot(longtest, aes(d = D, m = M, color = Algorithm)) +
  geom_roc(n.cuts = 0) +
  theme_bw() + geom_abline(intercept = 0, slope = 1, linetype = 2, color = 'gray') +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_color_manual(values = setNames(Model_Color_Vector, model_levels)) +
  xlab('') + ylab('') +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        text = element_text(size = 6, family = 'serif'),
        legend.position.inside = c(0.77, 0.27)) +
  labs(title = "Training Set") +
  theme(plot.title = element_text(hjust = 0.5))
pdf(file = file.path(OUT_DIR, 'Figure 4A ROC for Training.pdf'), height = 6, width = 6)
print(p); dev.off()
plots[1] <- list(p)

## Validation ROC ##
predtest <- list(
  predtest_dt, predtest_enet, predtest_knn,
  predtest_logistic, predtest_rf, predtest_rsvm,
  predtest_xgboost
)
names(predtest) <- algorithm

test <- data.frame(D = predtest_logistic$Group,
                   DT = predtest_dt[[Pred_Analysis_Group]],
                   ENet = predtest_enet[[Pred_Analysis_Group]],
                   KNN = predtest_knn[[Pred_Analysis_Group]],
                   Logistic = predtest_logistic[[Pred_Analysis_Group]],
                   RF = predtest_rf[[Pred_Analysis_Group]],
                   RSVM = predtest_rsvm[[Pred_Analysis_Group]],
                   XGBoost = predtest_xgboost[[Pred_Analysis_Group]])

resci <- data.frame()
for (i in 2:ncol(test)) {
  ROC <- rocit(score = test[, i], class = test[, 1])
  rt <- ciAUC(ROC)
  dt <- data.frame(algorithm = colnames(test)[i],
                   ROC = round(rt$AUC, 4),
                   Lower = round(rt$lower, 4),
                   Upper = round(rt$upper, 4))
  resci <- rbind(resci, dt)
}
resci <- resci[order(resci$algorithm), ]
resci$AUC <- paste0(resci$algorithm, ' AUC: ', resci$ROC, '(', resci$Lower, '-', resci$Upper, ')')
cat("验证集 ROC AUC(95%CI):\n"); print(resci[, 1:4])

longtest <- melt_roc(test, "D", resci$algorithm)
colnames(longtest)[3] <- 'Algorithm'
longtest$D <- as.character(longtest$D)
longtest$D <- ifelse(longtest$D == Analysis_Group, 1, 0)
longtest$Algorithm <- factor(longtest$Algorithm, levels = resci$algorithm, labels = resci$AUC)
model_levels <- levels(longtest$Algorithm)

p <- ggplot(longtest, aes(d = D, m = M, color = Algorithm)) +
  geom_roc(n.cuts = 0) +
  theme_bw() + geom_abline(intercept = 0, slope = 1, linetype = 2, color = 'gray') +
  scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
  scale_color_manual(values = setNames(Model_Color_Vector, model_levels)) +
  xlab('') + ylab('') +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        text = element_text(size = 6, family = 'serif'),
        legend.position.inside = c(0.77, 0.27)) +
  labs(title = "Validation Set") +
  theme(plot.title = element_text(hjust = 0.5))
pdf(file = file.path(OUT_DIR, 'Figure 4B ROC for Validation.pdf'), height = 6, width = 6)
print(p); dev.off()
plots[2] <- list(p)
cat(sprintf("[%s] PART B 完成:Figure 4A/4B\n", format(Sys.time())))

####################################################################
## PART C. Figure 4C/4D 校准曲线(原 C11:191-266 / 451-517 verbatim logic)
####################################################################
predtrain <- bind_rows(
  predtrain_dt, predtrain_enet, predtrain_knn,
  predtrain_logistic, predtrain_rf, predtrain_rsvm,
  predtrain_xgboost
)
predtrain2 <- predtrain %>%
  dplyr::select(-!!sym(Pred_Reference_Group)) %>%
  mutate(id = rep(1:nrow(predtrain_logistic), Model_Num)) %>%
  pivot_wider(names_from = model, values_from = !!sym(Pred_Analysis_Group))

library(PredictABEL)
predtrain4 <- predtrain2
predtrain4$Group <- ifelse(predtrain4$Group == Reference_Group, 0, 1)
calall <- data.frame()
for (i in 4:ncol(predtrain4)) {
  cal <- plotCalibration(data = as.data.frame(predtrain4), cOutcome = 1, predRisk = predtrain4[[i]])
  caldf <- cal$Table_HLtest %>% as.data.frame() %>% rownames_to_column("pi") %>%
    mutate(model = colnames(predtrain4)[i])
  calall <- rbind(calall, caldf)
}

p <- calall %>%
  ggplot(aes(x = meanpred * 100, y = meanobs * 100, colour = model)) +
  xlab('Predicted risk (%)') + ylab('Observed frequency (%)') +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = 'gray') +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_color_manual(values = setNames(Model_Color_Vector, Model_Name_Vector)) +
  geom_point() + geom_line() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        text = element_text(size = 12, family = 'serif'),
        legend.position = c(0.77, 0.25)) +
  labs(title = "Training Set") +
  theme(plot.title = element_text(hjust = 0.5))
pdf(file = file.path(OUT_DIR, 'Figure 4C Calibration for Training.pdf'), height = 6, width = 6)
print(p); dev.off()
plots[3] <- list(p)

## Validation 校准 ##
predtest <- bind_rows(
  predtest_dt, predtest_enet, predtest_knn,
  predtest_logistic, predtest_rf, predtest_rsvm,
  predtest_xgboost
)
predtest2 <- predtest %>%
  dplyr::select(-!!sym(Pred_Reference_Group)) %>%
  mutate(id = rep(1:nrow(predtest_logistic), Model_Num)) %>%
  pivot_wider(names_from = model, values_from = !!sym(Pred_Analysis_Group))

predtest4 <- predtest2
predtest4$Group <- ifelse(predtest4$Group == Reference_Group, 0, 1)
calall <- data.frame()
for (i in 4:ncol(predtest4)) {
  cal <- plotCalibration(data = as.data.frame(predtest4), cOutcome = 1, predRisk = predtest4[[i]])
  caldf <- cal$Table_HLtest %>% as.data.frame() %>% rownames_to_column("pi") %>%
    mutate(model = colnames(predtest4)[i])
  calall <- rbind(calall, caldf)
}

p <- calall %>%
  ggplot(aes(x = meanpred * 100, y = meanobs * 100, colour = model)) +
  xlab('Predicted risk (%)') + ylab('Observed frequency (%)') +
  geom_abline(intercept = 0, slope = 1, linetype = 2, color = 'gray') +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  scale_color_manual(values = setNames(Model_Color_Vector, Model_Name_Vector)) +
  geom_point() + geom_line() +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        text = element_text(size = 12, family = 'serif'),
        legend.position = c(0.77, 0.25)) +
  labs(title = "Validation Set") +
  theme(plot.title = element_text(hjust = 0.5))
pdf(file = file.path(OUT_DIR, 'Figure 4D Calibration for Validation.pdf'), height = 6, width = 6)
print(p); dev.off()
plots[4] <- list(p)
cat(sprintf("[%s] PART C 完成:Figure 4C/4D\n", format(Sys.time())))

####################################################################
## PART D. Figure 4G/4H DCA(原 C11:299-341 / 550-591 verbatim logic)
####################################################################
dca_obj <- dcurves::dca(
  as.formula(paste0("Group ~ ", paste(colnames(predtrain4)[4:(ncol(predtrain4))], collapse = " + "))),
  data = predtrain4,
  thresholds = seq(0, 1, by = 0.05)
) %>% dcurves::as_tibble()

tmp <- dca_obj[!is.nan(dca_obj$net_benefit) & !is.infinite(dca_obj$net_benefit) & dca_obj$net_benefit != -Inf, ]
tmp$variable <- factor(tmp$variable, levels = c(dca_obj$variable %>% unique()), ordered = T)
Model_Name_Vector_combine <- c("all", "none", Model_Name_Vector)
Model_Color_Vector_combine <- c("#999", "#666", Model_Color_Vector)

p <- ggplot(tmp, aes(x = threshold, y = net_benefit)) +
  geom_line(aes(color = variable), size = 1) +
  scale_color_manual(name = "Models Types",
                     values = setNames(Model_Color_Vector_combine, Model_Name_Vector_combine)) +
  scale_x_continuous(labels = scales::label_percent(accuracy = 1), name = "Threshold Probility") +
  scale_y_continuous(limits = c(0, 0.4), name = "Net Benefit") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major = element_blank(),
        text = element_text(size = 8, family = 'serif'),
        legend.position.inside = c(0.13, 0.4)) +
  labs(title = "Training Set") +
  theme(plot.title = element_text(hjust = 0.5))
pdf(file = file.path(OUT_DIR, 'Figure 4G DCA for Training.pdf'), height = 6, width = 6)
print(p); dev.off()
plots[7] <- list(p)

## Validation DCA ##
dca_obj <- dcurves::dca(
  as.formula(paste0("Group ~ ", paste(colnames(predtest4)[4:(ncol(predtest4))], collapse = " + "))),
  data = predtest4,
  thresholds = seq(0, 1, by = 0.05)
) %>% dcurves::as_tibble()

tmp <- dca_obj[!is.nan(dca_obj$net_benefit) & !is.infinite(dca_obj$net_benefit) & dca_obj$net_benefit != -Inf, ]
tmp$variable <- factor(tmp$variable, levels = c(dca_obj$variable %>% unique()), ordered = T)

p <- ggplot(tmp, aes(x = threshold, y = net_benefit)) +
  geom_line(aes(color = variable), size = 1) +
  scale_color_manual(name = "Models Types",
                     values = setNames(Model_Color_Vector_combine, Model_Name_Vector_combine)) +
  scale_x_continuous(labels = scales::label_percent(accuracy = 1), name = "Threshold Probility") +
  scale_y_continuous(limits = c(0, 0.7), name = "Net Benefit") +
  theme_bw(base_size = 12) +
  theme(panel.grid.major = element_blank(),
        text = element_text(size = 8, family = 'serif'),
        legend.position.inside = c(0.13, 0.4)) +
  labs(title = "Validation Set") +
  theme(plot.title = element_text(hjust = 0.5))
pdf(file = file.path(OUT_DIR, 'Figure 4H DCA for Validation.pdf'), height = 6, width = 6)
print(p); dev.off()
plots[8] <- list(p)
cat(sprintf("[%s] PART D 完成:Figure 4G/4H\n", format(Sys.time())))

####################################################################
## PART E. 合图 Figure 4(原 C11:593-635 verbatim logic)
####################################################################
library(cowplot)
library(ggplot2)
library(extrafont)
try(loadfonts(device = "pdf"), silent = TRUE)
# 工程适配:本机(Linux)pdf 设备无 "Times New Roman"(原 Windows 机有);
# "serif" 在 pdf 设备映射 Adobe Times AFM(与 TNR 同度量),panel 字母视觉一致。
label_family <- if ("Times New Roman" %in% names(grDevices::pdfFonts())) "Times New Roman" else "serif"
num_cols <- 4
num_plots <- length(plots)
num_rows <- ceiling(num_plots / num_cols)
labels <- sapply(1:num_plots, function(i) LETTERS[i])
labeled_plots <- lapply(seq_along(plots), function(i) {
  p <- plots[[i]]
  ggdraw(p) +
    draw_label(labels[i], x = 0.02, y = 0.98, hjust = 0, vjust = 1, size = 12,
               fontfamily = label_family, fontface = "bold")
})
row_plots <- list()
for (i in 1:num_rows) {
  start_index <- (i - 1) * num_cols + 1
  end_index <- min(i * num_cols, num_plots)
  row_plots[[i]] <- plot_grid(plotlist = labeled_plots[start_index:end_index], ncol = num_cols)
}
combined_plot <- plot_grid(plotlist = row_plots, ncol = 1)
ggsave(filename = file.path(FIG_OUT, 'Figure 4. Predictive performance of machine learning models in training and validation sets.pdf'),
       height = 12, width = 24, plot = combined_plot)
fig4_pdf <- file.path(FIG_OUT, 'Figure 4. Predictive performance of machine learning models in training and validation sets.pdf')
fig4_tif <- file.path(FIG_OUT, 'Figure 4. Predictive performance of machine learning models in training and validation sets.tif')
system2("pdftoppm", c("-tiff", "-r", "300", "-singlefile", shQuote(fig4_pdf),
                      shQuote(tools::file_path_sans_ext(fig4_tif))))
if (file.exists(paste0(tools::file_path_sans_ext(fig4_tif), ".tiff")))
  file.rename(paste0(tools::file_path_sans_ext(fig4_tif), ".tiff"), fig4_tif)
cat(sprintf("[%s] PART E 完成:Figure 4 合图(8 panel,pdf+tif)\n", format(Sys.time())))

####################################################################
## PART F. Table S2 超参数(原 C14 verbatim logic版式;串只留超参列,同交付版风格)
####################################################################
cat(sprintf("[%s] PART F:Table S2...\n", format(Sys.time())))
hp_rows <- data.frame(Model = character(), Hyperparameter = character())
hp_key_map <- list(
  c("dt",      "hpbest_dt",      "Decision Tree (DT)"),
  c("rf",      "hpbest_rf",      "Random Forest (RF)"),
  c("xgboost", "hpbest_xgboost", "Extreme Gradient Boosting (XGBoost)"),
  c("enet",    "hpbest_enet",    "Elastic Net (ENet)"),
  c("rsvm",    "hpbest_rsvm",    "Reduced Support Vector Machine (RSVM)"),
  c("logistic","hpbest_logistic","Logistic Regression (LR)"),
  c("knn",     "hpbest_knn",     "K-Nearest Neighbors (KNN)")
)
for (row in hp_key_map) {
  if (row[1] == "logistic") {
    hp_rows <- rbind(hp_rows, data.frame(Model = row[3], Hyperparameter = "none"))
    next
  }
  hp <- NULL; load(file.path("cls2_clean_result", paste0("tune_", row[1], "_clean.RData")), envir = environment())
  hp <- get(row[2])
  hp_cols <- seq_len(which(names(hp) == ".config") - 1)   # .config 之前 = 超参列(与 C30/C14 口径一致)
  hpstr <- paste(names(hp)[hp_cols], hp[1, hp_cols], sep = "=", collapse = ", ")
  hpstr <- gsub(", ", ", ", hpstr)
  hp_rows <- rbind(hp_rows, data.frame(Model = row[3], Hyperparameter = hpstr))
}
df <- hp_rows
print(df)
library(rJava)
library(openxlsx)
wb <- createWorkbook()
addWorksheet(wb, "Sheet1")
writeData(wb, "Sheet1", df, startRow = 2, startCol = 1, rowNames = FALSE)
writeData(wb, "Sheet1", "Table S2. Hyperparameters for models", startRow = 1, startCol = 1)
mergeCells(wb, "Sheet1", cols = 1:(ncol(df) + 1), rows = 1)
mergeStyle <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold",
                          border = "bottom", halign = "center", valign = "center")
boldStyle <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold")
bottomBorderStyle <- createStyle(border = "bottom", fontName = "Times New Roman", fontSize = 12)
myFontStyle <- createStyle(fontName = "Times New Roman", fontSize = 12)
addStyle(wb, "Sheet1", myFontStyle, rows = 1:(nrow(df) + 1), cols = 1:(ncol(df)), gridExpand = TRUE)
addStyle(wb, "Sheet1", mergeStyle, rows = 1, cols = 1:(ncol(df)), gridExpand = FALSE)
addStyle(wb, "Sheet1", boldStyle, rows = 2, cols = 1:(ncol(df)), gridExpand = FALSE)
addStyle(wb, "Sheet1", bottomBorderStyle, rows = nrow(df) + 2, cols = 1:(ncol(df) + 1), gridExpand = FALSE)
showGridLines(wb, "Sheet1", showGridLines = FALSE)
setColWidths(wb, "Sheet1", cols = 1:(ncol(df) + 1), widths = "auto")
setColWidths(wb, "Sheet1", cols = 1, widths = 50)
setColWidths(wb, "Sheet1", cols = 2, widths = 100)
saveWorkbook(wb, file.path(TAB_OUT, "Table S2. Hyperparameters for models.xlsx"), overwrite = TRUE)
cat(sprintf("[%s] PART F 完成:Table S2\n", format(Sys.time())))

####################################################################
## PART G. Table S3 Log-Loss(原 C15 verbatim logic,LightGBM 行剔除)
####################################################################
cat(sprintf("[%s] PART G:Table S3...\n", format(Sys.time())))
library(Metrics)
#### Training set ####
predtrain_dt$Group       <- ifelse(predtrain_dt$Group == Reference_Group, 0, 1)
predtrain_enet$Group     <- ifelse(predtrain_enet$Group == Reference_Group, 0, 1)
predtrain_knn$Group      <- ifelse(predtrain_knn$Group == Reference_Group, 0, 1)
predtrain_logistic$Group <- ifelse(predtrain_logistic$Group == Reference_Group, 0, 1)
predtrain_rf$Group       <- ifelse(predtrain_rf$Group == Reference_Group, 0, 1)
predtrain_rsvm$Group     <- ifelse(predtrain_rsvm$Group == Reference_Group, 0, 1)
predtrain_xgboost$Group  <- ifelse(predtrain_xgboost$Group == Reference_Group, 0, 1)
log_loss_train_dt       <- logLoss(actual = predtrain_dt$Group, predicted = predtrain_dt[[Pred_Analysis_Group]])
log_loss_train_enet     <- logLoss(actual = predtrain_enet$Group, predicted = predtrain_enet[[Pred_Analysis_Group]])
log_loss_train_knn      <- logLoss(actual = predtrain_knn$Group, predicted = predtrain_knn[[Pred_Analysis_Group]])
log_loss_train_logistic <- logLoss(actual = predtrain_logistic$Group, predicted = predtrain_logistic[[Pred_Analysis_Group]])
log_loss_train_rf       <- logLoss(actual = predtrain_rf$Group, predicted = predtrain_rf[[Pred_Analysis_Group]])
log_loss_train_rsvm     <- logLoss(actual = predtrain_rsvm$Group, predicted = predtrain_rsvm[[Pred_Analysis_Group]])
log_loss_train_xgboost  <- logLoss(actual = predtrain_xgboost$Group, predicted = predtrain_xgboost[[Pred_Analysis_Group]])

#### Validation set ####
predtest_dt$Group       <- ifelse(predtest_dt$Group == Reference_Group, 0, 1)
predtest_enet$Group     <- ifelse(predtest_enet$Group == Reference_Group, 0, 1)
predtest_knn$Group      <- ifelse(predtest_knn$Group == Reference_Group, 0, 1)
predtest_logistic$Group <- ifelse(predtest_logistic$Group == Reference_Group, 0, 1)
predtest_rf$Group       <- ifelse(predtest_rf$Group == Reference_Group, 0, 1)
predtest_rsvm$Group     <- ifelse(predtest_rsvm$Group == Reference_Group, 0, 1)
predtest_xgboost$Group  <- ifelse(predtest_xgboost$Group == Reference_Group, 0, 1)
(log_loss_test_dt       <- logLoss(actual = predtest_dt$Group, predicted = predtest_dt[[Pred_Analysis_Group]]))
(log_loss_test_enet     <- logLoss(actual = predtest_enet$Group, predicted = predtest_enet[[Pred_Analysis_Group]]))
(log_loss_test_knn      <- logLoss(actual = predtest_knn$Group, predicted = predtest_knn[[Pred_Analysis_Group]]))
(log_loss_test_logistic <- logLoss(actual = predtest_logistic$Group, predicted = predtest_logistic[[Pred_Analysis_Group]]))
(log_loss_test_rf       <- logLoss(actual = predtest_rf$Group, predicted = predtest_rf[[Pred_Analysis_Group]]))
(log_loss_test_rsvm     <- logLoss(actual = predtest_rsvm$Group, predicted = predtest_rsvm[[Pred_Analysis_Group]]))
(log_loss_test_xgboost  <- logLoss(actual = predtest_xgboost$Group, predicted = predtest_xgboost[[Pred_Analysis_Group]]))

# Inf 处理(原 C15:64-69 same approach;p=0/1 精确退化时 log(0)→NaN)
# 工程适配:原脚本仅对污染代实测出现 NaN 的 RF/KNN 测试集两格做 epsilon 夹取;
# 本次用户划分下退化格变为 DT 测试/KNN 训练/RF 训练等,故将同一 1e-15 夹取
# 规则扩展至全部 14 格(同一公式,无口径变化,仅覆盖面随数据事实扩展)
epsilon <- 1e-15
clip_log <- function(frame, actual) {
  p <- pmax(pmin(frame[[Pred_Analysis_Group]], 1 - epsilon), epsilon)
  logLoss(actual = actual, predicted = p)
}
log_loss_train_dt       <- clip_log(predtrain_dt,       predtrain_dt$Group)
log_loss_train_enet     <- clip_log(predtrain_enet,     predtrain_enet$Group)
log_loss_train_knn      <- clip_log(predtrain_knn,      predtrain_knn$Group)
log_loss_train_logistic <- clip_log(predtrain_logistic, predtrain_logistic$Group)
log_loss_train_rf       <- clip_log(predtrain_rf,       predtrain_rf$Group)
log_loss_train_rsvm     <- clip_log(predtrain_rsvm,     predtrain_rsvm$Group)
log_loss_train_xgboost  <- clip_log(predtrain_xgboost,  predtrain_xgboost$Group)
log_loss_test_dt        <- clip_log(predtest_dt,        predtest_dt$Group)
log_loss_test_enet      <- clip_log(predtest_enet,      predtest_enet$Group)
log_loss_test_knn       <- clip_log(predtest_knn,       predtest_knn$Group)
log_loss_test_logistic  <- clip_log(predtest_logistic,  predtest_logistic$Group)
log_loss_test_rf        <- clip_log(predtest_rf,        predtest_rf$Group)
log_loss_test_rsvm      <- clip_log(predtest_rsvm,      predtest_rsvm$Group)
log_loss_test_xgboost   <- clip_log(predtest_xgboost,   predtest_xgboost$Group)

df <- data.frame(
  Model = c("DT", "ENet", "KNN", "Logistic", "RF", "RSVM", "XGBoost"),
  Log_Loss_Train = c(log_loss_train_dt, log_loss_train_enet, log_loss_train_knn,
                     log_loss_train_logistic, log_loss_train_rf, log_loss_train_rsvm,
                     log_loss_train_xgboost),
  Log_Loss_Test = c(log_loss_test_dt, log_loss_test_enet, log_loss_test_knn,
                    log_loss_test_logistic, log_loss_test_rf, log_loss_test_rsvm,
                    log_loss_test_xgboost)
)
print(df)

wb <- createWorkbook()
addWorksheet(wb, "Sheet1")
writeData(wb, "Sheet1", df, startRow = 2, startCol = 1, rowNames = FALSE)
writeData(wb, "Sheet1", "Table S3. Log-Loss comparison of different machine learning models in the training and validation sets", startRow = 1, startCol = 1)
mergeCells(wb, "Sheet1", cols = 1:(ncol(df) + 1), rows = 1)
mergeStyle <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold",
                          border = "bottom", halign = "center", valign = "center")
boldStyle <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold")
bottomBorderStyle <- createStyle(border = "bottom", fontName = "Times New Roman", fontSize = 12)
myFontStyle <- createStyle(fontName = "Times New Roman", fontSize = 12)
addStyle(wb, "Sheet1", myFontStyle, rows = 1:(nrow(df) + 1), cols = 1:(ncol(df)), gridExpand = TRUE)
addStyle(wb, "Sheet1", mergeStyle, rows = 1, cols = 1:(ncol(df)), gridExpand = FALSE)
addStyle(wb, "Sheet1", boldStyle, rows = 2, cols = 1:(ncol(df)), gridExpand = FALSE)
addStyle(wb, "Sheet1", bottomBorderStyle, rows = nrow(df) + 2, cols = 1:(ncol(df) + 1), gridExpand = FALSE)
showGridLines(wb, "Sheet1", showGridLines = FALSE)
setColWidths(wb, "Sheet1", cols = 1:(ncol(df) + 1), widths = "auto")
setColWidths(wb, "Sheet1", cols = 1, widths = 30)
setColWidths(wb, "Sheet1", cols = 2, widths = 40)
setColWidths(wb, "Sheet1", cols = 3, widths = 40)
saveWorkbook(wb, file.path(TAB_OUT, "Table S3. Log-Loss comparison of different machine learning models in the training and validation sets.xlsx"), overwrite = TRUE)
cat(sprintf("[%s] PART G 完成:Table S3\n", format(Sys.time())))

####################################################################
## PART H. Table S4/S5 DeLong(原 C16 verbatim logic,eval/pred 中 LightGBM 引用剔除)
####################################################################
cat(sprintf("[%s] PART H:Table S4/S5 DeLong...\n", format(Sys.time())))
library(pROC)
# 原脚本为独立进程(rm(list=ls()) 后自行 list.files(cls2) 重载,Group 为因子);
# C31 同进程串联,PART G 已把 Group 改 0/1,此处按原架构重载新鲜对象
for (m in c("dt","enet","knn","logistic","rf","rsvm","xgboost")) {
  load(file.path("cls2_clean_result", paste0("evalresult_", m, "_clean.RData")), .GlobalEnv)
}
models <- c("DT", "ENet", "KNN", "Logistic", "RF", "RSVM", "XGBoost")

#### Training set ####
predtrain_dt$Group       <- ifelse(predtrain_dt$Group == Reference_Group, 0, 1)
predtrain_enet$Group     <- ifelse(predtrain_enet$Group == Reference_Group, 0, 1)
predtrain_knn$Group      <- ifelse(predtrain_knn$Group == Reference_Group, 0, 1)
predtrain_logistic$Group <- ifelse(predtrain_logistic$Group == Reference_Group, 0, 1)
predtrain_rf$Group       <- ifelse(predtrain_rf$Group == Reference_Group, 0, 1)
predtrain_rsvm$Group     <- ifelse(predtrain_rsvm$Group == Reference_Group, 0, 1)
predtrain_xgboost$Group  <- ifelse(predtrain_xgboost$Group == Reference_Group, 0, 1)
train_predictions <- list()
train_predictions[["DT"]]       <- predtrain_dt[[Pred_Analysis_Group]]
train_predictions[["ENet"]]     <- predtrain_enet[[Pred_Analysis_Group]]
train_predictions[["KNN"]]      <- predtrain_knn[[Pred_Analysis_Group]]
train_predictions[["Logistic"]] <- predtrain_logistic[[Pred_Analysis_Group]]
train_predictions[["RF"]]       <- predtrain_rf[[Pred_Analysis_Group]]
train_predictions[["RSVM"]]     <- predtrain_rsvm[[Pred_Analysis_Group]]
train_predictions[["XGBoost"]]  <- predtrain_xgboost[[Pred_Analysis_Group]]
train_true_labels <- list()
train_true_labels[["DT"]]       <- predtrain_dt$Group
train_true_labels[["ENet"]]     <- predtrain_enet$Group
train_true_labels[["KNN"]]      <- predtrain_knn$Group
train_true_labels[["Logistic"]] <- predtrain_logistic$Group
train_true_labels[["RF"]]       <- predtrain_rf$Group
train_true_labels[["RSVM"]]     <- predtrain_rsvm$Group
train_true_labels[["XGBoost"]]  <- predtrain_xgboost$Group

train_results <- data.frame(
  `New model - Baseline model` = character(),
  `New model` = character(),
  `Baseline model` = character(),
  `Difference of AUC` = numeric(),
  `95% CI` = character(),
  `Z statistic` = numeric(),
  `P value` = numeric()
)
num_models <- length(models)
for (i in 1:(num_models - 1)) {
  for (j in (i + 1):num_models) {
    new_model <- models[i]; baseline_model <- models[j]
    roc_new <- roc(train_true_labels[[new_model]], train_predictions[[new_model]])
    roc_baseline <- roc(train_true_labels[[baseline_model]], train_predictions[[baseline_model]])
    test_result <- roc.test(roc_new, roc_baseline, method = "delong")
    auc_difference <- pROC::auc(roc_new) - pROC::auc(roc_baseline)
    ci <- sprintf("%.3f ~ %.3f", test_result$conf.int[1], test_result$conf.int[2])
    new_row <- data.frame(
      `New model - Baseline model` = paste(new_model, "-", baseline_model),
      `New model` = pROC::auc(roc_new),
      `Baseline model` = pROC::auc(roc_baseline),
      `Difference of AUC` = auc_difference,
      `95% CI` = ci,
      `Z statistic` = test_result$statistic,
      `P value` = test_result$p.value
    )
    train_results <- rbind(train_results, new_row)
  }
}
print(train_results)
df <- train_results
colnames(df) <- c("New model-Baseline model", "New model", "Baseline model",
                  "Difference of AUC", "95% CI", "Z statistic", "P value")
# 补 BH 校正列(对齐交付版 8 列;由本表 21 对 P 值 p.adjust 现算,按 BH 值判 < 0.001)
.bhv <- p.adjust(df$`P value`, method = "BH")
df$`P value (BH-adjusted)` <- ifelse(.bhv < 0.001, "< 0.001",
                                     format(round(.bhv, 3), nsmall = 3))
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "Sheet1")
writeData(wb, "Sheet1", df, startRow = 2, startCol = 1, rowNames = FALSE)
writeData(wb, "Sheet1", "Table S4. Delong test results of AUC differences between various machine learning models in the training set", startRow = 1, startCol = 1)
mergeCells(wb, "Sheet1", cols = 1:(ncol(df) + 1), rows = 1)
mergeStyle <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold",
                          border = "bottom", halign = "center", valign = "center")
boldStyle <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold")
bottomBorderStyle <- createStyle(border = "bottom", fontName = "Times New Roman", fontSize = 12)
myFontStyle <- createStyle(fontName = "Times New Roman", fontSize = 12)
addStyle(wb, "Sheet1", myFontStyle, rows = 1:(nrow(df) + 1), cols = 1:(ncol(df)), gridExpand = TRUE)
addStyle(wb, "Sheet1", mergeStyle, rows = 1, cols = 1:(ncol(df)), gridExpand = FALSE)
addStyle(wb, "Sheet1", boldStyle, rows = 2, cols = 1:(ncol(df)), gridExpand = FALSE)
addStyle(wb, "Sheet1", bottomBorderStyle, rows = nrow(df) + 2, cols = 1:(ncol(df) + 1), gridExpand = FALSE)
showGridLines(wb, "Sheet1", showGridLines = FALSE)
setColWidths(wb, "Sheet1", cols = 1:(ncol(df) + 1), widths = "auto")
setColWidths(wb, "Sheet1", cols = 1, widths = 30)
setColWidths(wb, "Sheet1", cols = 2, widths = 20)
setColWidths(wb, "Sheet1", cols = 3, widths = 20)
openxlsx::saveWorkbook(wb, file.path(TAB_OUT, "Table S4. DeLong test results of AUC differences between various machine learning models in the training set.xlsx"), overwrite = TRUE)

#### Validation set ####
predtest_dt$Group       <- ifelse(predtest_dt$Group == Reference_Group, 0, 1)
predtest_enet$Group     <- ifelse(predtest_enet$Group == Reference_Group, 0, 1)
predtest_knn$Group      <- ifelse(predtest_knn$Group == Reference_Group, 0, 1)
predtest_logistic$Group <- ifelse(predtest_logistic$Group == Reference_Group, 0, 1)
predtest_rf$Group       <- ifelse(predtest_rf$Group == Reference_Group, 0, 1)
predtest_rsvm$Group     <- ifelse(predtest_rsvm$Group == Reference_Group, 0, 1)
predtest_xgboost$Group  <- ifelse(predtest_xgboost$Group == Reference_Group, 0, 1)
test_predictions <- list()
test_predictions[["DT"]]       <- predtest_dt[[Pred_Analysis_Group]]
test_predictions[["ENet"]]     <- predtest_enet[[Pred_Analysis_Group]]
test_predictions[["KNN"]]      <- predtest_knn[[Pred_Analysis_Group]]
test_predictions[["Logistic"]] <- predtest_logistic[[Pred_Analysis_Group]]
test_predictions[["RF"]]       <- predtest_rf[[Pred_Analysis_Group]]
test_predictions[["RSVM"]]     <- predtest_rsvm[[Pred_Analysis_Group]]
test_predictions[["XGBoost"]]  <- predtest_xgboost[[Pred_Analysis_Group]]
test_true_labels <- list()
test_true_labels[["DT"]]       <- predtest_dt$Group
test_true_labels[["ENet"]]     <- predtest_enet$Group
test_true_labels[["KNN"]]      <- predtest_knn$Group
test_true_labels[["Logistic"]] <- predtest_logistic$Group
test_true_labels[["RF"]]       <- predtest_rf$Group
test_true_labels[["RSVM"]]     <- predtest_rsvm$Group
test_true_labels[["XGBoost"]]  <- predtest_xgboost$Group

test_results <- data.frame(
  `New model - Baseline model` = character(),
  `New model` = character(),
  `Baseline model` = character(),
  `Difference of AUC` = numeric(),
  `95% CI` = character(),
  `Z statistic` = numeric(),
  `P value` = numeric()
)
for (i in 1:(num_models - 1)) {
  for (j in (i + 1):num_models) {
    new_model <- models[i]; baseline_model <- models[j]
    roc_new <- roc(test_true_labels[[new_model]], test_predictions[[new_model]])
    roc_baseline <- roc(test_true_labels[[baseline_model]], test_predictions[[baseline_model]])
    test_result <- roc.test(roc_new, roc_baseline, method = "delong")
    auc_difference <- pROC::auc(roc_new) - pROC::auc(roc_baseline)
    ci <- sprintf("%.3f ~ %.3f", test_result$conf.int[1], test_result$conf.int[2])
    new_row <- data.frame(
      `New model - Baseline model` = paste(new_model, "-", baseline_model),
      `New model` = pROC::auc(roc_new),
      `Baseline model` = pROC::auc(roc_baseline),
      `Difference of AUC` = auc_difference,
      `95% CI` = ci,
      `Z statistic` = test_result$statistic,
      `P value` = test_result$p.value
    )
    test_results <- rbind(test_results, new_row)
  }
}
print(test_results)
df <- test_results
colnames(df) <- c("New model-Baseline model", "New model", "Baseline model",
                  "Difference of AUC", "95% CI", "Z statistic", "P value")
# 补 BH 校正列(同 S4)
.bhv <- p.adjust(df$`P value`, method = "BH")
df$`P value (BH-adjusted)` <- ifelse(.bhv < 0.001, "< 0.001",
                                     format(round(.bhv, 3), nsmall = 3))
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "Sheet1")
writeData(wb, "Sheet1", df, startRow = 2, startCol = 1, rowNames = FALSE)
writeData(wb, "Sheet1", "Table S5. Delong test results of AUC differences between various machine learning models in the validation set", startRow = 1, startCol = 1)
mergeCells(wb, "Sheet1", cols = 1:(ncol(df) + 1), rows = 1)
mergeStyle <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold",
                          border = "bottom", halign = "center", valign = "center")
boldStyle <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold")
bottomBorderStyle <- createStyle(border = "bottom", fontName = "Times New Roman", fontSize = 12)
myFontStyle <- createStyle(fontName = "Times New Roman", fontSize = 12)
addStyle(wb, "Sheet1", myFontStyle, rows = 1:(nrow(df) + 1), cols = 1:(ncol(df)), gridExpand = TRUE)
addStyle(wb, "Sheet1", mergeStyle, rows = 1, cols = 1:(ncol(df)), gridExpand = FALSE)
addStyle(wb, "Sheet1", boldStyle, rows = 2, cols = 1:(ncol(df)), gridExpand = FALSE)
addStyle(wb, "Sheet1", bottomBorderStyle, rows = nrow(df) + 2, cols = 1:(ncol(df) + 1), gridExpand = FALSE)
showGridLines(wb, "Sheet1", showGridLines = FALSE)
setColWidths(wb, "Sheet1", cols = 1:(ncol(df) + 1), widths = "auto")
setColWidths(wb, "Sheet1", cols = 1, widths = 30)
setColWidths(wb, "Sheet1", cols = 2, widths = 20)
setColWidths(wb, "Sheet1", cols = 3, widths = 20)
openxlsx::saveWorkbook(wb, file.path(TAB_OUT, "Table S5. DeLong test results of AUC differences between various machine learning models in the validation set.xlsx"), overwrite = TRUE)
cat(sprintf("[%s] PART H 完成:Table S4/S5\n", format(Sys.time())))

####################################################################

####################################################################
## PART J. Table 5(交付版式:5A 训练 + 5B 验证 + 3 Notes;Notes 数字如实生成)
####################################################################
cat(sprintf("[%s] PART J:Table 5...\n", format(Sys.time())))
ev_all <- bind_rows(eval_dt, eval_enet, eval_knn, eval_logistic, eval_rf, eval_rsvm, eval_xgboost)
mk_t5 <- function(ds) {
  ev_all %>%
    dplyr::filter(dataset == ds, .metric %in% c("roc_auc", "accuracy", "sens", "spec", "f_meas")) %>%
    dplyr::select(model, .metric, .estimate) %>%
    tidyr::pivot_wider(names_from = .metric, values_from = .estimate) %>%
    dplyr::slice(match(Model_Name_Vector, model)) %>%
    dplyr::mutate(dplyr::across(dplyr::where(is.numeric), ~ round(.x, 3))) %>%
    dplyr::rename(Model = model, AUC = roc_auc, Accuracy = accuracy,
                  Specificity = spec, Sensitivity = sens, F1 = f_meas) %>%
    dplyr::select(Model, AUC, Accuracy, Specificity, Sensitivity, F1)
}
t5a <- mk_t5("train"); t5b <- mk_t5("test")
stopifnot(nrow(t5a) == 7, nrow(t5b) == 7, !any(is.na(t5a[, -1])), !any(is.na(t5b[, -1])))
# 最优模型选择一律用全精度(显示值 3 位舍入并列时如实写并列)
mk_t5_full <- function(ds) {
  ev_all %>%
    dplyr::filter(dataset == ds, .metric %in% c("roc_auc", "accuracy", "sens", "spec", "f_meas")) %>%
    dplyr::select(model, .metric, .estimate) %>%
    tidyr::pivot_wider(names_from = .metric, values_from = .estimate) %>%
    dplyr::slice(match(Model_Name_Vector, model)) %>%
    dplyr::rename(Model = model, AUC = roc_auc, Accuracy = accuracy, Specificity = spec,
                  Sensitivity = sens, F1 = f_meas) %>%
    dplyr::select(Model, AUC, Accuracy, Specificity, Sensitivity, F1)
}
t5b_full <- mk_t5_full("test")
stopifnot(all(abs(t5b_full[, -1] - t5b[, -1]) < 5e-4))
ord_auc <- order(-t5b_full$AUC)
i_auc <- ord_auc[1]; i_f1 <- which.max(t5b_full$F1); i_sens <- which.max(t5b_full$Sensitivity)
auc_gap <- t5b_full$AUC[ord_auc[1]] - t5b_full$AUC[ord_auc[2]]
auc_txt <- if (auc_gap < 5e-4) {
  tied <- sort(c(t5b_full$Model[ord_auc[1]], t5b_full$Model[ord_auc[2]]))
  sprintf("%s and %s achieved the highest validation AUC (%.3f)", tied[1], tied[2], t5b$AUC[i_auc])
} else {
  sprintf("the %s retained the highest validation AUC (%.3f)", t5b$Model[i_auc], t5b$AUC[i_auc])
}
note1 <- sprintf(paste0("Note 1: The event (positive) class is HR-HPV positivity (High_Risk); sensitivity, ",
                        "specificity and F1 are computed with HR-HPV positivity as the positive event, and all values ",
                        "are shown to 3 decimals. Accordingly, %s; validation F1 was highest for %s (%.3f), ",
                        "whereas validation sensitivity was highest for %s (%.3f)."),
                 auc_txt, t5b$Model[i_f1], t5b$F1[i_f1], t5b$Model[i_sens], t5b$Sensitivity[i_sens])
note2 <- paste0("Note 2: Accuracy, sensitivity, specificity and F1 were computed at the classification ",
                "threshold determined by the Youden index on the training-set ROC curve of each model; the ",
                "internal validation set was not used to select thresholds. AUC is threshold-free.")
note3 <- "Note 3: 'Validation' (internal validation) is used consistently throughout instead of 'test'."
wb5 <- createWorkbook(); addWorksheet(wb5, "Sheet1")
t5_font  <- createStyle(fontName = "Times New Roman", fontSize = 12)
t5_title <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold", halign = "left")
t5_hdr   <- createStyle(fontName = "Times New Roman", fontSize = 12, textDecoration = "bold", halign = "center")
writeData(wb5, "Sheet1", "Table 5A. Performance comparison of Machine Learning Models Training", startRow = 1, startCol = 1, colNames = FALSE)
writeData(wb5, "Sheet1", t5a, startRow = 2, startCol = 1, rowNames = FALSE)
writeData(wb5, "Sheet1", "Table 5B. Performance comparison of Machine Learning Models Validation", startRow = 10, startCol = 1, colNames = FALSE)
writeData(wb5, "Sheet1", t5b, startRow = 11, startCol = 1, rowNames = FALSE)
writeData(wb5, "Sheet1", note1, startRow = 19, startCol = 1, colNames = FALSE)
writeData(wb5, "Sheet1", note2, startRow = 20, startCol = 1, colNames = FALSE)
writeData(wb5, "Sheet1", note3, startRow = 21, startCol = 1, colNames = FALSE)
addStyle(wb5, "Sheet1", t5_title, rows = c(1, 10), cols = 1, gridExpand = FALSE)
addStyle(wb5, "Sheet1", t5_hdr, rows = c(2, 11), cols = 1:6, gridExpand = TRUE)
addStyle(wb5, "Sheet1", t5_font, rows = 3:21, cols = 1:6, gridExpand = TRUE)
setColWidths(wb5, "Sheet1", cols = 1:6, widths = "auto")
saveWorkbook(wb5, file.path(TAB_OUT, "Table 5. Performance comparison of Machine Learning Models-Train.xlsx"), overwrite = TRUE)
cat(sprintf("[%s] PART J 完成:Table 5(交付版式);验证 AUC 最优 = %s (%.3f)\n",
    format(Sys.time()), t5b$Model[i_auc], t5b$AUC[i_auc]))
cat(sprintf("[%s] C33 全部完成:Fig4(pdf+tif)→ %s;Table 5/S2-S5 → %s\n", format(Sys.time()), FIG_OUT, TAB_OUT))
