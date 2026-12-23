# =====================================================================
# C38_SHAP_final_grouped.R —— SHAP 按原始变量聚合版(
#   "能不能画成 11 个变量那种 别把他们的分类拆开")
# 口径:最终调参 XGBoost(去 nzv 重训版;C32 重训后 booster 同源);
#   独热列的 SHAP 按原始变量行级求和聚合(GroupedSHAP;SHAP 可加性保证聚合后
#   f(x) 不变),Age(连续)单列直取。去 nzv 后 11 个 Boruta 阳性指标全部在模
#   (25 独热列)→ 聚合后 = 11 个原始变量(SHAP 画 11 个)。
#   X = D03 第一完成集的原始变量列(Age 数值 + 10 个 factor,行序与 D01_baked
#   逐行对位[C00b 断言])。
# 呈现:变量名 = 交付版空格风格(Ureaplasma Urealyticum 等);瀑布/依赖显示原始取值(factor)。
# 版式:C34/C36 verbatim logic(A 重要性 show_numbers/B 蜂群/C 瀑布 row_id=1/D 9 panel
#   依赖;A-D 标签;合图;pdftoppm 200dpi tif)。
# 输出:覆盖 result/Figures/Figure 5(pdf+tif);审计件落 SHAP_final_grouped_20261216/。
# =====================================================================
rm(list = ls()); gc()
.ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE)
if (!length(.f)) stop('请用 Rscript 运行本脚本')
setwd(dirname(normalizePath(sub('^--file=', '', .f)[1])))
cat(sprintf("[%s] C38 启动,工作目录: %s\n", format(Sys.time()), getwd()))

suppressMessages({library(xgboost); library(shapviz); library(ggplot2); library(cowplot); library(workflows)})
FIG_OUT <- "../../result/Figures"
OUT_DIR <- "SHAP_final_grouped_20261216"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

load("../../Step06_Model/cls2_clean_result/D01_baked_clean_result.RData")
stopifnot(nrow(df_train) == 2723)
load("../../Step06_Model/cls2_clean_result/evalresult_xgboost_clean.RData")
booster <- workflows::extract_fit_engine(final_xgboost)

Final_Features <- setdiff(names(df_train), c("Disease", "Group"))
X21 <- df_train[, Final_Features]

# ---- 聚合映射(21 独热列 → 9 原始变量)----
GROUPS <- list(
  "Age"                    = "Age",
  "Chlamydia Trachomatis"  = c("Chlamydia_Trachomatis_negative","Chlamydia_Trachomatis_positive"),
  "Ureaplasma Urealyticum" = c("Ureaplasma_Urealyticum_negative","Ureaplasma_Urealyticum_positive"),
  "Neisseria Gonorrhoeae"  = c("Neisseria_Gonorrhoeae_negative","Neisseria_Gonorrhoeae_positive"),
  "Trichomonas"            = c("Trichomonas_negative","Trichomonas_positive"),
  "Bv Score"               = c("Bv_Score_normal","Bv_Score_moderate","Bv_Score_severe"),
  "Av Score"               = c("Av_Score_normal","Av_Score_mild"),
  "Ph Value"               = c("Ph_Value_normal","Ph_Value_abnormal"),
  "Leukocyte Esterase"     = c("Leukocyte_Esterase_negative","Leukocyte_Esterase_weak_positive","Leukocyte_Esterase_positive"),
  "Sialidase"              = c("Sialidase_negative","Sialidase_weak_positive","Sialidase_positive"),
  "Coccus"                 = c("Coccus_negative","Coccus_small_amount","Coccus_positive")
)   # 键 = 交付版显示名(空格风格);值 = bake 数据列名
stopifnot(sum(lengths(GROUPS)) == length(Final_Features),
          setequal(unlist(GROUPS), Final_Features))
SV <- get_shap_values(shapviz(booster, X_pred = data.matrix(X21), X = X21))
S_agg <- sapply(names(GROUPS), function(g) rowSums(SV[, GROUPS[[g]], drop = FALSE]))
stopifnot(ncol(S_agg) == 11)

# X = 原始变量(D03 第一完成集,行序与 df_train 一致)
load("../../Step01_RawData/D03_MI_within_sets.RData")
tr0 <- train_completed[[1]]
ORIG <- c("Age","Chlamydia_Trachomatis","Ureaplasma_Urealyticum","Neisseria_Gonorrhoeae","Trichomonas",
          "Bv_Score","Av_Score","Ph_Value","Leukocyte_Esterase","Sialidase","Coccus")
ORIG_DISP <- names(GROUPS)   # 显示名(交付版空格风格)
stopifnot(identical(as.character(tr0$Disease), as.character(df_train$Disease)))   # 行序对位断言
Xg <- tr0[, ORIG]
names(Xg) <- ORIG_DISP
Xg$Age <- as.numeric(Xg$Age)
Xg[["Chlamydia Trachomatis"]] <- factor(Xg[["Chlamydia Trachomatis"]])
Xg[["Ureaplasma Urealyticum"]] <- factor(Xg[["Ureaplasma Urealyticum"]])
Xg[["Neisseria Gonorrhoeae"]] <- factor(Xg[["Neisseria Gonorrhoeae"]], levels = c("negative","positive"))
Xg$Trichomonas <- factor(Xg$Trichomonas, levels = c("negative","positive"))
Xg[["Bv Score"]] <- factor(Xg[["Bv Score"]], levels = c("normal","moderate","severe"))
Xg[["Av Score"]] <- factor(Xg[["Av Score"]], levels = c("normal","mild"))
Xg[["Ph Value"]] <- factor(Xg[["Ph Value"]], levels = c("normal","abnormal"))
Xg[["Leukocyte Esterase"]] <- factor(Xg[["Leukocyte Esterase"]], levels = c("negative","weak_positive","positive"))
Xg$Sialidase <- factor(Xg$Sialidase, levels = c("negative","weak_positive","positive"))
Xg$Coccus <- factor(Xg$Coccus, levels = c("negative","small_amount","positive"))
# 取值显示层:下划线 → 空格(交付版风格;仅改 factor levels 显示,数据匹配已完成)
for (v in c("Neisseria Gonorrhoeae","Trichomonas","Leukocyte Esterase","Sialidase","Coccus"))
  levels(Xg[[v]]) <- gsub("_", " ", levels(Xg[[v]]))

shp <- shapviz(S_agg, X = Xg)

# ---- 重要性 csv(聚合 + 分列明细两份)----
agg_imp <- data.frame(feature = colnames(S_agg), mean_abs_shap = colMeans(abs(S_agg)))
agg_imp <- agg_imp[order(-agg_imp$mean_abs_shap), ]
write.csv(agg_imp, file.path(OUT_DIR, "SHAP_importance_final_grouped.csv"), row.names = FALSE)
col_imp <- data.frame(feature = colnames(SV), mean_abs_shap = colMeans(abs(SV)))
write.csv(col_imp[order(-col_imp$mean_abs_shap), ],
          file.path(OUT_DIR, "SHAP_importance_final_xgboost_columns.csv"), row.names = FALSE)
cat("聚合版 Top5:", paste(head(agg_imp$feature, 5), collapse=" > "), "\n")
print(agg_imp, row.names = FALSE, digits = 4)

p1 <- sv_importance(shp, show_numbers = TRUE)
p2 <- sv_importance(shp, kind = "bee")
# 图 C:选最终模型预测 HR-HPV 阳性概率最高的训练样本(交付版叙事same approach)
load("../../Step06_Model/cls2_clean_result/evalresult_xgboost_clean.RData")
pr_fin <- predtrain_xgboost$.pred_High_Risk
row_id_f <- which.max(pr_fin)
cat(sprintf("瀑布样本 row_id=%d,最终模型预测 P(HR-HPV+)=%.4f,真实结局=%s\n",
            row_id_f, pr_fin[row_id_f], as.character(df_train$Disease[row_id_f])))
p3 <- sv_waterfall(shp, row_id = row_id_f)
# D 面板:逐 panel 显式指定着色变量(shapviz 0.10.4 的 color_var="auto" 对全 factor X
#   退化为单色;交付版为彩色点+图例,故显式配对——按面板间最强关联选着色变量)
COLOR_PAIRS <- c(
  "Age" = "Ureaplasma Urealyticum", "Chlamydia Trachomatis" = "Ureaplasma Urealyticum",
  "Ureaplasma Urealyticum" = "Bv Score", "Neisseria Gonorrhoeae" = "Ureaplasma Urealyticum",
  "Trichomonas" = "Chlamydia Trachomatis", "Bv Score" = "Sialidase",
  "Av Score" = "Chlamydia Trachomatis", "Ph Value" = "Sialidase",
  "Leukocyte Esterase" = "Ureaplasma Urealyticum", "Sialidase" = "Ureaplasma Urealyticum",
  "Coccus" = "Age"
)
p4_list <- lapply(ORIG_DISP, function(v)
  sv_dependence(shp, v = v, color_var = COLOR_PAIRS[[v]]))
names(p4_list) <- ORIG_DISP
p4 <- cowplot::plot_grid(plotlist = p4_list, ncol = 4)

labels <- c("A", "B", "C", "D")
plots <- list(p1, p2, p3, p4)
labeled_plots <- lapply(seq_along(plots), function(i) {
  ggdraw(plots[[i]]) +
    draw_label(labels[i], x = 0.02, y = 0.98, hjust = 0, vjust = 1, size = 10, fontface = "bold")
})
combined_plot <- plot_grid(
  plot_grid(labeled_plots[[1]], labeled_plots[[2]], labeled_plots[[3]], ncol = 3),
  labeled_plots[[4]],
  ncol = 1,
  rel_heights = c(1, 1)
)
fig5_pdf <- file.path(FIG_OUT, "Figure 5. Global and local model explanation by the SHapley Additive exPlanation (SHAP) method.pdf")
fig5_tif <- file.path(FIG_OUT, "Figure 5. Global and local model explanation by the SHapley Additive exPlanation (SHAP) method.tif")
ggsave(fig5_pdf, combined_plot, width = 15, height = 19)
system2("pdftoppm", c("-tiff", "-r", "200", "-singlefile", shQuote(fig5_pdf), shQuote(tools::file_path_sans_ext(fig5_tif))))
if (file.exists(paste0(tools::file_path_sans_ext(fig5_tif), ".tiff")))
  file.rename(paste0(tools::file_path_sans_ext(fig5_tif), ".tiff"), fig5_tif)
ggsave(file.path(OUT_DIR, "Figure 5A SHAP grouped.pdf"), p1, width = 6, height = 6)
ggsave(file.path(OUT_DIR, "Figure 5B SHAP grouped.pdf"), p2, width = 6, height = 6)
ggsave(file.path(OUT_DIR, "Figure 5C SHAP grouped.pdf"), p3, width = 6, height = 6)
ggsave(file.path(OUT_DIR, "Figure 5D SHAP grouped.pdf"), p4, width = 15, height = 13)
cat(sprintf("[%s] C38 完成:Figure 5(原始变量聚合版)→ result/Figures;审计件 → %s\n", format(Sys.time()), OUT_DIR))
