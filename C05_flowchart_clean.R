################################################################################
#  C05_flowchart_clean.R —— 2026-12-15(delivered-result 干净口径包)v3
#  Figure 1. Flowchart of sample selection(交付命名,pdf+tif)
#  纳排段verbatim logic保留;其后按干净管线补足:先分层划分(seed 42)→ 组内插补
#  (m=5 CART)→ 训练集内特征筛选(11 特征)→ 7 模型训练 → 内部验证评估。
#  全部盒子单一数据表统一管理,衬线字体,黑白+淡色。
################################################################################

rm(list = ls()); gc()
FIG_OUT <- "../../result/Figures"
dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)
library(ggplot2)

# cx, cy, w, h, 标签, 填充, 字号
B <- data.frame(
  cx = c(6.0, 6.0, 10.3, 3.9, 8.1, 6.0, 3.9, 8.1, 6.0, 6.0, 6.0, 6.0),
  cy = c(14.0, 12.6, 13.3, 11.2, 11.2, 9.8, 8.4, 8.4, 7.0, 5.6, 4.1, 2.7),
  w  = c(4.2, 4.2, 3.6, 3.4, 3.4, 5.4, 3.8, 3.8, 7.2, 7.4, 6.6, 5.2),
  h  = c(0.9, 0.9, 1.5, 0.9, 0.9, 0.9, 1.0, 1.0, 0.9, 1.2, 0.9, 0.9),
  fill = c("white","white","#F2F2F2","white","white","#EDF3FA","#EDF3FA","#EDF3FA","white","white","white","#FDF3E3"),
  size = c(3.2, 3.2, 2.55, 3.1, 3.1, 3.1, 3.0, 3.0, 3.1, 3.0, 3.1, 3.2),
  label = c(
    "Total sample\n(N = 3,568)",
    "Final analytic sample\n(N = 3,403)",
    "Excluded missing core microecology indicators (n = 165):\nMissing Lactobacillus ratio;  Missing leukocyte esterase",
    "HR-HPV Positive\n(n = 765)",
    "Non-HR-HPV\n(n = 2,638)",
    "Stratified 8:2 train–validation partition (seed = 42)",
    "Training set\n(n = 2,723; HR-HPV+ 612)",
    "Internal validation set\n(n = 680; HR-HPV+ 153)",
    "Within-set multiple imputation (m = 5, CART),\nperformed separately within each set",
    "Feature selection in the training set only\nUnivariable screening → VIF → correlation filtering → Boruta\n(11 features retained)",
    "Seven machine learning models trained\n(10-fold CV; hyperparameter tuning in training set only)",
    "Evaluation on the internal validation set"))
B$y1 <- B$cy - B$h / 2; B$y2 <- B$cy + B$h / 2
B$x1 <- B$cx - B$w / 2; B$x2 <- B$cx + B$w / 2

# 箭头(起点在源盒底/侧,终点在目标盒顶/侧)
A <- data.frame(
  x1 = c(6.0, 6.0, 6.0, 3.9, 8.1, 6.0, 3.9, 8.1, 6.0, 6.0, 6.0),
  y1 = c(13.55, 12.15, 12.15, 10.75, 10.75, 9.35, 7.90, 7.90, 6.55, 5.00, 3.65),
  x2 = c(6.0, 6.0, 3.9, 5.2, 6.8, 3.9, 5.6, 6.4, 6.0, 6.0, 6.0),
  y2 = c(13.05, 11.65, 11.65, 10.25, 10.25, 8.90, 8.90, 8.90, 6.20, 4.55, 3.15))
A <- rbind(A, c(6.0, 13.55, 8.5, 13.30))   # 排除框支线(Total→Final 中点 → 排除框左缘)

p <- ggplot() +
  geom_rect(data = B, aes(xmin = x1, xmax = x2, ymin = y1, ymax = y2, fill = fill),
            colour = "black", linewidth = 0.6) +
  scale_fill_identity() +
  geom_text(data = B, aes(x = cx, y = cy, label = label, size = size),
            family = "serif", lineheight = 0.95) +
  geom_segment(data = A, aes(x = x1, y = y1, xend = x2, yend = y2),
               arrow = arrow(length = unit(0.09, "inches"), type = "closed"),
               linewidth = 0.55, colour = "black") +
  annotate("text", x = 10.3, y = 8.4,
           label = "Internal validation set: evaluation only\n(no role in imputation, feature\nselection, or tuning)",
           size = 2.6, family = "serif", fontface = "italic", colour = "#444444", lineheight = 0.95) +
  scale_size(range = c(2.5, 3.2)) +
  xlim(0.2, 12.4) + ylim(2.0, 14.7) +
  theme_void() + theme(legend.position = "none")

fig1_pdf <- file.path(FIG_OUT, "Figure 1. Flowchart of sample selection.pdf")
fig1_tif <- file.path(FIG_OUT, "Figure 1. Flowchart of sample selection.tif")
ggsave(fig1_pdf, p, width = 7.4, height = 9.4, device = cairo_pdf)
system2("pdftoppm", c("-tiff", "-r", "300", "-singlefile", shQuote(fig1_pdf), shQuote(tools::file_path_sans_ext(fig1_tif))))
if (file.exists(paste0(tools::file_path_sans_ext(fig1_tif), ".tiff")))
  file.rename(paste0(tools::file_path_sans_ext(fig1_tif), ".tiff"), fig1_tif)
cat("已生成:Figure 1. Flowchart of sample selection(pdf+tif)→ result/Figures\n")
