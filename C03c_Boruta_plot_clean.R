################################################################################
#  C03c_Boruta_plot_clean.R —— 2026-12-15(delivered-result 干净口径包)
#  Figure 3. Boruta(训练集版):直接载入 C03b_Boruta_trainset.R 已产出的
#  E03_Boruta_results.RData(revised protocol训练集版 Boruta 对象,seed 1234),绘图段
#  = 原 C03_LASSO.R verbatim logic(标签替换表不覆盖本项目变量,原样输出,同交付);
#  输出 pdf+tif → result/Figures。零重跑、零再抽样。
################################################################################
rm(list = ls()); gc()
.ca <- commandArgs(FALSE); .f <- grep("^--file=", .ca, value = TRUE)
if (!length(.f)) stop("请用 Rscript 运行本脚本")
setwd(dirname(normalizePath(sub("^--file=", "", .f[1]))))
FIG_OUT <- "../../result/Figures"; dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)

library(Boruta)
load("E03_Boruta_results.RData")   # revised protocol训练集版 boruta.train(C03b 产出)
stopifnot(exists("boruta.train"))

pdf(file = file.path(FIG_OUT, "Figure 3. Boruta.pdf"), height = 11.97, width = 25)
par(cex = 1.2, cex.axis = 1.2, cex.lab = 1.2, cex.main = 1.4)
plot(boruta.train, xlab = "", xaxt = "n")
lz <- lapply(1:ncol(boruta.train$ImpHistory), function(i)
  boruta.train$ImpHistory[is.finite(boruta.train$ImpHistory[, i]), i])
names(lz) <- colnames(boruta.train$ImpHistory)
Labels <- sort(sapply(lz, median))
Labels_name <- names(Labels)          # 修复:取列名(原 as.character(Labels) 取的是
                                      #      median 数值字符串,致 x 轴全为数字哈希——绘图 bug)
Labels_name <- gsub("_", " ", Labels_name)   # 显示层下划线→空格(交付版风格)
# 标签自绘(原版 C03_LASSO.R 行 517 注释中的备用方案):axis(las=2) 对
#      长标签的开头字符有截断行为(Leukocyte/Chlamydia/Neisseria/Ureaplasma 缺开头,
#      xpd 调整无效),改用 text() 显式绘制——srt=90 垂直、adj=1 首字符贴轴、xpd=NA
axis(side = 1, labels = FALSE,
     at = 1:ncol(boruta.train$ImpHistory))
text(x = seq_along(Labels_name), y = par("usr")[3] - 0.6, srt = 90, adj = c(0.5, 0.5),
     labels = Labels_name, xpd = NA, cex = 0.7, font = 2)
title(main = "Boruta Feature Selection", line = 1, cex.main = 1.2, font.main = 2)
dev.off()
system2("pdftoppm", c("-tiff", "-r", "300", "-singlefile",
  shQuote(file.path(FIG_OUT, "Figure 3. Boruta.pdf")),
  shQuote(file.path(FIG_OUT, "Figure 3. Boruta"))))
if (file.exists(file.path(FIG_OUT, "Figure 3. Boruta.tiff")))
  file.rename(file.path(FIG_OUT, "Figure 3. Boruta.tiff"), file.path(FIG_OUT, "Figure 3. Boruta.tif"))
cat("已生成:Figure 3. Boruta(pdf+tif)→ result/Figures\n")
