rm(list = ls())
gc()

# ==============================================================================
# 0) 工作路径
# ==============================================================================
if (!requireNamespace("rstudioapi", quietly = TRUE)) install.packages("rstudioapi")
.ca <- commandArgs(FALSE); .f <- grep("^--file=", .ca, value = TRUE)
script_path <- dirname(normalizePath(sub("^--file=", "", .f[1])))
setwd(script_path)

# ==============================================================================
# 1) 安装并加载必要包
# ==============================================================================
cran_pkgs <- c("corrplot", "RColorBrewer")
for (p in cran_pkgs) {
  if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
}

library(corrplot)
library(RColorBrewer)

# ==============================================================================
# 2) 读取数据
# ==============================================================================
# —— 干净口径数据交换(2026-12-15):D03 组内插补池(先划分后插补)——
load("../../Step01_RawData/D03_MI_within_sets.RData")
data_imp <- rbind(train_completed[[1]], validation_completed[[1]])
load("D08_VIF_OK.RData")


data_imp <- data_imp[, intersect(c(VIF_OK), colnames(data_imp)), drop = FALSE]


# ==============================================================================
# 3) 指定变量类型
# ==============================================================================
factor_cols <- intersect(c(
  "Chlamydia_Trachomatis",
  "Ureaplasma_Urealyticum",
  "Neisseria_Gonorrhoeae",
  "Trichomonas",
  "Flora_Diversity",
  "Lactobacillus_Ratio",
  "Ph_Value"
), colnames(data_imp))

ordered_cols <- intersect(c(
  "Bv_Score",
  "Av_Score",
  "Leukocyte_Esterase",
  "Sialidase",
  "Coccus"
), colnames(data_imp))

numeric_cols <- intersect(c(
  "Age"
), colnames(data_imp))


df_sub <- data_imp

# ==============================================================================
# 4) 类型转换
# ==============================================================================
if (length(factor_cols) > 0) {
  df_sub[factor_cols] <- lapply(df_sub[factor_cols], function(x) {
    factor(trimws(as.character(x)))
  })
}

make_ordered_factor <- function(x) {
  x <- trimws(as.character(x))
  x[x %in% c("", "NA", "NaN")] <- NA
  
  levs <- unique(x[!is.na(x)])
  if (length(levs) > 0 && all(grepl("^[-+]?[0-9]+(\\.[0-9]+)?$", levs))) {
    levs <- as.character(sort(as.numeric(levs)))
  } else {
    levs <- sort(levs)
  }
  
  ordered(x, levels = levs)
}

if (length(ordered_cols) > 0) {
  df_sub[ordered_cols] <- lapply(df_sub[ordered_cols], make_ordered_factor)
}

if (length(numeric_cols) > 0) {
  df_sub[numeric_cols] <- lapply(df_sub[numeric_cols], function(x) {
    as.numeric(as.character(x))
  })
}

# ==============================================================================
# 5) 定义混合型变量关联度函数
# ==============================================================================
# 数值-数值：Spearman绝对相关
assoc_num_num <- function(x, y) {
  out <- suppressWarnings(cor(x, y, use = "pairwise.complete.obs", method = "spearman"))
  abs(as.numeric(out))
}

# 分类-分类：Cramer's V
assoc_cat_cat <- function(x, y) {
  ok <- complete.cases(x, y)
  x <- x[ok]
  y <- y[ok]
  
  if (length(x) == 0) return(NA_real_)
  x <- as.factor(x)
  y <- as.factor(y)
  
  if (nlevels(x) < 2 || nlevels(y) < 2) return(NA_real_)
  
  tab <- table(x, y)
  if (min(dim(tab)) < 2) return(NA_real_)
  
  chi2 <- suppressWarnings(chisq.test(tab, correct = FALSE)$statistic)
  n <- sum(tab)
  r <- nrow(tab)
  k <- ncol(tab)
  
  as.numeric(sqrt(chi2 / (n * min(r - 1, k - 1))))
}

# 数值-分类：Correlation Ratio (eta)
assoc_num_cat <- function(num_x, cat_y) {
  ok <- complete.cases(num_x, cat_y)
  num_x <- num_x[ok]
  cat_y <- cat_y[ok]
  
  if (length(num_x) == 0) return(NA_real_)
  
  cat_y <- as.factor(cat_y)
  if (nlevels(cat_y) < 2) return(NA_real_)
  
  grand_mean <- mean(num_x)
  group_means <- tapply(num_x, cat_y, mean)
  group_n <- tapply(num_x, cat_y, length)
  
  ss_between <- sum(group_n * (group_means - grand_mean)^2)
  ss_total <- sum((num_x - grand_mean)^2)
  
  if (ss_total == 0) return(NA_real_)
  
  sqrt(ss_between / ss_total)
}

is_numeric_var <- function(x) is.numeric(x) || is.integer(x)
is_cat_var <- function(x) is.factor(x) || is.character(x) || is.logical(x) || is.ordered(x)

# ==============================================================================
# 6) 构建关联矩阵
# ==============================================================================
var_names <- colnames(df_sub)
p <- length(var_names)

assoc_mat <- matrix(NA_real_, nrow = p, ncol = p)
rownames(assoc_mat) <- var_names
colnames(assoc_mat) <- var_names

for (i in 1:p) {
  for (j in i:p) {
    xi <- df_sub[[i]]
    xj <- df_sub[[j]]
    
    val <- NA_real_
    
    if (i == j) {
      val <- 1
    } else if (is_numeric_var(xi) && is_numeric_var(xj)) {
      val <- assoc_num_num(xi, xj)
    } else if (is_cat_var(xi) && is_cat_var(xj)) {
      val <- assoc_cat_cat(xi, xj)
    } else if (is_numeric_var(xi) && is_cat_var(xj)) {
      val <- assoc_num_cat(xi, xj)
    } else if (is_cat_var(xi) && is_numeric_var(xj)) {
      val <- assoc_num_cat(xj, xi)
    }
    
    assoc_mat[i, j] <- val
    assoc_mat[j, i] <- val
  }
}

# ==============================================================================
# 7) 缩短标签名称(核心！)
# ==============================================================================
# short_names <- c(
#   "Disease" = "Disease",
#   "Age" = "Age",
#   "Gender" = "Gender",
#   "Smoking_History" = "Smoking",
#   "Alcohol_History" = "Alcohol",
#   "Hypertension" = "HTN",
#   "Coronary_Heart_Disease" = "CHD",
#   "Cerebral_Infarction" = "CI",
#   "AISI" = "AISI",
#   "Total_Cholesterol" = "TC",
#   "PT" = "PT",
#   "APTT" = "APTT",
#   "Fibrinogen" = "Fib",
#   "Atrial_Enlargement_Qualitative" = "Atr_Enlarge",
#   "Atrial_Fibrillation_Qualitative" = "AF",
#   "Periventricular_White_Matter_Grading" = "PVWM",
#   "Deep_White_Matter_Grading" = "DWM",
#   "Microbleed_Grading" = "Microbleed"
# )
# 
# new_names <- colnames(assoc_mat)
# new_names[new_names %in% names(short_names)] <- short_names[new_names[new_names %in% names(short_names)]]
# 
# rownames(assoc_mat) <- new_names
# colnames(assoc_mat) <- new_names

# ==============================================================================
# 8) 绘图
# ==============================================================================
col_palette <- colorRampPalette(c("#FFFFFF", "#DCEAF6", "#6BAED6", "#2171B5"))(200)

FIG_OUT <- "../../result/Figures"; dir.create(FIG_OUT, recursive = TRUE, showWarnings = FALSE)
pdf(file.path(FIG_OUT, "Figure 2. Association heatmap.pdf"), width = 12, height = 10)

corrplot(
  assoc_mat,
  method = "circle",
  type = "upper",
  order = "original",
  col = col_palette,
  is.corr = FALSE,
  cl.lim = c(0, 1),
  col.lim = c(0, 1),
  
  # 数值显示
  addCoef.col = "black",
  number.cex = 0.55,
  
  # 标签显示
  tl.col = "black",
  tl.cex = 1.0,
  tl.srt = 35,
  tl.offset = 0.5,
  
  diag = TRUE,
  mar = c(1, 1, 3, 1)
)

title("Association Heatmap for Mixed Variables", line = 1)
dev.off()
system2("pdftoppm", c("-tiff", "-r", "300", "-singlefile",
  shQuote(file.path(FIG_OUT, "Figure 2. Association heatmap.pdf")),
  shQuote(sub("\\.pdf$", "", file.path(FIG_OUT, "Figure 2. Association heatmap.pdf")))))
if (file.exists(file.path(FIG_OUT, "Figure 2. Association heatmap.tiff")))
  file.rename(file.path(FIG_OUT, "Figure 2. Association heatmap.tiff"), file.path(FIG_OUT, "Figure 2. Association heatmap.tif"))
cat("已生成:Figure 2. Association heatmap(pdf+tif)→ result/Figures\n")

