
rm(list = ls())
gc()

.ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE)
if (!length(.f)) stop('请用 Rscript 运行本脚本')
script_path <- dirname(normalizePath(sub('^--file=', '', .f[1])))
setwd(script_path) # 设定当前文件目录为工作路径

# 加载 extrafont 包
#字体包 生成的pdf字体应为Times New Roman
library(tidyverse)
library(extrafont) 
library(gtsummary)
library(dplyr)

# 导入字体
# 只需运行一次，导入系统字体
#font_import() 
# 确保字体在PDF中可用
loadfonts(device = "pdf")  
# 查看系统中可用的字体
fonts()  
source("../RDATA/initConfig.R")
source("../RDATA/table_style.R")

###检查正态分布
# —— 干净口径数据交换(2026-12-15):D03 组内插补池,列集/列序对齐交付口径 ——
load('../Step01_RawData/D01_AfterMI_Data.RData')            # 仅取交付口径的列序(33 列,无 Cleanliness)
OLD_ORDER <- names(data_imp)
load('../Step01_RawData/D03_MI_within_sets.RData')          # 干净链:先划分后组内插补
data_imp <- rbind(train_completed[[1]], validation_completed[[1]])
stopifnot(!any(is.na(data_imp[, OLD_ORDER])))
data_imp <- data_imp[, OLD_ORDER]
cat("干净池:", dim(data_imp)[1], "x", dim(data_imp)[2], "(列序=交付口径)\n")

# —— 交付格式惯例(与交付版逐项对齐)——
for (cc in setdiff(names(data_imp), "Disease")) {
  if (is.factor(data_imp[[cc]])) levels(data_imp[[cc]]) <- gsub("_", " ", levels(data_imp[[cc]]))
}
names(data_imp) <- gsub("_", " ", names(data_imp))
data_imp$Disease <- factor(data_imp$Disease,
                           levels = c("Non_High_Risk", "High_Risk"),
                           labels = c("HR-HPV Negative", "HR-HPV Positive"))
colnames(data_imp)

df <- data_imp

table(df$Disease)


#####


#####调整顺序
colnames(df)

(continuous_vars <- df %>%
    dplyr::select(where(is.numeric)) %>%  # 选择数值型变量
    names())

normality_results <- sapply(df[continuous_vars], function(x) {
  if (length(x) >= 3 && length(x) <= 5000) {  # Shapiro检验要求3 ≤ n ≤ 5000
    shapiro.test(x)$p.value
  } else {
    NA  # 样本量超出范围时标记为NA
  }
})
# 结果整理为数据框
normality_df <- data.frame(
  Variable = continuous_vars,
  P_Value = normality_results,
  Is_Normal = ifelse(normality_results > 0.05, "Yes", "No")
)
non_normal_vars <- normality_df %>%filter(Is_Normal == "No") %>%pull(Variable)

###检查正态分布

tb <- df %>%
  tbl_summary(by = Disease,
              # include = -c('new_Weight','WTINT2YR','WTMEC2YR','SDMVSTRA','SDMVPSU'),  ###排除ID列不参与计算
              digits = list(all_continuous() ~ 2,all_categorical() ~ 2),
              statistic = list(
                all_continuous() ~ "{mean} ({sd})", #连续变量
                all_of(non_normal_vars)~"{median} ({p25}, {p75})",
                all_categorical() ~ "{n} ({p}%)"   #分类变量
              )) %>%
  add_p(pvalue_fun = ~ style_pvalue(.x, digits = 3)) %>% #指定了P值的显示格式为保留两位小数
  add_overall() %>%  #添加总体统计信息
  # add_n() %>%  #添加样本量
  modify_header(label ~ "**Variable**") %>% #修改表头标签格式
  # modify_spanning_header(c("stat_1", "stat_2") ~ "**Before PSM**") %>%  #合并列头
  modify_footnote(  #添加脚注说明数据格式
    all_stat_cols() ~ "Mean (sd) or Frequency (%)"
  ) %>%
  modify_caption("**Table 1. Baseline Characteristics of Participants Categorized by High-Risk Status**") %>% #修改表格标题(交付措辞)
  bold_labels()

print(tb)
wb_table1_title <- paste0("Table 1.Baseline Characteristics of Participants Categorized by ",Disease)


################table1 样式调整开始############################

tbl_df <- as.data.frame(tb)
# 非正态连续变量行:中位数剥 ".00"(交付惯例:31 (27.00, 36.00))
nn_rows <- which(tbl_df[[1]] %in% gsub("_", " ", non_normal_vars) | tbl_df[[1]] %in% non_normal_vars)
nn_level_rows <- unlist(lapply(nn_rows, function(r) {
  out <- c(); rr <- r + 1
  while (rr <= nrow(tbl_df) && !is.na(tbl_df[rr, 2]) && (is.na(tbl_df[rr, 1]) || tbl_df[rr, 1] == "")) { out <- c(out, rr); rr <- rr + 1 }
  out }))
tbl_df[nn_level_rows, 2:4] <- lapply(tbl_df[nn_level_rows, 2:4], function(x)
  ifelse(is.na(x), NA, gsub("^(\\d+)\\.00 ", "\\1 ", x)))
cat("中位数格式剥整行数:", length(nn_level_rows), "\n")

wb_table1 <- openxlsx::createWorkbook()

# 添加一个工作表
addWorksheet(wb_table1, "Sheet1")

# 交付格式:整数统计剥 ".00 "(计数/中位数);表头 col3/4 换行改双空格
tbl_df[, 2:4] <- lapply(tbl_df[, 2:4], function(x) ifelse(is.na(x), NA, gsub("\\.00 \\(", " (", x)))
nm <- names(tbl_df)
nm[grepl("HR-HPV", nm)] <- ifelse(grepl("Positive", nm), gsub("  N = ", " N = ", gsub("\n", "", nm[grepl("HR-HPV", nm)])), gsub("\n", "", nm[grepl("HR-HPV", nm)]))
names(tbl_df) <- nm
rows_with_underscore <- grep("^_.*_$", tbl_df[,1])  # 获取第一列包含前后下划线的行
tbl_df[rows_with_underscore, 1] <- gsub("^_+|_+$", "", tbl_df[rows_with_underscore, 1])  # 去掉第一列数据前后的下划线
colnames(tbl_df) <- gsub("\\*\\*", "", colnames(tbl_df))

# 第一行，插入 "Table 1. Patient Characteristics"，合并5列，居中加粗
writeData(wb_table1, sheet = 1, x = wb_table1_title, startRow = 1, startCol = 1, colNames = FALSE, rowNames = FALSE)
mergeCells(wb_table1, sheet = 1, rows = 1, cols = 1:5)  # 合并1到9列
addStyle(wb_table1, sheet = 1, style = header_with_border, rows = 1, cols = 1:5, gridExpand = TRUE)

# 写入数据并设置样式
writeData(wb_table1, sheet = 1, x = tbl_df, startRow = 2, startCol = 1, colNames = TRUE, rowNames = FALSE)
addStyle(wb_table1, sheet = 1, style = header_with_border, rows = 2, cols = 1:5, gridExpand = TRUE)

# 应用数据行样式
addStyle(wb_table1, sheet = 1, style = body_center_with_border, rows = 3:(nrow(tbl_df) + 3), cols = 1:ncol(tbl_df), gridExpand = TRUE)

# 只对包含前后下划线的行应用加粗左对齐样式
addStyle(wb_table1, sheet = 1, style = body_bold_left, rows = rows_with_underscore + 2, cols = 1, gridExpand = TRUE)

# 结尾四行插入标注
mergeCells(wb_table1, sheet = 1, rows = nrow(tbl_df) + 3, cols = 1:5)  # 合并1到5列
mergeCells(wb_table1, sheet = 1, rows = nrow(tbl_df) + 4, cols = 1:5)  # 合并1到5列
writeData(wb_table1, sheet = 1, x = "Continuous variables are presented as mean (standard deviation) or median (interquartile range) depending on their distribution. Categorical variables are presented as count (percentage). ", startRow = nrow(tbl_df) + 3, startCol = 1, colNames = FALSE, rowNames = FALSE)
writeData(wb_table1, sheet = 1, x = "Statistical comparisons were performed using the Wilcoxon rank-sum test or Pearson\u2019s chi-squared test. ", startRow = nrow(tbl_df) + 4, startCol = 1, colNames = FALSE, rowNames = FALSE)
addStyle(wb_table1, sheet = 1, style = bottom_wo_border, rows = (nrow(tbl_df) + 3), cols = 1:5, gridExpand = TRUE)
addStyle(wb_table1, sheet = 1, style = bottom_with_border, rows = (nrow(tbl_df) + 4), cols = 1:5, gridExpand = TRUE)

# 设置列宽
openxlsx::setColWidths(wb_table1, sheet = 1, cols = 1:ncol(tbl_df), widths = "auto")

# 保存工作簿
Table1_name <- 'Table 1. Baseline Characteristics of Participants Categorized by High-Risk Status.xlsx'
openxlsx::saveWorkbook(wb_table1, file = Table1_name, overwrite = TRUE)

