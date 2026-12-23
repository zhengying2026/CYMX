################################################################################
#  C02c_VIF_trainset.R
#  2026-12-14 revised protocol():Table 2/3/Figure 3 全换训练集版——特征筛选链
#  (单变量→VIF→相关性→Boruta)全部只用训练集(2,723),验证集零参与(R1-2 要求)。
#  原脚本(C02_Multicollinearity.R)分析设定verbatim logic保留;仅基础设施适配(不触碰分析设定):
#   ①rstudioapi → commandArgs(C00 先例);
#   ②数据源 → D03 训练集五套完成集(本链数值等价:插补变量"总评估"不进入任何回归/筛选模型,任一完成集的分析数据相同;Methods 的 Rubin 合并口径与本实现结果一致);
#   ③相对路径深度 ../ → ../../(本件位于 trainset/ 子文件夹,输出也随之落在
#     子文件夹内,与全队列版产物天然隔离,零覆盖)。
################################################################################

############## 需要将所有factors的指标替换成1 2

rm(list = ls())
gc()
script_path <- normalizePath(dirname(local({ .ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE); if (length(.f)) normalizePath(sub('^--file=', '', .f)[1]) else stop('run via Rscript --file') })))  # 获取当前文件目录 by dyy
setwd(script_path) # 设定当前文件目录为工作路径

library(mice)
library(ggplot2)
library(ggpubr)
library(tidyverse)
library(gtsummary)
library(openxlsx)
# 加载相关库
library(survival)
library(car)  # 用于VIF计算
source("../../RDATA/initConfig.R")
source("../../RDATA/table_style.R")

# load("./D03_PsmMatched_CHARLS.RData")
load("../../Step01_RawData/D03_MI_within_sets.RData")   # 数据源(2026-12-14 revised protocol):仅训练集
data_imp <- train_completed[[1]]                     # 训练集五套完成集(本链数值等价:插补变量"总评估"不进入任何回归/筛选模型,任一完成集的分析数据相同;Methods 的 Rubin 合并口径与本实现结果一致)(口径同原版 complete(imp)),N=2,723
data_imp$Cleanliness <- NULL                         # 列集对齐交付代次(旧 D01_AfterMI 无此列)
table(data_imp$Disease)
# data_imp$Disease <- ifelse(data_imp$Disease == "Non-survivor", 1, 0)
load('./Univariable_Features.Rdata')
tb2
# Index <- Index_all[1]

#####

str(data_imp)
table(data_imp$Race)
library(dplyr)
factor_columns <- sapply(data_imp, is.factor)
factor_names <- names(data_imp)[factor_columns]
factor_names

a <-intersect(tb2,factor_names)
a

for (i in a) {

  if(length(unique(data_imp[[i]])) ==2){
    data_imp[[i]] <- case_when(
      data_imp[[i]] == unique(data_imp[[i]])[1] ~ 1,
      data_imp[[i]] == unique(data_imp[[i]])[2] ~ 2,
      TRUE ~ NA_real_
    )
  }
  if(length(unique(data_imp[[i]])) ==3){
    data_imp[[i]] <- case_when(
      data_imp[[i]] == unique(data_imp[[i]])[1] ~ 1,
      data_imp[[i]] == unique(data_imp[[i]])[2] ~ 2,
      data_imp[[i]] == unique(data_imp[[i]])[3] ~ 3,
      # data_imp$Race == "Other Hispanic" ~ 4,
      # data_imp$Race == "Other Race" ~ 5,
      TRUE ~ NA_real_
    )
  }
  if(length(unique(data_imp[[i]])) ==4){
    data_imp[[i]] <- case_when(
      data_imp[[i]] == unique(data_imp[[i]])[1] ~ 1,
      data_imp[[i]] == unique(data_imp[[i]])[2] ~ 2,
      data_imp[[i]] == unique(data_imp[[i]])[3] ~ 3,
      data_imp[[i]] == unique(data_imp[[i]])[4] ~ 4,
      TRUE ~ NA_real_
    )
  }
  if(length(unique(data_imp[[i]])) ==5){
    data_imp[[i]] <- case_when(
      data_imp[[i]] == unique(data_imp[[i]])[1] ~ 1,
      data_imp[[i]] == unique(data_imp[[i]])[2] ~ 2,
      data_imp[[i]] == unique(data_imp[[i]])[3] ~ 3,
      data_imp[[i]] == unique(data_imp[[i]])[4] ~ 4,
      data_imp[[i]] == unique(data_imp[[i]])[5] ~ 5,
      TRUE ~ NA_real_
    )
  }
  if(length(unique(data_imp[[i]])) ==6){
    data_imp[[i]] <- case_when(
      data_imp[[i]] == unique(data_imp[[i]])[1] ~ 1,
      data_imp[[i]] == unique(data_imp[[i]])[2] ~ 2,
      data_imp[[i]] == unique(data_imp[[i]])[3] ~ 3,
      data_imp[[i]] == unique(data_imp[[i]])[4] ~ 4,
      data_imp[[i]] == unique(data_imp[[i]])[5] ~ 5,
      data_imp[[i]] == unique(data_imp[[i]])[6] ~ 6,
      TRUE ~ NA_real_
    )
  }
  if(length(unique(data_imp[[i]])) ==7){
    data_imp[[i]] <- case_when(
      data_imp[[i]] == unique(data_imp[[i]])[1] ~ 1,
      data_imp[[i]] == unique(data_imp[[i]])[2] ~ 2,
      data_imp[[i]] == unique(data_imp[[i]])[3] ~ 3,
      data_imp[[i]] == unique(data_imp[[i]])[4] ~ 4,
      data_imp[[i]] == unique(data_imp[[i]])[5] ~ 5,
      data_imp[[i]] == unique(data_imp[[i]])[6] ~ 6,
      data_imp[[i]] == unique(data_imp[[i]])[7] ~ 7,
      TRUE ~ NA_real_
    )
  }
  
  
  
}


library(car)

## 如果方差膨胀因子(VIF)小于4 说明模型中多重共线性 —— 很小
## 如果方差膨胀因子(VIF)4~10 说明模型中多重共线性 —— 存在。
## 如果方差膨胀因子(VIF)10~100 说明模型中多重共线性 —— 较强。
## 如果方差膨胀因子(VIF)大于 100 说明模型中多重共线性 —— 严重。

GetFactors <- tb2
data2 <- data_imp
table(data_imp$Disease)
# data_imp$Disease <- as.character(data_imp$Disease)
# data_imp$Disease <- ifelse(data_imp$Disease == "Non-survivor", 1, 0)


# 设置公式，包含生存时间、事件状态和协变量
fml03 <- as.formula(paste('Disease', '~', paste(c(GetFactors),collapse = '+'),collapse = ' '))
# 拟合Cox比例风险回归模型
mod3 <- glm(fml03, family = binomial(link = 'logit'),data = data2)

# 查看模型的系数和结果
summary(mod3)

# 计算VIF来检查多重共线性
vif(mod3)

dt03 <- summary(mod3)$coefficients

# C03 <- Hmisc::rcorrcens(Disease ~ predict(mod3,newdata = data2),data = data2)
# 计算 C-index
# C03 <- Hmisc::rcorrcens(Surv(futime, fustatus) ~ predict(mod3, newdata = data2), data = data2)
# 
# (C_index03 <- round(C03[1,1],2))
# (C_index_Low03 <- round(c(C03[1,1] - 1.96*C03[1,4]/2),2))
# (C_index_High03 <- round(c(C03[1,1] + 1.96*C03[1,4]/2),2))


# Column01 <- c('','Variable',GetFactors)
Variable <- c(GetFactors)
length(Variable)


library(car)

# 计算VIF值
vif_values <- vif(mod3)

# 手动四舍五入到小数点后3位
vif_rounded <- round(vif_values, 3)

# 获取第一个VIF值并转换为字符
vif_1 <- paste0(as.numeric(vif_rounded[1]), "")  # 转换为字符
vif_2 <- paste0(as.numeric(vif_rounded[2]), "")  # 转换为字符
vif_3 <- paste0(as.numeric(vif_rounded[3]), "")  # 转换为字符
vif_4 <- paste0(as.numeric(vif_rounded[4]), "")  # 转换为字符
vif_5 <- paste0(as.numeric(vif_rounded[5]), "")  # 转换为字符
vif_6 <- paste0(as.numeric(vif_rounded[6]), "")  # 转换为字符
vif_7 <- paste0(as.numeric(vif_rounded[7]), "")  # 转换为字符
vif_8 <- paste0(as.numeric(vif_rounded[8]), "")  # 转换为字符
vif_9 <- paste0(as.numeric(vif_rounded[9]), "")  # 转换为字符
vif_10 <- paste0(as.numeric(vif_rounded[10]), "")  # 转换为字符
vif_11 <- paste0(as.numeric(vif_rounded[11]), "")  # 转换为字符
vif_12 <- paste0(as.numeric(vif_rounded[12]), "")  # 转换为字符
vif_13 <- paste0(as.numeric(vif_rounded[13]), "")  # 转换为字符
vif_14 <- paste0(as.numeric(vif_rounded[14]), "")  # 转换为字符
vif_15 <- paste0(as.numeric(vif_rounded[15]), "")  # 转换为字符
vif_16 <- paste0(as.numeric(vif_rounded[16]), "")  # 转换为字符
vif_17 <- paste0(as.numeric(vif_rounded[17]), "")  # 转换为字符
vif_18 <- paste0(as.numeric(vif_rounded[18]), "")  # 转换为字符
vif_19 <- paste0(as.numeric(vif_rounded[19]), "")  # 转换为字符
vif_20 <- paste0(as.numeric(vif_rounded[20]), "")  # 转换为字符
vif_21 <- paste0(as.numeric(vif_rounded[21]), "")  # 转换为字符
vif_22 <- paste0(as.numeric(vif_rounded[22]), "")  # 转换为字符
vif_23 <- paste0(as.numeric(vif_rounded[23]), "")  # 转换为字符
vif_24 <- paste0(as.numeric(vif_rounded[24]), "")  # 转换为字符
vif_25 <- paste0(as.numeric(vif_rounded[25]), "")  # 转换为字符
vif_26 <- paste0(as.numeric(vif_rounded[26]), "")  # 转换为字符
vif_27 <- paste0(as.numeric(vif_rounded[27]), "")  # 转换为字符
vif_28 <- paste0(as.numeric(vif_rounded[28]), "")  # 转换为字符
vif_29 <- paste0(as.numeric(vif_rounded[29]), "")  # 转换为字符
vif_30 <- paste0(as.numeric(vif_rounded[30]), "")  # 转换为字符
vif_31 <- paste0(as.numeric(vif_rounded[31]), "")  # 转换为字符
vif_32 <- paste0(as.numeric(vif_rounded[32]), "")  # 转换为字符
vif_33 <- paste0(as.numeric(vif_rounded[33]), "")  # 转换为字符
vif_34 <- paste0(as.numeric(vif_rounded[34]), "")  # 转换为字符
vif_35 <- paste0(as.numeric(vif_rounded[35]), "")  # 转换为字符
vif_36 <- paste0(as.numeric(vif_rounded[36]), "")  # 转换为字符
vif_37 <- paste0(as.numeric(vif_rounded[37]), "")  # 转换为字符
vif_38 <- paste0(as.numeric(vif_rounded[38]), "")  # 转换为字符
vif_39 <- paste0(as.numeric(vif_rounded[39]), "")  # 转换为字符


# 输出结果
vif_1

VIF <- c(     paste0(as.numeric(vif_rounded[1]), ""),
              paste0(as.numeric(vif_rounded[2]), ""),
              paste0(as.numeric(vif_rounded[3]), ""),
              paste0(as.numeric(vif_rounded[4]), ""),
              paste0(as.numeric(vif_rounded[5]), ""),
              paste0(as.numeric(vif_rounded[6]), ""),
              paste0(as.numeric(vif_rounded[7]), ""),
              paste0(as.numeric(vif_rounded[8]), ""),
              paste0(as.numeric(vif_rounded[9]), ""),
              paste0(as.numeric(vif_rounded[10]), ""),
              paste0(as.numeric(vif_rounded[11]), ""),
              paste0(as.numeric(vif_rounded[12]), ""),
              paste0(as.numeric(vif_rounded[13]), ""),
              paste0(as.numeric(vif_rounded[14]), ""),
              paste0(as.numeric(vif_rounded[15]), ""),
              paste0(as.numeric(vif_rounded[16]), ""),
              paste0(as.numeric(vif_rounded[17]), ""),
              paste0(as.numeric(vif_rounded[18]), ""),
              paste0(as.numeric(vif_rounded[19]), ""),
              paste0(as.numeric(vif_rounded[20]), ""),
              paste0(as.numeric(vif_rounded[21]), ""),
              paste0(as.numeric(vif_rounded[22]), ""),
              paste0(as.numeric(vif_rounded[23]), ""),
              paste0(as.numeric(vif_rounded[24]), ""),
              paste0(as.numeric(vif_rounded[25]), ""),
              paste0(as.numeric(vif_rounded[26]), ""),
              paste0(as.numeric(vif_rounded[27]), ""),
              paste0(as.numeric(vif_rounded[28]), ""),
              paste0(as.numeric(vif_rounded[29]), ""),
              paste0(as.numeric(vif_rounded[30]), ""),
              paste0(as.numeric(vif_rounded[31]), ""))


tb <- data.frame(cbind(Variable,VIF))

tb2 <- tb

tb2$VIF <- as.numeric(tb2$VIF)

VIF_NG <- tb2$Variable[tb2$VIF >= 4 & !is.na(tb2$VIF)]

VIF_OK <- tb2$Variable[tb2$VIF <= 4 & !is.na(tb2$VIF)]

save(VIF_NG,file = 'D07_VIF_NG.RData')
save(VIF_OK,file = 'D08_VIF_OK.RData')

# View(tb)

tb

############# table S3 多重共线性文件格式调整
wb_tableS3_title <- paste0("Table S3. Multicollinearity Analysis")

tbl_df <- as.data.frame(tb)

# tbl_df <- tbl_df[,-4]

wb_tableS3 <- openxlsx::createWorkbook()

# 添加一个工作表
addWorksheet(wb_tableS3, "Sheet1")

# rows_with_underscore <- grep("^_.*_$", tbl_df[,1])  # 获取第一列包含前后下划线的行
# tbl_df[rows_with_underscore, 1] <- gsub("^_+|_+$", "", tbl_df[rows_with_underscore, 1])  # 去掉第一列数据前后的下划线
# tbl_df[1, ] <- gsub("\\*", "", tbl_df[1, ])# 去掉第二行数据前后的*
# colnames(tbl_df) <- gsub("\\*\\*", "", colnames(tbl_df))

# 第一行，插入 "Table 1. Patient Characteristics"，合并5列，居中加粗
writeData(wb_tableS3, sheet = 1, x = wb_tableS3_title, startRow = 1, startCol = 1, colNames = FALSE, rowNames = FALSE)
mergeCells(wb_tableS3, sheet = 1, rows = 1, cols = 1:2)  # 合并1到6列
addStyle(wb_tableS3, sheet = 1, style = header_with_border, rows = 1, cols = 1:2, gridExpand = TRUE)

# 写入数据并设置样式
writeData(wb_tableS3, sheet = 1, x = tbl_df, startRow = 2, startCol = 1, colNames = TRUE, rowNames = FALSE)
addStyle(wb_tableS3, sheet = 1, style = header_with_border, rows = 2, cols = 1:2, gridExpand = TRUE)

# 应用数据行样式
addStyle(wb_tableS3, sheet = 1, style = body_left_wo_border, rows = 3:(nrow(tbl_df) + 1), cols = 1:ncol(tbl_df), gridExpand = TRUE)

# 最后一行加边框
addStyle(wb_tableS3, sheet = 1, style = bottom_with_border, rows = (nrow(tbl_df) + 2), cols = 1:ncol(tbl_df), gridExpand = TRUE)

# 设置列宽
setColWidths(wb_tableS3, sheet = 1, cols = 1:ncol(tbl_df), widths = "auto")

# 保存工作簿
Table1_name <- paste0(wb_tableS3_title,'.xlsx')
openxlsx::saveWorkbook(wb_tableS3, file = Table1_name, overwrite = TRUE)

