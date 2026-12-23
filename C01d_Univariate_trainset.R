################################################################################
#  C01d_Univariate_trainset.R
#  2026-12-14 revised protocol():Table 2/3/Figure 3 全换训练集版——特征筛选链
#  (单变量→VIF→相关性→Boruta)全部只用训练集(2,723),验证集零参与(R1-2 要求)。
#  原脚本(C01_Univariate_Analysis.R)分析设定verbatim logic保留;仅基础设施适配(不触碰分析设定):
#   ①rstudioapi → commandArgs(C00 先例);
#   ②数据源 → D03 训练集五套完成集(本链数值等价:插补变量"总评估"不进入任何回归/筛选模型,任一完成集的分析数据相同;Methods 的 Rubin 合并口径与本实现结果一致);
#   ③相对路径深度 ../ → ../../(本件位于 trainset/ 子文件夹,输出也随之落在
#     子文件夹内,与全队列版产物天然隔离,零覆盖)。
################################################################################

#### Step 2 单因素分析###
rm(list = ls())
gc()
script_path <- normalizePath(dirname(local({ .ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE); if (length(.f)) normalizePath(sub('^--file=', '', .f)[1]) else stop('run via Rscript --file') })))  # 获取当前文件目录 by dyy
setwd(script_path) # 设定当前文件目录为工作路径
load("../../Step01_RawData/D03_MI_within_sets.RData")   # 数据源(2026-12-14 revised protocol):仅训练集
data_imp <- train_completed[[1]]                     # 训练集五套完成集(本链数值等价:插补变量"总评估"不进入任何回归/筛选模型,任一完成集的分析数据相同;Methods 的 Rubin 合并口径与本实现结果一致)(口径同原版 complete(imp)),N=2,723
data_imp$Cleanliness <- NULL                         # 列集对齐交付代次(旧 D01_AfterMI 无此列)
source("../../RDATA/initConfig.R")
colnames(data_imp)
str(data_imp)


# #####  相关性太强 所以删掉

data_imp <- data_imp[, !(colnames(data_imp) %in% c('Microecology_Evaluation'
                                                   ,'Other_Bacteria_Ratio','Short_Bacillus'
                                                   ,'Monococcus',"N_Acetyl_Glucosaminidase"
                                                   ))]



data_imp <- data_imp[, !(colnames(data_imp) %in% c("Beta_Glucuronidase"
                                                   ,"Clue_Cell"
                                                 ))]


colnames(data_imp)

# mean(data_imp$ApoE)
library(autoReg)
library(xlsx)
library(dplyr)

data_MI<-data_imp
summary(data_MI)
gaze( ~ ., data = data_MI)

data_factor <- data_MI


######## 找到所有取值完全相同的列 ######
del_id <- c()
for (i in 1:ncol(data_factor)) {
  if (length(unique(data_factor[, i])) == 1) {
    del_id <- c(del_id, i)
  }
}
if (!is.null(del_id))
  data_factor <- data_factor[, -del_id]
colnames(data_factor)
colnames(data_factor)
table(data_factor$Disease)



data_factor$Disease <- ifelse(data_factor$Disease == Disease, 1, 0)
table(data_factor$Disease)


predictor_vars <- setdiff(names(data_factor), "Disease")



# 将列名用 + 连接起来
formula_str <- paste0(predictor_vars, collapse = "+")
# 构建完整的公式字符串
full_formula_str <- paste0("Disease ~ ", formula_str)
# 将字符串转换为公式对象
full_formula <- as.formula(full_formula_str)
# 使用公式对象拟合 glm 模型
fit <- glm(full_formula, data = data_factor, family = "binomial")

tb <- autoReg(fit,uni = TRUE,multi = F,threshold = 0.05)
tb
source("F01_Pvalue_MIMIC.R")
result <- Select_Pvalue_variabale(tb)
# (tb1<-result$multivariable_features)# 多变量分析显著的特征
(tb2<-result$univariable_features)    # 单变量分析显著的特征
# save(tb1, file = paste0("Multivariable_Features_",d,".Rdata"))
save(tb2, file = paste0("Univariable_Features.Rdata"))

print(tb)
colnames(tb)
# 替换 "p=." 为 "p=0."
tb$`OR (univariable)` <- gsub("p=\\.", "p=0.", tb$`OR (univariable)`)
tb$`OR (univariable)` <- gsub("p<\\.", "p<0.", tb$`OR (univariable)`)
# tb$`OR (multivariable)` <- gsub("p=\\.", "p=0.", tb$`OR (multivariable)`)
# tb$`OR (multivariable)` <- gsub("p<\\.", "p<0.", tb$`OR (multivariable)`)
tb
df <- tb
df <- df[, !names(df) %in% c("id", "OR (multivariable)")]

#####调整格式####
source("F01_Adjust_table_1_2.R")
Adjust_table(df = df,Disease=Disease)

##### 提取连续变量和分类变量####
factor<-names(data_factor)
# 自动区分连续变量和分类变量

(continuous_vars <- factor[sapply(data_factor[, factor], function(x) is.numeric(x))]%>% setdiff("Disease"))
(categorical_vars <- setdiff(factor, continuous_vars) %>% setdiff("Disease"))  # 排除分组变量本身
####p<0.05的连续变量和分类变量
(continuous <- intersect(result$univariable_features, continuous_vars))
(categorical <- intersect(result$univariable_features, categorical_vars))
##保存
writeLines(continuous, paste0("continuous.txt"))
writeLines(categorical, paste0("categorical.txt"))

# stop()



####分成训练集和验证集#####
load("../../Step01_RawData/D03_MI_within_sets.RData")   # 数据源(2026-12-14 revised protocol):仅训练集
data_imp <- train_completed[[1]]                     # 训练集五套完成集(本链数值等价:插补变量"总评估"不进入任何回归/筛选模型,任一完成集的分析数据相同;Methods 的 Rubin 合并口径与本实现结果一致)(口径同原版 complete(imp)),N=2,723
data_imp$Cleanliness <- NULL                         # 列集对齐交付代次(旧 D01_AfterMI 无此列)
table(data_imp$Disease)

# 筛选列(保留Disease)
df_final <- data_imp %>% dplyr::select(Disease,all_of(tb2) )
# df_final<-subset(df_final,select = c(colnames(df_final)[-c(1:41)],colnames(df_final)[c(1:41)]))


# df_final$Disease <- factor(df_final$Disease,levels = c(0, 1),labels = c("Normal", "Disease"))

colnames(df_final)
library(caret)
save(df_final,file = 'df_final_RData.RData')

#
