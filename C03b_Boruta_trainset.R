################################################################################
#  C03b_Boruta_trainset.R
#  2026-12-14 revised protocol():Table 2/3/Figure 3 全换训练集版——特征筛选链
#  (单变量→VIF→相关性→Boruta)全部只用训练集(2,723),验证集零参与(R1-2 要求)。
#  原脚本(C03_LASSO.R 第388-545行 Boruta 块verbatim logic提取)分析设定verbatim logic保留;仅基础设施适配(不触碰分析设定):
#   ①rstudioapi → commandArgs(C00 先例);
#   ②数据源 → D03 训练集五套完成集(本链数值等价:插补变量"总评估"不进入任何回归/筛选模型,任一完成集的分析数据相同;Methods 的 Rubin 合并口径与本实现结果一致);
#   ③相对路径深度 ../ → ../../(本件位于 trainset/ 子文件夹,输出也随之落在
#     子文件夹内,与全队列版产物天然隔离,零覆盖)。
################################################################################

# ######### Boruta #####

rm(list = ls())
gc()
script_path <- normalizePath(dirname(local({ .ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE); if (length(.f)) normalizePath(sub('^--file=', '', .f)[1]) else stop('run via Rscript --file') })))  # 获取当前文件目录 by dyy
setwd(script_path) # 设定当前文件目录为工作路径
source("../../RDATA/initConfig.R")
load("./df_final_RData.RData")   # 训练集版 df_final(本文件夹 C01d 产出)

df_train <- df_final
df_train$Disease <- ifelse(df_train$Disease == Disease, 1, 0)


colnames(df_train)
colnames(df_train)[colnames(df_train) == "Disease"] <- "Group"

df <- df_train
rm(df_train)
str(df)

# 加载 extrafont 包
#字体包 生成的pdf字体应为Times New Roman
library(extrafont) 
# 导入字体
# 只需运行一次，导入系统字体
#font_import() 
# 确保字体在PDF中可用
loadfonts(device = "pdf")  
# 查看系统中可用的字体
fonts()  


library(Boruta)
library(dplyr)
set.seed(1234)

boruta.train <- Boruta(Group~., data = df, doTrace = 3)
save(boruta.train, file = "E03_Boruta_results.RData")
load( "E03_Boruta_results.RData")
print(boruta.train)
# par(family = "Times New Roman")
# 在绘图前设置全局文字放大参数
par(cex = 1.2,  # 基本文字放大系数(默认1)
    cex.axis = 1.2,  # 坐标轴刻度标签
    cex.lab = 1.2,  # 坐标轴标题
    cex.main = 1.4)  # 主标题
plot(boruta.train, xlab = "", xaxt = "n")
lz<-lapply(1:ncol(boruta.train$ImpHistory),function(i)
  boruta.train$ImpHistory[is.finite(boruta.train$ImpHistory[,i]),i])
names(lz) <- colnames(boruta.train$ImpHistory)
Labels <- sort(sapply(lz,median))
baseline_replace_rules2 <- list(
  "Age" = "Age",
  "Gender" = "Gender",
  "Race" = "Race",
  "Edu" = "Edu",
  "PIR" = "PIR",
  "Smoke" = "Smoke",
  "Alcohol" = "Alcohol",
  "BMI" = "BMI",
  "Weight" = "Weight",
  "Waist" = "Waist",
  "SBP" = "SBP",
  "Diabetes" = "Diabetes",
  "Hypertension" = "Hypertension",
  "Cardiovasculardiseases" = "Cardiovasculardiseases",
  "Antidiabetic_agents" = "Antidiabetic agents",
  "Insulin" = "Insulin",
  "Antihypertensive_agents" = "Antihypertensive agents",
  "White_blood_cells" = "White blood cells",
  "Hemoglobin" = "Hemoglobin",
  "Platelet" = "Platelet",
  "ALT" = "ALT",
  "AST" = "AST",
  "Creatinine_mol" = "Creatinine",
  "Fasting_Glucose" = "Fasting Glucose",
  "Glycohemoglobin" = "Glycohemoglobin",
  "Triglycerides" = "Triglycerides",
  "HDL_C" = "HDL-C",
  "Albumin_urine" = "Albumin urine",
  "Red_blood_cells" = "Red blood cells",
  "Mean_Cell_Hgb_Conc" = "Mean Cell Hgb Conc",
  "Mean_cell_hemoglobin" = "Mean cell hemoglobin",
  "Hematocrit" = "Hematocrit",
  "CRP" = "CRP",
  "HDL_C_mol" = "HDL-C",
  "Total_Cholesterol" = "Total Cholesterol",
  "Total_Cholesterol_mol" = "Total Cholesterol",
  "TBIL_mol" = "TBIL",
  "BUN" = "BUN",
  "Total_Protein_gdL" = "Total Protein",
  "TBIL" = "TBIL",
  "Chloride" = "Chloride",
  "Total_Protein_gL" = "Total Protein",
  "Total_Calcium" = "Total Calcium",
  "Creatinine" = "Creatinine",
  "ALB_gL" = "ALB",
  "Total_Calcium_mol" = "Total Calcium",
  "Cholesterol" = "Cholesterol",
  "Lactate" = "Lactate",
  "ALB_gdL" = "ALB",
  "BUN_mol" = "BUN",
  "Potassium" = "Potassium",
  "Cholesterol_mol" = "Cholesterol",
  "Sodium" = "Sodium",
  "Triglycerides_mol" = "Triglycerides",
  "Fasting_Glucose_mol" = "Fasting Glucose",
  "Insulin_Lab" = "Insulin",
  "LDL_C" = "LDL-C",
  "LDL_C_mol" = "LDL-C",
  "Ferritin_ugL" = "Ferritin",
  "Ferritin_ngmL" = "Ferritin",
  "Specific_Gravity" = "Specific Gravity",
  "Triiodothyronine_free" = "Triiodothyronine free",
  "Thyroxine_total" = "Thyroxine total",
  "Thyroxine_free_mol" = "Thyroxine free",
  "Triiodothyronine_total_mol" = "Triiodothyronine total",
  "TSH_mIUL" = "TSH",
  "TSH_uIUmL" = "TSH",
  "Triiodothyronine_total" = "Triiodothyronine total",
  "Thyroxine_free" = "Thyroxine free",
  "Fibrinogen_mgdL" = "Fibrinogen",
  "Fibrinogen_gL" = "Fibrinogen",
  "Thyroxine_mol" = "Thyroxine",
  "Thyroxine" = "Thyroxine",
  "Serum_ferritin" = "Serum ferritin"
  
)
Labels_name <- recode(names(Labels), !!!baseline_replace_rules2)
# text(x=seq(1,89,by=1),y=-5.5, srt = 45, adj = 1, labels = names(Labels),xpd = TRUE,cex = 0.5)
axis(side = 1,las=2,labels = Labels_name,
     at = 1:ncol(boruta.train$ImpHistory), cex.axis = 0.7,font.axis = 2)
title(main = "Boruta Feature Selection",line = 1,cex.main = 1.2,font.main = 2)
# 捕获当前图形
p_boruta <- recordPlot()

pdf(file = 'Fig 3B.Boruta.pdf',height = 10,width = 25)
replayPlot(p_boruta)
dev.off()

# 保存图片
Feature_Select_Figure_RData <- paste0(script_path,"\\Feature_Select_Figure.RData")
if (file.exists(Feature_Select_Figure_RData)) {
  load(Feature_Select_Figure_RData)
} else {
  feature_select_figure <- list()
}
feature_select_figure$p_boruta <- p_boruta
save(feature_select_figure, file = Feature_Select_Figure_RData)

boruta_Features <- TentativeRoughFix(boruta.train)
print(boruta_Features)
boruta_Features <- getSelectedAttributes(boruta_Features, withTentative = F)
save(boruta_Features,file = './D03_Boruta_Features.RData')

load('D03_Boruta_Features.RData')
boruta_Features

