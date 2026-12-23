# =====================================================================
# C32_clean_package_backbone.R —— 2026-12-15 新建(second-revision line·干净口径包)
#
# 目的( 2026-12-15):为 delivered result/ 交付包提供干净口径的全部
#   ML 评估对象(Figure 4 / Table 5 / Table S2-S5 的统一数据源)。
#
# 数据 = canonical 干净链(与 /各件同源):
#   D03_MI_within_sets(先 8:2 分层划分 seed42、组内 mice 插补的五个完成集,
#   训练 2,723/验证 680)→ 训练集版 Boruta 11 特征 → C01 同配方 bake →
#   (manuscript-conformant: the final model is fitted on the first completed training dataset,
#    predicted probabilities are computed for each of the five completed datasets, and predictions
#    are averaged across imputations — see Methods; the modelling variables are fully observed, so
#    the five completed datasets coincide and the averaging leaves the predictions unchanged)
#   (step_normalize + step_dummy one_hot=TRUE)。
#   去掉 step_nzv(近零方差过滤)——Boruta 11 个阳性指标
#   全部进模型(NG/Tri 不再被 nzv 剔除;26 列 bake)。评估段 conf_mat summary
#   同步合入 C32b 的高危=阳性口径(event_level="second",修复),不再需要补丁。
#
# 与 C30 的关系:模型/引擎/超参范围/网格/选择规则/set.seed(42)/Fold_Num=10/
#   评估口径(训练 ROC Youden 阈值两集合统一)verbatim logic同 C30;仅数据源与输出命名不同。
#
# 输出(全部新增,零覆盖):
#   cls2_clean_result/evalresult_<m>_clean.RData  每模型评估对象(C11/C13-C17 逻辑可用)
#   cls2_clean_result/tune_<m>_clean.RData        调参对象(审计)
#   cls2_clean_result/D01_baked_clean_result.RData 干净烘焙件(审计)
#   Hpbest_result_clean.RData / Eval_table_clean_result.csv
# =====================================================================

# =====================================================================
# 0. 数据:canonical 干净链烘焙(在脚本内构造,不依赖任何外部文件)
# =====================================================================
suppressMessages({library(dplyr); library(tidymodels)})
source("../../RDATA/initConfig.R")   # Disease/Reference_Group/Analysis_Group/Pred_*_Group/Fold_Num
Fold_Num <- 10                    # initConfig Fold_Num = 10(原脚本一致)
suppressMessages({
  e1 <- new.env(); load("../../Step01_RawData/D03_MI_within_sets.RData", envir = e1)
  e2 <- new.env(); load("../../Step03_Feature_selection/trainset/D03_Boruta_Features.RData", envir = e2)
})
boruta_Features <- e2$boruta_Features
# —— 标准化参数(Methods: standardized using training-set parameters):
#    recipe 只在首个完成训练集上 prep,全部训练/验证完成集一律用该 prep 结果 bake;
#    11 个建模变量完全观测,五套完成训练集数值相同,故该 prep 对五套等价。——
sel_cols <- function(d) d %>% select(Disease, all_of(boruta_Features))
rec_clean <- recipe(Disease ~ ., data = sel_cols(e1$train_completed[[1]])) %>%
  step_normalize(all_numeric_predictors()) %>%
  step_dummy(all_nominal_predictors(), -all_outcomes(), one_hot = TRUE)
clean_prep <- prep(rec_clean)
bake_with_train_prep <- function(d0) {
  bake(clean_prep, new_data = d0) %>% relocate(Disease, .before = everything())
}
df_train      <- bake_with_train_prep(sel_cols(e1$train_completed[[1]]))
df_validation <- bake_with_train_prep(sel_cols(e1$validation_completed[[1]]))

stopifnot(nrow(df_train) == 2723, nrow(df_validation) == 680,
          ncol(df_train) == 26, ncol(df_validation) == 26,
          !any(is.na(df_train)), !any(is.na(df_validation)))
stopifnot(all.equal(table(df_train$Disease)[["High_Risk"]], 612),
          all.equal(table(df_validation$Disease)[["High_Risk"]], 153))
# —— 手稿口径(五套插补合并):五个完成集统一用训练集参数烘焙;调参在参考完成集
#    (第 1 套,traindata2/testdata2)上进行;最终模型拟合于参考完成集,对每套完成集
#    分别预测,预测概率按患者平均,再以平均后概率计算一切性能指标。 ——
bakes_train      <- lapply(seq_len(5), function(i) bake_with_train_prep(sel_cols(e1$train_completed[[i]])))
bakes_validation <- lapply(seq_len(5), function(i) bake_with_train_prep(sel_cols(e1$validation_completed[[i]])))
for (i in seq_len(5)) {
  stopifnot(nrow(bakes_train[[i]]) == 2723, nrow(bakes_validation[[i]]) == 680,
            ncol(bakes_train[[i]]) == 26, ncol(bakes_validation[[i]]) == 26,
            !any(is.na(bakes_train[[i]])), !any(is.na(bakes_validation[[i]])),
            all.equal(table(bakes_train[[i]]$Disease)[["High_Risk"]], 612),
            all.equal(table(bakes_validation[[i]]$Disease)[["High_Risk"]], 153),
            identical(bakes_train[[i]]$Disease, bakes_train[[1]]$Disease),          # 五套行序一致(同一切患者)
            identical(bakes_validation[[i]]$Disease, bakes_validation[[1]]$Disease))
}
cat("训练集:", nrow(df_train), "(High_Risk", table(df_train$Disease)[["High_Risk"]],
    ")  验证集:", nrow(df_validation), "(High_Risk", table(df_validation$Disease)[["High_Risk"]], ")\n")
cat("结构断言通过:canonical 干净链 bake 26 列(11 变量独热,去 nzv 版, 2026-12-16)。\n\n")
dir.create("cls2_clean_result", showWarnings = FALSE)
save(df_train, df_validation, file = file.path("cls2_clean_result", "D01_baked_clean_result.RData"))

# =====================================================================
# 1. 数据制备(= C02-C010 各脚本现行逻辑verbatim logic)
# =====================================================================
colnames(df_train)[colnames(df_train) == "Disease"] <- "Group"          # C02:12
colnames(df_validation)[colnames(df_validation) == "Disease"] <- "Group" # C02:13

datarecipe <- recipe(Group ~ ., df_train) %>%                            # C02:22-27
  step_naomit(all_predictors(), skip = F) %>%
  step_dummy(all_nominal_predictors()) %>%
  prep()
traindata2 <- bake(datarecipe, new_data = NULL) %>% dplyr::select(Group, everything())
testdata2  <- bake(datarecipe, new_data = df_validation) %>% dplyr::select(Group, everything())

traindata2$Group <- factor(traindata2$Group, ordered = FALSE)            # C02:43
testdata2$Group  <- factor(testdata2$Group, ordered = FALSE)
traindata2$Group <- factor(traindata2$Group, levels = c("Non_High_Risk", Disease))  # C02:50
testdata2$Group  <- factor(testdata2$Group, levels = c("Non_High_Risk", Disease))
cat("Group 水平:", paste(levels(traindata2$Group), collapse = " < "),
    "  入模列数:", ncol(traindata2), "\n")

# =====================================================================
# 2. 公共部件
# =====================================================================
tune_metrics <- metric_set(yardstick::accuracy, yardstick::roc_auc,
                           yardstick::spec, yardstick::sens, yardstick::pr_auc)

CLS2_DIR <- "cls2_clean_result"
dir.create(CLS2_DIR, showWarnings = FALSE)
HPBEST_FILE <- "Hpbest_result_clean.RData"
hpbest_list <- list()

record_hpbest <- function(key, model_label, hpbest) {
  hpbest_process <- hpbest[, -which(names(hpbest) == ".config"), drop = FALSE]  # 原脚本逻辑
  hpbest_concat <- paste(names(hpbest_process), hpbest_process[1, ], sep = "=", collapse = ", ")
  hpbest_list[[key]] <<- data.frame(Model = model_label, Hyperparameter = hpbest_concat)
  save(hpbest_list, file = HPBEST_FILE)
}

# 评估段(= C02:180-273 / C08:96-186 same approach,对象名带模型后缀保存)
# mi_avg 非空时,predtrain/predtest 为五套插补平均后的概率(mi_average_block 产出),
# 手稿口径下一切指标均以平均后概率计算。
evaluate_block <- function(final_wf, model_name, file_key, mi_avg = NULL) {
  # —— 训练集(原脚本same approach三段:prob 预测 → ROC/Youden → 混淆矩阵/指标)——
  # mi_avg 非空 = 手稿口径:predtrain 为五套插补平均后的概率
  if (is.null(mi_avg)) {
  predtrain <- final_wf %>%
    predict(new_data = traindata2, type = "prob") %>%
    bind_cols(traindata2 %>% dplyr::select(Group)) %>%
    mutate(dataset = "train") %>% mutate(model = model_name)
  } else predtrain <- mi_avg$predtrain
  roctrain <- predtrain %>%
    roc_curve(Group, !!sym(Pred_Reference_Group), event_level = "first") %>%
    mutate(dataset = "train")
  yueden <- roctrain %>%
    mutate(yueden = sensitivity + specificity - 1) %>% slice_max(yueden) %>% pull(.threshold)
  predtrain_c <- predtrain %>%
    mutate(.pred_class = factor(ifelse(.data[[Pred_Reference_Group]] >= yueden,
                                       Reference_Group, Analysis_Group),
                                levels = levels(traindata2$Group)))
  cmtrain <- conf_mat(predtrain_c, truth = Group, estimate = .pred_class)
  eval_train <- cmtrain %>% summary(event_level = "second") %>%   # HR-阳性口径
    bind_rows(predtrain %>% roc_auc(Group, !!sym(Pred_Reference_Group), event_level = "first")) %>%
    mutate(dataset = "train")
  # —— 验证集(same approach)——
  if (is.null(mi_avg)) {
  predtest <- final_wf %>%
    predict(new_data = testdata2, type = "prob") %>%
    bind_cols(testdata2 %>% dplyr::select(Group)) %>%
    mutate(dataset = "test") %>% mutate(model = model_name)
  } else predtest <- mi_avg$predtest
  roctest <- predtest %>%
    roc_curve(Group, !!sym(Pred_Reference_Group), event_level = "first") %>%
    mutate(dataset = "test")
  predtest_c <- predtest %>%
    mutate(.pred_class = factor(ifelse(.data[[Pred_Reference_Group]] >= yueden,
                                       Reference_Group, Analysis_Group),
                                levels = levels(testdata2$Group)))
  cmtest <- conf_mat(predtest_c, truth = Group, estimate = .pred_class)
  eval_test <- cmtest %>% summary(event_level = "second") %>%     # HR-阳性口径
    bind_rows(predtest %>% roc_auc(Group, !!sym(Pred_Reference_Group), event_level = "first")) %>%
    mutate(dataset = "test")
  eval_all <- eval_train %>% bind_rows(eval_test) %>% mutate(model = model_name)

  # 汇总行(控制台/汇总表用;AUC 类目互换不变)
  row <- data.frame(
    Model     = model_name,
    AUC_train = round(predtrain %>% roc_auc(Group, !!sym(Pred_Reference_Group), event_level = "first") %>% pull(.estimate), 4),
    AUC_test  = round(predtest  %>% roc_auc(Group, !!sym(Pred_Reference_Group), event_level = "first") %>% pull(.estimate), 4),
    Accuracy_test = round(accuracy(predtest_c, Group, .pred_class) %>% pull(.estimate), 4),
    Sens_HR_test  = round(sens(predtest_c, Group, .pred_class, event_level = "second") %>% pull(.estimate), 4),
    Spec_HR_test  = round(spec(predtest_c, Group, .pred_class, event_level = "second") %>% pull(.estimate), 4),
    F1_HR_test    = round(f_meas(predtest_c, Group, .pred_class, event_level = "second") %>% pull(.estimate), 4),
    Youden_threshold_train = round(yueden, 6)
  )
  list(predtrain = predtrain, predtest = predtest,
       roctrain = roctrain, roctest = roctest, yueden = yueden,
       cmtrain = cmtrain, cmtest = cmtest,
       eval_train = eval_train, eval_test = eval_test, eval_all = eval_all,
       summary_row = row)
}

# best-CV5 三件套(= C02:294-336 same approach;有 tune_res 的模型才做)
# 工程适配:原脚本各模型硬编码 hpbest[,1:3] / c(4,6,8)(DT 恰有 3 超参才成立;
# KNN 1 超参/RSVM 2/XGBoost 6 原样会越界或错位)。此处按"select_* 输出中
# .config 之前的列 = 超参列"动态取列,join 指标列取 c(n+1, n+3, n+5)
# (.metric/.mean/std_err),语义与原脚本一致且对各模型普适。
best_cv5_block <- function(tune_res, hpbest, model_name, cv5_prefix) {
  hp_cols <- seq_len(which(names(hpbest) == ".config") - 1)
  mtr_idx <- length(hp_cols) + c(1, 3, 5)
  eval_best_cv <- eval_tune <- tune_res %>% collect_metrics() %>% inner_join(hpbest[, hp_cols])
  roc5 <- tune_res %>% collect_predictions() %>% inner_join(hpbest[, hp_cols]) %>%
    group_by(id) %>% roc_auc(Group, !!sym(Pred_Reference_Group)) %>% ungroup() %>%
    mutate(model = model_name) %>% inner_join(eval_best_cv[mtr_idx])
  spec5 <- tune_res %>% collect_predictions() %>% inner_join(hpbest[, hp_cols]) %>%
    group_by(id) %>% metrics(truth = Group, estimate = .pred_class) %>% ungroup() %>%
    mutate(model = model_name) %>% inner_join(eval_best_cv[mtr_idx])
  sens5 <- tune_res %>% collect_predictions() %>% inner_join(hpbest[, hp_cols]) %>%
    group_by(id) %>% sens(truth = Group, estimate = .pred_class) %>% ungroup() %>%
    mutate(model = model_name) %>% inner_join(eval_best_cv[mtr_idx])
  assign(paste0("eval_best_cv5_", cv5_prefix), roc5, envir = globalenv())
  assign(paste0("eval_best_cv5_", cv5_prefix, "_spec"), spec5, envir = globalenv())
  assign(paste0("eval_best_cv5_", cv5_prefix, "_sens"), sens5, envir = globalenv())
  invisible(list(roc5 = roc5, spec5 = spec5, sens5 = sens5))
}

# —— 五套插补平均(手稿口径):五个完成集分别重拟合 → 预测概率按患者平均 ——
mi_average_block <- function(final_wf, model_name) {
  prob_cols <- NULL; ptr <- pte <- list()
  for (i in seq_len(5)) {
    pt <- final_wf %>% predict(new_data = bakes_train[[i]], type = "prob")      %>% as.data.frame()
    pv <- final_wf %>% predict(new_data = bakes_validation[[i]], type = "prob") %>% as.data.frame()
    if (is.null(prob_cols)) prob_cols <- grep("^\\.pred_", names(pt), value = TRUE)
    ptr[[i]] <- pt[, prob_cols, drop = FALSE]; pte[[i]] <- pv[, prob_cols, drop = FALSE]
  }
  ptr_avg <- as.data.frame(Reduce(`+`, ptr) / length(ptr)); names(ptr_avg) <- prob_cols
  pte_avg <- as.data.frame(Reduce(`+`, pte) / length(pte)); names(pte_avg) <- prob_cols
  predtrain <- ptr_avg %>% bind_cols(bakes_train[[1]] %>% dplyr::select(Group = Disease)) %>%
    mutate(dataset = "train") %>% mutate(model = model_name)
  predtest  <- pte_avg %>% bind_cols(bakes_validation[[1]] %>% dplyr::select(Group = Disease)) %>%
    mutate(dataset = "test") %>% mutate(model = model_name)
  list(predtrain = predtrain, predtest = predtest)
}

# final_predictions(= C02:338-357 same approach;Step08 Shiny 用,顺手产出;mi_avg 非空时用五套平均概率)
final_predictions_block <- function(final_wf, model_name, file_key, mi_avg = NULL) {
  if (is.null(mi_avg)) {
  fpt <- final_wf %>% predict(testdata2, type = "prob") %>% bind_cols(testdata2)
  fpt$dataset <- "Validation set"
  fpr <- final_wf %>% predict(traindata2, type = "prob") %>% bind_cols(traindata2)
  fpr$dataset <- "Training set"
  } else {
  fpt <- mi_avg$predtest  %>% dplyr::select(-dataset, -model) %>% bind_cols(bakes_validation[[1]] %>% dplyr::select(-Disease))
  fpt$dataset <- "Validation set"
  fpr <- mi_avg$predtrain %>% dplyr::select(-dataset, -model) %>% bind_cols(bakes_train[[1]]      %>% dplyr::select(-Disease))
  fpr$dataset <- "Training set"
  }
  fp <- rbind(fpt, fpr)
  fp <- fp[, !names(fp) %in% Pred_Reference_Group]
  names(fp)[names(fp) == Pred_Analysis_Group] <- paste0(model_name, "_predicted_value")
  assign(paste0("final_predictions_", file_key), fp, envir = globalenv())
  invisible(fp)
}

SUMMARY <- data.frame()

# =====================================================================
# 3. Logistic(C08 verbatim logic:glm,无超参,fit_resamples)
# =====================================================================
t0 <- Sys.time(); cat(sprintf("\n[%s] ▶ Logistic(C08)开始\n", format(Sys.time())))
model_logistic <- logistic_reg(mode = "classification", engine = "glm")
set.seed(42)
folds <- vfold_cv(traindata2, v = Fold_Num)                                 # C08 same approach折构造
set.seed(42)
cv_logistic <- model_logistic %>% fit_resamples(Group ~ ., resamples = folds,
  metrics = tune_metrics, control = control_resamples(save_pred = TRUE))
eval_cv_logistic <- collect_metrics(cv_logistic)
set.seed(42)
fit_logistic <- model_logistic %>% fit(Group ~ ., traindata2)               # C08:63
record_hpbest("hpbest_logistic", "Logistic Regression (LR)", data.frame(x = "none")[1, , drop = FALSE])
mi_avg_logistic <- mi_average_block(fit_logistic, "Logistic")
eb <- evaluate_block(fit_logistic, "Logistic", "logistic", mi_avg = mi_avg_logistic)
predtrain_logistic <- eb$predtrain; predtest_logistic <- eb$predtest
roctrain_logistic <- eb$roctrain;   roctest_logistic <- eb$roctest
yueden_logistic <- eb$yueden;       cmtrain_logistic <- eb$cmtrain; cmtest_logistic <- eb$cmtest
eval_train_logistic <- eb$eval_train; eval_test_logistic <- eb$eval_test; eval_logistic <- eb$eval_all
eval_best_cv5_logistic <- collect_predictions(cv_logistic) %>% group_by(id) %>%
  roc_auc(Group, !!sym(Pred_Reference_Group), event_level = "first") %>% ungroup() %>%
  mutate(model = "Logistic") %>% left_join(eval_cv_logistic[c(1, 3, 5)])
final_predictions_block(fit_logistic, "Logistic", "logistic", mi_avg = mi_avg_logistic)
save(fit_logistic, final_predictions_logistic, predtrain_logistic, predtest_logistic,
     eval_logistic, eval_best_cv5_logistic,
     file = file.path(CLS2_DIR, "evalresult_logistic_clean.RData"))
SUMMARY <- bind_rows(SUMMARY, eb$summary_row)
cat(sprintf("[%s] ✔ Logistic 完成(%.1f min)AUC_train=%.4f AUC_test=%.4f\n",
    format(Sys.time()), as.numeric(difftime(Sys.time(), t0, units = "mins")),
    tail(SUMMARY$AUC_train, 1), tail(SUMMARY$AUC_test, 1)))

# =====================================================================
# 4. DT(C02 verbatim logic:rpart;grid_random size=5;select_by_one_std_err)
# =====================================================================
t0 <- Sys.time(); cat(sprintf("\n[%s] ▶ DT(C02)开始\n", format(Sys.time())))
model_dt <- decision_tree(mode = "classification", engine = "rpart",
                          tree_depth = tune(), min_n = tune(), cost_complexity = tune()) %>%
  set_args(model = TRUE)
wk_dt <- workflow() %>% add_model(model_dt) %>% add_formula(Group ~ .)
set.seed(42)
folds <- vfold_cv(traindata2, v = Fold_Num)
hpset_dt <- parameters(tree_depth(range = c(3, 7)), min_n(range = c(5, 10)),
                       cost_complexity(range = c(-6, -1)))
set.seed(42)
hpgrid_dt <- grid_random(hpset_dt, size = 5)
set.seed(42)
tune_dt <- wk_dt %>% tune_grid(resamples = folds, grid = hpgrid_dt, metrics = tune_metrics,
                               control = control_grid(save_pred = TRUE, verbose = FALSE))
hpbest_dt <- tune_dt %>% select_by_one_std_err(metric = "roc_auc", desc(cost_complexity))  # C02:112
record_hpbest("hpbest_dt", "Decision Tree (DT)", hpbest_dt)
set.seed(42)
final_dt <- wk_dt %>% finalize_workflow(hpbest_dt) %>% fit(traindata2)
mi_avg_dt <- mi_average_block(final_dt, "DT")
eb <- evaluate_block(final_dt, "DT", "dt", mi_avg = mi_avg_dt)
predtrain_dt <- eb$predtrain; predtest_dt <- eb$predtest
eval_dt <- eb$eval_all
best_cv5_block(tune_dt, hpbest_dt, "DT", "dt")
final_predictions_block(final_dt, "DT", "dt", mi_avg = mi_avg_dt)
save(final_dt, final_predictions_dt, predtrain_dt, predtest_dt, eval_dt,
     eval_best_cv5_dt, eval_best_cv5_dt_spec, eval_best_cv5_dt_sens,
     file = file.path(CLS2_DIR, "evalresult_dt_clean.RData"))
save(tune_dt, hpbest_dt, file = file.path(CLS2_DIR, "tune_dt_clean.RData"))
SUMMARY <- bind_rows(SUMMARY, eb$summary_row)
cat(sprintf("[%s] ✔ DT 完成(%.1f min)AUC_test=%.4f  最优超参: %s\n",
    format(Sys.time()), as.numeric(difftime(Sys.time(), t0, units = "mins")),
    tail(SUMMARY$AUC_test, 1),
    paste(names(hpbest_dt)[1:3], hpbest_dt[1, 1:3], sep = "=", collapse = ", ")))

# =====================================================================
# 5. ENet(C05 verbatim logic:glmnet;grid_regular c(5,10);select_by_one_std_err desc(penalty))
# =====================================================================
t0 <- Sys.time(); cat(sprintf("\n[%s] ▶ ENet(C05)开始\n", format(Sys.time())))
model_enet <- logistic_reg(mode = "classification", engine = "glmnet",
                           mixture = tune(), penalty = tune())
wk_enet <- workflow() %>% add_model(model_enet) %>% add_formula(Group ~ .)
set.seed(42)
folds <- vfold_cv(traindata2, v = Fold_Num)
hpset_enet <- parameters(dials::mixture() %>% dials::range_set(c(0, 1)),
                         dials::penalty() %>% dials::range_set(c(-5, 0)))
hpgrid_enet <- grid_regular(hpset_enet, levels = c(5, 10))
set.seed(42)
tune_enet <- wk_enet %>% tune_grid(resamples = folds, grid = hpgrid_enet, metrics = tune_metrics,
                                   control = control_grid(save_pred = TRUE, verbose = FALSE))
hpbest_enet <- tune_enet %>% select_by_one_std_err(metric = "roc_auc", desc(penalty))       # C05:114
record_hpbest("hpbest_enet", "Elastic Net (ENet)", hpbest_enet)                             # 标签与 Table S2 一致(Elastic Net)
set.seed(42)
final_enet <- wk_enet %>% finalize_workflow(hpbest_enet) %>% fit(traindata2)
mi_avg_enet <- mi_average_block(final_enet, "ENet")
eb <- evaluate_block(final_enet, "ENet", "enet", mi_avg = mi_avg_enet)
predtrain_enet <- eb$predtrain; predtest_enet <- eb$predtest; eval_enet <- eb$eval_all
best_cv5_block(tune_enet, hpbest_enet, "ENet", "enet")
final_predictions_block(final_enet, "ENet", "enet", mi_avg = mi_avg_enet)
save(final_enet, final_predictions_enet, predtrain_enet, predtest_enet, eval_enet,
     eval_best_cv5_enet, eval_best_cv5_enet_spec, eval_best_cv5_enet_sens,
     file = file.path(CLS2_DIR, "evalresult_enet_clean.RData"))
save(tune_enet, hpbest_enet, file = file.path(CLS2_DIR, "tune_enet_clean.RData"))
SUMMARY <- bind_rows(SUMMARY, eb$summary_row)
cat(sprintf("[%s] ✔ ENet 完成(%.1f min)AUC_test=%.4f  最优超参: %s\n",
    format(Sys.time()), as.numeric(difftime(Sys.time(), t0, units = "mins")),
    tail(SUMMARY$AUC_test, 1),
    paste(names(hpbest_enet)[1:2], hpbest_enet[1, 1:2], sep = "=", collapse = ", ")))

# =====================================================================
# 6. KNN(C010 verbatim logic:kknn;grid_regular levels=5;select_best)
# =====================================================================
t0 <- Sys.time(); cat(sprintf("\n[%s] ▶ KNN(C010)开始\n", format(Sys.time())))
model_knn <- nearest_neighbor(mode = "classification", engine = "kknn",
                              neighbors = tune(), weight_func = "rectangular", dist_power = 2)
wk_knn <- workflow() %>% add_model(model_knn) %>% add_formula(Group ~ .)
set.seed(42)
folds <- vfold_cv(traindata2, v = Fold_Num)
hpset_knn <- parameters(dials::neighbors() %>% range_set(c(3, 11)))
hpgrid_knn <- grid_regular(hpset_knn, levels = 5)
set.seed(42)
tune_knn <- wk_knn %>% tune_grid(resamples = folds, grid = hpgrid_knn, metrics = tune_metrics,
                                 control = control_grid(save_pred = TRUE, verbose = FALSE))
hpbest_knn <- tune_knn %>% select_best(metric = "roc_auc")                                  # C010:126
record_hpbest("hpbest_knn", "K-Nearest Neighbors (KNN)", hpbest_knn)                        # C010:134
set.seed(42)
final_knn <- wk_knn %>% finalize_workflow(hpbest_knn) %>% fit(traindata2)
mi_avg_knn <- mi_average_block(final_knn, "KNN")
eb <- evaluate_block(final_knn, "KNN", "knn", mi_avg = mi_avg_knn)
predtrain_knn <- eb$predtrain; predtest_knn <- eb$predtest; eval_knn <- eb$eval_all
best_cv5_block(tune_knn, hpbest_knn, "KNN", "knn")
final_predictions_block(final_knn, "KNN", "knn", mi_avg = mi_avg_knn)
save(final_knn, final_predictions_knn, predtrain_knn, predtest_knn, eval_knn,
     eval_best_cv5_knn, eval_best_cv5_knn_spec, eval_best_cv5_knn_sens,
     file = file.path(CLS2_DIR, "evalresult_knn_clean.RData"))
save(tune_knn, hpbest_knn, file = file.path(CLS2_DIR, "tune_knn_clean.RData"))
SUMMARY <- bind_rows(SUMMARY, eb$summary_row)
cat(sprintf("[%s] ✔ KNN 完成(%.1f min)AUC_test=%.4f  最优超参: neighbors=%s\n",
    format(Sys.time()), as.numeric(difftime(Sys.time(), t0, units = "mins")),
    tail(SUMMARY$AUC_test, 1), hpbest_knn$neighbors[1]))

# =====================================================================
# 7. XGBoost(C04 verbatim logic:xgboost trees=1000 stop_iter=25 validation=0.2;
#    六超参 grid_random size=Fold_Num;select_best。sample_prop→同名自定义 double 参数=C20 已验证方案)
# =====================================================================
t0 <- Sys.time(); cat(sprintf("\n[%s] ▶ XGBoost(C04)开始\n", format(Sys.time())))
model_xgboost <- boost_tree(mode = "classification", engine = "xgboost",
                            mtry = tune(), trees = 1000, min_n = tune(),
                            tree_depth = tune(), learn_rate = tune(),
                            loss_reduction = tune(), sample_size = tune(),
                            stop_iter = 25) %>%
  set_args(validation = 0.2)
wk_xgboost <- workflow() %>% add_model(model_xgboost) %>% add_formula(Group ~ .)
set.seed(42)
folds <- vfold_cv(traindata2, v = 10)                                                       # C04:86 原样 v=10
hpset_xgboost <- parameters(mtry(range = c(2, 8)), min_n(range = c(5, 20)),
                            tree_depth(range = c(1, 3)), learn_rate(range = c(-3, -1)),
                            loss_reduction(range = c(-3, 0)),
                            dials::new_quant_param(type = "double", range = c(0.8, 1),
                                                   inclusive = c(TRUE, TRUE),
                                                   label = c(sample_size = "Sample Size (subsample fraction)"),
                                                   trans = NULL))
set.seed(42)
hpgrid_xgboost <- grid_random(hpset_xgboost, size = Fold_Num)
set.seed(42)
tune_xgboost <- wk_xgboost %>% tune_grid(resamples = folds, grid = hpgrid_xgboost,
                                         metrics = tune_metrics,
                                         control = control_grid(save_pred = TRUE, verbose = FALSE))
hpbest_xgboost <- tune_xgboost %>% select_best(metric = "roc_auc")                          # C04:126
record_hpbest("hpbest_xgboost", "Extreme Gradient Boosting (XGBoost)", hpbest_xgboost)      # C04:137
set.seed(42)
final_xgboost <- wk_xgboost %>% finalize_workflow(hpbest_xgboost) %>% fit(traindata2)
mi_avg_xgboost <- mi_average_block(final_xgboost, "XGBoost")
eb <- evaluate_block(final_xgboost, "XGBoost", "xgboost", mi_avg = mi_avg_xgboost)
predtrain_xgboost <- eb$predtrain; predtest_xgboost <- eb$predtest; eval_xgboost <- eb$eval_all
best_cv5_block(tune_xgboost, hpbest_xgboost, "XGBoost", "xgboost")
final_predictions_block(final_xgboost, "XGBoost", "xgboost", mi_avg = mi_avg_xgboost)
save(final_xgboost, final_predictions_xgboost, predtrain_xgboost, predtest_xgboost,
     eval_xgboost, eval_best_cv5_xgboost, eval_best_cv5_xgboost_spec, eval_best_cv5_xgboost_sens,
     file = file.path(CLS2_DIR, "evalresult_xgboost_clean.RData"))
save(tune_xgboost, hpbest_xgboost, file = file.path(CLS2_DIR, "tune_xgboost_clean.RData"))
SUMMARY <- bind_rows(SUMMARY, eb$summary_row)
cat(sprintf("[%s] ✔ XGBoost 完成(%.1f min)AUC_test=%.4f\n",
    format(Sys.time()), as.numeric(difftime(Sys.time(), t0, units = "mins")),
    tail(SUMMARY$AUC_test, 1)))

# =====================================================================
# 8. RF(C03 verbatim logic:randomForest importance=T;grid_regular c(2,2,2);select_best)
# =====================================================================
t0 <- Sys.time(); cat(sprintf("\n[%s] ▶ RF(C03)开始\n", format(Sys.time())))
model_rf <- rand_forest(mode = "classification", engine = "randomForest",
                        mtry = tune(), trees = tune(), min_n = tune()) %>%
  set_args(importance = TRUE)
wk_rf <- workflow() %>% add_model(model_rf) %>% add_formula(Group ~ .)
set.seed(42)
folds <- vfold_cv(traindata2, v = Fold_Num)
hpset_rf <- parameters(mtry(range = c(2, 10)), trees(range = c(200, 500)), min_n(range = c(20, 50)))
hpgrid_rf <- grid_regular(hpset_rf, levels = c(2, 2, 2))
set.seed(42)
tune_rf <- wk_rf %>% tune_grid(resamples = folds, grid = hpgrid_rf, metrics = tune_metrics,
                               control = control_grid(save_pred = TRUE, verbose = FALSE))
hpbest_rf <- tune_rf %>% select_best(metric = "roc_auc")                                    # C03:122
record_hpbest("hpbest_rf", "Random Forest (RF)", hpbest_rf)                                 # C03:130
set.seed(42)
final_rf <- wk_rf %>% finalize_workflow(hpbest_rf) %>% fit(traindata2)
mi_avg_rf <- mi_average_block(final_rf, "RF")
eb <- evaluate_block(final_rf, "RF", "rf", mi_avg = mi_avg_rf)
predtrain_rf <- eb$predtrain; predtest_rf <- eb$predtest; eval_rf <- eb$eval_all
best_cv5_block(tune_rf, hpbest_rf, "RF", "rf")
final_predictions_block(final_rf, "RF", "rf", mi_avg = mi_avg_rf)
save(final_rf, final_predictions_rf, predtrain_rf, predtest_rf, eval_rf,
     eval_best_cv5_rf, eval_best_cv5_rf_spec, eval_best_cv5_rf_sens,
     file = file.path(CLS2_DIR, "evalresult_rf_clean.RData"))
save(tune_rf, hpbest_rf, file = file.path(CLS2_DIR, "tune_rf_clean.RData"))
SUMMARY <- bind_rows(SUMMARY, eb$summary_row)
cat(sprintf("[%s] ✔ RF 完成(%.1f min)AUC_test=%.4f\n",
    format(Sys.time()), as.numeric(difftime(Sys.time(), t0, units = "mins")),
    tail(SUMMARY$AUC_test, 1)))

# =====================================================================
# 9. RSVM(C06 verbatim logic:kernlab;grid_regular c(2,3);select_best)
# =====================================================================
t0 <- Sys.time(); cat(sprintf("\n[%s] ▶ RSVM(C06)开始\n", format(Sys.time())))
model_rsvm <- svm_rbf(mode = "classification", engine = "kernlab",
                      cost = tune(), rbf_sigma = tune())
wk_rsvm <- workflow() %>% add_model(model_rsvm) %>% add_formula(Group ~ .)
set.seed(42)
folds <- vfold_cv(traindata2, v = Fold_Num)
hpset_rsvm <- parameters(cost(range = c(-5, 5)), rbf_sigma(range = c(-4, -1)))
hpgrid_rsvm <- grid_regular(hpset_rsvm, levels = c(2, 3))
set.seed(42)
tune_rsvm <- wk_rsvm %>% tune_grid(resamples = folds, grid = hpgrid_rsvm, metrics = tune_metrics,
                                   control = control_grid(save_pred = TRUE, verbose = FALSE))
hpbest_rsvm <- tune_rsvm %>% select_best(metric = "roc_auc")                                # C06:110
record_hpbest("hpbest_rsvm", "Reduced Support Vector Machine (RSVM)", hpbest_rsvm)          # C06:118
set.seed(42)
final_rsvm <- wk_rsvm %>% finalize_workflow(hpbest_rsvm) %>% fit(traindata2)
mi_avg_rsvm <- mi_average_block(final_rsvm, "RSVM")
eb <- evaluate_block(final_rsvm, "RSVM", "rsvm", mi_avg = mi_avg_rsvm)
predtrain_rsvm <- eb$predtrain; predtest_rsvm <- eb$predtest; eval_rsvm <- eb$eval_all
best_cv5_block(tune_rsvm, hpbest_rsvm, "RSVM", "rsvm")
final_predictions_block(final_rsvm, "RSVM", "rsvm", mi_avg = mi_avg_rsvm)
save(final_rsvm, final_predictions_rsvm, predtrain_rsvm, predtest_rsvm, eval_rsvm,
     eval_best_cv5_rsvm, eval_best_cv5_rsvm_spec, eval_best_cv5_rsvm_sens,
     file = file.path(CLS2_DIR, "evalresult_rsvm_clean.RData"))
save(tune_rsvm, hpbest_rsvm, file = file.path(CLS2_DIR, "tune_rsvm_clean.RData"))
SUMMARY <- bind_rows(SUMMARY, eb$summary_row)
cat(sprintf("[%s] ✔ RSVM 完成(%.1f min)AUC_test=%.4f\n",
    format(Sys.time()), as.numeric(difftime(Sys.time(), t0, units = "mins")),
    tail(SUMMARY$AUC_test, 1)))

# =====================================================================
# 10. 汇总
# =====================================================================
cat("\n========== 7 模型汇总(干净口径:canonical seed-42;D03 组内插补→训练集 Boruta→同配方 bake)==========\n")
print(SUMMARY, row.names = FALSE)
write.csv(SUMMARY, "Eval_table_clean_result.csv", row.names = FALSE)
saveRDS(sessionInfo(), file.path(CLS2_DIR, "sessionInfo_C32.rds"))
save(SUMMARY, file = file.path(CLS2_DIR, "Eval_table_clean_result.RData"))
cat(sprintf("\n[%s] 全部完成:cls2_clean_result/ + Hpbest_result_clean.RData + Eval_table_clean_result.csv\n",
    format(Sys.time())))
