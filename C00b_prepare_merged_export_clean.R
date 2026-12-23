# C00b —— 2026-12-15(delivered-result 干净口径包)
# 基因型多标签数据导出(干净版):
#   · 特征池 = canonical 干净链(D03 组内插补;先划分后插补)
#   · 特征   = 训练集版 Boruta 11(revised protocol)
#   · ID     = D02 划分文件的检验号(与 D03 行序逐行一致,C20/C24 same approach断言)
#   · 划分   = canonical seed-42(ID 精确对位,写进 config,python 不再自行切分)
#   WHO 12 型面板/≥30 阳性入选/全阴判定 等分析设定verbatim logic同 C00。

suppressPackageStartupMessages({
  library(dplyr); library(readr); library(jsonlite)
})

this_file <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
if (length(this_file)) setwd(dirname(normalizePath(this_file))) else stop("请用 Rscript 运行")

proj_root <- normalizePath(file.path(getwd(), ".."))
path_pool  <- file.path(proj_root, "Step01_RawData", "D03_MI_within_sets.RData")
path_d02   <- file.path(proj_root, "Step01_RawData", "D02_TrainVal_Split_BeforeMI.RData")
path_boruta<- file.path(proj_root, "Step03_Feature_selection", "trainset", "D03_Boruta_Features.RData")
# de-identified analysis dataset produced by the raw-processing step;
# rename to match your project tree here (single configuration point)
RAW_CSV    <- file.path(proj_root, "RDATA", "ling_data_processed.csv")
path_csv   <- RAW_CSV

inter_dir <- file.path(getwd(), "intermediate_clean")
dir.create(inter_dir, showWarnings = FALSE, recursive = TRUE)

MIN_POSITIVE_MULTILABEL <- 30L
EXCLUDE_AGE <- isTRUE(as.logical(Sys.getenv("STEP09_EXCLUDE_AGE", "FALSE")))

hpv_who_hr_groups <- list(
  `1a_very_high` = c("hpv_16"),
  `1b_high` = c("hpv_18", "hpv_45"),
  `1c_oncogenic` = c("hpv_31", "hpv_33", "hpv_35", "hpv_52", "hpv_58"),
  `1d_moderate` = c("hpv_39", "hpv_51", "hpv_56", "hpv_59")
)
hpv_panel_hr_order <- unlist(hpv_who_hr_groups, use.names = FALSE)
who_subgroup_for <- function(hpv_lower) {
  for (g in names(hpv_who_hr_groups)) if (hpv_lower %in% tolower(hpv_who_hr_groups[[g]])) return(g)
  NA_character_
}

# ---- 干净池 + ID ----
load(path_pool); load(path_d02)
boruta_Features <- get(load(path_boruta))

pool <- rbind(train_completed[[1]], validation_completed[[1]])
ids  <- c(as.character(df_train$ID), as.character(df_validation$ID))
stopifnot(nrow(pool) == 3403, length(ids) == 3403,
          identical(as.character(df_train$Disease), as.character(train_completed[[1]]$Disease)),
          identical(as.character(df_validation$Disease), as.character(validation_completed[[1]]$Disease)))
pool$ID <- ids
data_imp <- pool

fix_name <- function(nm, ref_names) ref_names[match(tolower(nm), tolower(ref_names))]
feat_in_data <- fix_name(boruta_Features, names(data_imp))
stopifnot(!any(is.na(feat_in_data)))
if (EXCLUDE_AGE) feat_in_data <- feat_in_data[!tolower(feat_in_data) %in% "age"]

# ---- CSV 基因型(ID 精确对位)----
raw <- read.csv(path_csv, fileEncoding = "UTF-8", check.names = FALSE)
hpv_cols_all <- grep("^hpv_", names(raw), value = TRUE, ignore.case = TRUE)
id_csv <- names(raw)[[1]]
raw[[id_csv]] <- as.character(raw[[id_csv]])
name_map <- stats::setNames(hpv_cols_all, tolower(hpv_cols_all))
resolve_cols <- function(w) unname(name_map[tolower(w)][!is.na(name_map[tolower(w)])])
hpv_hr_cols <- resolve_cols(hpv_panel_hr_order)
stopifnot(length(hpv_hr_cols) >= 2L)
hpv_lr_cols <- hpv_cols_all[!tolower(hpv_cols_all) %in% tolower(hpv_panel_hr_order)]

risk_tbl <- dplyr::bind_rows(
  tibble::tibble(hpv_type = hpv_hr_cols, risk_group = "high_risk_who_panel",
                 who_subgroup = vapply(tolower(hpv_hr_cols), who_subgroup_for, character(1))),
  tibble::tibble(hpv_type = hpv_lr_cols, risk_group = "other_hpv_not_in_who_panel", who_subgroup = NA_character_))
readr::write_csv(risk_tbl, file.path(getwd(), "S00_HPV_type_risk_grouping_clean.csv"))

merged <- dplyr::inner_join(data_imp, raw %>% dplyr::select(dplyr::all_of(c(id_csv, hpv_cols_all))), by = c("ID" = id_csv))
stopifnot(nrow(merged) == 3403)

prev_hr_full <- tibble::tibble(
  hpv_type = hpv_hr_cols,
  who_subgroup = vapply(tolower(hpv_hr_cols), who_subgroup_for, character(1)),
  n_positive = vapply(hpv_hr_cols, function(h) sum(as.integer(merged[[h]]) == 1L, na.rm = TRUE), integer(1))) %>%
  dplyr::arrange(dplyr::desc(n_positive))
eligible_hr <- prev_hr_full %>% dplyr::filter(n_positive >= MIN_POSITIVE_MULTILABEL)
hpv_use <- eligible_hr$hpv_type
stopifnot(length(hpv_use) >= 2L)

out_ml <- merged %>% dplyr::select(ID, Disease, dplyr::all_of(feat_in_data), dplyr::all_of(hpv_use)) %>%
  as.data.frame(stringsAsFactors = FALSE)
for (h in hpv_use) { out_ml[[h]] <- as.integer(out_ml[[h]] == 1L); out_ml[[h]][is.na(out_ml[[h]])] <- 0L }
out_ml$IsTrain <- out_ml$ID %in% as.character(df_train$ID)
stopifnot(sum(out_ml$IsTrain) == 2723, sum(!out_ml$IsTrain) == 680)

shap_base <- merged %>% dplyr::select(ID, dplyr::all_of(feat_in_data), dplyr::all_of(hpv_hr_cols)) %>%
  as.data.frame(stringsAsFactors = FALSE)
for (h in hpv_hr_cols) { shap_base[[h]] <- as.integer(shap_base[[h]] == 1L); shap_base[[h]][is.na(shap_base[[h]])] <- 0L }

readr::write_csv(prev_hr_full, file.path(getwd(), "S01_HPV_highrisk_prevalence_full_cohort_sorted_clean.csv"))
readr::write_csv(eligible_hr, file.path(getwd(), "S02_HPV_highrisk_selected_ge30_for_Chain_clean.csv"))
readr::write_csv(out_ml, file.path(inter_dir, "full_cohort_multilabel_hr_clean.csv"))

cfg <- list(
  feature_cols = feat_in_data, hpv_label_cols = hpv_use, n_samples = nrow(out_ml),
  min_positive_multilabel = MIN_POSITIVE_MULTILABEL, exclude_age = EXCLUDE_AGE,
  cohort = "Clean_canonical_seed42_within_set_MI",
  multilabel_csv = "full_cohort_multilabel_hr_clean.csv",
  hpv_highrisk_panel_cols = hpv_hr_cols, hpv_highrisk_selected_for_chain = hpv_use,
  hpv_lowrisk_panel_cols = hpv_lr_cols,
  who_guideline = "WHO HPV DNA genotyping screening guideline (1a-1d, 12 types)",
  who_hr_groups = hpv_who_hr_groups,
  split_train_ids = as.character(df_train$ID), split_test_ids = as.character(df_validation$ID),
  scheme_A_definition = "Per WHO HR type: positive vs ALL 12-type panel negatives; exclude other patterns"
)
write_json(cfg, file.path(inter_dir, "step09_config_clean.json"), auto_unbox = TRUE, pretty = TRUE)

save(merged, shap_base, out_ml, prev_hr_full, eligible_hr, hpv_hr_cols, hpv_lr_cols, hpv_use,
     hpv_panel_hr_order, hpv_who_hr_groups, boruta_Features, feat_in_data,
     file = file.path(inter_dir, "merged_highrisk_workspace_clean.RData"))

message("C00b 完成:干净池 n=", nrow(out_ml), ";WHO 高危面板=", length(hpv_hr_cols),
        " 型;入选(>=", MIN_POSITIVE_MULTILABEL, ")=", length(hpv_use), " → ", paste(hpv_use, collapse = ", "),
        ";canonical 划分(训练/验证)=", sum(out_ml$IsTrain), "/", sum(!out_ml$IsTrain))
