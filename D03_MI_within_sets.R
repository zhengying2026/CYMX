#!/usr/bin/env Rscript
# =====================================================================
# D03_MI_within_sets.R — within-set multiple imputation (leakage-free)
# =====================================================================
# Manuscript (Methods, Missing-data handling): the stratified 8:2 split was
# performed BEFORE imputation, and multiple imputation by chained equations
# (mice; m = 5, classification and regression tree method, 20 iterations,
# random seed = 1234) was carried out separately within the training set and
# the internal validation set. The outcome variable was not imputed.
#
# Determinism: the split used here is NOT re-drawn. Set membership is read
# from the preserved patient-level split identifiers shipped with this
# package (02_split_identifiers/split_identifiers.csv), so this script
# reproduces exactly the training (n = 2,723) / internal validation
# (n = 680) partition of the revised analysis regardless of R version.
#
# Input  : the de-identified, one-row-per-patient analysis data set
#          (RAW_CSV below — single configuration point; the file contains
#          no direct identifiers and ships separately on request, cf. the
#          Data Availability Statement).
# Output : D03_MI_within_sets.RData with train_completed[[1..5]] and
#          validation_completed[[1..5]] (the five completed data sets per
#          set). Downstream: each of the five completed training data sets
#          is used to fit a separate model and predicted probabilities are
#          averaged across imputations (see 01_code/single_label/C32).
# =====================================================================

rm(list = ls()); gc()
script_path <- normalizePath(dirname(local({ .ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE); if (length(.f)) normalizePath(sub('^--file=', '', .f)[1]) else stop('run via Rscript --file') })))
setwd(script_path)

suppressMessages({library(mice); library(dplyr)})

# ---- configuration (single point; adjust names to your project tree) ----
RAW_CSV  <- file.path("..", "..", "RDATA", "ling_data_processed.csv")  # de-identified analysis data set
ID_COL   <- "ID"          # patient identifier matching 02_split_identifiers/split_identifiers.csv
OUTCOME  <- "Disease"     # HR-HPV status (High_Risk / Non_High_Risk) — not imputed
M_IMP    <- 5; MAXIT <- 20; METHOD <- "cart"; SEED_IMP <- 1234

# ---- preserved split identifiers (no re-splitting here) ----
ids <- read.csv("../../02_split_identifiers/split_identifiers.csv",
                colClasses = c(ID = "character", set = "character"))
stopifnot(nrow(ids) == 3403,
          setequal(unique(ids$set), c("training", "internal_validation")))

# ---- analysis data set ----
raw <- read.csv(RAW_CSV, colClasses = c(ID = "character"))
stopifnot(nrow(raw) == 3403, !any(duplicated(raw[[ID_COL]])))
stopifnot(setequal(raw[[ID_COL]], ids$ID))

raw <- merge(ids, raw, by = "ID")                       # attach set assignment
train_df <- raw[raw$set == "training", ][, setdiff(names(raw), "set")]
valid_df <- raw[raw$set == "internal_validation",][, setdiff(names(raw), "set")]

# ---- within-set multiple imputation (outcome excluded from the frame) ----
impute_once <- function(d) {
  d_out  <- d[[OUTCOME]]
  d_pred <- d[, setdiff(names(d), OUTCOME), drop = FALSE]
  im <- mice(d_pred, m = M_IMP, method = METHOD, maxit = MAXIT, seed = SEED_IMP, printFlag = FALSE)
  lapply(seq_len(M_IMP), function(i) {
    comp <- complete(im, i)
    comp[[OUTCOME]] <- d_out                            # outcome re-attached, never imputed
    comp
  })
}
set.seed(1234)                                          # belt-and-braces; mice seed fixed above
train_completed      <- impute_once(train_df)
set.seed(1234)
validation_completed <- impute_once(valid_df)

# ---- structural assertions (mirror the manuscript numbers) ----
stopifnot(length(train_completed) == 5, length(validation_completed) == 5,
          all(sapply(train_completed, nrow) == 2723),
          all(sapply(validation_completed, nrow) == 680),
          all(sapply(train_completed, function(d) !any(is.na(d)))),
          all(sapply(validation_completed, function(d) !any(is.na(d)))),
          all(sapply(train_completed, function(d) sum(d[[OUTCOME]] == "High_Risk")) == 612),
          all(sapply(validation_completed, function(d) sum(d[[OUTCOME]] == "High_Risk")) == 153))

save(train_completed, validation_completed,
     file = "D03_MI_within_sets.RData")
cat(sprintf("[D03] within-set MI done: 5 completed training sets (n = 2,723; 612 HR-HPV+) and 5 completed validation sets (n = 680; 153 HR-HPV+) saved to D03_MI_within_sets.RData\n"))
