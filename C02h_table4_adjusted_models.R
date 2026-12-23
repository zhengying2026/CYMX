#!/usr/bin/env Rscript
# =====================================================================
# C02h_table4_adjusted_models.R — Table 4 generator
# =====================================================================
# Implements the adjustment sets exactly as stated in the Table 4 footnote
# and the Methods:
#   Crude model: the exposure only (unadjusted).
#   Model 1:     exposure + age + the genital tract infection indicators
#                (CT, UU, NG, Trichomonas).
#   Model 2:     Model 1 + the microecological predictors retained by
#                feature selection (BV score, AV score, vaginal pH,
#                leukocyte esterase, sialidase, cocci abundance).
# For each row the analyzed variable is excluded from its own adjustment
# set (Table 4 footnote). Age enters Models 1-2 as a continuous covariate;
# the Low_Age/High_Age rows are the display dichotomy at the cohort median
# (31 years; High_Age = reference), entered as the exposure for the age
# rows only. Estimates are pooled across the five within-set imputations
# using Rubin's rules (Methods, Missing-data handling).
#
# Input : ../../Step01_RawData/D03_MI_within_sets.RData
#         (train_completed[[1..5]], validation_completed[[1..5]]; produced
#          by Step01_RawData/D03_MI_within_sets.R from the preserved split)
# Output: ../../result/Tables/Table 4. Logistic regression analysis.xlsx
# =====================================================================

rm(list = ls()); gc()
script_path <- normalizePath(dirname(local({ .ca <- commandArgs(FALSE); .f <- grep('^--file=', .ca, value = TRUE); if (length(.f)) normalizePath(sub('^--file=', '', .f)[1]) else stop('run via Rscript --file') })))
setwd(script_path)

suppressMessages({library(openxlsx)})

# ---- configuration (single point) ----
OUTCOME <- "Disease"          # High_Risk / Non_High_Risk (never imputed)
M_IMP   <- 5

# display name -> safe modeling key; align right-hand side with the
# column names of the completed data sets if your tree differs
VARMAP <- c(
  AGE = "Age",
  CT  = "Chlamydia_Trachomatis",
  UU  = "Ureaplasma_Urealyticum",
  NG  = "Neisseria_Gonorrhoeae",
  TRI = "Trichomonas",
  BV  = "Bv_Score",
  AV  = "Av_Score",
  PH  = "Ph_Value",
  LE  = "Leukocyte_Esterase",
  SIA = "Sialidase",
  COC = "Coccus"
)

# reference category (first-listed level in Table 4) per exposure
REF_LEVELS <- list(
  CT = "negative", UU = "negative", NG = "negative", TRI = "negative",
  BV = "normal",   AV = "normal",   PH = "normal",   LE = "negative",
  SIA = "negative", COC = "negative"
)
# ordinal exposures with >= 3 levels -> p for trend rows
TREND_KEYS <- c("BV", "LE", "SIA", "COC")

INF_KEYS <- c("CT", "UU", "NG", "TRI")   # Model 1 additions
MIC_KEYS <- c("BV", "AV", "PH", "LE", "SIA", "COC")  # Model 2 additions

# ---- data: five within-set completed cohorts (train_i + validation_i) ----
load("../../Step01_RawData/D03_MI_within_sets.RData")

full_sets <- lapply(seq_len(M_IMP), function(i) {
  d <- rbind(train_completed[[i]], validation_completed[[i]])
  stopifnot(nrow(d) == 3403, !any(is.na(d)))
  stopifnot(all(unname(VARMAP) %in% names(d)))
  names(d)[match(unname(VARMAP), names(d))] <- names(VARMAP)
  d$Disease_num <- ifelse(as.character(d[[OUTCOME]]) == "High_Risk", 1, 0)
  d
})
stopifnot(all.equal(table(full_sets[[1]][[OUTCOME]])[["High_Risk"]], 765))

# ---- Rubin pooling ----
pool_glm <- function(fits) {
  m <- length(fits)
  bt <- sapply(fits, coef)
  est <- rowMeans(bt)
  W <- Reduce(`+`, lapply(fits, vcov)) / m
  B <- apply(bt, 1, var)
  T_ <- W + (1 + 1 / m) * B
  se <- sqrt(T_)
  df <- ifelse(B > 0, (m - 1) * (1 + W / ((1 + 1 / m) * B))^2, Inf)
  list(est = est, se = setNames(se, names(est)), df = setNames(df, names(est)))
}

fmt_p <- function(p) {
  if (is.na(p)) return("")
  if (p < 0.001) return("< 0.001")
  format(round(p, 3), nsmall = 3)
}
fmt_res <- function(key, pool, df_vec) {
  nm <- key
  est <- pool$est[[nm]]; se <- pool$se[[nm]]; df <- pool$df[[nm]]
  or <- exp(est)
  lo <- exp(est - qt(0.975, df) * se); hi <- exp(est + qt(0.975, df) * se)
  p <- 2 * pt(-abs(est / se), df)
  c(format(round(or, 3), nsmall = 3),
    paste0('(', format(round(lo, 3), nsmall = 3), ',',
           format(round(hi, 3), nsmall = 3), ')'),
    fmt_p(p))
}

# ---- per-exposure model run (pooled across M_IMP imputations) ----
run_exposure <- function(key, dats, is_age_display = FALSE) {
  # reference-first level order
  if (is_age_display) {
    lev <- c("High_Age", "Low_Age")   # High = reference (display dichotomy, median 31 y)
  } else {
    lev <- levels(factor(dats[[1]][[key]]))
    lev <- c(REF_LEVELS[[key]], setdiff(lev, REF_LEVELS[[key]]))
  }
  cov_m1 <- if (is_age_display) INF_KEYS else setdiff(c("AGE", INF_KEYS), key)
  cov_m2 <- if (is_age_display) c(INF_KEYS, MIC_KEYS) else setdiff(c("AGE", INF_KEYS, MIC_KEYS), key)

  dats <- lapply(dats, function(d) {
    x <- d
    x$Group <- factor(as.character(x[[key]]), levels = lev)
    x$Num   <- as.numeric(x$Group)
    x
  })

  f_crude <- lapply(dats, function(x) glm(Disease_num ~ Group, family = binomial, data = x))
  f_m1    <- lapply(dats, function(x) glm(as.formula(paste("Disease_num ~ Group +", paste(cov_m1, collapse = " + "))),
                                          family = binomial, data = x))
  f_m2    <- lapply(dats, function(x) glm(as.formula(paste("Disease_num ~ Group +", paste(cov_m2, collapse = " + "))),
                                          family = binomial, data = x))
  p_crude <- pool_glm(f_crude); p_m1 <- pool_glm(f_m1); p_m2 <- pool_glm(f_m2)

  pt <- NULL
  if (key %in% TREND_KEYS) {
    t1 <- lapply(dats, function(x) glm(as.formula(paste("Disease_num ~ Num +", paste(cov_m1, collapse = " + "))),
                                       family = binomial, data = x))
    t2 <- lapply(dats, function(x) glm(as.formula(paste("Disease_num ~ Num +", paste(cov_m2, collapse = " + "))),
                                       family = binomial, data = x))
    pt1 <- pool_glm(t1); pt2 <- pool_glm(t2)
    pt <- c(fmt_p(2 * pt(-abs(pt1$est[["Num"]] / pt1$se[["Num"]]), pt1$df[["Num"]])),
            fmt_p(2 * pt(-abs(pt2$est[["Num"]] / pt2$se[["Num"]]), pt2$df[["Num"]])))
  }

  rows <- list()
  rows[[length(rows) + 1]] <- c(key, rep('', 11))
  for (i in seq_along(lev)) {
    perc <- paste0(sum(dats[[1]][[key]] == lev[i]), '(', round(100 * mean(dats[[1]][[key]] == lev[i]), 2), '%)')
    if (i == 1) {
      rows[[length(rows) + 1]] <- c(lev[i], '-', perc, 'Ref', 'Ref', '', 'Ref', 'Ref', '', 'Ref', 'Ref', '')
    } else {
      nm <- paste0('Group', lev[i])
      rows[[length(rows) + 1]] <- c(lev[i], '-', perc,
                                    fmt_res(nm, p_crude), fmt_res(nm, p_m1), fmt_res(nm, p_m2))
    }
  }
  if (!is.null(pt)) {
    rows[[length(rows) + 1]] <- c('p for trend', rep('', 4), pt[1], '', '', pt[2], '', '', pt[3])
  }
  rows
}

# ---- assemble the full table ----
AGE_DISP <- "Age_Group"   # display dichotomy used only for the age rows
dats_age <- lapply(full_sets, function(d) {
  x <- d
  med <- median(x$AGE)                       # cohort median age (3,403 patients) = 31
  x$Age_Group <- factor(ifelse(x$AGE <= med, "Low_Age", "High_Age"),
                        levels = c("High_Age", "Low_Age"))
  x
})

OUT_ROWS <- list()
OUT_ROWS <- append(OUT_ROWS, run_exposure(AGE_DISP, dats_age, is_age_display = TRUE))  # AGE_DISP = "Age_Group"; column names aligned to D03 completed-set underscores per C02b
for (k in c("CT", "UU", "NG", "TRI", "BV", "AV", "PH", "LE", "SIA", "COC")) {
  OUT_ROWS <- append(OUT_ROWS, run_exposure(k, full_sets))
}

tab <- do.call(rbind, OUT_ROWS)
colnames(tab) <- c('Characteristic', '', 'Case (%)', 'OR', '95%CI', 'P-value',
                   'OR', '95%CI', 'P-value', 'OR', '95%CI', 'P-value')

# ---- write ----
BASE <- normalizePath(file.path(getwd(), "..", ".."))
dir.create(file.path(BASE, "result", "Tables"), recursive = TRUE, showWarnings = FALSE)
out_path <- file.path(BASE, "result", "Tables",
                      "Table 4. Logistic regression analysis.xlsx")
wb <- createWorkbook()
addWorksheet(wb, "Sheet1")
writeData(wb, "Sheet1", tab, colNames = TRUE, rowNames = FALSE)
saveWorkbook(wb, out_path, overwrite = TRUE)
write.csv(tab, file.path(script_path, "table4_adjusted_rows.csv"), row.names = FALSE)
cat(sprintf("[C02h] Table 4 rebuilt with footnote adjustment sets (Rubin-pooled, m = 5 within-set imputations) -> %s\n", out_path))
