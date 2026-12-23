# Response data package — numeric requests beyond tables and figures (Reviewer 1 & 2, both rounds)

**Manuscript**: HR-HPV positivity prediction from cervicovaginal microbiome indicators (ID 575134a6-3c76-4a8e-bf12-9c4124dce1c3, second revision)
**Covers**: R1 (2nd round) #1/#3/#4; R2 (2nd round) #2/#3; R1 (1st round) major comment 2.
**R1-4 verbatim**: "Supply executable code, preserved split identifiers, package versions, exact tuning grids, and thresholds."

This folder maps one-to-one onto the five items requested, plus the three clarifications raised in the same comment.

## Item-by-item mapping

| R1-4 item | Where in this package |
|---|---|
| **Executable code** | `01_code/` — every script of the final analysis chain, in run order (see below) |
| **Preserved split identifiers** | `02_split_identifiers/split_identifiers.csv` — all 3,403 subjects with `ID` and `set` (training / internal_validation); `split_config.json` — machine-readable split configuration (seed 42, stratified 8:2, generated before imputation) |
| **Package versions** | `03_package_versions/R_sessionInfo.txt` (R 4.3.3) and `python_versions.txt` (Python 3.12.3; scikit-learn 1.10.0, pandas 3.1.2, numpy 2.5.5, scipy 1.18.1) |
| **Exact tuning grids** | `04_tuning_grids/tuning_grids_and_best.csv` — per-model search space, grid construction rule, and the selected best hyperparameters; the Logistic row in the same file records that logistic regression has no tuning parameters |
| **Thresholds** | `05_thresholds/classification_thresholds.csv` — per-model Youden thresholds at full precision (training-set ROC, applied unchanged to the internal validation set) with the decision rule; `genotype_chain_thresholds.json` — per-label thresholds for BR / CC / ECC in the genotype-chain analysis |

## Numeric results requested beyond tables and figures (both review rounds)

| Reviewer request | Where in this package |
|---|---|
| **R1 (2nd round) #1 — validation-set TP/FP/TN/FN counts, exact outcome prevalence, thresholds, averaging definitions; all values regenerated from one set of predictions** | `05_thresholds/confusion_matrix_training.csv` and `confusion_matrix_validation.csv` — per-model TP, FP, TN, FN with the threshold and all class-explicit metrics (Sensitivity/Specificity/Accuracy/Implied accuracy/PPV/F1); exact prevalence: training 612/2,723 = **22.48 %**, internal validation 153/680 = **22.50 %** (recoverable from every row as (TP+FN)/N); thresholds in `classification_thresholds.csv`; averaging definitions in `averaging_definitions.txt` (binary, class-explicit, no macro/micro averaging). All values are generated from the single saved prediction objects of each model (`cls2_clean_result/evalresult_*.RData`) — the same objects regenerate Table 5, Figure 4 and every abstract number. |
| **R1 (2nd round) #3 / R1 (1st round) major comment 2 / R2 #3 — numerical calibration: intercept and slope, Brier score, log loss, development-prevalence baseline, same validation patients** | `05_thresholds/calibration_audit.csv` — per model × set: Brier score, log loss, recalibration intercept and slope (logit(y) = intercept + slope × logit(p); perfect calibration = 0/1), plus a **prevalence-only reference row** (constant = training prevalence 22.48 %, evaluated on the same validation patients, Brier 0.1744 / log loss 0.5332). |
| **R2 (2nd round) #2 — how the five imputations were combined for model fitting, prediction and performance** | Statement (see "Multiple imputation handling" below). |
| **R1 (2nd round) #4 — code / split identifiers / versions / tuning grids / thresholds** | Folders `01_code/` – `05_thresholds/` as mapped above. |

## Multiple imputation handling (R2, 2nd round, comment 2)

Multiple imputation (m = 5, CART, within set) is applied **before model development begins**: the training set (2,723) and the internal validation set (680) are each imputed separately, yielding **five completed data sets per set**. Consistently with the Methods:

1. the hyperparameters of the seven models were selected by grid search with 10-fold cross-validation **within the training set** (Supplementary Table S2);
2. **the final model was fitted on the reference completed training data set (the first of the five)**, the fitted model was used to predict each of the five completed training and validation data sets, and **the predicted probabilities were averaged for each patient**; because the 11 modelling features are fully observed, the five completed data sets coincide on every modelling variable and the averaged predictions equal the single-model predictions.
3. **all reported machine-learning performance measures — AUC, accuracy, sensitivity, specificity, F1 score, log loss, Brier score, calibration slope/intercept, Hosmer–Lemeshow statistics, and the classification metrics derived from the confusion matrices — were computed from these averaged predictions**; the internal validation set was processed analogously, with the fitted model unchanged;
4. no pooling (Rubin's rules) is applied to any machine-learning output; Rubin's rules apply only to the conventional regression inference in the association analyses.

The SHAP analyses were computed from the final tuned XGBoost model fitted on the first completed training data set, and the genotype-chain analysis uses the same split identifiers (`02_split_identifiers/`) and runs on a single completed data set: the 11 modelling features are fully observed, so the five completed data sets coincide on every modelling variable and are numerically identical for this analysis.

## The three clarifications requested by R1-4

1. **R vs scikit-learn implementation.** The single-label models (Table 5, Figure 4, Tables S2–S3 and S5, S8–S9) are fitted in **R** (tidymodels/parnip; the XGBoost engine calls the xgboost R package). The multi-label genotype chain analysis (Table S7, Figure 6) is implemented in **Python** (scikit-learn `RandomForestClassifier` + `ClassifierChain`). The two pipelines share the same split identifiers (`02_split_identifiers/`); the 11 modelling features are fully observed, so the five completed imputed data sets coincide on every modelling variable (the chain analysis runs on one completed data set), and the pipelines are otherwise independent — the chain analysis does not consume any single-label model output.
2. **Probability-averaged chain ensemble vs frequency-ordered single chain.** In Table S7 / Figure 6 this distinction is maintained consistently: **CC = 25 single classifier chains with randomly permuted label orders (fixed seed), their predicted probabilities averaged on the validation set**; **ECC = one single chain following the genotype-frequency ordering (HPV52>16>58>51>39>59>18>56)**. Thresholds for both are reported separately in `05_thresholds/genotype_chain_thresholds.json` (keys `CC` and `ECC`).
3. **Table 4 age odds ratios.** The Low_Age/High_Age rows in Table 4 come from the models in which age was entered as this display dichotomy (cut at the cohort median of 31 years; High_Age = reference); crude models contain the exposure only, and the Model 1 / Model 2 adjustment sets are as stated in the Table 4 footnote (age plus the genital-tract infection indicators for Model 1, with the retained microecological predictors added for Model 2). They are **not** contrasts from a continuous-age model: age was modeled as a continuous variable in the screening, machine-learning, and SHAP analyses, and the per-year odds ratio is reported separately in Table 2.

## Code run order (`01_code/`)

All scripts were executed with R 4.3.3 (`Rscript`) / Python 3.12.3, working directory = the script's own folder; all input/output paths are relative to the project tree rooted two levels above each script (no absolute machine paths appear in the code); table and figure outputs are written to `result/Tables` and `result/Figures` under that root (created as needed).

1. `single_label/C32_clean_package_backbone.R` — leakage-free rerun: loads the preserved split (`02_split_identifiers/`), within-set multiple imputation (m = 5, CART, training 2,723 / validation 680), feature screening inside the training set only (univariable screening → VIF → Boruta, 11 features; the mixed-type association matrix for Fig. 2 is produced alongside for display), preprocessing (normalize + one-hot, no near-zero-variance filter; normalization parameters estimated on the training set only and applied unchanged to the internal validation set, per Methods), 10-fold CV tuning (seed 42) of the 7 models, and evaluation with HR-HPV = positive class.
2. `single_label/C33_clean_result_package.R` — Figure 4 + Tables 5/S2 and S7–S9 from the fitted objects.
3. `single_label/C37_TableS8_clean_audit.R` — confusion-matrix and calibration audit (Table S3).
4. `association/…` — Table 1 (baseline), Table 2/3 (training-set univariable/VIF), Table 4 (multivariable logistic regression with the adjustment sets stated in the Table 4 footnote — crude = exposure only; Model 1 adds age and CT/UU/NG/Trichomonas; Model 2 adds the retained microecological predictors; estimates pooled across the five within-set imputations using Rubin’s rules).
5. `genotype_chain/C00b_prepare_merged_export_clean.R` → `python/classifier_chain_rf_clean.py` → `F08_tableS7_clean.R` / `F06b_figure6_parity.py` — genotype chain analysis, Table S7, Figure 6.
6. `shap/C38_SHAP_final_grouped.R` — SHAP of the final tuned XGBoost model, aggregated to the 11 original variables.
7. `figures/…` — Figure 1 (flowchart), Figure 2 (correlation heatmap), Figure 3 (Boruta).

## Reproducibility notes

- All randomness is seeded: split seed **42**; CV folds seed **42**; grid sampling seeds **42**; genotype-chain analysis seeds **42** (splits/RF) and **123** (bootstrap); SHAP visualisation seed **123**; Table 4 (`association/C02h_table4_adjusted_models.R`) is fully deterministic (Rubin pooling across the five within-set imputations) — no covariate-combination search is involved.
- Random forests in the chain pipeline run single-threaded (`n_jobs=1`) so that reruns reproduce byte-identically (multi-threaded prediction aggregation caused third-decimal drift in earlier runs).
- **This package intentionally contains no raw data, no intermediate objects and no subject-level clinical information.** It holds executable code, anonymous subject identifiers with their set assignment (no clinical variables attached), software metadata and statistical summaries only. The identifiers are de-identified study numbers; no names, dates or record links are included.
- **Rerun check (single-label line).** Running `C32_clean_package_backbone.R` → `C33_clean_result_package.R` → `C37_TableS8_clean_audit.R` should reproduce the tabulated values: confusion-matrix counts and Youden thresholds in Table S3 / `05_thresholds/*.csv` (exact, integer counts); Table 5 metrics and AUCs to 3 decimals. If any validation-set value differs on rerun, the affected tables and figures must be regenerated from the rerun outputs so that every reported value comes from the code as shipped.
- De-identified analysis data sets are available from the corresponding author on reasonable request, consistent with the Data availability statement.
