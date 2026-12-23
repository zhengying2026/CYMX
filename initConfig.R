# =====================================================================
# initConfig.R — project configuration
# Project: classifying contemporaneous HR-HPV positivity and genotype
#          co-infection from genital tract microecological and pathogen
#          characteristics (manuscript ID 575134a6-3c76-4a8e-bf12-9c4124dce1c3)
# =====================================================================

library(haven)
library(mice)

# ---- outcome / class conventions ----
Disease               <- "High_Risk"       # outcome class of interest
Reference_Group       <- "Non_High_Risk"   # negative class
Analysis_Group        <- "High_Risk"       # positive class

# ---- probability column names used by the tidymodels predict(type="prob") ----
Pred_Reference_Group <- paste0(".pred_", Reference_Group)
Pred_Analysis_Group  <- paste0(".pred_", Analysis_Group)

# ---- cross-validation ----
Fold_Num <- 10
