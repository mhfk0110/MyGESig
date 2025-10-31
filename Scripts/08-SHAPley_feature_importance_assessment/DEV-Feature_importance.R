rm(list=ls())
gc()

library(iml)

X_val <- readRDS("13-SHAPley_feature_importance_assessment/OLD_Objects/MyBrCa/X_val-minusLR-RNAOnly-MyGESig.rds")
Y_val <- readRDS("13-SHAPley_feature_importance_assessment/OLD_Objects/MyBrCa/Y_val-minusLR-RNAOnly-MyGESig.rds")
load("Sessions/13_SHAPley_values/SHAP_-Clinical_Run_-MyGESig.RData")

modelAll_ALL[[1]][[1]]



Y_val[[s]] <- as.numeric(Y_val[[s]] == "Good_Prognosis")

SHAP_model <- Predictor$new(
  model = modelAll_ALL[[1]][[1]],
  data = as.data.frame(val_data_final[[1]][[1]][,-c(1:2)]),
  y = as.data.frame(val_data_final[[1]][[1]][,2]),
  type = "prob")


model_imp <- FeatureImp$new(predictor = SHAP_model, loss = "ce")

plot(model_imp)
dev.off()

library(MLmetrics)

# Check prediction probabilities
probabilities <- predict(modelAll_ALL[[s]][[iterated_model]], newdata = X_val[[s]], type = "prob")[, "Good_Prognosis"]

# Compare with actual labels
actual <- Y_val[[s]]

# A quick AUC
auc_score <- AUC(actual = actual, predicted = probabilities)
print(auc_score)

data("attrition")

df <- rsample::attrition

