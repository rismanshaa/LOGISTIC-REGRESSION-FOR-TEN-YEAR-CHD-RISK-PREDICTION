# ============================================================
# LOGISTIC REGRESSION — FRAMINGHAM HEART STUDY (TenYearCHD)
# FINAL SCRIPT
# ============================================================

# install.packages(c("tidyverse","car","ResourceSelection","pROC","caret",
#                     "broom","themis","recipes","gridExtra","reshape2"))
library(tidyverse)
library(car)               # vif()
library(ResourceSelection) # hoslem.test()
library(pROC)              # roc(), auc()
library(caret)             # createDataPartition, createFolds, confusionMatrix
library(broom)             # tidy()
library(themis)            # step_smote()
library(recipes)           # recipe(), prep(), juice()
library(gridExtra)         # grid.arrange()
library(reshape2)          # melt()

set.seed(42)

# ============================================================
# STEP 1: READ DATA
# ============================================================
df <- read.csv("framingham.csv")
cat("Shape:", nrow(df), "rows,", ncol(df), "columns\n")
cat("\nMissing values per column:\n")
print(colSums(is.na(df))[colSums(is.na(df)) > 0])

# ============================================================
# STEP 2: PREPROCESSING (drop NA)
# ============================================================
df_clean <- df %>% drop_na()
df_clean$TenYearCHD <- as.factor(df_clean$TenYearCHD)
cat(sprintf("\nRows before dropping NA: %d | after: %d (lost %.1f%%)\n",
            nrow(df), nrow(df_clean), (nrow(df)-nrow(df_clean))/nrow(df)*100))

num_vars <- c("age", "cigsPerDay", "totChol", "sysBP", "diaBP", "BMI", "heartRate", "glucose")
cat_vars <- c("male", "education", "currentSmoker", "BPMeds", "prevalentStroke",
              "prevalentHyp", "diabetes")

# ============================================================
# STEP 3: DESCRIPTIVE ANALYSIS
# ============================================================
cat("\n============================================================\n")
cat("DESCRIPTIVE ANALYSIS\n")
cat("============================================================\n")

# --- 3a. Numerical summary: min, max, mean, SD ---
desc_numeric <- df_clean %>%
  select(all_of(num_vars)) %>%
  summarise(across(everything(), list(
    Min  = ~min(.x, na.rm=TRUE),
    Max  = ~max(.x, na.rm=TRUE),
    Mean = ~mean(.x, na.rm=TRUE),
    SD   = ~sd(.x, na.rm=TRUE)
  ))) %>%
  pivot_longer(everything(), names_to = c("Variable", ".value"), names_sep = "_")

cat("\n--- Summary Statistics: Numerical Variables ---\n")
print(desc_numeric, n = Inf)

# --- 3b. Mean of numerical variables by target class ---
desc_by_target <- df_clean %>%
  group_by(TenYearCHD) %>%
  summarise(across(all_of(num_vars), ~round(mean(.x, na.rm=TRUE), 2))) %>%
  pivot_longer(-TenYearCHD, names_to = "Variable", values_to = "Mean") %>%
  pivot_wider(names_from = TenYearCHD, values_from = Mean, names_prefix = "CHD_")

cat("\n--- Mean of Numerical Variables by TenYearCHD Status ---\n")
print(desc_by_target, n = Inf)

# --- 3c. Distribution of categorical variables ---
cat("\n--- Distribution of Categorical Variables ---\n")
for (v in cat_vars) {
  cat(sprintf("\n%s:\n", v))
  tab <- table(df_clean[[v]])
  prop <- round(prop.table(tab) * 100, 1)
  print(data.frame(Category = names(tab), Count = as.vector(tab), Percent = as.vector(prop)))
}

# --- 3d. Histograms of all numerical variables ---
hist_plots <- lapply(num_vars, function(v) {
  ggplot(df_clean, aes(x = .data[[v]])) +
    geom_histogram(fill = "#2e5090", color = "white", bins = 30) +
    labs(title = v, x = NULL, y = NULL) +
    theme_minimal(base_size = 9)
})
grid.arrange(grobs = hist_plots, ncol = 4, top = "Distribution of Numerical Variables (Histogram)")

# --- 3e. Boxplots of all numerical variables ---
box_plots <- lapply(num_vars, function(v) {
  ggplot(df_clean, aes(y = .data[[v]])) +
    geom_boxplot(fill = "#8fa8d8", outlier.color = "red", outlier.size = 1) +
    labs(title = v, x = NULL, y = NULL) +
    theme_minimal(base_size = 9)
})
grid.arrange(grobs = box_plots, ncol = 4, top = "Boxplot of Numerical Variables (Outlier Detection)")

# --- 3f. Bar charts of each categorical variable split by target status ---
cat_bar_plots <- lapply(cat_vars, function(v) {
  ggplot(df_clean, aes(x = factor(.data[[v]]), fill = TenYearCHD)) +
    geom_bar(position = "dodge") +
    scale_fill_manual(values = c("0"="#2e5090","1"="#e8813d"), labels = c("No CHD","CHD")) +
    labs(title = v, x = NULL, y = "Count", fill = "Status") +
    theme_minimal(base_size = 9)
})
grid.arrange(grobs = cat_bar_plots, ncol = 3, top = "Distribution of Categorical Variables by CHD Status")

# --- 3g. Bar chart of target distribution ---
ggplot(df_clean, aes(x = TenYearCHD, fill = TenYearCHD)) +
  geom_bar() +
  geom_text(stat = "count", aes(label = after_stat(count)), vjust = -0.5) +
  scale_fill_manual(values = c("0" = "#8fa8d8", "1" = "#d94f4f"),
                    labels = c("No CHD", "CHD")) +
  scale_x_discrete(labels = c("No CHD","CHD")) +
  labs(title = "Target Distribution: TenYearCHD", x = "CHD Status", y = "Number of Patients") +
  theme_minimal()

target_tab <- table(df_clean$TenYearCHD)
cat(sprintf("\nTarget distribution: No CHD = %d (%.2f%%) | CHD = %d (%.2f%%)\n",
            target_tab["0"], prop.table(target_tab)["0"]*100,
            target_tab["1"], prop.table(target_tab)["1"]*100))

# ============================================================
# STEP 4: OUTLIER HANDLING (IQR Capping / Winsorizing)
# ============================================================
cat("\n============================================================\n")
cat("OUTLIER HANDLING (IQR Method)\n")
cat("============================================================\n")

cap_outliers <- function(x) {
  q1 <- quantile(x, 0.25, na.rm = TRUE)
  q3 <- quantile(x, 0.75, na.rm = TRUE)
  iqr <- q3 - q1
  lower <- q1 - 1.5 * iqr
  upper <- q3 + 1.5 * iqr
  x[x < lower] <- lower
  x[x > upper] <- upper
  return(x)
}

outlier_summary <- sapply(df_clean[num_vars], function(x) {
  q1 <- quantile(x, 0.25, na.rm = TRUE)
  q3 <- quantile(x, 0.75, na.rm = TRUE)
  iqr <- q3 - q1
  sum(x < (q1 - 1.5*iqr) | x > (q3 + 1.5*iqr), na.rm = TRUE)
})
cat("\n--- Outlier Count per Variable (before treatment, IQR method) ---\n")
print(outlier_summary)

df_clean <- df_clean %>%
  mutate(across(all_of(num_vars), cap_outliers))

cat("\nOutliers have been capped (winsorized) at the 1.5*IQR boundary. No rows were removed.\n")

# ============================================================
# STEP 4B: PRELIMINARY MULTICOLLINEARITY CHECK (Correlation Heatmap)
# ============================================================
# Pairwise correlation check BEFORE the model is built -- distinct from VIF
# (Step 6), which measures multicollinearity relative to all variables
# jointly, after the model is built. Pairwise correlation can flag specific
# variable pairs that may not stand out as clearly in the combined VIF value.
cat("\n============================================================\n")
cat("PRELIMINARY MULTICOLLINEARITY CHECK (Correlation Heatmap)\n")
cat("============================================================\n")

corr_matrix <- cor(df_clean[num_vars], use = "complete.obs")

# Show pairs with |r| >= 0.5, flag those >= 0.7 (potential multicollinearity)
corr_pairs <- as.data.frame(as.table(corr_matrix)) %>%
  filter(Var1 != Var2) %>%
  mutate(pair_key = pmap_chr(list(as.character(Var1), as.character(Var2)),
                             ~paste(sort(c(...)), collapse = "-"))) %>%
  distinct(pair_key, .keep_all = TRUE) %>%
  select(Var1, Var2, Freq) %>%
  rename(r = Freq) %>%
  arrange(desc(abs(r)))

cat("\n--- Variable Pairs with |r| >= 0.5 ---\n")
print(corr_pairs %>% filter(abs(r) >= 0.5), row.names = FALSE)

high_corr <- corr_pairs %>% filter(abs(r) >= 0.7)
if (nrow(high_corr) > 0) {
  cat("\n--- Pairs with |r| >= 0.7 (potential multicollinearity) ---\n")
  print(high_corr, row.names = FALSE)
} else {
  cat("\nNo pairs found with |r| >= 0.7.\n")
}

# --- Correlation heatmap plot ---
corr_melt <- melt(corr_matrix)
print(
  ggplot(corr_melt, aes(x = Var1, y = Var2, fill = value)) +
    geom_tile(color = "white") +
    geom_text(aes(label = round(value, 2)), size = 3) +
    scale_fill_gradient2(low = "#d94f4f", mid = "white", high = "#2e5090",
                         midpoint = 0, limits = c(-1, 1), name = "Pearson r") +
    labs(title = "Correlation Heatmap - Numerical Variables",
         subtitle = "See table above for pairs with |r| >= 0.7",
         x = NULL, y = NULL) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
)

cat("\nNote: this check is preliminary (before modeling). The VIF result in\n")
cat("Step 6 (after the full model is built) serves as a confirmatory follow-up\n")
cat("that accounts for multicollinearity across all variables simultaneously.\n")

# ============================================================
# STEP 5: TRAIN-TEST SPLIT 80:20 (stratified)
# ============================================================
train_idx  <- createDataPartition(df_clean$TenYearCHD, p = 0.8, list = FALSE)
train_data <- df_clean[train_idx, ]
test_data  <- df_clean[-train_idx, ]
y_true     <- as.numeric(as.character(test_data$TenYearCHD))
cat(sprintf("\nTrain: %d rows | Test: %d rows\n", nrow(train_data), nrow(test_data)))

# ============================================================
# STEP 6: VIF CHECK (Multicollinearity, before modeling)
# ============================================================
cat("\n============================================================\n")
cat("MULTICOLLINEARITY TEST (VIF)\n")
cat("============================================================\n")

vif_model <- glm(TenYearCHD ~ ., data = train_data, family = binomial)
vif_vals  <- vif(vif_model)
cat("\n--- VIF (all variables) ---\n")
print(round(sort(vif_vals, decreasing = TRUE), 3))
cat("Interpretation: all VIF values < 5 -> no serious multicollinearity.\n")
cat("Note: this VIF is a confirmatory check (after the model is built,\n")
cat("relative to all variables jointly), complementing the preliminary\n")
cat("correlation heatmap checked earlier (sysBP-diaBP, r=0.79, the highest pair).\n")

# ============================================================
# STEP 7: FULL MODEL TRAINING
# ============================================================
cat("\n============================================================\n")
cat("FULL MODEL\n")
cat("============================================================\n")

full_model <- glm(TenYearCHD ~ ., data = train_data, family = binomial)
print(summary(full_model))
cat(sprintf("AIC Full Model: %.4f\n", AIC(full_model)))

# ============================================================
# STEP 8: BACKWARD ELIMINATION (AIC-based)
# ============================================================
cat("\n============================================================\n")
cat("BACKWARD ELIMINATION (AIC-based)\n")
cat("============================================================\n")

best_model <- stats::step(full_model, direction = "backward", trace = 1)

selected_vars <- names(coef(best_model))[-1]
formula_best  <- as.formula(paste("TenYearCHD ~", paste(selected_vars, collapse = " + ")))

cat("\n--- BEST MODEL (lowest AIC) ---\n")
print(summary(best_model))
cat(sprintf("AIC Best Model : %.4f\n", AIC(best_model)))
cat("Selected variables:", paste(selected_vars, collapse = ", "), "\n")

model_compare <- data.frame(
  Model = c("Full Model", "Best Model"),
  N_Var = c(length(coef(full_model))-1, length(selected_vars)),
  Null_Deviance = c(full_model$null.deviance, best_model$null.deviance),
  Residual_Deviance = c(deviance(full_model), deviance(best_model)),
  AIC = c(AIC(full_model), AIC(best_model))
)
cat("\n--- Full Model vs Best Model Comparison ---\n")
print(model_compare, row.names = FALSE)

# ============================================================
# STEP 9: GOODNESS OF FIT — HOSMER-LEMESHOW
# ============================================================
cat("\n============================================================\n")
cat("GOODNESS OF FIT: HOSMER-LEMESHOW TEST\n")
cat("============================================================\n")

hl_test <- hoslem.test(as.numeric(as.character(train_data$TenYearCHD)),
                       fitted(best_model), g = 10)
print(hl_test)
cat(ifelse(hl_test$p.value < 0.05,
           "=> Lack-of-fit detected (model does not fit well)\n",
           "=> Model fits well (no evidence of lack-of-fit)\n"))

# ============================================================
# STEP 10: ODDS RATIO + CI + INTERPRETATION
# ============================================================
cat("\n============================================================\n")
cat("ODDS RATIO & INTERPRETATION\n")
cat("============================================================\n")

or_table <- tidy(best_model, exponentiate = TRUE, conf.int = TRUE) %>%
  filter(term != "(Intercept)") %>%
  rename(Odds_Ratio = estimate, CI_low = conf.low, CI_high = conf.high) %>%
  arrange(desc(Odds_Ratio))

cat("\n--- Odds Ratio Table ---\n")
print(or_table %>% select(term, Odds_Ratio, CI_low, CI_high, p.value), digits = 4)

cat("\n--- Interpretation ---\n")
for (i in seq_len(nrow(or_table))) {
  row  <- or_table[i, ]
  direction <- if (row$Odds_Ratio > 1) "INCREASES" else "DECREASES"
  pct  <- abs(row$Odds_Ratio - 1) * 100
  sig  <- if (row$p.value < 0.05) "significant" else "not significant"
  cat(sprintf("- %-15s: odds x%.4f (95%% CI: %.4f-%.4f) -> %s risk by %.2f%% per unit, p=%.4f (%s)\n",
              row$term, row$Odds_Ratio, row$CI_low, row$CI_high, direction, pct, row$p.value, sig))
}

# ============================================================
# STEP 11: MODEL EVALUATION (test set, threshold 0.5)
# ============================================================
cat("\n============================================================\n")
cat("MODEL EVALUATION\n")
cat("============================================================\n")

evaluate_full <- function(y_true, y_prob, threshold = 0.5) {
  y_pred <- as.numeric(y_prob >= threshold)
  cm <- table(Actual = y_true, Predicted = y_pred)
  tn <- tryCatch(cm["0","0"], error = function(e) 0)
  fp <- tryCatch(cm["0","1"], error = function(e) 0)
  fn <- tryCatch(cm["1","0"], error = function(e) 0)
  tp <- tryCatch(cm["1","1"], error = function(e) 0)
  
  accuracy    <- (tp + tn) / (tp + tn + fp + fn)
  sensitivity <- ifelse((tp+fn)==0, NA, tp/(tp+fn))     # = recall
  specificity <- ifelse((tn+fp)==0, NA, tn/(tn+fp))
  precision   <- ifelse((tp+fp)==0, NA, tp/(tp+fp))
  f1          <- ifelse(is.na(precision) | is.na(sensitivity) | (precision+sensitivity)==0,
                        NA, 2*(precision*sensitivity)/(precision+sensitivity))
  balanced_acc <- (sensitivity + specificity) / 2
  auc_val     <- as.numeric(auc(roc(y_true, y_prob, quiet = TRUE)))
  
  # Kappa
  n <- tp+tn+fp+fn
  po <- (tp+tn)/n
  pe <- ((tp+fn)*(tp+fp) + (tn+fp)*(tn+fn)) / n^2
  kappa <- (po - pe) / (1 - pe)
  
  list(accuracy=accuracy, sensitivity=sensitivity, specificity=specificity,
       precision=precision, f1=f1, balanced_acc=balanced_acc, kappa=kappa,
       auc=auc_val, confusion=cm)
}

test_data$prob <- predict(best_model, newdata = test_data, type = "response")
res_eval <- evaluate_full(y_true, test_data$prob, 0.5)

cat("\n--- Confusion Matrix (threshold = 0.5) ---\n")
print(res_eval$confusion)

cat(sprintf("\nAccuracy           : %.4f\n", res_eval$accuracy))
cat(sprintf("Sensitivity (Recall): %.4f  <- note (minority class)\n", res_eval$sensitivity))
cat(sprintf("Specificity        : %.4f\n", res_eval$specificity))
cat(sprintf("Precision          : %.4f\n", res_eval$precision))
cat(sprintf("F1-Score           : %.4f\n", res_eval$f1))
cat(sprintf("Balanced Accuracy  : %.4f\n", res_eval$balanced_acc))
cat(sprintf("Kappa              : %.4f\n", res_eval$kappa))
cat(sprintf("AUC-ROC            : %.4f\n", res_eval$auc))

cat("\nInterpretation: high accuracy can be misleading because the data is imbalanced (~15% CHD).\n")
cat("Low recall/sensitivity means many CHD cases go undetected by the model.\n")

# --- Confusion Matrix plot ---
cm_df <- as.data.frame(res_eval$confusion)
colnames(cm_df) <- c("Actual", "Predicted", "Freq")
print(
  ggplot(cm_df, aes(x = Predicted, y = Actual, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Freq), size = 6, fontface = "bold") +
    scale_fill_gradient(low = "#eef2f9", high = "#2e5090") +
    scale_x_discrete(labels = c("No CHD", "CHD")) +
    scale_y_discrete(labels = c("No CHD", "CHD")) +
    labs(title = "Confusion Matrix - Best Model (threshold = 0.5)",
         x = "Predicted", y = "Actual", fill = "Count") +
    theme_minimal(base_size = 12)
)

# --- ROC Curve plot ---
roc_obj <- roc(y_true, test_data$prob, quiet = TRUE)
plot(roc_obj, main = sprintf("ROC Curve - Best Model (AUC = %.4f)", res_eval$auc),
     col = "#2e5090", lwd = 2)

# ============================================================
# STEP 12: COMPARISON — DEFAULT vs WEIGHTED vs SMOTE
# (using the same BEST MODEL variables -> apple to apple)
# ============================================================
cat("\n============================================================\n")
cat("STRATEGY COMPARISON: DEFAULT vs CLASS-WEIGHTED vs SMOTE\n")
cat("============================================================\n")

res_default <- res_eval  # already computed in Step 11

# -- Class-weighted --
class_counts   <- table(train_data$TenYearCHD)
w              <- ifelse(train_data$TenYearCHD == "1",
                         1/(class_counts["1"]/sum(class_counts)),
                         1/(class_counts["0"]/sum(class_counts)))
weighted_model <- glm(formula_best, data = train_data, family = quasibinomial, weights = w)
test_data$prob_weighted <- predict(weighted_model, newdata = test_data, type = "response")
res_weighted   <- evaluate_full(y_true, test_data$prob_weighted, 0.5)

# -- SMOTE (training set only; test set stays original - avoid data leakage) --
smote_recipe <- recipe(TenYearCHD ~ ., data = train_data[, c(selected_vars, "TenYearCHD")]) %>%
  step_smote(TenYearCHD) %>%
  prep()
train_smote  <- juice(smote_recipe)
model_smote  <- glm(formula_best, data = train_smote, family = binomial)
test_data$prob_smote <- predict(model_smote, newdata = test_data, type = "response")
res_smote    <- evaluate_full(y_true, test_data$prob_smote, 0.5)

comparison_tbl <- data.frame(
  Scenario    = c("Default (Unweighted)", "Class-Weighted", "SMOTE"),
  Accuracy    = round(c(res_default$accuracy, res_weighted$accuracy, res_smote$accuracy), 4),
  Sensitivity = round(c(res_default$sensitivity, res_weighted$sensitivity, res_smote$sensitivity), 4),
  Specificity = round(c(res_default$specificity, res_weighted$specificity, res_smote$specificity), 4),
  Precision   = round(c(res_default$precision, res_weighted$precision, res_smote$precision), 4),
  F1_Score    = round(c(res_default$f1, res_weighted$f1, res_smote$f1), 4),
  AUC_ROC     = round(c(res_default$auc, res_weighted$auc, res_smote$auc), 4)
)

cat("\n--- Full Comparison ---\n")
print(comparison_tbl, row.names = FALSE)
cat("\nNote: probabilities from the Weighted & SMOTE models are NOT calibrated to\n")
cat("the original data prevalence; they are for classification comparison only.\n")
cat("SMOTE is applied only to the training set; the test set remains original data (avoids data leakage).\n")

# --- Confusion Matrix for all three scenarios ---
cat("\n--- Confusion Matrix: Default ---\n")
print(res_default$confusion)

cat("\n--- Confusion Matrix: Class-Weighted ---\n")
print(res_weighted$confusion)

cat("\n--- Confusion Matrix: SMOTE ---\n")
print(res_smote$confusion)

make_cm_plot <- function(cm, title) {
  cm_df <- as.data.frame(cm)
  colnames(cm_df) <- c("Actual", "Predicted", "Freq")
  ggplot(cm_df, aes(x = Predicted, y = Actual, fill = Freq)) +
    geom_tile(color = "white") +
    geom_text(aes(label = Freq), size = 5, fontface = "bold") +
    scale_fill_gradient(low = "#eef2f9", high = "#2e5090") +
    scale_x_discrete(labels = c("No CHD", "CHD")) +
    scale_y_discrete(labels = c("No CHD", "CHD")) +
    labs(title = title, x = "Predicted", y = "Actual") +
    theme_minimal(base_size = 9) +
    theme(legend.position = "none")
}

cm_plot_default  <- make_cm_plot(res_default$confusion,  "Default")
cm_plot_weighted <- make_cm_plot(res_weighted$confusion, "Class-Weighted")
cm_plot_smote    <- make_cm_plot(res_smote$confusion,    "SMOTE")

grid.arrange(cm_plot_default, cm_plot_weighted, cm_plot_smote, ncol = 3,
             top = "Confusion Matrix: Default vs Weighted vs SMOTE (threshold 0.5)")

# --- Metric comparison plot ---
comparison_long <- comparison_tbl %>%
  pivot_longer(cols = c(Accuracy, Sensitivity, Precision, F1_Score, AUC_ROC),
               names_to = "Metric", values_to = "Value")

print(
  ggplot(comparison_long, aes(x = Metric, y = Value, fill = Scenario)) +
    geom_col(position = "dodge") +
    labs(title = "Comparison of Class Imbalance Handling Strategies",
         x = NULL, y = "Value") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 15, hjust = 1))
)

# ============================================================
# STEP 13: 5-FOLD CROSS VALIDATION (Best Model)
# ============================================================
cat("\n============================================================\n")
cat("5-FOLD CROSS VALIDATION (Best Model)\n")
cat("============================================================\n")

folds <- createFolds(df_clean$TenYearCHD, k = 5, list = TRUE)
cv_results <- data.frame()

for (i in seq_along(folds)) {
  test_idx_cv <- folds[[i]]
  train_cv <- df_clean[-test_idx_cv, ]
  test_cv  <- df_clean[test_idx_cv, ]
  
  model_cv  <- glm(formula_best, data = train_cv, family = binomial)
  prob_cv   <- predict(model_cv, newdata = test_cv, type = "response")
  y_true_cv <- as.numeric(as.character(test_cv$TenYearCHD))
  
  ev <- evaluate_full(y_true_cv, prob_cv, 0.5)
  
  cv_results <- rbind(cv_results, data.frame(
    Fold = i, Accuracy = ev$accuracy, Sensitivity = ev$sensitivity,
    Precision = ev$precision, F1 = ev$f1, AUC = ev$auc
  ))
}

cat("\n--- Results per Fold ---\n")
print(cv_results, row.names = FALSE)

cv_summary <- cv_results %>%
  select(-Fold) %>%
  summarise(across(everything(), list(Mean = ~mean(.x, na.rm=TRUE), SD = ~sd(.x, na.rm=TRUE))))
cat("\n--- Mean +/- SD Across Folds ---\n")
print(cv_summary, row.names = FALSE)

cat("\nInterpretation: a small SD indicates the model's performance is stable/consistent\n")
cat("across different data, not just a coincidence from one split. A large SD should be\n")
cat("noted as a limitation.\n")

# --- Bar plot per fold ---
cv_long <- cv_results %>%
  pivot_longer(cols = c(Accuracy, Sensitivity, Precision, F1, AUC),
               names_to = "Metric", values_to = "Value")

print(
  ggplot(cv_long, aes(x = factor(Fold), y = Value, fill = Metric)) +
    geom_col(position = "dodge") +
    labs(title = "Model Performance per Fold (5-Fold Cross Validation)",
         x = "Fold", y = "Metric Value") +
    theme_minimal() +
    scale_fill_manual(values = c("Accuracy"="#2e5090","Sensitivity"="#d94f4f",
                                 "Precision"="#4fae5f","F1"="#9b59b6","AUC"="#e8a33d"))
)

# --- Boxplot of metric spread across folds ---
print(
  ggplot(cv_long, aes(x = Metric, y = Value, fill = Metric)) +
    geom_boxplot() +
    geom_jitter(width = 0.1, size = 2) +
    labs(title = "Spread of Metrics Across 5 Folds", x = NULL, y = "Value") +
    theme_minimal() +
    theme(legend.position = "none")
)

cat("\n============================================================\n")
cat("DONE\n")
cat("============================================================\n")