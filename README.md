# Logistic Regression for Ten-Year CHD Risk Prediction: Addressing Class Imbalance in the Framingham Dataset

An interpretable logistic regression model for ten-year coronary heart disease (CHD) risk, and a comparison of how class-imbalance handling (none, class weighting, SMOTE) changes its behaviour.

## Research question
Do class-imbalance techniques actually improve a model's ability to discriminate, or do they mainly move its operating point?

## Data
Framingham Heart Study dataset from Kaggle (`framingham.csv`, not included): 4,238 observations, 15 predictors, target `TenYearCHD`. After listwise deletion, 3,656 observations remain (557 CHD events, 15.24%).

## Method
1. Listwise deletion of missing values
2. Descriptive analysis
3. IQR winsorizing of the 8 numerical variables
4. Multicollinearity screening (Pearson |r| ≥ 0.7, VIF < 5)
5. Stratified 80:20 train-test split (2,926 / 730)
6. Full logistic regression, then AIC-based backward elimination
7. Hosmer-Lemeshow test and odds ratios
8. Test-set evaluation at threshold 0.5
9. Default vs class-weighted vs SMOTE (training data only)
10. 5-fold cross-validation

![Methodology](figures/methodology_flow.jpeg)

## Results

### Final model (6 predictors, AIC 2235.3, Hosmer-Lemeshow p = 0.959)
| Predictor | Odds ratio | 95% CI | p-value |
|---|---|---|---|
| diabetes | 1.90 | 1.147–3.100 | 0.0109 |
| male | 1.57 | 1.247–1.979 | 0.0001 |
| prevalentHyp | 1.35 | 0.990–1.831 | 0.0573 |
| age | 1.07 | 1.056–1.085 | <0.0001 |
| cigsPerDay | 1.02 | 1.011–1.030 | <0.0001 |
| sysBP | 1.02 | 1.008–1.023 | <0.0001 |

Odds ratios for age, cigsPerDay and sysBP are per one unit.

### Class-imbalance strategies (test set)
| Scenario | Accuracy | Sensitivity | Specificity | Precision | F1 | AUC |
|---|---|---|---|---|---|---|
| Default | 0.848 | 0.054 | 0.990 | 0.500 | 0.098 | 0.736 |
| Class-weighted | 0.677 | 0.703 | 0.672 | 0.278 | 0.398 | 0.736 |
| SMOTE | 0.671 | 0.703 | 0.666 | 0.274 | 0.394 | 0.737 |

Rebalancing raised sensitivity from 5.4% to 70.3%, at the cost of accuracy, specificity and precision. AUC stayed essentially unchanged, so the gain comes from a shifted operating point rather than better discrimination.

![ROC curve](figures/roc_curve.png)
![Confusion matrices](figures/confusion_matrices_imbalance.png)
![Strategy comparison](figures/imbalance_comparison.png)

### 5-fold cross-validation (default model)
| Metric | Mean | SD |
|---|---|---|
| Accuracy | 0.8485 | 0.0032 |
| Sensitivity | 0.0485 | 0.0163 |
| Precision | 0.5323 | 0.1078 |
| F1 | 0.0884 | 0.0283 |
| AUC | 0.7310 | 0.0292 |

## Limitations
- Single cohort, with no external validation.
- Only the 0.5 threshold was compared; threshold tuning was not explored.
- Variables were selected before cross-validation, so CV results may be slightly optimistic.
- Winsorizing bounds were computed on the full dataset before the train-test split.
- This is academic work, not a clinical tool.

## Repository structure
```
R/FinalScriptCDA.R   full analysis script
figures/       figures from the paper
```

## Reproducing
Download `framingham.csv` from Kaggle into the repository root, then run:

```r
install.packages(c("tidyverse", "car", "ResourceSelection", "pROC", "caret",
                   "broom", "themis", "recipes", "gridExtra", "reshape2"))
source("R/FinalScriptCDA.R", echo = TRUE, max.deparse.length = Inf)
```

The script uses `set.seed(42)`. Results may vary slightly across R and package versions.

## Authors
Risma Choerunnisa, Berliana Indah Alyanti, Feriza Anggraeni, Richella Macharlen Yasper, Edwin Setiawan Nugraha
Actuarial Science Department, Faculty of Business, President University
