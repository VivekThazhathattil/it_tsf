# ml3 report: S7 regression, S8 classification (all in ch33; labels `ch33:ml-<sec>-<k>`, tag ML<sec>#k)
Existing labels used (DUP/partial): ols, map, ridge-lasso, logistic, svm, kernel, tree, forest, boosting, knn, nb, roc, calibration, leakage, biasvar, cv (ch33); ps-g8.
## S7
- 7.1 simple/multiple linear regression | ch33:ml-7-1, ml-7-2 (+ existing ch33:ols, ch33:ps-g8)
- 7.2 OLS derivation | DUP ch33:ols (+ ch33:ps-g8); projection view ch33:ml-7-1
- 7.3 normal equations, matrix form | ch33:ml-7-1 (hat matrix, QR vs normal equations), existing ch33:ols
- 7.4 assumptions: linearity, independence, homoscedasticity, normality | ch33:ml-7-3, ch33:ml-7-4 (multicollinearity/VIF)
- 7.5 polynomial and nonlinear regression | polynomial ch33:ml-7-5; nonlinear (Gauss-Newton) ch33:ml-7-6
- 7.6 ridge, lasso | ch33:ml-7-7 (ridge SVD, dof), ch33:ml-7-8 (lasso), existing ch33:ridge-lasso, ch33:map
- 7.7 elastic net | ch33:ml-7-9
- 7.8 Bayesian linear regression | ch33:ml-7-10
- 7.9 regression trees | ch33:ml-7-11
- 7.10 random forest regression | ch33:ml-7-12 (existing ch33:forest for classification/general)
- 7.11 gradient boosting regression | ch33:ml-7-13 (existing ch33:boosting)
- 7.12 SVR | ch33:ml-7-14
- 7.13 kNN regression | ch33:ml-7-15 (existing ch33:knn)
- 7.14 Gaussian process regression | ch33:ml-7-16
- 7.15 MSE, RMSE, MAE, median AE, R2, adjusted R2 | ch33:ml-7-17
- 7.16 residual analysis, CI, PI, uncertainty | ch33:ml-7-18 (also ch33:ml-7-3)
## S8
- 8.1 binary/multiclass/multilabel | ch33:ml-8-1 (+ ch33:ml-8-2 softmax gradient)
- 8.2 logistic regression, probabilistic interpretation | ch33:ml-8-3, ch33:ml-8-2; existing ch33:logistic
- 8.3 decision boundaries, thresholds | ch33:ml-8-4, ch33:ml-8-20
- 8.4 kNN classification | ch33:ml-8-5 (existing ch33:knn)
- 8.5 naive Bayes Gaussian/multinomial/Bernoulli | ch33:ml-8-6 (existing ch33:nb)
- 8.6 trees: entropy, Gini, information gain, pruning | ch33:ml-8-7 (entropy/Gini/gain in existing ch33:tree)
- 8.7 random forests, feature importance | ch33:ml-8-8 (existing ch33:forest)
- 8.8 SVM: max margin, soft margin, kernels, kernel trick | ch33:ml-8-9; DUP max-margin/kernel trick ch33:svm, ch33:kernel
- 8.9 ensemble classification | ch33:ml-8-10
- 8.10 gradient boosting classifiers | ch33:ml-8-11 (existing ch33:boosting)
- 8.11 AdaBoost, XGBoost, LightGBM, CatBoost | ch33:ml-8-12 (AdaBoost), ch33:ml-8-13 (XGBoost derivation; LightGBM/CatBoost described from documentation, not run)
- 8.12 LDA, QDA | ch33:ml-8-14
- 8.13 neural-network classification | ch33:ml-8-15 (numpy MLP; backprop itself in ch34)
- 8.14 accuracy, precision, recall, specificity, F1, balanced accuracy, MCC | ch33:ml-8-16 (existing ch33:roc for imbalance)
- 8.15 confusion matrices, classification reports | ch33:ml-8-16, ch33:ml-8-1
- 8.16 ROC, AUC | ch33:ml-8-17; existing ch33:roc
- 8.17 PR curves, average precision | ch33:ml-8-18
- 8.18 calibration, calibration curves, Brier score | ch33:ml-8-19; DUP calibration curves/Platt/isotonic ch33:calibration
- 8.19 cost-sensitive classification, thresholds | ch33:ml-8-20, ch33:ml-8-4
## Counts
38 questions written (S7: 18, S8: 20), 11 interview-tagged, 3 figures (ch33_ml_poly, ch33_ml_gp, ch33_ml_extrap; scripts/fig_ml3_*.py), numbers from scripts/ml3_numbers.py and scripts/ml3_numbers2.py. DUP-only bullets: none fully (7.2, 8.8 partly, 8.18 partly covered by existing).
## Caveats
- Not run / from documentation or memory: LightGBM and CatBoost internals (XGBoost objective is derived), Zou-Hastie grouping-effect bound and 1+lambda2 rescaling (quoted from memory, flagged in text), PyTorch/Keras not used (numpy MLP was run).
- Simulation numbers (coverage, MDI, SVM, ensemble accuracies) depend on fixed seeds; small test sets (iris 38, wine 45, breast cancer 142) so 1-3 point differences are noise (stated in text).
- Chebyshev-basis polynomial fit in the figure vs monomial-basis numbers in text (stated).
