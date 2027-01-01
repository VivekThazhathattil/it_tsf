# ml2 report (S4, S5, S6) -- all questions placed in ch33 (`%%CH 33`), tags ML4/5/6\#k, labels `ch33:ml-<sec>-<k>`
Existing labels used for already-covered topics: learning-problem (ERM, train/test), biasvar, learncurve, ridge-lasso (L1/L2), cv, nfl, leakage, roc (imbalance metrics), calibration, pca, tsne (t-SNE/UMAP), kernel, svm, logistic, op-7 (GD).
Figures: ch33_ml_fuzzy (scripts/fig_ml2_fuzzy.py), ch33_ml_dd (fig_ml2_dd.py), ch33_ml_manifold (fig_ml2_manifold.py).
## S4
4.1 facts/rules/concepts/relations/ontologies -> ch33:ml-4-1 (ontologies also ml-4-7)
4.2 propositional logic: syntax, semantics, connectives, truth tables, equivalence, satisfiability, inference -> ch33:ml-4-2
4.3 FOL: predicates, variables, quantifiers, functions, relations, interpretations -> ch33:ml-4-3
4.4 modus ponens, modus tollens, resolution, unification -> ch33:ml-4-4; forward/backward chaining -> ch33:ml-4-5
4.5 rule-based and production systems -> ch33:ml-4-5
4.6 semantic networks, frames, scripts, conceptual graphs -> ch33:ml-4-1
4.7 knowledge graphs and graph-based reasoning -> ch33:ml-4-6
4.8 ontology engineering, description logics -> ch33:ml-4-7
4.9 non-monotonic, default reasoning, reasoning under uncertainty -> ch33:ml-4-8 (also ml-4-11 Bayes, ml-4-10 fuzzy)
4.10 expert systems: architecture, knowledge acquisition, inference engines, explanation, applications -> ch33:ml-4-9
4.11 fuzzy sets, membership functions, fuzzy relations, FIS, defuzzification -> ch33:ml-4-10
4.12 Bayesian networks, PGMs, probabilistic reasoning -> ch33:ml-4-11
4.13 Markov models and HMMs -> ch33:ml-4-12
4.14 causal reasoning and causal graphs -> ch33:ml-4-13
## S5
5.1 definition, objectives, history, evolution -> ch33:ml-5-1
5.2 AI vs ML vs DL vs data science -> ch33:ml-5-1
5.3 supervised, unsupervised, semi-supervised, self-supervised, RL -> ch33:ml-5-2
5.4 training/validation/test sets -> ch33:ml-5-3
5.5 features, labels, targets, observations, samples, feature spaces -> ch33:ml-5-4
5.6 parameters, hyperparameters, objectives, losses -> ch33:ml-5-4 (losses also existing ch33:losses)
5.7 ERM and SRM -> ch33:ml-5-5 (ERM also ch33:learning-problem)
5.8 generalisation, over/underfitting, bias-variance -> ch33:ml-5-6 + existing ch33:biasvar
5.9 L1, L2, elastic net, dropout, early stopping -> ch33:ml-5-7 (L1/L2 existing ch33:ridge-lasso)
5.10 capacity, learning curves, generalisation error -> ch33:ml-5-6 + existing ch33:learncurve
5.11 leakage -> DUP ch33:leakage; sampling bias, distribution shift -> ch33:ml-5-9; class imbalance -> ch33:ml-5-8 (+ DUP ch33:roc, ml-6-14)
5.12 NFL and limitations -> ch33:ml-5-10 (+ existing ch33:nfl)
## S6
6.1 acquisition, formats, types, quality -> ch33:ml-6-1
6.2 missing values -> ch33:ml-6-2; duplicates, inconsistent records, outliers -> ch33:ml-6-3
6.3 normalisation, standardisation, scaling, transformations -> ch33:ml-6-4
6.4 one-hot, ordinal, target encoding -> ch33:ml-6-6
6.5 feature construction, transformation, extraction -> ch33:ml-6-7
6.6 filter, wrapper, embedded selection -> ch33:ml-6-8
6.7 PCA -> DUP ch33:pca; kernel PCA -> ch33:ml-6-9; ICA -> ch33:ml-6-10; LDA -> ch33:ml-6-11
6.8 t-SNE, UMAP -> DUP ch33:tsne + ch33:ml-6-13 (pitfalls); Isomap, LLE -> ch33:ml-6-12
6.9 oversampling, undersampling, SMOTE, class weighting -> ch33:ml-6-14
6.10 detrending, filtering, resampling, windowing, feature extraction -> ch33:ml-6-15, ml-6-16
6.11 augmentation, synthetic data -> ch33:ml-6-17
6.12 pipelines, reproducible preprocessing -> ch33:ml-6-18
6.13 scaling and distance/gradient-based algorithms -> ch33:ml-6-5
## Caveats
Quoted from memory (flagged in text): history dates, MYCIN/CF formulas, kidney-stone counts, SAT threshold 4.27, Vapnik bound, Bishop 1995, Rete, OWL/PSPACE statements. Not run: HDF5/NetCDF/Parquet, MLflow/DVC/Docker, Rete, ADF test, mixup, DL reasoner. TransE numbers deliberately not quoted beyond composition 90% (toy). Double-descent uses medians (mean infinite at D=n).
