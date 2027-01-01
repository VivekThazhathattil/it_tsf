# ml4 report (S9 unsupervised, S10 ensembles, S14 Bayesian/probabilistic). 46 questions written, 0 exact DUP. All in ch33 except ML14#5 (ch34).
Partial overlaps (more specific angle written; existing label named in the text): k-means ch33:kmeans, GMM/EM ch33:gmm, cluster comparison ch33:clustercmp, spectral ch35:spectral + ch35:gt-15-4, forest ch33:forest, boosting ch33:boosting, tree ch33:tree, MAP ch33:map, Gaussian VI ch22:vi, VAE ELBO ch34:vae, bootstrap ch22:more3-bootstrap, Kalman ch22:more6-kalman.

## S9
- 9.1 objectives/applications -> ch33:ml-9-1 (+ ch33:pca, ch33:tsne for dimension reduction)
- 9.2 similarity, dissimilarity, distance metrics, cluster validity -> ch33:ml-9-1 (distances, concentration), ch33:ml-9-12 (validity indices)
- 9.3 k-means objective, Lloyd, convergence, limitations -> ch33:ml-9-2 (existing derivation: ch33:kmeans)
- 9.4 k-medoids -> ch33:ml-9-3
- 9.5 hierarchical agglomerative/divisive -> ch33:ml-9-4
- 9.6 linkage single/complete/average/Ward -> ch33:ml-9-5
- 9.7 DBSCAN, HDBSCAN -> ch33:ml-9-6
- 9.8 GMM -> ch33:ml-9-7 (existing: ch33:gmm)
- 9.9 EM -> ch33:ml-9-8
- 9.10 spectral clustering, graph Laplacians -> ch33:ml-9-9 (existing ch35:spectral, ch35:gt-15-4)
- 9.11 fuzzy c-means -> ch33:ml-9-10
- 9.12 self-organising maps -> ch33:ml-9-11
- 9.13 silhouette, Davies-Bouldin, Calinski-Harabasz, ARI -> ch33:ml-9-12
- 9.14 anomaly detection: statistical, isolation forest, one-class SVM, LOF -> ch33:ml-9-13 (statistical, LOF), ch33:ml-9-14 (isolation forest, one-class SVM)
- 9.15 association rules, support/confidence/lift, Apriori -> ch33:ml-9-15

## S10
- 10.1 motivation/theory of ensembles -> ch33:ml-10-1
- 10.2 homogeneous vs heterogeneous -> ch33:ml-10-2
- 10.3 bagging -> ch33:ml-10-4
- 10.4 random forests, extra-trees -> ch33:ml-10-5 (existing: ch33:forest)
- 10.5 boosting fundamentals -> ch33:ml-10-6
- 10.6 AdaBoost -> ch33:ml-10-7
- 10.7 gradient boosting, functional gradient descent -> ch33:ml-10-8 (Newton/second-order extension; the basic derivation is existing ch33:boosting)
- 10.8 XGBoost, LightGBM, CatBoost -> ch33:ml-10-8 (XGBoost maths, run), ch33:ml-10-9 (LightGBM/CatBoost described, NOT run)
- 10.9 stacking, blending, voting -> ch33:ml-10-3 (stacking, blending), ch33:ml-10-2 (voting)
- 10.10 diversity and error correlation -> ch33:ml-10-10 (also ch33:ml-10-1)
- 10.11 bias/variance reduction by ensembles -> ch33:ml-10-11 (also ch33:ml-10-1)
- 10.12 interpretability in ensembles -> ch33:ml-10-12

## S14
- 14.1 Bayesian inference, Bayes' theorem -> ch33:ml-14-1 (existing ch22:bayes)
- 14.2 prior, likelihood, posterior, evidence -> ch33:ml-14-1
- 14.3 MLE and MAP -> ch33:ml-14-2 (existing ch33:map)
- 14.4 Bayesian linear and logistic regression -> ch33:ml-14-3, ch33:ml-14-4
- 14.5 Bayesian neural networks -> ch34:ml-14-5
- 14.6 Bayesian model selection/comparison -> ch33:ml-14-6
- 14.7 MCMC -> ch33:ml-14-7
- 14.8 Metropolis-Hastings -> ch33:ml-14-8
- 14.9 Gibbs sampling -> ch33:ml-14-9
- 14.10 Hamiltonian Monte Carlo -> ch33:ml-14-10
- 14.11 variational inference and ELBO -> ch33:ml-14-11 (existing ch22:vi, ch34:vae)
- 14.12 approximate Bayesian inference -> ch33:ml-14-12
- 14.13 Gaussian processes and kernel methods -> ch33:ml-14-13, ch33:ml-14-14 (existing ch33:kernel)
- 14.14 aleatoric and epistemic uncertainty -> ch33:ml-14-15
- 14.15 prediction and credible intervals -> ch33:ml-14-16
- 14.16 Bayesian optimisation -> ch33:ml-14-17
- 14.17 Bayesian networks and Markov random fields -> ch33:ml-14-18, ch33:ml-14-19

## Counts and caveats
Written 46 (S9 15, S10 12, S14 19); interview-tagged 11; figures 4 (ch33_ml_clusters, ch33_ml_gp, ch33_ml_mcmc, ch33_ml_ensemble; scripts/fig_ml4_*.py, viewed at 70 dpi). All numbers computed in numpy/scipy/scikit-learn 1.6 (HDBSCAN from sklearn); scratch scripts s9*.py, s10*.py, s14*.py in the session scratchpad.
Not run / from memory: XGBoost, LightGBM, CatBoost (not installed; described from papers/docs, ML10#9); PyTorch/Pyro BNN methods (ML14#5; only a numpy deep-ensemble proxy was run); NUTS/Stan; theory constants quoted from memory: k-means++ O(log k) guarantee, Roberts-Gelman-Gilks 0.234 and MALA 0.574, Neal's O(d^{1/4}) HMC scaling (marked as such), Onsager beta_c, Hoffman-Gelman NUTS, Wenzel cold posteriors, Schapire margin/weak-learnability results, Breiman bagging remark.
Minor observations flagged in text: ensemble majority vote worse than best member (ML10#2/#10), mtry=3 worse than bagging on Friedman-1 (ML10#5), tolerance slack of the one-class SVM nu-property (ML9#14).
