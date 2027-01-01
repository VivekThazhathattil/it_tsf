# iq4 report (ch20, ch22, ch23): 17 + 16 + 15 = 48 new questions, staged in notes/onenote/iq4.tex

No figures were made (none needed). All numeric claims were computed with numpy/scipy/sympy in scratch scripts (v20.py, v20b.py, v22.py, v22b.py, v23.py, v23b.py in the session scratchpad `...\scratchpad\iq4\`, not copied into the repo). Labels `chNN:iq-k` are unique and do not occur in chapters/*.tex or other staged files; tags `[interview; IQ<NN>\#k]`.

Dedupe: titles and keyword greps of ch20/22/23 and notes/onenote/*.tex were checked. Topics dropped as already covered: Landauer, quantisation/ADC bits, false nearest neighbours, bootstrap, FDR/Bonferroni, LOOCV, Simpson's paradox, gambler's ruin/optional stopping, Borel-Cantelli, Lorenz fixed points and Kaplan-Yorke, Poincare-Bendixson, Wiener filter, Monty Hall and birthday problem (staged in ml1/ml6 by other agents).

## ch20 (17)
1. Box-Muller transform (derivation, Marsaglia variant) - checked: mean/var/corr/KS on 1e6 pairs.
2. Coupon collector, K H_K, K=100: 518.7 +- 125.8 - checked by simulation (2000 runs).
3. Fixed points of a random permutation (indicator trick, E=Var=1, P(none)->1/e) - checked n=10 by simulation + exact sum.
4. Expected maximum of n samples (exponential H_n, Gaussian sqrt(2 ln n) and refined centring) - checked by simulation n=10..1e5.
5. Law of total variance (intermittent turbulent / non-turbulent example) - checked 0.538 by simulation.
6. Poisson limit of binomial, Le Cam bound, superposition, thinning - TV distances computed.
7. Wald's identity and compound-sum variance (Poisson N, exponential X) - checked by simulation.
8. Memoryless property implies exponential (proof, hazard, discrete case, Weibull ageing) - arithmetic only.
9. Is H(X+Y) >= H(X)? (independent proof, Y=-X counterexample, two dice 3.274 bits) - computed.
10. Maximum entropy: exponential for fixed mean, power law for fixed E ln X; entropies of rival densities computed.
11. Gaussian tail probabilities, Mills bound, 5 sigma rates vs Laplace - computed with scipy.
12. Two-child / "at least one" conditional probability and Tuesday variant (1/3, 1/2, 13/27) - enumerated.
13. Polya recurrence, return probability 0.3405 in 3D - Watson integral computed numerically (1.5164).
14. Monte Carlo error N^-1/2, pi estimation, ball/cube ratio, antithetic and stratified sampling - computed by repeated runs.
15. Records in an i.i.d. sequence (1/k, H_n) - checked by simulation (n=1e4, 2000 runs).
16. Information lower bound for comparison sorting (log2 n!, Stirling, merge sort) - computed.
17. Entropy of a mixture (bounds, Jensen-Shannon), gamma=0.3 example - numerically integrated.

## ch22 (16)
1. MLE for U(0,theta): bias, MSE, failure of Cramer-Rao, exact interval - simulated.
2. Power and sample size (n = 2 (z+z)^2 sigma^2/delta^2) - checked by simulated t tests.
3. Kolmogorov-Smirnov test, Lilliefors, Anderson-Darling - simulated rejection rates and Lilliefors 95% point.
4. ROC and AUC = P(S1>S0), Gaussian AUC, rare-event precision - computed, one simulation.
5. Wald SPRT: thresholds, ASN, comparison with fixed n - simulated (20000 runs per hypothesis); Wald's approximations underestimate ASN because of overshoot (stated in the text).
6. Delta method and Fisher z for the correlation coefficient, CI for r=0.5, n=30 - simulated (1e5).
7. Variance of the sample variance and kurtosis; sample sizes; chi-square CI - computed; t5 simulation (26% vs formula 28%).
8. OLS covariance, Gauss-Markov, collinearity (VIF) - simulated designs.
9. Sufficiency and Rao-Blackwell (Poisson e^-lambda) - simulated (variance 0.2326 -> 0.01426).
10. Optional stopping inflates type-I error (11.8%, 31.4%, 48.6%, 62.1%) - simulated.
11. Permutation test, exact p = 2/252, vs t test - enumerated all 252 relabellings.
12. Anscombe's quartet - the four data sets were typed from memory and the summary statistics recomputed (they reproduce the well-known values, which supports the data).
13. Median of means for heavy-tailed data (Pareto 1.5) - simulated; the text states the estimator's downward bias; theoretical guarantee constants are not reproduced.
14. Rule of three - computed.
15. MSE-optimal variance divisor n+1 - derived and simulated.
16. Distribution-free CI for the median from order statistics - exact binomial sums, Cauchy simulation.

## ch23 (15)
1. Lyapunov functions: Lorenz global stability r<1 and trapping region (R^2 = 1540.3) - dV/dt formula checked numerically along a trajectory; maximum on ellipsoid by optimisation.
2. Bifurcation normal forms (saddle-node, transcritical, pitchforks, Hopf) - analytic; Re_c about 47 is quoted from the literature, not computed.
3. Feigenbaum constants computed for logistic and sine maps (delta 4.6692, alpha -2.5029); experiments mentioned only as not reproduced.
4. Poincare section and Lorenz z-maximum map - computed (2671 maxima, branch slopes +1.61 / -1.68); the slope estimates are rough (stated); Tucker 2002 quoted from the literature.
5. Loschmidt / Zermelo paradoxes via the Ehrenfest urn - recurrence times simulated (64.0, 257.6, 1036).
6. Einstein relation and Stokes-Einstein numbers, Schmidt and Peclet numbers - arithmetic computed.
7. Szilard engine (kT ln2 at 300 K) - arithmetic; generalised second law quoted (Sagawa-Ueda), not derived.
8. Gottwald-Melbourne 0-1 test - own simplified implementation, results listed (0.82 at r=3.9, noise 0.955); limitations stated.
9. Period three, Li-Yorke, Sharkovskii; logistic window at 1+sqrt8 - sign changes of f^3(x)-x counted (1 vs 7).
10. Arnold cat map: lambda=ln((3+sqrt5)/2)=0.9624, ergodic vs mixing, grid periods computed (10, 30, 150, 25, 96, 192, 750). The bound Pi(N) <= 3N (Dyson-Falk) is quoted from memory (consistent with the computed periods).
11. Trace-determinant classification with five matrices; incompressible 2D flow Delta = (omega^2 - 2 S_ij S_ij)/4 checked symbolically.
12. Gibbs paradox - 2R ln2 = 11.5 J/K computed; otherwise conceptual.
13. Floquet multipliers, van der Pol mu=1: multiplier 8.597e-4 from the return map and from exp(oint div) agree.
14. Backward integration of Lorenz: forward-backward errors computed for two step sizes (error growth rate about e^{13T}); explanation via flipped exponents (value 14.57 for lambda_3 is the standard value, also used in the existing chapter).
15. Finite-time Lyapunov exponents of the logistic map r=3.9 - distribution computed for T=5,10,20,50; the large-deviation rate function was not computed (stated).

## Caveats
- Nothing was compiled; only brace/dollar balance, end/begin counts and label uniqueness were checked by script.
- No figures; no edits to chapters/*.tex, no git.
