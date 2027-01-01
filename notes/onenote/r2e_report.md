# r2e report (round 2, chapters 20, 22, 23)
Staged file: `notes/onenote/r2e.tex` (37 qa blocks, labels `chNN:jq-k`, tags `JQNN\#k`). No figures made (none needed). Verification scripts: `scripts/r2e_verify_ch20.py`, `r2e_verify_ch22.py`, `r2e_verify_ch23.py`, `r2e_verify_ch23b.py`, `r2e_esn_lorenz.py` (all run, outputs quoted in the answers).
Dedupe method: titles of chapters/ch20,22,23 plus all staged `%%CH 20/22/23` blocks (iq1..iq8, ps*, wk*, c2*, nb*, ...) and keyword greps over every chapter/staged title; topics already present in other chapters (LASSO, Huber, Brier, spurious regression, Welford, MCMC, Kelly/horse race, secretary, Monty Hall, birthday, coupon, gambler's ruin, DMD/SINDy, convolutional-code Viterbi) were skipped. Batches r2a..r2d/f..j could not be checked (not yet staged).

## ch20 (15)
1 Bertrand paradox (three chord recipes; simulated 0.333/0.499/0.250)
2 Benford's law (scale invariance; 2^n, log-uniform, lognormal, narrow Gaussian checked)
3 St Petersburg paradox (median 4, capped-bank value L+1, log utility; simulated averages)
4 Polya random-walk recurrence (3D return probability 0.34054 from Bessel integral; DP return probabilities in 1D/2D/3D)
5 Azuma-Hoeffding / McDiarmid (empty-bins example, simulation 20000 runs)
6 Moment problem (lognormal vs perturbed lognormal, equal moments by quadrature)
7 Inspection (waiting-time) paradox (exponential and uniform gaps simulated)
8 Two-envelope paradox (proper geometric prior, exact conditional gains, total gain 0)
9 KL versus Wasserstein (Gaussians, disjoint bumps, sample W1)
10 Coin-pattern waiting times and Penney's game (Markov-chain solves; E[T]=6,4,14,10,8,20,30; 7/8, 2/3)
11 Records in an iid sequence (H_n, variance, simulation)
12 High-dimensional geometry (ball volume in shell, Gaussian norm, near-orthogonality, sampling, acceptance rates)
13 Gaussian tail / Mills ratio bounds (bounds proved, table to x=10, 6-sigma)
14 Von Neumann coin debiasing and Peres iteration (yield 0.21 vs H=0.881; Peres 0.869 simulated)
15 Overdispersion, Gamma-Poisson = negative binomial, Fano factor, dispersion test

## ch22 (11)
1 One-way ANOVA (F=3.41, p=0.048, Bonferroni follow-up)
2 Chi-square test of independence and Fisher exact test (2x3 table, 2x2 small table)
3 Return levels and Gumbel block maxima (50-year fit, bootstrap interval, simulation)
4 Bias-variance decomposition with kNN regression (table of bias2/variance/MSE from 20000 simulations)
5 Heteroscedasticity: OLS, WLS, sandwich (20000-replication simulation)
6 Quasi-Monte Carlo (scrambled Sobol vs MC, d=5, error table; slopes -0.48 and -1.35)
7 Mahalanobis distance (rho=0.9 examples, chi-square thresholds, simulated flag rate)
8 Fisher z interval for correlation (coverage 95.06% vs naive 91.6%)
9 Likelihood-ratio, Wald, score tests (Poisson example, small-sample size, reparameterisation)
10 Winner's curse / selection bias (max of 100; observed 3.54 vs true 1.77)
11 Method of moments vs MLE for the Gamma shape (variance ratio 1.63)

## ch23 (11)
1 Lyapunov spectrum by QR and Kaplan-Yorke dimension of Lorenz (0.906, -0.002, -14.570; D_KY=2.062; sum check)
2 Hidden Markov model: forward algorithm, Viterbi, smoothing (checked against brute force over 256 paths)
3 Fokker-Planck, Kramers escape rate vs exact MFPT (quadrature + 400-trajectory simulation)
4 Topological entropy via lap counting (r=4, 3.8, 1+sqrt8), relation to lambda and KS entropy
5 Chaotic advection with alternating sine-shear map (finite-time Lyapunov exponents, chaotic fraction vs amplitude)
6 Circle map, Arnold tongues, devil's staircase (tongue half-width K/2pi verified numerically)
7 Type-I intermittency scaling eps^(-1/2) (logistic map, fitted exponent -0.477)
8 Melnikov analysis of forced Duffing oscillator (integrals verified by quadrature)
9 Reservoir computing (echo state network) forecast of Lorenz (median 7.3 Lyapunov times; hyperparameter variants reported)
10 OGY control of the logistic map (window, capture time, noise tolerance simulated)
11 Master equation for immigration-death process, Poisson stationary law, batch-arrival overdispersion (numerical generator and Gillespie)

## Caveats (honest)
- ch20 #5 (McDiarmid): the proof sketch cites Hoeffding's lemma in one clause; not re-derived in full.
- ch22 #5: with only 40 points the sandwich (HC1) interval did not improve coverage in my run; reported as is.
- ch22 #3 / ch23 #3: Kramers/Gumbel statements are leading-order; Kramers formula is 10-14% off at the noise values tested (reported).
- ch23 #6: locked-fraction numbers use a crude plateau test with q<=12 and are lower bounds; the dimension 0.87 of the unlocked set at K=1 is quoted from the literature (Jensen, Bak, Bohr), not computed here.
- ch23 #8: only the Melnikov integrals were verified numerically; no simulation of the forced Duffing oscillator was run.
- ch23 #9: ESN result depends strongly on hyperparameters (a poor first configuration gave ~1.1 Lyapunov times); single random reservoir seed, 20 forecast starts.
- ch23 #10: my one-dimensional control law targets the unperturbed fixed point; the general OGY formula is only stated in words.
- Not checked against batches r2a-r2d, r2f-r2j (not staged when I ran). No further non-duplicate technical topics are being claimed exhausted: remaining candidates I did not write include Kelly criterion for ch20 (judged covered by an existing horse-race question), Wiener-Khinchin/OU spectrum (partly covered), stochastic resonance, Rossler/Duffing numerics.
