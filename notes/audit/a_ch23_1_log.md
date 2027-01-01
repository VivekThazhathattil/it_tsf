# a_ch23_1 audit log (ch23, questions 1-43)

Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}`.
Recomputed numerically (numpy/scipy): logistic Lyapunov exponents, Lorenz t_p numbers, permutation entropies (logistic, sine, white noise, Lorenz at four sampling intervals), differential entropies, Jaynes dice, log2 C(256,8), rate-distortion table, scalar Kalman steady state and tuning table, Hermite sensor placement, Lorenz nudging observer, finite-size/finite-time Lyapunov table, transfer-entropy experiments (Q34, Q39, Q40), bias table, Kleeman numbers, entropy-production numbers. All agree except the items below.

## Substantive errors found (fixed)
- Q35 (FTLE): text said each trajectory had a random initial direction and the mean converged from below because of alignment. The original script (scripts/fig23_more_b.py) relaxes the tangent vector during the 20-unit transient, so the vector is already aligned. Text corrected. Standard deviations reproduce (1.49, 0.79, 0.32, 0.17, 0.09, 0.06); means and negative fractions at T=1 scatter by about 0.04 and 2% between seeds (my runs: mean 0.91-0.94, 29-30% negative, vs 0.861 and 31% in the table; table left as the original run, flagged in text). The alignment explanation for the std exponent -0.9 was unsupported and removed. Relative spread 10-18% corrected to 10-19% (0.17/0.906).
- Q40 (hidden driver): the quoted TE values 0.186/0.181 correspond to the simultaneous sample x_t predicting y_t (script uses source delay u=1 = concurrent), not x_t predicting y_{t+1} as the text said (that gives 0.32 bit, also non-vanishing with k). Text rewritten to match the existing numbers and figure; explanation of "why history does not help" updated (0.9^2 memory).
- Q25 (observer): initial error is 8.8, not 10; z-observation error reaches the attractor size (up to ~50), not 1-10. Fixed.
- Q41 (Szego): "narrow spectral holes (S->0)" is wrong; divergence needs a band with S=0. Fixed.

## Per question
1 GLOSS+1 (Birkhoff). Numbers OK (lambda 3.5: -0.87, 3.7: 0.355, 3.9: 0.496, 4: ln2).
2 OK (lambda3=-14.57, D_KY=2.06 verified).
3 OK (t_p values 10.9, 21.1, 31.3, 41.4 verified).
4 GLOSS+1 (SRB); CLARIFIED periodic windows near 3.83-3.85.
5 OK.
6 OK (PE example 1.055 nat, 0.589; sine 0.246; white 0.9999 verified).
7 OK (logistic r=4 h_PE 0.68 "about 0.7"; Lorenz 0.22/0.41/0.79/0.97 and d=3 0.45/0.62/0.93/1.00 reproduced).
8 OK (Gauss 2.047, Laplace 1.943, t5 1.980).
9 OK.
10 FIXED wording ("result is concave" -> entropy concave); numbers verified.
11 FIXED: entropy of air quoted from memory flagged; clarified last sentence on non-equilibrium.
12 FIXED 1.39 -> 1.40 bit (exact 1.398).
13 GLOSS+1 (Wilks); numbers OK (0.162, 0.231, 0.118).
14 OK (sync threshold 0.39 verified analytically).
15 OK.
16 OK.
17 OK.
18 OK.
19 OK (K ln(N/K) and ratios; log2 C(256,8)=48.5 verified).
20 CLARIFIED relative-noise amplification; kappa=1.14 and sensors +-0.44,1.34,2.36 verified; random median kappa 2e5 verified.
21 OK.
22 OK (table reproduced exactly).
23 OK (P-=0.02157, K=0.0794, 0.0597 bit).
24 OK.
25 FIXED (see above); conclusions (y fast, x slow, z fails) verified by simulation.
26 OK.
27 OK.
28 OK.
29 OK.
30 CLARIFIED (mean energy statement); statistical error of 4000 trajectories noted as limiting the 1/tau claim for tau=400 (not changed).
31 OK.
32 OK (0.7546, 0.27 verified).
33 OK.
34 OK (TE table, bias table, exp 2 value 0.117 reproduced).
35 FIXED (see above).
36 OK (r=3.5 words/H values and lambda(3.8)=0.432 verified).
37 OK (tuning table reproduced to within sampling noise).
38 Not recomputed (heavy); same script generated the verified FTLE part. OK, unverified.
39 OK (rho 0.80/0.59/0.53/0.17, TE list 0.073...0.013 reproduced).
40 FIXED (see above).
41 FIXED (see above); AR(1) numbers OK; the -5/3 numbers (F=0.160) not recomputed.
42 OK (all Kleeman numbers recomputed by hand).
43 OK (all numbers recomputed).

Glosses: 3 (Q1, Q4, Q13). Figures: none added.
Not done: no new figures; the existing Q35/Q40 figures were not regenerated (Q40 figure numbers 0.18 match the corrected text).
