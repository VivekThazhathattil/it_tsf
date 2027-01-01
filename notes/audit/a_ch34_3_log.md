# Audit log a_ch34_3 (ch34 qa blocks 99-147; number = order of \begin{qa}, source tag in brackets)

## Substantive errors fixed (recomputed in numpy/scipy)
- 125 [ML25#19]: the trained "2-16-2 network" was said to have 114 parameters; it has 82 (114 belongs to the 2-8-8-2 gradient-check net). Reran training: loss 0.016-0.024, so text fixed to 82.
- 115 [ML27#18]: residual variances of the X2-predictor in the two training environments were 0.054/0.429; recomputation gives 0.07/0.35 (consistent with the test errors quoted in the same paragraph). Also defined noise as standard deviations and X1, eps standard normal.
- 108 [ML27#11]: local log-log slope at N=1e6 is -0.23, not -0.22 (naive fit slope -0.168 and extrapolation 0.74 confirmed).
- 113 [ML27#16]: constriction PSO formula mixed forms (chi multiplying bracket with c=1.49618 is wrong); now chi=0.7298, c1=c2=2.05 inside the bracket, equivalently inertia 0.7298 with c=1.49618.
- 146 [ML11#1]: (R/gamma)^2 = (4.2/0.3)^2 = 196, not 195.
- 116 [ML27#19]: conditional coverages recomputed (|x|<0.5: 0.97, |x|>1.5: 0.82), text had 0.98 / 0.85. Mean coverage 0.900 and half-width 0.76 confirmed.
- 134 [ML26#9]: chi-square for (0.5,0.3,0.2)->(0.45,0.33,0.22), n=1e4 each: chi2=50.1 (p=1.3e-11), text had 53.3.
- 127/128/142/140/126/147/104 (minor): see per-question lines.

## Per question
99 CLARIFIED/GLOSS+1 (support/query set); MAML quadratic numbers (2, -0.4, 0, 0.81, 0.32, 9, 1.8) verified.
100 GLOSS+1 (hubness); few-shot simulation reproduced (d=16: .79/.89/.95/.97; sigma=2; d=2; d=64) within noise. OK.
101 OK (table reading consistent with text).
102 GLOSS+1 (ideal joint hypothesis); proxy-A values, 0.88 sum, rotation/translation errors verified analytically. OK.
103 GLOSS+2 (Laplace approximation, Fisher information).
104 FIXED (FedAvg equals full-batch GD only for a single full-batch step per round) + GLOSS+1 (non-IID).
105 GLOSS+2 (doubly stochastic, spectral gap); ring eigenvalues 0.873/0.127 verified; W_ii>0 stated.
106 GLOSS+1 (cross-attention); chance levels OK.
107 GLOSS+1 (mixed precision); 112 GB, 14 GB, 4.2e6 LoRA parameters verified.
108 FIXED (slope -0.23); extrapolated value and 1.773 verified.
109 GLOSS+1 (TF-IDF).
110 CLARIFIED (0.992^20=0.85 spelled out); table verified.
111 CLARIFIED (model counting); 0.44, 0.821, convolution, posterior 0.8/0.2 verified.
112 OK (Horner tree 13 nodes, example tree verified).
113 FIXED (PSO coefficients) + GLOSS+1 (no free lunch); 11^10 verified.
114 CLARIFIED (kernel concentration: inputs uniform on [0,pi], factor 0.70 per qubit, Haar mean 0) + GLOSS+2 (Haar-random, dequantisation).
115 FIXED (residual variances) + CLARIFIED (setup) + GLOSS+1 (ICA); pooled coefficients 0.21/0.79 and test MSEs verified by simulation.
116 FIXED (conditional coverage) + GLOSS+1 (exchangeable); sd 0.019 decomposition verified.
117 GLOSS+1 (upper confidence bound); peak height 1.58 verified.
118 GLOSS+1 (extended Kalman filter); k range 4.0-6.76 and RMS offset 1.9 verified.
119 GLOSS+1 (Sobol); error exponent 0.6 verified.
120 GLOSS+1 (computational graph); autograd derivatives reproduced to 6 digits.
121 OK (parameter counts 8320+8256+650=17226 verified).
122 CLARIFIED (P_peak and B defined) + GLOSS+1 (roofline); intensities and GB/s versus GFLOP/s consistent.
123 GLOSS+1 (all-reduce).
124 OK.
125 FIXED (82 parameters) + CLARIFIED (epsilon step, unit round-off u).
126 CLARIFIED (why logistic regression hides the unit bug; earlier wording "coefficient is rescaled" was wrong).
127 GLOSS+1 (level and power); sample sizes 3013/899/11620/18519 verified.
128 FIXED (throughput gain B=16 is about sevenfold, not sixfold) + GLOSS+1 (sojourn time); queue and batching numbers verified.
129 OK.
130 GLOSS+1 (Merkle tree).
131 GLOSS+1 (non-inferiority); half-widths verified.
132 GLOSS+1 (exact McNemar); p=0.0010, z=1.36, z^2 = 1.8 and 11.4 verified.
133 GLOSS+2 (CUSUM allowance, Bonferroni); 1-0.95^100 verified.
134 FIXED (chi-square value) + CLARIFIED (chi-square sentence was a fragment) + GLOSS+1 (symmetrised KL).
135 GLOSS+1 (AUC).
136 OK.
137 GLOSS+1 (MAC); 24,234 parameters, 2.80e6 MACs, activation memory verified.
138 OK; checkpoint table reproduced by simulation (2680, 2351, 2194, 2149, 2124, 2143, 2240, 2612 vs 2680 ... 2607).
139 GLOSS+1 (ZeRO/FSDP); bubble fractions, KV cache sizes verified.
140 FIXED (SQNR offset: values lie about 8 dB below 6.02 b, sign was ambiguous) + GLOSS+1 (straight-through estimator) + closing period of the question.
141 OK.
142 CLARIFIED (cross-entropy and alpha defined; T=8 attribution of the 5.6 point gain); gradient (0.510,-0.618,0.108) verified.
143 GLOSS+1 (AUC).
144 GLOSS+1 (calibrated).
145 GLOSS+2 (ELBO, tempered posterior).
146 FIXED (196) + GLOSS+1 (linearly separable).
147 CLARIFIED (784-dimensional case: h<d gives 2^100 patterns, polynomial growth only for h much larger than d) + GLOSS+1 (hyperplane arrangement); counts 56, 1024, 616666 verified.

Totals: 12 corrections (7 substantive numerical/model errors), ~10 clarifications, 40 glosses, 0 figures. Doubtful, left: simulation-based numbers I could not re-run exactly (seed-dependent tables in 100, 103-105, 112-113, 133-136, 140-145) were accepted as consistent with analytic checks.
