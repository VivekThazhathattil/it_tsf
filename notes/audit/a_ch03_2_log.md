# a_ch03_2 audit log: ch03_info_testing.tex, questions 43-84 (order of \begin{qa}; lines about 924-1500)

Numbers recomputed with numpy/scipy (scripts in the session scratchpad) for Q43-Q58, Q63-Q84; the original Monte-Carlo tables (Q45 SPRT, Q53, Q58 AIC, Q70) were checked for internal consistency only.

## Substantive errors found (fixed)
- Q69 (ch03:comp-p1-55): per-sample exponents at n=400 were wrong. Exact -log2(alpha)/n = 0.0785 bit (text said 0.081), Gaussian estimate gives 0.084 bit at n=400 while its n->infinity limit is 0.074 bit (text mixed the two). Rewritten; also 7.6e-11 -> 7.8e-11, 5.1e-9 -> 5.2e-9.
- Q54 (more6-design): "sign ambiguity costs roughly half a bit or more at low noise" was false (table gives 0.28 bit at sigma=0.2, 0.46 at 0.1; tends to 1 bit as sigma->0). Fixed.
- Q43 (more3-mismatch): n=100 averaging probability 2.2e-3 not reproduced (rerun 2.6e-3); softened. "order of magnitude" corrected to factor 6. Also LLR statement clarified (redescending, not "saturates").
- Q82 (iq-1): equality condition of Fano was incomplete (also needs E independent of the estimate); fixed.
- Q83 (iq-2): item 3 implied a filtered field can carry more information about the large-scale flow than the raw field (contradicts data processing); rewritten.
- Q58 (more6-iv-aic): "optimism is exactly k nats" -> "about k nats" (later text says about).
- Q64 (comp-p1-40): 7.5e-7 -> 7.7e-7 (recomputed Q(1.52/sqrt(0.1))).
- Q57 (more6-iv-pvalue): the likelihood-ratio numbers (LR 2.40, posteriors 0.71/0.21/0.024) assume real effects of random sign; the text did not say so. Stated.
- Q53 (more6-miest): "estimate near K^2/(2N ln2)" -> (K-1)^2/(2N ln2) bit (as derived in the same answer).
- Q84 (iq-3): exact sample sizes 27096/54183/95569 not reproduced by an independent search (27084/54169/95490); rounded and note added (minimal n is ill-defined to a few tens).

## Per question
43 FIXED (see above), GLOSS+1 (heavy-tailed), CLARIFIED (Q(.) defined)
44 CLARIFIED (D_3 vs D_2 labels), GLOSS+1 (Markov chain). Numbers all verified (0.2136, 0.1134, 0.3191, 0.235, 0.249).
45 GLOSS+2 (polynomial prefactor, Wald's approximation). Table: Bayes and SPRT/Wald numbers verified; Stein column recomputed as 211/389/552/707 with randomisation vs 213/392/554/709 in text (difference 2, left).
46 GLOSS+1 (dither), CLARIFIED (optimum range). Table and range efficiencies verified exactly.
47 OK (all table entries, decay rates, wrong-prior ratios verified).
48 CLARIFIED (explanation of the 0.27 Pearson "power"), GLOSS+1 (permutation test). Simulation re-run agrees (0.85 vs 0.81 at c=0.2 linear, 0.26 and 0.99 quadratic).
49 CLARIFIED (intuition rewritten), GLOSS+1 (Fisher information). Sizes, tails, 4.516 vs 4.762 verified.
50 CLARIFIED (h_b defined). All table values verified (exact, I, Fano bound).
51 CLARIFIED (Phi, Q defined), GLOSS+1 (total variation). 0.166 at c=2.38, 0.074 at c=4/3 verified.
52 OK (power table verified).
53 FIXED (K-1)^2; true value 1.485 bit verified, bias formula 0.058/0.607 verified.
54 FIXED (see above), CLARIFIED (sensitivity vs noise). Table verified to +-0.003; crossing near sigma=0.52.
55 GLOSS+1 (randomisation interpolates). All numbers verified by hand.
56 CLARIFIED (intuition sentence), GLOSS+1 (effective number of independent samples). Table verified exactly (n_eff, false alarm, power, D).
57 FIXED (random sign stated), GLOSS+1 (posterior odds = prior odds x LR). PPV values verified.
58 FIXED (exactly->about). Table arithmetic (kN/(N-k-1), gaps, AIC/AICc picks) checked; simulation not rerun.
59 FIG ch03_stopping_time (scripts/fig_audit_ch03_stopping_time.py), GLOSS+1 (stopping time), CLARIFIED (symbol clash S vs S_n: running ratio renamed L_n; "adapted" replaced).
60 OK (0.19, 0.04, 1.9, 1.2 verified).
61 OK.
62 OK (7.5, 0.0201 nat verified).
63 CLARIFIED (D(P_XY||P_X P_Y) remark). Entropies 0.971/0.881/1.601/0.251 verified.
64 FIXED (7.7e-7), CLARIFIED (costs c01, c10 defined). 0.327, 0.918 verified.
65 OK (D=2.89e-4 bit, 7e4 samples verified).
66 GLOSS+1 (type), CLARIFIED (T(tau), T_n defined). 1.09e-3, 0.0688, 0.0085 verified.
67 OK (1.737 bit, 0.3^100 verified).
68 OK (alpha, beta, Bayes thresholds k>=49, 5.2e-5, 1.0e-2 verified).
69 FIXED (see above).
70 OK (Ljung-Box formula, 18.8, 65% verified analytically; Ljung-Box rejection rates not rerun).
71 FIXED ("Chernoff entropy" -> information; Stein false-alarm exponent wording).
72 GLOSS+1 (change of measure). Exact table, randomised beta=0.1253, bound 0.017, t=3.80 verified.
73 FIG ch03_simplex (scripts/fig_audit_ch03_simplex.py), GLOSS+1 (affine subspace). lambda*=0.5055 and Bern(0.447) verified.
74 OK (3.93e-5, 2.67e-4, 8.8e-38, Gaussian values verified).
75 GLOSS+1 (cumulant generating function). Poisson rates and exact tails verified.
76 CLARIFIED (assumption that Lambda'(theta)=a' has a solution; limit step), numbers verified (1.88e-6).
77 OK (all table entries verified).
78 OK (D values and sample counts verified).
79 OK (all examples verified).
80 OK (0.0354, 0.0358, 0.0014, 0.144, 0.322 bit, 0.918 verified).
81 OK (0.0688, 0.2651, 0.0652 verified).
82 FIXED (tightness condition); m=1024 example (0.311, 0.300, 0.110) verified.
83 FIXED (item 3), GLOSS+1 (sufficient statistic). 0.486, 0.369, 1.292 verified.
84 FIXED/CLARIFIED (see above). Normal-approximation sizes, D, C-based sizes verified.

## Totals
Errors fixed: about 10 (4 numerical, 6 logical/wording). Glosses added: 17 (\glossa, yellow). Figures: 2 (ch03_stopping_time in Q59, ch03_simplex in Q73).
