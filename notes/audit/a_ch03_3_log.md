# Audit log a_ch03_3 (ch03, questions 85-125)
## Substantive errors fixed
- Q93 (JQ03#6, Cramer-Rao): MSE of the Gaussian-variance estimators was wrong for divisor n+1 (0.174 -> exact 2/(n+1)=0.182); also 0.223 -> 0.222 and 0.191 -> 0.190 (exact formulas now given).
- Q96 (JQ03#9, Rao-Blackwell): MLE row corrected to mean 0.2398, variance 0.00842 (exact), MSE 0.0087 (was 0.0086); exact variance of RB estimator 0.00805 noted.
- Q122 (PS5.6, Neyman-Pearson): likelihood ratio P1/P0 was called the "price-to-benefit" ratio; it is benefit-to-price.
- Q98 (P456): sentence on (d) "one error vanishes while the other still goes to zero" was muddled; rewritten (error under H2 is exactly 0, exponent infinite).
## Per question (85 = IQ03#4 ... 125 = PS6.10)
85 GLOSS+1 (submodular), CLARIFIED (greedy guarantee wording, evaluation counts). Table recomputed: OK.
86 GLOSS+1 (sandwich estimator), CLARIFIED (tail statement). Numbers OK.
87 GLOSS+1 (odds form), CLARIFIED (sensitivity/specificity, prior odds 1/(N-1)). Numbers OK.
88 GLOSS+1 (p uniform under null), CLARIFIED (simulation set-up: two-sided, power definition). Simulation re-run reproduces table.
89 GLOSS+2 (optional stopping, spending function). Looks table, Pocock 2.413, OBF 2.04 re-simulated: OK.
90 GLOSS+1 (power, placed in the body not in the title). Formula/numbers recomputed (31233; 122123 = 3.91x): OK; clarified halving factor.
91 GLOSS+1 (Bayes factor), CLARIFIED (the "Why" paragraph), FIG ch03_lindley (fig-audit-lindley). BF/posterior table recomputed: OK.
92 GLOSS+1 (collider). MI values recomputed (0.0024, 0.0036, 0.207, 0.031): OK.
93 FIXED (above), GLOSS+1 (Fisher information), CLARIFIED (MSE definition).
94 GLOSS+1 (average run length), CLARIFIED (Shewhart). CUSUM re-simulated (h=3,4,5: ARL0 117, 337, 929; delay 6.4, 8.4, 10.4): consistent with table within Monte Carlo noise.
95 GLOSS+1 (bootstrap), CLARIFIED (plug-in definition). Miller-Madow arithmetic OK; coverage numbers not re-run (random law not reproducible).
96 FIXED (above), GLOSS+1 (sufficient), CLARIFIED (theta needs a prior for I(theta;T)).
97 GLOSS+1 (Jeffreys prior), CLARIFIED (coverage definition). Coverage table and example intervals recomputed exactly: OK.
98 FIXED/CLARIFIED (see above). Values (0.6055, 0.6363, ln2) OK.
99 OK (numerical check recomputed).
100 GLOSS+1 (Pythagoras-type relation). Counterexample in the caveat re-verified numerically: OK.
101 GLOSS+1 (type).
102 OK.
103 OK (D(p2||p1)=D(p1||p2)=1/4 bit).
104 OK (numerical check recomputed).
105 GLOSS+1 (conditional limit theorem). Exponent and chi-square tails recomputed: OK.
106 CLARIFIED (Sanov statement). P*, Z, D* recomputed: OK.
107 CLARIFIED (MAP, q=1-p).
108 OK (negative-binomial tails recomputed).
109 OK (exact exponents recomputed).
110 OK (lambda*=0.458, C=0.1124, exact values recomputed).
111 OK (conditional probabilities recomputed).
112 OK.
113 CLARIFIED (clumsy sentence about the sample variance).
114 OK.
115 CLARIFIED (which hypothesis has mean +mu / -mu), GLOSS+1 (Markov chain). 2.885 and 1.643 bits recomputed: OK.
116 OK (all exponents recomputed, E=0.0158 bit).
117-120 OK (formulas and numbers checked).
121 GLOSS+1 (Fisher information). Numerical check recomputed: OK.
122 FIXED (benefit-to-price).
123 FIG ch03_dice_maxent (fig-audit-dice), CLARIFIED (binary entropy). t=0.6296, P*, H, D recomputed: OK.
124 OK.
125 OK.
## Figures
scripts/fig_audit_ch03_lindley.py -> figures/ch03_lindley.pdf; scripts/fig_audit_ch03_dice_maxent.py -> figures/ch03_dice_maxent.pdf
