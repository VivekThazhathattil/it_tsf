# Audit log a_ch02_2 (ch02, questions 51-100: more-dpi-kl ... rp-hit-4)
All numerics recomputed (scipy/numpy) unless noted. Figure scripts shared: scripts/fig_audit_ch02_classes.py -> figures/ch02_classes.pdf.

## Substantive errors found (fixed)
- 58 (more3-runs): transitions 0->1 were stated as r (starts with a one) / r-1 (starts with a zero); reversed. Fixed.
- 51 (more-dpi-kl): quantisation value for w=8 given as 0.023; the script/figure gives 0 (single cell) and with edges at multiples of w it would be 1.21; text now says 0 with the edge convention stated.
- 56 (more3-gaussd): Stein direction wrong ("samples from P, false alarms under Q" gives D(Q||P)); rewritten with the correct convention.
- 52, 54 (tails-kl, incrementkl): Stein wording ("true law P", "miss probability") ambiguous about which error is held fixed; made explicit.
- 69 (more6-revpinsker): TV=|0.01-eta|<=0.01 holds only for eta<=0.02; fixed; table column units (bit) stated.
- 71 (more6-iv-crossent): derivative of squared error missed a factor 2 (150x claim); now defined with 1/2 factor. Explanation of "loss slightly below floor" was wrong (it is sampling noise, fitting one parameter gives only 1/(2N)); fixed.
- 72 (more6-iv-isample): table said 1.6e-4 for 15 hits, text 1.5e-4; table fixed.
- 100 (rp-hit-4): finite-horizon sequence omitted n=0/n=1 zeros; fixed.
- Minor: more-maxent (continuous case needs zero mean/second moment; muddled "common mistake" sentence), note-17 (P^n -> pi needs irreducible aperiodic), more4-notmetric (first-person remark, 22.5% -> about 23%).

## Per question (order of \begin{qa}; 51..100)
51 more-dpi-kl: FIXED (w=8 value), GLOSS+2 (Stein's lemma, sufficient statistic)
52 more-tails-kl: CLARIFIED (Stein), GLOSS+1 (kurtosis/flatness); numbers verified
53 more3-sanovexam: OK (all numbers verified), GLOSS+1 (Sanov's theorem)
54 more3-incrementkl: CLARIFIED (Stein), GLOSS+1 (flatness); table verified
55 more3-emptybins: GLOSS+1 (pseudo-count); MC numbers not re-run (bias formula checked: 0.046 vs 0.0456)
56 more3-gaussd: FIXED (Stein direction); numbers verified
57 more3-invariance: OK (0.5955 bit verified), GLOSS+1 (Jacobian)
58 more3-runs: FIXED (0->1 transitions), GLOSS+1 (Vandermonde); counts, 169.3/172.2 bits verified
59 more4-notmetric: CLARIFIED (wording); 0.6184, 2.3292, 25.8% violations verified
60 more4-blockent: OK (bounds 1,0.7453,... verified), GLOSS+1 (entropy rate)
61 more4-whitenoise: OK, GLOSS+1 (exclusive or)
62 more4-maxent: CLARIFIED (zero-mean, common mistake); lambda=-0.3710, H values verified; GLOSS 0
63 more4-entprod: OK (sigma values verified by hand), GLOSS+1 (detailed balance)
64 more5-parry: CLARIFIED (N_n defined before use, AEP sentence), GLOSS+1 (AEP); Fibonacci numbers verified
65 more5-lagmi: OK (I(tau) values verified), GLOSS+1 (Kolmogorov-Sinai entropy)
66 more5-markovD: OK (0.0241/0.0298 verified), CLARIFIED (sufficient-statistic remark)
67 more6-pythag: OK (lambda=1.0874, Z=3.150, P*, 0.5409 bit verified), GLOSS+1 (I-projection)
68 more6-gprocess: OK (0.0973, 0.4199, 1.2082, OU values verified), GLOSS+1 (quadratic variation)
69 more6-revpinsker: FIXED (TV range), table units; all table entries verified
70 more6-poisson: OK (table k, false alarm, beta verified exactly), GLOSS+1 (Neyman-Pearson test)
71 more6-iv-crossent: FIXED (factor 2, explanation of loss below floor), GLOSS+1 (perplexity)
72 more6-iv-isample: FIXED (table entry), GLOSS+1 (importance sampling); exact tail 1.763e-4 verified
73 note-20241017-8: OK (0.896 nat, fluxes verified)
74 note-20241017-17: CLARIFIED (aperiodic/irreducible); P^2, P^3, eigenvalues verified
75 note-20241018-7: OK
76 note-20241018-25: OK (numbers verified), FIG ch02_classes (transition diagram with classes)
77 note-20241020-9: OK
78 note-20241020-10: OK
79 note-20241020-11: OK (P^2 verified)
80 note-20241020-14: OK
81 note-20241104-3: OK (0.7125, 0.57 verified)
82 note-20241104-4: OK
83 note-20241104-5: OK (f00=0.8, 5.0 verified)
84 note-20241113-2: OK
85 note-20241113-3: OK (tail numbers verified)
86 note-20241113-4: OK
87 note-20241104-6: OK
88 note-20241104-8: OK (0.553 bit verified)
89 note-20241114-3: OK
90 note-20241114-1: OK
91 note-20241114-2: OK
92 note-20241116-1: OK (pi, E N=p(1-p)/(q-p) rederived)
93 note-20241119-3: OK
94 note-20241122-1: OK
95 rp-prac-1: OK
96 rp-prac-2: OK (5/7)
97 rp-hit-1: OK (3/8)
98 rp-hit-2: OK (28/9)
99 rp-hit-3: OK
100 rp-hit-4: FIXED (n-sequence)

## Not re-verified
- Monte Carlo statements (simulation hit counts, KS distances, empty-bin infinity probabilities, 4000-record LLR statistics) were not re-run; the analytic parts were.
- H(Y|X)=0.4620 nat (quadrature overflowed in my check; plausible, left as is).
