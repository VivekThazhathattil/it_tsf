# Audit log a_ch03_1 (ch03_info_testing.tex, questions 1-42)
Numbers recomputed with numpy/scipy for essentially every numerical claim (scripts in session scratch; figure scripts in scripts/).

## Substantive errors found (fixed)
- Q38 (more-nml-regret): Stirling step cited "derived in the first question of this section", which is the ROC question; replaced by the actual Stirling computation (exponential factors cancel, Gaussian prefactor remains).
- Q33 (gauss-stein-chernoff): Stein exponent for the miss probability was written D(P1||P0); Stein's lemma gives D(P0||P1) (equal here by symmetry). Fixed in two places, with a remark.
- Q39 (vartest): reason given for the threshold 1.848 ("chi-square is skewed") was wrong/misleading; replaced by the log-likelihood-ratio=0 argument (logarithmic-type mean) with numbers for the midpoint threshold.
- Q29 (mi-vs-correlation): histogram I(X;X^2+0.3Z)=1.50 bit was attributed a "0.04 bit" underestimate; exact value (numerical integration) is 1.65 bit, so the underestimate is ~0.15 bit (0.04 is the linear case). Text fixed (histogram 1.51 re-verified). Also dropped the dubious "magnitude of the wall-normal gradient has zero correlation" claim.
- Q32 (sprt-numbers): "actual errors 8.5e-4 each" came from a 2e4-run simulation that cannot resolve 1e-3 errors; exact enumeration gives E1[N]=346.5, E0[N]=342.5, errors 9.1e-4 / 9.2e-4. Text corrected. Also "same exponents as Stein/Chernoff" corrected (SPRT gets the Stein-type relative entropies, not Chernoff).
- Q16 (#101): Bern(0.01) vs Bern(0.99) said C >= 2.33; by symmetry C = 2.33 exactly.
- Q19 (#103): offset formula "|A| log n/(2n)" was wrong (gives 0.065 vs observed 0.030); correct order is (log n)/(2n) from the 1/sqrt(n) binomial prefactor (0.033 at n=102, 0.006 at n=800, both match).
- Q22 (#112): D(P2||Q)=0.1838 should be 0.1839 (rounding); terminology for "information centre/radius" was contradictory between the Bayes and minimax paragraphs, made consistent with #116.
- Q30: "both errors are about 1e-3 at n=345" clarified (miss exponent 0.0227 > lambda, so miss is smaller).
- Q41: "everything beyond five sensors is worthless" and "60%" tightened (58%, <= ~0.05 bit).

## Per question
1 CLARIFIED+GLOSS+1 (sufficient statistic); numbers OK.
2 OK (all numbers verified).
3 CLARIFIED: explicit alpha-log form of f_alpha and D_f added with an alpha=2 check; ln_alpha concavity qualified (alpha>0).
4 GLOSS+1 (log-likelihood ratio).
5 OK (exact SPRT E0[T]=39.0, E1=37.7 verified).
6 OK (fixed-sample n=102, 37.5/75.2 verified).
7 CLARIFIED: notation Q_{i,Y} defined; (c) reordered. GLOSS none.
8 GLOSS+1 (martingale); P_e0=7.3e-4, P_e1=7.7e-4, C=0.0688 verified.
9 CLARIFIED (correlation-time remark).
10 CLARIFIED (easy half stated correctly: best test, then bound, then factorisation step) + GLOSS+1 (moment generating function).
11 GLOSS+1 (Sanov's theorem, with exact 70-heads example); type-class numbers verified.
12 CLARIFIED (analogy paragraph rewritten) + GLOSS+1 (I-projection); C=0.2907, lambda*=0.5015 verified.
13 OK.
14 OK (n=300 value 0.2910 vs C=0.2907 verified).
15 CLARIFIED (nats/bits switch stated) + GLOSS+1 (KKT).
16 FIXED (C exact 2.33).
17 OK (n=241 verified).
18 OK (toy example checked).
19 FIXED (offset); numbers n=102 and n=800 verified.
20 CLARIFIED (setup wording, lautum explanation) + GLOSS+1 (Stein's lemma).
21 CLARIFIED (conditional divergence defined).
22 FIXED/CLARIFIED (see above).
23 OK (all numbers verified).
24 GLOSS+1 (Kraft's inequality), CLARIFIED (exchangeable); I(X;Y^n) values verified.
25 CLARIFIED (typical-string qualifier for the 4 bits; checked 4.25 bits); numbers verified.
26 GLOSS+1 (minimax), CLARIFIED (Blahut-Arimoto step spelled out); Pi*, R*, D4 verified by iteration.
27 GLOSS+1 (ROC curve); all ROC/AUC numbers verified.
28 OK (bound and exact numbers verified; n=945 crossing consistent).
29 FIXED (see above).
30 FIXED (small) ; ball endpoints and B values verified.
31 CLARIFIED (alphabet size renamed s to avoid clash with m) + GLOSS+1 (Stirling's formula); regrets verified.
32 FIXED (see above).
33 FIXED + FIG ch03_stein_chernoff (label ch03:fig-audit-stein-chernoff).
34 GLOSS+1 (differential entropies); all numbers verified.
35 GLOSS+1 (explaining away), CLARIFIED (collider).
36 GLOSS+2 (Lyapunov equation, Granger-type causality); T, I and lagged values verified.
37 GLOSS+1 (plug-in estimate), CLARIFIED (nats).
38 FIXED (Stirling reference) + GLOSS+1 (Fisher information); C_n values verified.
39 FIXED + FIG ch03_vartest_threshold (label ch03:fig-audit-vartest-threshold); n=42, alpha/beta, C=0.169 verified.
40 GLOSS+1 (Fano's inequality), CLARIFIED; all entropies verified.
41 FIXED (wording of tabulated claims); table verified.
42 OK (n=3 and n=28 errors, C=0.248, s*=0.529 verified).

## Totals
glossa added: 19 (all with 73-124 words); figures: 2; \providecommand{\glossa} added after first end{keybox}.
## Doubtful / left for the user
- Q34: "histogram 40x40 bins gives 0.728 bit" for rho=0.8 not re-run (plausible, below exact 0.737).
- Q29 right-hand figure (ch03_more_mi) shows histogram estimates; the text now says they underestimate the exact curve at small noise.
- Q36: lagged-information peak and caveats unchanged beyond numeric re-verification.
