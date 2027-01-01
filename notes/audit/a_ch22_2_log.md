# a_ch22_2 log: chapters/ch22_statistics_learning.tex, questions 47-92

Numerics recomputed with numpy/scipy (KSG, bootstrap, JS risk, coverage tables, Kalman Riccati, t quantiles, MI of bivariate t, ESS tables, SA, surrogates, delay posterior, LOO/AIC/BIC).

## Substantive findings (listed first)
- Q66 (Pearson vs MI): the quoted histogram MI (1.42 bit for Y=X^2, 0.002 bit for an independent control) is not reproducible: 30 equal-width bins give about 2.2 bit and 0.23 bit (plug-in bias about 0.32 bit at n=2000); KSG gives 6.8 bit. FIXED with recomputed values and the bias explanation.
- Q65 (Bayesian delay): the quoted posterior probabilities are single noise realisations; sigma_n=5 case (0.81) is a lucky draw (median over 200 runs 0.42). FIXED by adding the ensemble medians and MAP hit rates.
- Q62 (ESS): for the narrow proposal N(0,0.7^2) the population ESS is zero (int p^2/q diverges); N(4,1) population ESS is e^-16. ADDED (previously the text implied a healthy ESS only as a sample artefact without the reason).
- Q49 (record length): the claim that skewness/flatness estimator correlations are rho^3, rho^4 holds only with mean subtracted and variance divided out; clarified. Flatness of the intermittent signal is exactly 3e^0.64=5.7 (5.5 measured); caption "four times more slowly" corrected to "four and a half times larger scatter".
- Q55 (James-Stein): d=1,2 rows of the positive-part risk used shrinkage constant max(d-2,0) (estimator = X); stated explicitly (a literal d-2<0 would expand, not shrink).
- Q81 (likelihood): item (iii) on reparametrisation was muddled; rewritten (likelihood values invariant, posterior density gets a Jacobian).
- Q91 (Student name): "t was Gosset's/Fisher's notation" is wrong as stated (Gosset used z); corrected and flagged as from memory.
- Q48: block-bootstrap coverage 90.5% not reproduced exactly (rerun 86.5%, width 0.467); uncertainty noted.
- Q88: SA success rates 70%/49.5% not reproduced exactly (rerun 67.5%/59%); sensitivity noted, conclusion robust.
- Q47: M3 residual 0.02 bit is noise not bias (rerun gave -0.03); reworded.

## Per question
47 FIXED (noise not bias; rerun values) + GLOSS+1 (KSG estimator)
48 FIXED (coverage uncertainty note)
49 FIXED (rho^3/rho^4 condition; flatness 5.7 exact; caption)
50 CLARIFIED ("in this realisation") + GLOSS+1 (false discovery rate)
51 OK (checked: 2.063, 1.238, MC 2.064/1.242, 15.9% / 31.5%)
52 OK (CI [0.271,39.5], [0.647,1.75], [0.79,1.31] verified)
53 OK (400/400 negative for R_u, 0 for R_b verified)
54 OK (MSE 0.5/0.36/0.333, c4 verified)
55 FIXED (d=1,2 convention) + GLOSS+1 (Stein's lemma); risk table reproduced
56 OK (I=1/2, pi^2/4 verified analytically)
57 OK (all numbers verified analytically)
58 CLARIFIED (rerun note) + GLOSS+1 (leverage); LOO/AIC/BIC rerun agrees within a few points
59 OK (P=0.2410, P-=0.3175, 0.199 bit, 0.509 bit verified)
60 OK (full coverage table reproduced exactly)
61 OK (R(f'')=0.2116, h=0.367, 0.778 verified)
62 FIXED/CLARIFIED (population ESS remarks); tail table reproduced
63 OK (Bayes numbers, power 0.505 verified)
64 OK (ball and cube volumes, 0.9^d verified)
65 FIXED (single-realisation caveat with ensemble values)
66 FIXED (MI numbers recomputed, bias explained)
67 CLARIFIED (about 4%) + GLOSS+1 (scale mixture); quantiles verified
68 OK (87.8% / 91.8% / 94.0% verified)
69 OK (formula reproduces all six quoted values to 4 digits)
70 OK
71 OK (crossings 0.63 and 2.78, tail probabilities verified)
72 OK
73 OK
74 OK
75 OK
76 FLAGGED "quoted from memory" (history paragraph)
77 OK
78 OK
79 OK (all bound values verified)
80 OK
81 FIXED (reparametrisation statement)
82 OK (Laplace 0.0492 verified)
83 OK
84 OK
85 OK (acceptance 0.048, Beta(7,15) moments verified)
86 CLARIFIED (one-sided M=19) + GLOSS+1 (phase-randomised); q=-2.59, surrogate mean 0.003 sd 0.136 reproduced
87 OK
88 CLARIFIED (rerun percentages; global minimum -1.377 at 1.566 verified)
89 OK (pi_T values, 2.2e4 and 5e8 steps verified)
90 OK
91 FIXED (t notation history) flagged from memory
92 CLARIFIED (variances in example (i)); numbers verified

Totals: errors/unreproducible numbers fixed 9 (Q47, 48, 49, 55, 62, 65, 66, 81, 88, 91 counted incl. soft ones), glosses 7, figures 0 (the range already has figures for most questions).
