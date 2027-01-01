# a_ch06_3 audit log: ch06_gaussian.tex, questions 81-120 (PP#12 ... notebook P506)

## Substantive errors found (all fixed)
- 100 (notebook P403 b): characteristic-function ratio stated as 2cos(w/2); correct ratio is cos(w/2) (sin(w)/w divided by sin(w/2)/(w/2)).
- 100 (P403 c): Blahut-Arimoto numbers were grid-limited and wrong (1.77 for a=0.4; 0.664, 0.498). Recomputed with grid-aligned discretisation: 1.792, 0.667, 0.500 (two-point input optimal for a>=1 confirmed).
- 86 (IQ06#3): Pearson correlation of (X, exp(3W)) quoted as 0.051 without comment; population value is 3*rho/sqrt(e^9-1)=0.027 (sample value is erratic, now stated).
- 85 (IQ06#2): upper-bound argument for the mixture entropy was garbled ("joint entropy bound in mixed sense"); replaced by h(X)=h(X|B)+I(X;B), I(X;B)<=H(B). Table lower/upper columns were empty; filled.
- 105 (P429 c): "mu_i+(Z_i-mu_i)=Z_i" was confusing/misleading; rewritten as Z_i=mu_i+Z_i' (offset plus fluctuation).
- 91 (JQ06#1): I(X;Y) paragraph reused Y for a second variable although Y=g(X); rewritten with another variable V.
- 94 (JQ06#4) intuition: wrong/muddled claim about discrete vs continuous and independence; rewritten.
- 95 (JQ06#5): "M orthonormal basis functions" should be r (dim of the span); fixed.
- 98 (P43): "Cholesky works for semi-definite C" is false for the plain algorithm; corrected (pivoting).
- 109 (P453): I~1.985 recomputed as 1.984 (trivial).

## Per question (order of \begin{qa}; 81 = PP#12)
81 PP#12: GLOSS+1 (Jensen).  82 PP#16: GLOSS+2 (functional derivative, digamma). All numbers recomputed OK.
83 WK#27: CLARIFIED (capacity sentence, cascade definition), GLOSS+1 (data-processing inequality). Numbers OK.
84 IQ06#1: GLOSS+1 (Mahalanobis), CLARIFIED (forward/reverse KL). D=1.0108/3.3503 and 1-D values verified.
85 IQ06#2: FIXED (bounds, table), table values verified.
86 IQ06#3: FIXED (correlation), GLOSS+1 (copula).
87 IQ06#4: GLOSS+1 (interquartile range). Cauchy and Student-t entropies verified.
88 IQ06#5: OK.
89 IQ06#6: GLOSS+1 (Wishart), CLARIFIED (assumptions), FIG ch06_audit_covbias. Bias table verified.
90 IQ06#7: CLARIFIED (JL fluctuation), GLOSS+1 (JL lemma).
91 JQ06#1: FIXED (V notation), GLOSS+1 (change of variables), caveat g'(0)=0. Values verified.
92 JQ06#2: CLARIFIED (rejection sampling sentence), FIG ch06_audit_shell. V_n and shell radii verified.
93 JQ06#3: GLOSS+1 (Cauchy-Schwarz), CLARIFIED (what to remember). Laplace numbers verified.
94 JQ06#4: FIXED intuition. Numbers verified.
95 JQ06#5: FIXED (r basis), GLOSS+1 (sufficient statistic).
96 JQ06#6: GLOSS+1 (information dimension). Numbers (0.584, 0.727, 6.027 nat) verified analytically.
97 P42: OK.  98 P43: FIXED (pivoted Cholesky), GLOSS+1 (Cholesky factor).
99 P402: OK (numbers verified).
100 P403: FIXED (cos, BA numbers), GLOSS+1 (convolution), FIG ch06_audit_unifcap.
101 P404: OK.  102 P405: OK.  103 P407: OK (numbers verified).  104 P428: OK.
105 P429: FIXED (c wording).  106 P431: OK (derivative of cos(theta) re-derived).
107 P433: OK.  108 P451: OK.  109 P453: FIXED (1.984).
110 P455: OK.  111 P485: OK.  112 P489: OK.  113 P490: OK.
114 P491: GLOSS+1 (Yule-Walker); numbers verified.
115 P492: OK (kappa=1.158 for I1/I0=0.5).  116 P494: OK.  117 P496: OK.  118 P498: OK.
119 P499: OK (lambda_1=1.113, h=1.050 verified).  120 P506: OK.

Figures: scripts/fig_audit_ch06_{covbias,shell,unifcap}.py -> figures/ch06_audit_{covbias,shell,unifcap}.pdf (labels ch06:fig-audit-*).
