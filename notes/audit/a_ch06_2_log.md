# a_ch06_2: ch06_gaussian.tex, questions 41-80 (by order of \begin{qa})

## Substantive errors found (fixed)
- Q75 (fading): "about 10x more power" to meet the 1% outage rate was wrong; guaranteeing 1.73 bit needs s*g_eps=10, s~1000, i.e. about 100x (20 dB). Fixed.
- Q44 (basis): coefficient definition x_{m,i}=<x,psi_{m,i}> contradicted x=sum[x1 psi1 - x2 psi2]; now x_{m,2}=-<x,psi_{m,2}>.
- Q52 (PAM): intuition said a flat density "needs more peak power"; wrong reason. Rewritten (Gaussian has maximal entropy at given power); caption claim "0.2-0.25 bit at moderate SNR" corrected (gap at 10 dB is 0.09 bit).
- Q60 (snapshot): -log2(Delta)=4.851 (not 4.853); eps=0.1 Laplace approx is 3.47 (exact 3.484), not 3.49; "approximation overestimates at coarse Delta" -> underestimates.
- Q73 (mmse): table recomputed on a fine grid: sigma=0.03 gave I=4.83 (was 4.754), mmse 0.00089, gap 0.012; sigma=0.29 and 2.6 changed in the 3rd digit (gap at 2.6 is 0.256, slightly above the 0.254 limit). Figure ch06_more6_mmse not regenerated (points differ slightly at small sigma).
- Q58 (assim): "16 correlated probes worth less than three independent" -> "two" (1.546 < 1.585 bit; three give 1.85).
- Q76 (iv-negh): invariance claim for h(X)-h(Y) now requires the same rescaling factor for both.
- Q64: "range six times wider" -> rms three times larger.

## Per question
41 CLARIFIED (eps defined in Chebyshev step, CLT symmetry), GLOSS+1 (law of large numbers); numbers 0.48/0.49/0.21/0.008 verified.
42 CLARIFIED (eps_n defined, last step justified), GLOSS+1 (union bound).
43 CLARIFIED (kT symbols, dBm), GLOSS+1 (sampling theorem), FIG ch06_audit_samples (fig-audit-samples).
44 FIXED (coefficient sign), GLOSS+1 (orthonormal).
45 OK.
46 GLOSS+1 (white Gaussian noise).
47 CLARIFIED (T as temperature clashed with duration T; "dimensionless" removed); numbers verified.
48 CLARIFIED (1/k^2 remark), GLOSS+1 (Fisher information); numbers verified (k=1,2,3,5).
49 GLOSS+1 (histogram plug-in); formulas checked; simulation table not re-run.
50 CLARIFIED (b used for both interval end and Laplace scale -> s), GLOSS+1 (Lagrange multipliers); entropies verified.
51 CLARIFIED (typo, "from memory" flag for rho_uv), numbers 1.485 bit verified.
52 FIXED (see above), GLOSS+1 (shaping loss); PAM table verified numerically.
53 GLOSS+1 (quantisation noise); numbers verified.
54 CLARIFIED (snr definition), GLOSS+1 (Wiener/Kalman gain); binary I_b, mmse_b verified.
55 GLOSS+1 (POD); numbers verified.
56 OK (numbers checked).
57 CLARIFIED (redundant phrase); h(f0)=1.415 nat verified.
58 FIXED (three->two), GLOSS+1 (precision).
59 CLARIFIED (negative-correlation intuition).
60 FIXED (see above), GLOSS+1 (entropy coder); numbers verified.
61 CLARIFIED (intuition sentence); numbers verified.
62 CLARIFIED (precision rule, last sentence).
63 CLARIFIED (ruler analogy, ENOB wording), GLOSS+1 (effective number of bits).
64 FIXED (range wording).
65 CLARIFIED (symmetry wording); table verified within grid accuracy.
66 GLOSS+1 (Wilks' theorem); bias table checked analytically, simulations not re-run.
67 GLOSS+1 (Batchelor scale); numbers verified analytically.
68 OK; tanh and cubic entropies verified.
69 GLOSS+1 (Cramer-Rao); table verified.
70 OK (numbers checked).
71 GLOSS+1 (excess kurtosis); D_n table verified (n=1..16).
72 CLARIFIED (Lapidoth result flagged "from memory").
73 FIXED (table), GLOSS+1 (Jensen's inequality).
74 GLOSS+1 (Blahut-Arimoto); capacities verified by own Blahut-Arimoto (0.161, 0.486, 0.942, 1.271, 1.536, 2.273; 3-level input at A=3 confirmed).
75 FIXED (100x), CLARIFIED (Rayleigh remark).
76 FIXED (invariance statement).
77 GLOSS+1 (channel dispersion, formula flagged from memory).
78 OK; Beta(2,2) -0.180 and truncated Gaussian -0.068 verified.
79 OK.
80 OK.

Totals: 8 substantive fixes, ~16 clarifications, 22 glosses (Q41-80), 1 figure (scripts/fig_audit_ch06_samples.py -> figures/ch06_audit_samples.pdf).
Not re-run: simulations in Q49, Q66; figure ch06_more6_mmse.
