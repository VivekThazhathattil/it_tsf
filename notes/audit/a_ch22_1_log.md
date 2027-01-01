# a_ch22_1 audit log (chapters/ch22_statistics_learning.tex, questions 1-46)
Added `\providecommand{\glossa}[2]{#1}` after the first `\end{keybox}` (no `\gloss` providecommand in this chapter).
All numerics recomputed with numpy/scipy (scratch scripts) unless noted.

## Substantive errors (fixed)
- Q18 (aic): the text said a 1.3-unit gain in -2lnL beat a penalty of 4. Correct: degree 3 -> 5 lowers -2lnL by about 5.3, which exceeds the penalty 4 by 1.3 (AIC -24.1 vs -22.8).
- Q21 (chaos): r=3.5 Lyapunov exponent written "-1.26/ln2 bits". Correct: -0.87 nats = -1.26 bits per step.
- Q3: P_e = 0.0337 corrected to 0.0336.
- Q46: -189.06 corrected to -189.09 (the AIC/BIC values were right).
- Q19: noise energy fraction 17% corrected to about 18% (simulation gives 17-19%).
- Q17: a figure reference pointed to the wrong figure ("right panel of next question"); now points to fig-aicbic.
- Q5: hard-coded "Q22 of this chapter" replaced with \qref{ch22:fishermetric}.
- Q13: text used D(P*||P_k), figure plots D(P_k||P*); a clarifying note was added.
- Q41 (EM proof): the "tangent parabolas" picture was wrong (surrogate is a minoriser); rewritten.
- Q42: confused sentence on mean/median invariance rewritten.
- Q15: "cheaper" (ambiguous direction) rewritten; the metric is sqrt2 x the Poincare half-plane length, now stated.
- Q7: entropy-power-inequality claim softened to "Stam's proof, with a Fisher information inequality".

## Verified OK (numbers recomputed)
Q1 (ROC numbers), Q2 (n=37), Q3, Q4, Q5-Q6, Q8 (not re-run: random data), Q10 (dice lambda, p, entropy), Q11, Q12 (Pythagoras numbers), Q13 (D=0.74, <1e-6 after 13-14 half-steps), Q14 (not re-run, random), Q15 (distances 0.980, 0.258, 0.243), Q16 (n=10, 50 exact), Q18/Q17 (AIC/BIC from RSS), Q20 (LZMA 12560/112/~6724 bytes), Q21 (lambda at r=3.6, 3.8, 3.95, 4), Q22 (KT table, 5/128, 0.176, regrets), Q23 (entropy rate 0.734), Q25 (regret ~43), Q26, Q27 (I(X;Y)=0.569, 0.454, 80%), Q28 (all rates and distortions), Q30 (5.15), Q31 (analytic), Q32 (all bounds), Q33 (a, b, entropies, p(4)), Q34 (information and mode counts), Q35 (Beta quantiles), Q36 (MSE algebra), Q37 (3.78, p=0.052, size table), Q38 (simulation agrees within noise: BIC ~79%, AIC ~49%), Q39 (algebra; design not re-run), Q40 (EIG maxima 1.80, 0.92, 2.27, 0.50, and values at s=2), Q42 (Bayes risks, median), Q43 (chi2 quantile, power ordering K=3 > K=8 confirmed), Q44 (gamma Fisher matrix), Q45 (Scott/FD constants), Q46 (table, weights).
Not independently reproducible (seeded simulations of the original scripts, plausible): Q8 mu-hat, Q14 EM trace, Q29 plug-in/KSG table, Q30 estimator table, Q41 numbers, Q39 design, Q46 fit parameters (noise-free log-law fit of the wake profile gives kappa about 0.33, B about 2.55, consistent with the quoted 0.333, 2.63).

## Per question
1 GLOSS+1 (likelihood ratio). 2 GLOSS+1 (large-deviation event), CLARIFIED (d', P_FA, P_M defined). 3 FIXED (0.0336), CLARIFIED (Q, Phi, d defined). 4 GLOSS+1 (Fisher information). 5 GLOSS+1 (metric tensor), FIXED (cross-ref), CLARIFIED (intermittency sentence). 6 GLOSS+1 (flatness). 7 GLOSS+1 (location Fisher information), FIXED (EPI claim). 8 OK. 9 GLOSS+1 (fluctuation-response), CLARIFIED (beta, C_V). 10 CLARIFIED (sign of lambda). 11 GLOSS+1 (I-projection), CLARIFIED. 12 GLOSS+1 (straight line in log-probability coordinates), CLARIFIED (proof completed). 13 GLOSS+1 (Sinkhorn), CLARIFIED. 14 GLOSS+1 (responsibilities), CLARIFIED. 15 GLOSS+1 (geodesics), FIXED/CLARIFIED, FIG ch22_audit_fishermetric. 16 GLOSS+1 (Sanov), CLARIFIED, FIG ch22_audit_gibbs. 17 GLOSS+1 (1/2 log2 n bits), FIXED (figure ref). 18 FIXED. 19 FIXED (18%). 20 OK. 21 FIXED (lambda units), flagged "from memory" (lambda*tau_eta ~ 0.1). 22-37 OK except as listed above (24, 25, 26, 28, 29, 30, 31, 32, 33, 34, 35, 36, 37 verified, no change). 38 GLOSS+1 (hat matrix). 39 OK. 40 OK. 41 FIXED/CLARIFIED (intuition paragraph). 42 FIXED (mean/median sentence). 43 OK. 44 CLARIFIED (theta = scale). 45 OK. 46 FIXED (-189.09).
Figures: scripts/fig_audit_ch22_fishermetric.py -> figures/ch22_audit_fishermetric.pdf; scripts/fig_audit_ch22_gibbs.py -> figures/ch22_audit_gibbs.pdf (both checked by rendering).
Doubtful, left: Q26 text "Hoeffding's inequality" for Hedge is strictly Hoeffding's lemma (not changed); Q19 "37 and 57 modes" are seed-dependent (my runs gave 37-39 and 57).
